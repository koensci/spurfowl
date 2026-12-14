//! Single-pass streaming PCR & optical duplicate collapsing for DNA WES / targeted panels.
//!
//! Uses **256-way sharded exact 64-bit fragment tables** partitioned by the top 8 bits of the
//! canonical fragment key so individual shards resize incrementally (`~2 MB` spike instead of a
//! `~600 MB` global 2× resize spike) and are dropped immediately after streaming finishes.

use crate::seq::mix64;
use rustc_hash::FxHashSet;

const NUM_SHARDS: usize = 256;

/// Optional UMI extraction mode from FASTQ read headers.
#[derive(Copy, Clone, Debug, Eq, PartialEq, Default)]
pub enum UmiMode {
    /// No UMI tags; collapse purely on `(chrom, 5'_r1, 5'_r2, strand_pair)`.
    #[default]
    None,
    /// Trailing `:UMI` token in read ID (e.g. `@INST:RUN:FC:1:1101:1000:2000:ACGTACGT`).
    ColonSuffix,
    /// Trailing `_UMI` token in read ID (e.g. `@READ1_ACGTACGT`).
    UnderscoreSuffix,
    /// `RX:Z:UMI` or `UMI:Z:UMI` tag in FASTQ header comment.
    HeaderTag,
    /// Auto-detect `RX:Z:` tag first, then `_UMI` / `:UMI` suffix if pure ACGT (len 4..=24).
    Auto,
}

impl UmiMode {
    pub fn parse(s: &str) -> Option<Self> {
        match s.trim().to_ascii_lowercase().as_str() {
            "none" | "off" => Some(Self::None),
            "colon" | "colon-suffix" => Some(Self::ColonSuffix),
            "underscore" | "underscore-suffix" => Some(Self::UnderscoreSuffix),
            "tag" | "header-tag" | "rx" => Some(Self::HeaderTag),
            "auto" => Some(Self::Auto),
            _ => None,
        }
    }
}

/// Extract a 64-bit UMI hash from a FASTQ header line (with or without leading `@`), or `0` if absent.
#[inline]
pub fn extract_umi_hash(header: &[u8], mode: UmiMode) -> u64 {
    if mode == UmiMode::None || header.is_empty() {
        return 0;
    }
    let clean = header.strip_prefix(b"@").unwrap_or(header);
    let umi_slice = match mode {
        UmiMode::None => None,
        UmiMode::HeaderTag => find_header_tag_umi(clean),
        UmiMode::ColonSuffix => find_suffix_umi(clean, b':'),
        UmiMode::UnderscoreSuffix => find_suffix_umi(clean, b'_'),
        UmiMode::Auto => find_header_tag_umi(clean)
            .or_else(|| find_suffix_umi(clean, b'_'))
            .or_else(|| find_suffix_umi(clean, b':')),
    };
    match umi_slice {
        Some(u) => hash_umi_bytes(u),
        None => 0,
    }
}

fn find_header_tag_umi(header: &[u8]) -> Option<&[u8]> {
    for tok in header.split(|&b| b == b' ' || b == b'\t') {
        if let Some(rest) = tok
            .strip_prefix(b"RX:Z:")
            .or_else(|| tok.strip_prefix(b"UMI:Z:"))
        {
            if is_valid_umi(rest) {
                return Some(rest);
            }
        }
    }
    None
}

fn find_suffix_umi(header: &[u8], sep: u8) -> Option<&[u8]> {
    let first_tok = header.split(|&b| b == b' ' || b == b'\t').next()?;
    let idx = first_tok.iter().rposition(|&b| b == sep)?;
    let cand = &first_tok[idx + 1..];
    if is_valid_umi(cand) {
        Some(cand)
    } else {
        None
    }
}

#[inline]
fn is_valid_umi(s: &[u8]) -> bool {
    if s.len() < 4 || s.len() > 24 {
        return false;
    }
    let mut bases = 0usize;
    for &b in s {
        match b {
            b'A' | b'C' | b'G' | b'T' | b'N' | b'a' | b'c' | b'g' | b't' | b'n' => bases += 1,
            b'+' | b'-' => {}
            _ => return false,
        }
    }
    bases >= 4
}

#[inline]
fn hash_umi_bytes(umi: &[u8]) -> u64 {
    let mut h = 0x9E37_79B9_7F4A_7C15u64;
    for &b in umi {
        let up = b.to_ascii_uppercase();
        h = mix64(h ^ (up as u64));
    }
    if h == 0 { 1 } else { h }
}

/// Compute canonical 64-bit fragment deduplication key for a paired-end alignment.
#[inline]
pub fn paired_fragment_key(
    chrom_id: u32,
    r1_5p: u32,
    r2_5p: u32,
    is_f1r2: bool,
    umi_hash: u64,
) -> u64 {
    let a = ((chrom_id as u64) << 33) | ((r1_5p as u64) << 1) | (is_f1r2 as u64);
    let b = ((r2_5p as u64) << 1) | 0x8000_0000_0000_0000;
    let base = mix64(a ^ mix64(b));
    if umi_hash != 0 {
        mix64(base ^ umi_hash)
    } else {
        base
    }
}

/// Compute canonical 64-bit fragment deduplication key for a single-end alignment.
#[inline]
pub fn single_fragment_key(chrom_id: u32, unclipped_5p: u32, is_rc: bool, umi_hash: u64) -> u64 {
    let a = ((chrom_id as u64) << 33) | ((unclipped_5p as u64) << 1) | (is_rc as u64);
    let base = mix64(a);
    if umi_hash != 0 {
        mix64(base ^ umi_hash)
    } else {
        base
    }
}

/// Compute summed Phred base quality for ranking duplicate representatives.
#[inline]
pub fn sum_base_qual(qual: &[u8]) -> u32 {
    let mut s = 0u32;
    for &q in qual {
        s += q.saturating_sub(33) as u32;
    }
    s
}

/// 256-way sharded streaming PCR/optical duplicate filter.
///
/// Sharding by `(key >> 56)` avoids simultaneous global hash-table doubling spikes on 50–70M
/// fragment WES datasets while preserving exact 64-bit deduplication and thread determinism.
pub struct StreamingDeduper {
    shards: Vec<FxHashSet<u64>>,
    pub enabled: bool,
    pub total_fragments: u64,
    pub duplicate_fragments: u64,
    pub umi_tagged_fragments: u64,
}

impl StreamingDeduper {
    pub fn new(enabled: bool) -> Self {
        let shards = if enabled {
            (0..NUM_SHARDS).map(|_| FxHashSet::default()).collect()
        } else {
            Vec::new()
        };
        Self {
            shards,
            enabled,
            total_fragments: 0,
            duplicate_fragments: 0,
            umi_tagged_fragments: 0,
        }
    }

    /// Test and record a canonical fragment key.
    /// Returns `true` if **unique**, `false` if a **PCR/optical duplicate**.
    #[inline]
    pub fn accept(&mut self, key: u64, has_umi: bool) -> bool {
        self.total_fragments += 1;
        if has_umi {
            self.umi_tagged_fragments += 1;
        }
        if !self.enabled {
            return true;
        }
        let shard_idx = (key >> 56) as usize;
        if self.shards[shard_idx].insert(key) {
            true
        } else {
            self.duplicate_fragments += 1;
            false
        }
    }

    /// Record a duplicate already eliminated during in-wave best-BQ selection.
    #[inline]
    pub fn record_skipped_duplicate(&mut self, has_umi: bool) {
        self.total_fragments += 1;
        self.duplicate_fragments += 1;
        if has_umi {
            self.umi_tagged_fragments += 1;
        }
    }

    #[inline]
    pub fn duplicate_rate(&self) -> f64 {
        if self.total_fragments == 0 {
            0.0
        } else {
            self.duplicate_fragments as f64 / self.total_fragments as f64
        }
    }

    pub fn unique_count(&self) -> usize {
        self.shards.iter().map(FxHashSet::len).sum()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_umi_extraction() {
        assert_ne!(
            extract_umi_hash(b"@INST:1:FC:1:1101:100:200:ACGTACGT 1:N:0:1", UmiMode::ColonSuffix),
            0
        );
        assert_eq!(
            extract_umi_hash(b"@READ1_TGCATGCA", UmiMode::UnderscoreSuffix),
            extract_umi_hash(b"@READ2 RX:Z:TGCATGCA", UmiMode::HeaderTag)
        );
        assert_eq!(extract_umi_hash(b"@READ1_TGCATGCA", UmiMode::None), 0);
    }

    #[test]
    fn test_streaming_dedup_sharded() {
        let mut d = StreamingDeduper::new(true);
        let k1 = paired_fragment_key(0, 1000, 1250, true, 0);
        let k2 = paired_fragment_key(0, 1000, 1250, true, 0);
        let k3 = paired_fragment_key(0, 1000, 1250, false, 0);
        assert!(d.accept(k1, false));
        assert!(!d.accept(k2, false));
        assert!(d.accept(k3, false));
        assert_eq!(d.total_fragments, 3);
        assert_eq!(d.duplicate_fragments, 1);
        assert_eq!(d.unique_count(), 2);
    }
}
