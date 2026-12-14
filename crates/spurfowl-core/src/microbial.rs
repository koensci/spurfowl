//! Single-pass unmapped-read contamination screening for Mycoplasma, oncogenic/lab viruses
//! (EBV, HPV16/18, HBV, SV40, Sendai), mouse PDX/stroma, and Drosophila.
//!
//! Uses a 5-probe blocked Bloom filter over zero-copy mmap `.sann` sorted canonical 25-mers
//! (`(canon_25mer << 14) | taxon_code`) with exact unique-k-mer genomic breadth tracking so
//! results are deterministic across any thread count.

use crate::error::Result;
use crate::seq::mix64;
use crate::sann::format::{
    unpack_microbial_kmer, unpack_microbial_taxon, MicrobialCategory, MmapAnn,
    TAXON_SHARED_BACTERIA, TAXON_SHARED_CROSS_SPECIES, TAXON_SHARED_MYCOPLASMA, TAXON_SHARED_VIRUS,
};
use rustc_hash::FxHashSet;
use smallvec::SmallVec;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

pub const DEFAULT_MICROBIAL_K: u8 = 25;
pub const DEFAULT_MICROBIAL_STRIDE_SHIFT: u8 = 3;

const BASE_2BIT_LUT: [u8; 256] = {
    let mut t = [4u8; 256];
    t[b'A' as usize] = 0;
    t[b'a' as usize] = 0;
    t[b'C' as usize] = 1;
    t[b'c' as usize] = 1;
    t[b'G' as usize] = 2;
    t[b'g' as usize] = 2;
    t[b'T' as usize] = 3;
    t[b't' as usize] = 3;
    t
};

#[inline]
const fn bloom_probe_mask(x: u64) -> u64 {
    (1u64 << ((x >> 20) & 63))
        | (1u64 << ((x >> 26) & 63))
        | (1u64 << ((x >> 32) & 63))
        | (1u64 << ((x >> 38) & 63))
        | (1u64 << ((x >> 44) & 63))
}

/// Complexity filter rejecting homopolymers / low-complexity repeats while retaining real
/// AT-rich *Mycoplasma* and viral sequences.
#[inline]
pub fn is_informative_kmer(kmer: u64, k: usize) -> bool {
    if !(15..=25).contains(&k) {
        return false;
    }
    let mut base_cnt = [0u32; 4];
    let mut max_run = 0u32;
    let mut cur_run = 0u32;
    let mut prev_b = 4u8;
    let mut trimer_mask = 0u64;

    for i in 0..k {
        let b = ((kmer >> (2 * i)) & 0x03) as u8;
        base_cnt[b as usize] += 1;
        if b == prev_b {
            cur_run += 1;
        } else {
            prev_b = b;
            cur_run = 1;
        }
        max_run = max_run.max(cur_run);
        if i + 3 <= k {
            let tri = ((kmer >> (2 * i)) & 0x3F) as u32;
            trimer_mask |= 1u64 << tri;
        }
    }
    if max_run >= 8 {
        return false;
    }
    let max_single = ((k * 3) / 5) as u32;
    let mut distinct = 0u32;
    for &c in &base_cnt {
        if c > max_single {
            return false;
        }
        if c > 0 {
            distinct += 1;
        }
    }
    distinct >= 3 && trimer_mask.count_ones() >= if k >= 21 { 9 } else { 7 }
}

/// Stream hash-subsampled canonical k-mers (`(mix64(canon) & stride_mask) == 0`) from `seq`.
#[inline]
pub fn for_each_sampled_canonical_kmer(
    seq: &[u8],
    k: usize,
    stride_mask: u64,
    mut f: impl FnMut(u64),
) {
    if seq.len() < k || k == 0 || k > 25 {
        return;
    }
    let k_mask = (1u64 << (2 * k)) - 1;
    let rc_shift = 2 * (k - 1);
    let mut fwd = 0u64;
    let mut rc = 0u64;
    let mut valid = 0usize;
    for &b in seq {
        let code = BASE_2BIT_LUT[b as usize];
        if code >= 4 {
            fwd = 0;
            rc = 0;
            valid = 0;
            continue;
        }
        let c = code as u64;
        fwd = ((fwd << 2) | c) & k_mask;
        rc = (rc >> 2) | ((c ^ 3) << rc_shift);
        valid += 1;
        if valid >= k {
            let canon = fwd.min(rc);
            if (mix64(canon) & stride_mask) == 0 {
                f(canon);
            }
        }
    }
}

/// Runtime L2/L3-cache-friendly Bloom + mmap binary-search index over `.sann` `MicrobialKmers`.
pub struct MicrobialScreenIndex<'a> {
    ann: &'a MmapAnn,
    k: usize,
    stride_shift: u8,
    stride_mask: u64,
    bloom: Vec<u64>,
    bloom_mask: usize,
}

impl<'a> MicrobialScreenIndex<'a> {
    pub fn build(ann: &'a MmapAnn) -> Option<Self> {
        let kmers = ann.microbial_kmers();
        if kmers.is_empty() || ann.microbial_taxa().is_empty() {
            return None;
        }
        let k = ann.header().microbial_k as usize;
        let stride_shift = ann.header().microbial_stride_shift;
        let stride_mask = (1u64 << stride_shift) - 1;

        let n_words = (kmers.len() * 10 / 64).next_power_of_two().clamp(512, 1 << 20);
        let bloom_mask = n_words - 1;
        let mut bloom = vec![0u64; n_words];

        for &entry in kmers {
            let km = unpack_microbial_kmer(entry);
            let x = mix64(km) >> stride_shift;
            let idx = (x as usize) & bloom_mask;
            bloom[idx] |= bloom_probe_mask(x);
        }

        Some(Self {
            ann,
            k,
            stride_shift,
            stride_mask,
            bloom,
            bloom_mask,
        })
    }

    #[inline]
    pub fn num_taxa(&self) -> usize {
        self.ann.microbial_taxa().len()
    }

    /// Screen one unmapped read (or pair of reads) and return the winning `(taxon_code, matched_kmer_indices)`.
    pub fn screen_fragment(&self, seq1: &[u8], seq2: Option<&[u8]>) -> Option<(u16, SmallVec<[u32; 8]>)> {
        let kmers = self.ann.microbial_kmers();
        let mut hits: SmallVec<[(u16, u32); 8]> = SmallVec::new();

        let mut probe = |seq: &[u8]| {
            for_each_sampled_canonical_kmer(seq, self.k, self.stride_mask, |km| {
                let x = mix64(km) >> self.stride_shift;
                let b_idx = (x as usize) & self.bloom_mask;
                let mask = bloom_probe_mask(x);
                if (self.bloom[b_idx] & mask) != mask {
                    return;
                }
                let key = km << 14;
                let pos = kmers.partition_point(|&e| e < key);
                if pos < kmers.len() && unpack_microbial_kmer(kmers[pos]) == km {
                    hits.push((unpack_microbial_taxon(kmers[pos]), pos as u32));
                }
            });
        };

        probe(seq1);
        if let Some(s2) = seq2 {
            probe(s2);
        }

        if hits.is_empty() {
            return None;
        }
        // Sort & deduplicate `(taxon, kidx)` in O(h log h) so we count DISTINCT k-mers per taxon cleanly!
        hits.sort_unstable();
        hits.dedup();
        let mut best_taxon = u16::MAX;
        let mut best_distinct = 0usize;
        let mut i = 0usize;
        while i < hits.len() {
            let t = hits[i].0;
            let mut j = i + 1;
            while j < hits.len() && hits[j].0 == t {
                j += 1;
            }
            let cnt = j - i;
            if cnt >= 2 {
                let is_specific = t < TAXON_SHARED_MYCOPLASMA;
                let best_specific = best_taxon < TAXON_SHARED_MYCOPLASMA;
                if best_taxon == u16::MAX
                    || (is_specific && !best_specific)
                    || (is_specific == best_specific
                        && (cnt > best_distinct || (cnt == best_distinct && t < best_taxon)))
                {
                    best_taxon = t;
                    best_distinct = cnt;
                }
            }
            i = j;
        }
        if best_taxon == u16::MAX || best_distinct < 2 {
            return None;
        }
        let matched: SmallVec<[u32; 8]> = hits
            .iter()
            .filter(|&&(t, _)| t == best_taxon)
            .map(|&(_, kidx)| kidx)
            .collect();
        Some((best_taxon, matched))
    }
}

/// Deterministic accumulator of unmapped-read microbial/viral/cross-species screening hits.
#[derive(Clone, Debug, Default)]
pub struct MicrobialAccum {
    pub unmapped_screened: u64,
    pub taxon_reads: Vec<u64>,
    pub taxon_unique_kmers: Vec<FxHashSet<u32>>,
    pub shared_reads: [u64; 4],
    pub shared_unique_kmers: [FxHashSet<u32>; 4],
}

impl MicrobialAccum {
    pub fn new(num_taxa: usize) -> Self {
        Self {
            unmapped_screened: 0,
            taxon_reads: vec![0u64; num_taxa],
            taxon_unique_kmers: vec![FxHashSet::default(); num_taxa],
            shared_reads: [0u64; 4],
            shared_unique_kmers: std::array::from_fn(|_| FxHashSet::default()),
        }
    }

    pub fn record(&mut self, taxon: u16, matched_kmers: &[u32]) {
        if (taxon as usize) < self.taxon_reads.len() {
            self.taxon_reads[taxon as usize] += 1;
            let set = &mut self.taxon_unique_kmers[taxon as usize];
            for &k in matched_kmers {
                if set.len() >= 20_000 {
                    break;
                }
                set.insert(k);
            }
        } else {
            let slot = match taxon {
                TAXON_SHARED_MYCOPLASMA => 0,
                TAXON_SHARED_VIRUS => 1,
                TAXON_SHARED_CROSS_SPECIES => 2,
                TAXON_SHARED_BACTERIA => 3,
                _ => return,
            };
            self.shared_reads[slot] += 1;
            let set = &mut self.shared_unique_kmers[slot];
            for &k in matched_kmers {
                if set.len() >= 20_000 {
                    break;
                }
                set.insert(k);
            }
        }
    }

    pub fn merge_from(&mut self, other: Self) {
        self.unmapped_screened += other.unmapped_screened;
        for (a, b) in self.taxon_reads.iter_mut().zip(other.taxon_reads) {
            *a += b;
        }
        for (a, b) in self.taxon_unique_kmers.iter_mut().zip(other.taxon_unique_kmers) {
            if a.len() < 20_000 {
                let mut sorted_b: Vec<u32> = b.into_iter().collect();
                sorted_b.sort_unstable();
                for k in sorted_b {
                    if a.len() >= 20_000 {
                        break;
                    }
                    a.insert(k);
                }
            }
        }
        for i in 0..4 {
            self.shared_reads[i] += other.shared_reads[i];
            if self.shared_unique_kmers[i].len() < 20_000 {
                let mut sorted_b: Vec<u32> = other.shared_unique_kmers[i].iter().copied().collect();
                sorted_b.sort_unstable();
                for k in sorted_b {
                    if self.shared_unique_kmers[i].len() >= 20_000 {
                        break;
                    }
                    self.shared_unique_kmers[i].insert(k);
                }
            }
        }
    }
}

#[derive(Clone, Debug)]
pub struct MicrobialHitRow {
    pub name: String,
    pub category: MicrobialCategory,
    pub accession: String,
    pub reads: u64,
    pub rpm: f64,
    pub unique_kmers: usize,
    pub status: &'static str,
}

#[derive(Clone, Debug, Default)]
pub struct MicrobialReport {
    pub unmapped_screened: u64,
    pub mycoplasma_status: &'static str,
    pub viral_hits: Vec<String>,
    pub cross_species_hits: Vec<String>,
    pub rows: Vec<MicrobialHitRow>,
}

/// Summarize microbial/viral/mouse-PDX screening hits into calibrated RPM & status calls.
pub fn summarize_microbial(
    ann: &MmapAnn,
    accum: &MicrobialAccum,
    total_fragments: u64,
) -> MicrobialReport {
    let denom_m = (total_fragments.max(1) as f64) / 1_000_000.0;
    let mut rows = Vec::new();
    let mut myco_reads_sum = accum.shared_reads[0];
    let mut myco_rpm_sum = (accum.shared_reads[0] as f64) / denom_m;
    let mut myco_uniq_sum = 0usize;
    let mut viral_hits = Vec::new();
    let mut cross_hits = Vec::new();

    for (i, t) in ann.microbial_taxa().iter().enumerate() {
        let reads = accum.taxon_reads.get(i).copied().unwrap_or(0);
        let uniq = accum.taxon_unique_kmers.get(i).map(|s| s.len()).unwrap_or(0);
        if reads == 0 {
            continue;
        }
        let rpm = reads as f64 / denom_m;
        let cat = MicrobialCategory::from_u32(t.category);
        let name = ann.str_of(t.name).to_owned();
        let acc = ann.str_of(t.accession).to_owned();
        let status = if reads >= 50 && uniq >= 25 && rpm >= 100.0 {
            "Contaminated"
        } else if reads >= 10 && uniq >= 8 && rpm >= 10.0 {
            "Low_Trace"
        } else {
            "Background"
        };
        if cat == MicrobialCategory::Mycoplasma {
            myco_reads_sum += reads;
            myco_rpm_sum += rpm;
            myco_uniq_sum += uniq;
        }
        if status != "Background" {
            match cat {
                MicrobialCategory::Virus => viral_hits.push(format!("{name}({rpm:.1}RPM)")),
                MicrobialCategory::CrossSpecies => cross_hits.push(format!("{name}({rpm:.1}RPM)")),
                _ => {}
            }
        }
        rows.push(MicrobialHitRow {
            name,
            category: cat,
            accession: acc,
            reads,
            rpm,
            unique_kmers: uniq,
            status,
        });
    }

    // Surface shared-LCA reads for Mycoplasma / Virus / CrossSpecies / Bacteria when present
    const SHARED_META: [(&str, MicrobialCategory); 4] = [
        ("Mycoplasma_spp_shared_LCA", MicrobialCategory::Mycoplasma),
        ("Virus_shared_LCA", MicrobialCategory::Virus),
        ("CrossSpecies_shared_LCA", MicrobialCategory::CrossSpecies),
        ("Bacteria_shared_LCA", MicrobialCategory::BacteriaOther),
    ];
    for (slot, &(sname, cat)) in SHARED_META.iter().enumerate() {
        let r = accum.shared_reads[slot];
        let u = accum.shared_unique_kmers[slot].len();
        if r > 0 {
            let rpm = r as f64 / denom_m;
            // Enforce the same distinct-kmer breadth check as species-specific taxa so a single
            // low-complexity/rRNA repeat k-mer cannot trigger a false Contaminated call!
            let st = if r >= 50 && u >= 25 && rpm >= 100.0 {
                "Contaminated"
            } else if r >= 10 && u >= 8 && rpm >= 10.0 {
                "Low_Trace"
            } else {
                "Background"
            };
            rows.push(MicrobialHitRow {
                name: sname.to_owned(),
                category: cat,
                accession: "LCA".to_owned(),
                reads: r,
                rpm,
                unique_kmers: u,
                status: st,
            });
        }
    }

    rows.sort_unstable_by_key(|a| std::cmp::Reverse(a.reads));

    let myco_total_uniq = myco_uniq_sum + accum.shared_unique_kmers[0].len();
    let mycoplasma_status = if myco_reads_sum >= 50
        && myco_rpm_sum >= 100.0
        && myco_total_uniq >= 25
    {
        "Contaminated"
    } else if myco_reads_sum >= 10
        && myco_rpm_sum >= 10.0
        && myco_total_uniq >= 8
    {
        "Low_Trace"
    } else {
        "Clean"
    };

    MicrobialReport {
        unmapped_screened: accum.unmapped_screened,
        mycoplasma_status,
        viral_hits,
        cross_species_hits: cross_hits,
        rows,
    }
}

pub fn write_microbial_tsv(path: &Path, report: &MicrobialReport) -> Result<()> {
    let f = File::create(path)?;
    let mut w = BufWriter::new(f);
    writeln!(
        w,
        "Taxon\tCategory\tAccession\tReads\tRPM\tUnique_Kmers\tStatus"
    )?;
    for r in &report.rows {
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{:.2}\t{}\t{}",
            r.name,
            r.category.as_str(),
            r.accession,
            r.reads,
            r.rpm,
            r.unique_kmers,
            r.status
        )?;
    }
    w.flush()?;
    Ok(())
}
