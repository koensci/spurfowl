//! Flat-buffer recycled streaming FASTQ reader (`QualFastqChunk`, zero per-read heap allocations)
//! supporting plain `.fastq`, `.fastq.gz` (`zlib-ng`), comma-separated multi-lane paths,
//! `--interleaved` paired-end streams, and `-` stdin.
//!
//! Completely skips `@header` storage unless `umi_mode != UmiMode::None` (when UMI hashes are
//! extracted inline into a flat `Vec<u64>`), keeping peak in-flight FASTQ RAM under ~50 MB.

use crate::dedup::{extract_umi_hash, UmiMode};
use crate::error::{Result, SpurfowlError};
use flate2::read::MultiGzDecoder;
use std::collections::VecDeque;
use std::fs::File;
use std::io::{self, BufRead, BufReader, Read};
use std::path::{Path, PathBuf};

/// Default records/pairs per parallel chunk (4,096 pairs × ~300 B × 2 mates ≈ 2.45 MB).
pub const DEFAULT_CHUNK_SIZE: usize = 4_096;

/// Recommended bounded wave/pool capacity (`n_threads + 6`) capping in-flight FASTQ RAM < 50 MB.
#[inline]
pub fn recommended_pool_capacity(n_threads: usize) -> usize {
    n_threads.max(1) + 6
}

/// Flat-buffer FASTQ chunk sharing a single `offsets` vector between `seqs` and `quals`
/// (zero per-read `Vec<u8>` allocations; recyclable across waves via `clear_for_reuse`).
#[derive(Clone, Debug, Default)]
pub struct QualFastqChunk {
    pub seqs: Vec<u8>,
    pub quals: Vec<u8>,
    pub offsets: Vec<u32>,
    /// 64-bit hash of each stripped read name (`@NAME`, before whitespace, minus `/1` or `/2`)
    /// for O(1) paired-end R1/R2 synchronization verification.
    pub name_hashes: Vec<u64>,
    /// Populated only when `umi_mode != UmiMode::None` (otherwise empty, 0 bytes).
    pub umi_hashes: Vec<u64>,
}

/// Fast 64-bit FNV-1a hash of a stripped FASTQ read name (drops leading `@`, anything after
/// ASCII whitespace, and trailing `/1` or `/2` mate suffix).
#[inline]
fn hash_read_name(header_line: &[u8]) -> u64 {
    let mut s = header_line.strip_prefix(b"@").unwrap_or(header_line);
    if let Some(ws) = s.iter().position(|&b| b == b' ' || b == b'\t') {
        s = &s[..ws];
    }
    if s.len() >= 2 && s[s.len() - 2] == b'/' && (s[s.len() - 1] == b'1' || s[s.len() - 1] == b'2')
    {
        s = &s[..s.len() - 2];
    }
    let mut h: u64 = 0xcbf29ce484222325;
    for &b in s {
        h ^= b as u64;
        h = h.wrapping_mul(0x100000001b3);
    }
    h
}

impl QualFastqChunk {
    pub fn with_capacity(max_records: usize, store_umis: bool) -> Self {
        let mut offsets = Vec::with_capacity(max_records + 1);
        offsets.push(0);
        Self {
            seqs: Vec::with_capacity(max_records * 152),
            quals: Vec::with_capacity(max_records * 152),
            offsets,
            name_hashes: Vec::with_capacity(max_records),
            umi_hashes: if store_umis {
                Vec::with_capacity(max_records)
            } else {
                Vec::new()
            },
        }
    }

    #[inline]
    pub fn clear_for_reuse(&mut self) {
        self.seqs.clear();
        self.quals.clear();
        self.offsets.clear();
        self.offsets.push(0);
        self.name_hashes.clear();
        self.umi_hashes.clear();
    }

    #[inline]
    pub fn len(&self) -> usize {
        self.offsets.len().saturating_sub(1)
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    #[inline]
    pub fn seq(&self, idx: usize) -> &[u8] {
        let s = self.offsets[idx] as usize;
        let e = self.offsets[idx + 1] as usize;
        &self.seqs[s..e]
    }

    #[inline]
    pub fn qual(&self, idx: usize) -> &[u8] {
        let s = self.offsets[idx] as usize;
        let e = self.offsets[idx + 1] as usize;
        &self.quals[s..e]
    }

    #[inline]
    pub fn umi(&self, idx: usize) -> u64 {
        self.umi_hashes.get(idx).copied().unwrap_or(0)
    }
}

/// Flat-buffer paired-end chunk pair `(r1, r2)`.
#[derive(Clone, Debug, Default)]
pub struct PairedQualChunk {
    pub chunk_id: u64,
    pub r1: QualFastqChunk,
    pub r2: QualFastqChunk,
}

impl PairedQualChunk {
    pub fn with_capacity(max_pairs: usize, store_umis: bool) -> Self {
        Self {
            chunk_id: 0,
            r1: QualFastqChunk::with_capacity(max_pairs, store_umis),
            r2: QualFastqChunk::with_capacity(max_pairs, false),
        }
    }

    #[inline]
    pub fn clear_for_reuse(&mut self) {
        self.r1.clear_for_reuse();
        self.r2.clear_for_reuse();
    }

    #[inline]
    pub fn len(&self) -> usize {
        self.r1.len()
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.r1.is_empty()
    }
}

/// Split a comma-separated FASTQ path specification (preserving `-` for stdin).
pub fn split_lane_paths(path: &Path) -> Vec<PathBuf> {
    let s = path.to_string_lossy();
    if s == "-" {
        return vec![PathBuf::from("-")];
    }
    if s.contains(',') {
        s.split(',')
            .map(str::trim)
            .filter(|p| !p.is_empty())
            .map(PathBuf::from)
            .collect()
    } else {
        vec![path.to_path_buf()]
    }
}

fn open_fastq_stream(path: &Path) -> Result<Box<dyn BufRead + Send>> {
    if path == Path::new("-") {
        let mut stdin = BufReader::with_capacity(512 * 1024, io::stdin());
        let buf = stdin.fill_buf()?;
        let is_gz = buf.len() >= 2 && buf[0] == 0x1f && buf[1] == 0x8b;
        if is_gz {
            Ok(Box::new(BufReader::with_capacity(
                512 * 1024,
                MultiGzDecoder::new(stdin),
            )))
        } else {
            Ok(Box::new(stdin))
        }
    } else {
        let mut f = File::open(path).map_err(|e| SpurfowlError::io_path(path, e))?;
        let mut magic = [0u8; 2];
        let n = f.read(&mut magic).map_err(|e| SpurfowlError::io_path(path, e))?;
        let is_gz = n >= 2 && magic == [0x1f, 0x8b];
        let f2 = File::open(path).map_err(|e| SpurfowlError::io_path(path, e))?;
        if is_gz {
            Ok(Box::new(BufReader::with_capacity(
                512 * 1024,
                MultiGzDecoder::new(f2),
            )))
        } else {
            Ok(Box::new(BufReader::with_capacity(512 * 1024, f2)))
        }
    }
}

/// Multi-lane sequential single-stream flat-buffer FASTQ reader.
pub struct FastqReader {
    pending: VecDeque<PathBuf>,
    current: Option<Box<dyn BufRead + Send>>,
    umi_mode: UmiMode,
    line_buf: Vec<u8>,
}

impl FastqReader {
    pub fn open(path: &Path, umi_mode: UmiMode) -> Result<Self> {
        let lanes = split_lane_paths(path);
        if lanes.is_empty() {
            return Err(SpurfowlError::Config("empty FASTQ path".into()));
        }
        let mut pending: VecDeque<PathBuf> = lanes.into();
        let first = pending.pop_front().unwrap();
        let current = Some(open_fastq_stream(&first)?);
        Ok(Self {
            pending,
            current,
            umi_mode,
            line_buf: Vec::with_capacity(512),
        })
    }

    fn read_line_into_scratch(&mut self, allow_next_lane: bool) -> Result<bool> {
        loop {
            let reader = match self.current.as_mut() {
                Some(r) => r,
                None => return Ok(false),
            };
            self.line_buf.clear();
            let n = reader.read_until(b'\n', &mut self.line_buf)?;
            if n == 0 {
                if allow_next_lane {
                    if let Some(next_path) = self.pending.pop_front() {
                        self.current = Some(open_fastq_stream(&next_path)?);
                        continue;
                    }
                }
                self.current = None;
                return Ok(false);
            }
            while self.line_buf.last().is_some_and(|&b| b == b'\n' || b == b'\r') {
                self.line_buf.pop();
            }
            return Ok(true);
        }
    }

    /// Append one FASTQ record directly into flat `chunk`. Returns `Ok(false)` at EOF.
    pub fn read_into_chunk(&mut self, chunk: &mut QualFastqChunk, record_umi: bool) -> Result<bool> {
        self.read_into_chunk_opt(chunk, record_umi, true)
    }

    fn read_into_chunk_opt(
        &mut self,
        chunk: &mut QualFastqChunk,
        record_umi: bool,
        allow_next_lane: bool,
    ) -> Result<bool> {
        // 1. Header line (only R1 / single-end line 1 may advance to next lane on EOF)
        loop {
            if !self.read_line_into_scratch(allow_next_lane)? {
                return Ok(false);
            }
            if !self.line_buf.is_empty() {
                break;
            }
        }
        if self.line_buf.first() != Some(&b'@') {
            return Err(SpurfowlError::Parse(format!(
                "expected FASTQ '@' header, got {:?}",
                String::from_utf8_lossy(&self.line_buf)
            )));
        }
        chunk.name_hashes.push(hash_read_name(&self.line_buf));
        if record_umi && self.umi_mode != UmiMode::None {
            chunk
                .umi_hashes
                .push(extract_umi_hash(&self.line_buf, self.umi_mode));
        }

        // 2. Sequence line (mid-record EOF must error, never cross lane!)
        if !self.read_line_into_scratch(false)? {
            return Err(SpurfowlError::Parse("truncated FASTQ sequence line".into()));
        }
        let seq_len = self.line_buf.len();
        chunk.seqs.extend_from_slice(&self.line_buf);

        // 3. '+' separator line
        if !self.read_line_into_scratch(false)? {
            return Err(SpurfowlError::Parse("truncated FASTQ '+' separator line".into()));
        }
        if self.line_buf.first() != Some(&b'+') {
            return Err(SpurfowlError::Parse(format!(
                "expected FASTQ '+' separator, got {:?}",
                String::from_utf8_lossy(&self.line_buf)
            )));
        }

        // 4. Quality line
        if !self.read_line_into_scratch(false)? {
            return Err(SpurfowlError::Parse("truncated FASTQ quality line".into()));
        }
        if self.line_buf.len() != seq_len {
            return Err(SpurfowlError::Parse(format!(
                "FASTQ seq len ({seq_len}) != qual len ({})",
                self.line_buf.len()
            )));
        }
        chunk.quals.extend_from_slice(&self.line_buf);
        let new_off = u32::try_from(chunk.seqs.len())
            .map_err(|_| SpurfowlError::Parse("FASTQ chunk exceeds 4 GiB offset limit".into()))?;
        chunk.offsets.push(new_off);
        Ok(true)
    }

    /// Fill `chunk` with up to `max_records`. Returns `Ok(false)` at EOF.
    pub fn fill_chunk(&mut self, chunk: &mut QualFastqChunk, max_records: usize) -> Result<bool> {
        chunk.clear_for_reuse();
        let record_umi = self.umi_mode != UmiMode::None;
        for _ in 0..max_records {
            if !self.read_into_chunk(chunk, record_umi)? {
                break;
            }
        }
        Ok(!chunk.is_empty())
    }
}

/// Paired-end flat-buffer FASTQ reader supporting separate R1/R2 files or `--interleaved` stream.
pub enum PairedFastqReader {
    Separate {
        r1: FastqReader,
        r2: FastqReader,
    },
    Interleaved {
        stream: FastqReader,
    },
}

impl PairedFastqReader {
    pub fn open_separate(r1_path: &Path, r2_path: &Path, umi_mode: UmiMode) -> Result<Self> {
        Ok(Self::Separate {
            r1: FastqReader::open(r1_path, umi_mode)?,
            r2: FastqReader::open(r2_path, UmiMode::None)?,
        })
    }

    pub fn open_interleaved(path: &Path, umi_mode: UmiMode) -> Result<Self> {
        Ok(Self::Interleaved {
            stream: FastqReader::open(path, umi_mode)?,
        })
    }

    /// Fill `pair_chunk` with up to `max_pairs`. Returns `Ok(false)` at EOF.
    pub fn fill_chunk(
        &mut self,
        pair_chunk: &mut PairedQualChunk,
        chunk_id: u64,
        max_pairs: usize,
    ) -> Result<bool> {
        pair_chunk.clear_for_reuse();
        pair_chunk.chunk_id = chunk_id;
        match self {
            Self::Separate { r1, r2 } => {
                // Decompress R1 and R2 .fastq.gz streams in parallel into flat buffers!
                let (res1, res2) = std::thread::scope(|s| {
                    let h2 = s.spawn(|| r2.fill_chunk(&mut pair_chunk.r2, max_pairs));
                    let res1 = r1.fill_chunk(&mut pair_chunk.r1, max_pairs);
                    let res2 = h2.join().expect("R2 reader thread panicked");
                    (res1, res2)
                });
                let _ = res1?;
                let _ = res2?;
                if pair_chunk.r1.len() != pair_chunk.r2.len() {
                    return Err(SpurfowlError::Parse(format!(
                        "R1 ({}) and R2 ({}) FASTQ files have mismatched read counts",
                        pair_chunk.r1.len(),
                        pair_chunk.r2.len()
                    )));
                }
                if pair_chunk.r1.name_hashes != pair_chunk.r2.name_hashes {
                    let bad_idx = pair_chunk
                        .r1
                        .name_hashes
                        .iter()
                        .zip(&pair_chunk.r2.name_hashes)
                        .position(|(a, b)| a != b)
                        .unwrap_or(0);
                    return Err(SpurfowlError::Parse(format!(
                        "R1 and R2 FASTQ read names are out of sync at chunk {chunk_id} pair {bad_idx}"
                    )));
                }
            }
            Self::Interleaved { stream } => {
                let rec_umi = stream.umi_mode != UmiMode::None;
                for pi in 0..max_pairs {
                    if !stream.read_into_chunk_opt(&mut pair_chunk.r1, rec_umi, true)? {
                        break;
                    }
                    // R2 must reside in the SAME lane file as R1 (allow_next_lane = false)!
                    if !stream.read_into_chunk_opt(&mut pair_chunk.r2, false, false)? {
                        return Err(SpurfowlError::Parse(
                            "interleaved FASTQ ended after R1 without matching R2".into(),
                        ));
                    }
                    if pair_chunk.r1.name_hashes[pi] != pair_chunk.r2.name_hashes[pi] {
                        return Err(SpurfowlError::Parse(format!(
                            "interleaved FASTQ R1 and R2 read names are out of sync at chunk {chunk_id} pair {pi}"
                        )));
                    }
                }
            }
        }
        Ok(!pair_chunk.is_empty())
    }
}
