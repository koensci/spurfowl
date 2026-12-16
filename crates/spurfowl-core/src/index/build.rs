//! `.sidx` v3 index builder with streaming chrom-by-chrom FASTA processing (no 3.1 GB full-genome
//! RAM buffer!), exact 1-bit `TargetCoreBitmap` + per-exon `CoreIntervals`, 2-pass counting scatter
//! cache-compact SoA minimizer tables (`u32` offsets + `u32` keys + 8-byte `MinSlot`), and
//! Alu/LINE-safe whole-genome competitive decoy extraction.

use crate::error::{Result, SpurfowlError};
use crate::index::format::{
    write_sidx, AmbigRunRecord, ChromRecord, CoreIntervalRecord, DecoyRecord, IndexBuffers,
    IndexHeader, MinSlot, MsiLocusRecord, PackedSeedHit, StrRef, TargetRecord,
    DECOY_TILE_BP, FLAG_HAS_AMBIG_RUNS, FLAG_HAS_DECOYS, FLAG_HAS_DECOY_BITMAP, FLAG_HAS_MSI_LOCI,
    FLAG_HAS_SECTION_CRC32, SIDX_MAGIC, SIDX_VERSION,
};
use crate::seq::{
    canonical_chrom, find_microsatellites_in_seq, for_each_minimizer, is_ambiguous,
    pack_2bit_append, ASCII_NORM,
};
use bytemuck::Zeroable;
use flate2::read::MultiGzDecoder;
use rayon::prelude::*;
use rustc_hash::FxHashMap;
use std::fs::File;
use std::io::{BufRead, BufReader, Read};
use std::path::Path;

const GAP_TILE_BP: usize = 1_048_576;

/// One unpadded capture target interval (1-based inclusive genomic coordinates).
#[derive(Clone, Debug)]
pub struct TargetIntervalInput {
    pub chrom: String,
    pub start_1based: u32,
    pub end_1based: u32,
    pub gene_name: String,
}

/// Configuration for building a `.sidx` index.
#[derive(Clone, Debug)]
pub struct IndexBuildConfig {
    /// Minimizer k-mer length (odd, 13..=25, default `19`).
    pub minimizer_k: usize,
    /// Minimizer window size (default `8` for 8-wide SWAR fast path).
    pub minimizer_w: usize,
    /// Symmetric padding added on both sides of each capture interval in bp (default `200`).
    pub target_pad_bp: u32,
    /// Maximum postings per target minimizer (default `128`).
    pub max_target_occ: usize,
    /// Enable whole-genome competitive decoy extraction (default `true`).
    pub enable_decoys: bool,
    /// Maximum target occurrence count eligible to trigger whole-genome decoy clusters (default `8`).
    /// Prevents repetitive intronic Alu/LINE elements from triggering genome-wide decoy explosions.
    pub decoy_max_target_occ: usize,
    /// Padding around decoy hit clusters in bp (default `250`).
    pub decoy_pad_bp: usize,
    /// Minimum *distinct* same-target minimizer hashes within `decoy_cluster_span_bp` (default `5`).
    pub decoy_min_hits: usize,
    /// Span window in bp for clustering same-target minimizers into a decoy contig (default `150`).
    pub decoy_cluster_span_bp: u32,
    /// Maximum postings per decoy minimizer (default `64`).
    pub max_decoy_occ: usize,
    /// Flanking bp required around microsatellite loci (default `8`).
    pub msi_flank_bp: usize,
}

impl Default for IndexBuildConfig {
    fn default() -> Self {
        Self {
            minimizer_k: 19,
            minimizer_w: 8,
            target_pad_bp: 200,
            max_target_occ: 128,
            enable_decoys: true,
            decoy_max_target_occ: 8,
            decoy_pad_bp: 250,
            decoy_min_hits: 5,
            decoy_cluster_span_bp: 150,
            max_decoy_occ: 64,
            msi_flank_bp: 8,
        }
    }
}

/// Summary statistics returned by `build_index_from_files` / `build_index_from_memory`.
#[derive(Clone, Debug)]
pub struct IndexBuildStats {
    pub num_chroms: usize,
    pub num_targets: usize,
    pub num_core_intervals: usize,
    pub total_core_bp: u64,
    pub total_padded_bp: u64,
    pub num_target_keys: u64,
    pub num_target_postings: u64,
    pub num_decoys: usize,
    pub total_decoy_bp: u64,
    pub num_decoy_keys: u64,
    pub num_decoy_postings: u64,
    pub num_msi_loci: usize,
}

fn open_maybe_gz(path: &Path) -> Result<Box<dyn BufRead>> {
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

/// Stream a FASTA file (plain or `.gz`) one chromosome at a time so GRCh38 indexing never holds
/// all 3.1 GB of uncompressed ASCII genome sequences in RAM simultaneously.
pub fn for_each_fasta_chrom(
    path: &Path,
    mut f: impl FnMut(String, Vec<u8>) -> Result<()>,
) -> Result<()> {
    let reader = open_maybe_gz(path)?;
    let mut cur_name: Option<String> = None;
    let mut cur_seq: Vec<u8> = Vec::new();
    let mut any = false;

    for line_res in reader.lines() {
        let line = line_res?;
        let trimmed = line.trim();
        if trimmed.is_empty() {
            continue;
        }
        if let Some(rest) = trimmed.strip_prefix('>') {
            if let Some(name) = cur_name.take() {
                any = true;
                f(name, std::mem::take(&mut cur_seq))?;
            }
            let raw_name = rest.split_whitespace().next().unwrap_or("");
            cur_name = Some(canonical_chrom(raw_name));
            cur_seq = Vec::with_capacity(1 << 20);
        } else {
            cur_seq.extend(trimmed.bytes().map(|b| ASCII_NORM[b as usize]));
        }
    }
    if let Some(name) = cur_name.take() {
        any = true;
        f(name, cur_seq)?;
    }
    if !any {
        return Err(SpurfowlError::Parse("FASTA contains no sequences".into()));
    }
    Ok(())
}

/// Parse a capture BED file (0-based half-open `[start, end)`, optional col4 gene/target label).
pub fn parse_bed_targets(path: &Path) -> Result<Vec<TargetIntervalInput>> {
    let reader = open_maybe_gz(path)?;
    let mut out = Vec::new();
    for line_res in reader.lines() {
        let line = line_res?;
        let s = line.trim();
        if s.is_empty() || s.starts_with('#') || s.starts_with("track ") || s.starts_with("browser ")
        {
            continue;
        }
        let mut cols = s.split('\t');
        let chrom_raw = match cols.next() {
            Some(c) => c,
            None => continue,
        };
        let start0: u32 = cols
            .next()
            .ok_or_else(|| SpurfowlError::Parse(format!("BED missing start: {s}")))?
            .parse()
            .map_err(|_| SpurfowlError::Parse(format!("BED invalid start: {s}")))?;
        let end0: u32 = cols
            .next()
            .ok_or_else(|| SpurfowlError::Parse(format!("BED missing end: {s}")))?
            .parse()
            .map_err(|_| SpurfowlError::Parse(format!("BED invalid end: {s}")))?;
        if end0 <= start0 {
            continue;
        }
        let gene_name = cols
            .next()
            .map(str::trim)
            .filter(|v| !v.is_empty() && *v != ".")
            .unwrap_or(".")
            .to_owned();
        out.push(TargetIntervalInput {
            chrom: canonical_chrom(chrom_raw),
            start_1based: start0 + 1,
            end_1based: end0,
            gene_name,
        });
    }
    if out.is_empty() {
        return Err(SpurfowlError::Parse("BED file produced zero target intervals".into()));
    }
    Ok(out)
}

/// Extract CDS (or exon fallback) intervals from a GENCODE GTF2.2 file when no BED is provided.
pub fn parse_gtf_targets(path: &Path, cds_only: bool) -> Result<Vec<TargetIntervalInput>> {
    let reader = open_maybe_gz(path)?;
    let mut out = Vec::new();
    for line_res in reader.lines() {
        let line = line_res?;
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let mut cols = line.split('\t');
        let chrom_raw = match cols.next() {
            Some(c) => c,
            None => continue,
        };
        let _source = cols.next();
        let feature = match cols.next() {
            Some(f) => f,
            None => continue,
        };
        if cds_only {
            if feature != "CDS" {
                continue;
            }
        } else if feature != "CDS" && feature != "exon" {
            continue;
        }
        let start1: u32 = match cols.next().and_then(|v| v.parse().ok()) {
            Some(v) => v,
            None => continue,
        };
        let end1: u32 = match cols.next().and_then(|v| v.parse().ok()) {
            Some(v) if v >= start1 => v,
            _ => continue,
        };
        let _score = cols.next();
        let _strand = cols.next();
        let _frame = cols.next();
        let attrs = cols.next().unwrap_or("");
        let gene_name = extract_gtf_attr(attrs, "gene_name")
            .or_else(|| extract_gtf_attr(attrs, "gene_id"))
            .unwrap_or_else(|| ".".to_owned());
        out.push(TargetIntervalInput {
            chrom: canonical_chrom(chrom_raw),
            start_1based: start1,
            end_1based: end1,
            gene_name,
        });
    }
    if out.is_empty() && cds_only {
        return parse_gtf_targets(path, false);
    }
    if out.is_empty() {
        return Err(SpurfowlError::Parse("GTF produced zero target intervals".into()));
    }
    Ok(out)
}

pub(crate) fn extract_gtf_attr(attrs: &str, key: &str) -> Option<String> {
    let pat = format!("{key} \"");
    let pos = attrs.find(&pat)?;
    let rest = &attrs[pos + pat.len()..];
    let end = rest.find('"')?;
    Some(rest[..end].to_owned())
}

struct StringPoolBuilder {
    buf: Vec<u8>,
    intern: FxHashMap<String, StrRef>,
}

impl StringPoolBuilder {
    fn new() -> Self {
        Self {
            buf: Vec::with_capacity(64 * 1024),
            intern: FxHashMap::default(),
        }
    }

    fn intern(&mut self, s: &str) -> StrRef {
        if let Some(&r) = self.intern.get(s) {
            return r;
        }
        let offset = self.buf.len() as u32;
        self.buf.extend_from_slice(s.as_bytes());
        let r = StrRef {
            offset,
            len: s.len() as u32,
        };
        self.intern.insert(s.to_owned(), r);
        r
    }
}

/// Build a `.sidx` index by streaming the reference FASTA chrom-by-chrom (2 lightweight streaming
/// passes: Pass 1 indexes padded targets + core bitmap + MSI loci; Pass 2 extracts Alu/LINE-safe
/// competitive whole-genome decoys).
pub fn build_index_from_files(
    fasta_path: &Path,
    bed_path: Option<&Path>,
    gtf_path: Option<&Path>,
    out_path: &Path,
    cfg: &IndexBuildConfig,
) -> Result<IndexBuildStats> {
    let raw_targets = match (bed_path, gtf_path) {
        (Some(bed), _) => parse_bed_targets(bed)?,
        (None, Some(gtf)) => parse_gtf_targets(gtf, true)?,
        (None, None) => {
            return Err(SpurfowlError::Config(
                "must supply either --bed or --gtf to define target intervals".into(),
            ));
        }
    };

    build_index_streaming(
        |cb| for_each_fasta_chrom(fasta_path, |name, seq| cb(&name, &seq)),
        &raw_targets,
        out_path,
        cfg,
    )
}

/// Build a `.sidx` index directly from in-memory chromosome sequences and target intervals.
pub fn build_index_from_memory(
    chrom_seqs: &[(String, Vec<u8>)],
    raw_targets: &[TargetIntervalInput],
    out_path: &Path,
    cfg: &IndexBuildConfig,
) -> Result<IndexBuildStats> {
    build_index_streaming(
        |cb| {
            for (name, seq) in chrom_seqs {
                let canon = canonical_chrom(name);
                cb(&canon, seq.as_slice())?;
            }
            Ok(())
        },
        raw_targets,
        out_path,
        cfg,
    )
}

fn build_index_streaming<F>(
    stream_chroms: F,
    raw_targets: &[TargetIntervalInput],
    out_path: &Path,
    cfg: &IndexBuildConfig,
) -> Result<IndexBuildStats>
where
    F: Fn(&mut dyn FnMut(&str, &[u8]) -> Result<()>) -> Result<()>,
{
    if cfg.minimizer_k < 13 || cfg.minimizer_k > 25 || cfg.minimizer_k.is_multiple_of(2) {
        return Err(SpurfowlError::Config(format!(
            "minimizer_k must be odd in 13..=25 (got {})",
            cfg.minimizer_k
        )));
    }
    if cfg.minimizer_w == 0 {
        return Err(SpurfowlError::Config("minimizer_w must be >= 1".into()));
    }
    if cfg.target_pad_bp > u16::MAX as u32 {
        return Err(SpurfowlError::Config(format!(
            "target_pad_bp ({}) exceeds maximum supported ({})",
            cfg.target_pad_bp,
            u16::MAX
        )));
    }
    let hash_bits: u32 = ((2 * cfg.minimizer_k) as u32).clamp(32, 48);
    let k = cfg.minimizer_k;
    let w = cfg.minimizer_w;

    // Group raw core target intervals by canonical chromosome name
    let mut raw_by_chrom: FxHashMap<String, Vec<(u32, u32, String)>> = FxHashMap::default();
    for t in raw_targets {
        raw_by_chrom
            .entry(canonical_chrom(&t.chrom))
            .or_default()
            .push((t.start_1based, t.end_1based, t.gene_name.clone()));
    }

    let mut pool = StringPoolBuilder::new();
    let mut chrom_records: Vec<ChromRecord> = Vec::new();
    let mut chrom_name_to_id: FxHashMap<String, u32> = FxHashMap::default();
    let mut target_records: Vec<TargetRecord> = Vec::new();
    let mut target_ambig_runs: Vec<AmbigRunRecord> = Vec::new();
    let mut core_intervals: Vec<CoreIntervalRecord> = Vec::new();
    let mut target_seq_2bit: Vec<u8> = Vec::new();
    let mut target_core_bitmap: Vec<u8> = Vec::new();
    let mut masked_per_chrom: Vec<Vec<(u32, u32)>> = Vec::new();
    let mut msi_loci: Vec<MsiLocusRecord> = Vec::new();
    let mut target_raw_pairs: Vec<(u64, PackedSeedHit)> = Vec::new();
    let mut total_padded_bp: u64 = 0;
    let mut total_core_bp: u64 = 0;
    let mut dropped_oob_intervals: usize = 0;

    // Pass 1: Stream chrom-by-chrom to build merged padded targets, exact core bitmap, core intervals,
    // MSI loci, and target minimizer postings.
    stream_chroms(&mut |cname: &str, cseq: &[u8]| {
        let cid = chrom_records.len() as u32;
        let clen = cseq.len() as u32;
        chrom_name_to_id.insert(cname.to_owned(), cid);
        let first_target = target_records.len() as u32;
        let mut chrom_masked: Vec<(u32, u32)> = Vec::new();

        if let Some(mut raw) = raw_by_chrom.remove(cname) {
            if clen > 0 && !raw.is_empty() {
                let before_len = raw.len();
                raw.retain(|&(s, e, _)| s <= clen && e >= 1);
                dropped_oob_intervals += before_len - raw.len();
                for (s, e, _) in &mut raw {
                    *s = (*s).max(1);
                    *e = (*e).max(*s).min(clen);
                }
                if raw.is_empty() {
                    chrom_records.push(ChromRecord {
                        name: pool.intern(cname),
                        length: clen,
                        first_target,
                        num_targets: 0,
                        _pad: 0,
                    });
                    masked_per_chrom.push(chrom_masked);
                    return Ok(());
                }
                raw.sort_unstable_by(|a, b| a.0.cmp(&b.0).then(a.1.cmp(&b.1)));

                // Keep distinct per-gene merged core intervals (so neighboring genes never lose symbols)
                let mut per_gene_core: Vec<(u32, u32, String)> = Vec::with_capacity(raw.len());
                for (s, e, g) in raw {
                    if let Some(last) = per_gene_core.last_mut() {
                        if s <= last.1.saturating_add(1) && (last.2 == g || g == "." || last.2 == ".") {
                            last.1 = last.1.max(e);
                            if last.2 == "." && g != "." {
                                last.2 = g;
                            }
                            continue;
                        }
                    }
                    per_gene_core.push((s, e, g));
                }

                // Group into merged padded targets
                struct PendingTarget {
                    padded_start: u32,
                    padded_end: u32,
                    cores: Vec<(u32, u32, String)>,
                }
                let mut groups: Vec<PendingTarget> = Vec::new();
                for (cs, ce, gene) in per_gene_core {
                    let ps = cs.saturating_sub(cfg.target_pad_bp).max(1);
                    let pe = ce.saturating_add(cfg.target_pad_bp).min(clen);
                    if let Some(last) = groups.last_mut() {
                        if ps <= last.padded_end.saturating_add(1) {
                            last.padded_end = last.padded_end.max(pe);
                            last.cores.push((cs, ce, gene));
                            continue;
                        }
                    }
                    groups.push(PendingTarget {
                        padded_start: ps,
                        padded_end: pe,
                        cores: vec![(cs, ce, gene)],
                    });
                }

                let start_tid = target_records.len();
                for grp in groups {
                    if target_records.len() >= (1usize << 24) {
                        return Err(SpurfowlError::Config(
                            "merged target count exceeds 24-bit PackedSeedHit limit (16,777,216)".into(),
                        ));
                    }
                    let tid = target_records.len() as u32;
                    chrom_masked.push((grp.padded_start, grp.padded_end));
                    let slice = &cseq[(grp.padded_start - 1) as usize..grp.padded_end as usize];
                    let seq_len = slice.len() as u32;
                    if seq_len >= (1u32 << 30) {
                        return Err(SpurfowlError::Config(
                            "target length exceeds 30-bit PackedSeedHit offset limit".into(),
                        ));
                    }
                    let mut gc_cnt = 0u32;
                    let mut acgt_cnt = 0u32;
                    let mut has_ambig = false;
                    let mut run_start: Option<u32> = None;
                    for (bi, &b) in slice.iter().enumerate() {
                        match ASCII_NORM[b as usize] {
                            b'G' | b'C' => {
                                gc_cnt += 1;
                                acgt_cnt += 1;
                                if let Some(rs) = run_start.take() {
                                    target_ambig_runs.push(AmbigRunRecord {
                                        target_id: tid,
                                        local_start: rs,
                                        len: (bi as u32) - rs,
                                        _pad: 0,
                                    });
                                }
                            }
                            b'A' | b'T' => {
                                acgt_cnt += 1;
                                if let Some(rs) = run_start.take() {
                                    target_ambig_runs.push(AmbigRunRecord {
                                        target_id: tid,
                                        local_start: rs,
                                        len: (bi as u32) - rs,
                                        _pad: 0,
                                    });
                                }
                            }
                            _ => {
                                has_ambig = true;
                                if run_start.is_none() {
                                    run_start = Some(bi as u32);
                                }
                            }
                        }
                    }
                    if let Some(rs) = run_start {
                        target_ambig_runs.push(AmbigRunRecord {
                            target_id: tid,
                            local_start: rs,
                            len: seq_len - rs,
                            _pad: 0,
                        });
                    }
                    let gc_x1000 = if acgt_cnt > 0 {
                        ((gc_cnt as u64 * 1000) / acgt_cnt as u64).min(1000) as u16
                    } else {
                        500
                    };
                    let seq_offset = pack_2bit_append(slice, &mut target_seq_2bit);
                    let depth_offset = total_padded_bp;
                    total_padded_bp += seq_len as u64;

                    // Resize TargetCoreBitmap and set exact 1-bit core positions
                    let need_bytes = (total_padded_bp as usize).div_ceil(8);
                    if target_core_bitmap.len() < need_bytes {
                        target_core_bitmap.resize(need_bytes, 0);
                    }
                    let mut exact_core_bp = 0u32;
                    let core_start = grp.cores.first().unwrap().0;
                    let core_end = grp.cores.iter().map(|c| c.1).max().unwrap();
                    let primary_gene = grp
                        .cores
                        .iter()
                        .find(|c| c.2 != ".")
                        .map(|c| c.2.as_str())
                        .unwrap_or(".");

                    for &(cs, ce, ref gname) in &grp.cores {
                        for pos in cs..=ce {
                            let d_idx = (depth_offset + (pos - grp.padded_start) as u64) as usize;
                            let mask = 1u8 << (d_idx & 7);
                            if (target_core_bitmap[d_idx >> 3] & mask) == 0 {
                                target_core_bitmap[d_idx >> 3] |= mask;
                                exact_core_bp += 1;
                            }
                        }
                        core_intervals.push(CoreIntervalRecord {
                            gene_name: pool.intern(gname),
                            target_id: tid,
                            chrom_id: cid,
                            start_1based: cs,
                            end_1based: ce,
                        });
                    }
                    total_core_bp += exact_core_bp as u64;

                    target_records.push(TargetRecord {
                        gene_name: pool.intern(primary_gene),
                        seq_offset,
                        depth_offset,
                        chrom_id: cid,
                        padded_start: grp.padded_start,
                        padded_end: grp.padded_end,
                        core_start,
                        core_end,
                        seq_len,
                        core_bp: exact_core_bp,
                        gc_x1000,
                        flags: if has_ambig {
                            TargetRecord::FLAG_HAS_AMBIG
                        } else {
                            0
                        },
                    });
                }

                // Parallel minimizer extraction & MSI locus scan across this chromosome's targets
                let chrom_targets = &target_records[start_tid..];
                let msi_flank = cfg.msi_flank_bp;
                type ChromTargetScan = (Vec<Vec<(u64, PackedSeedHit)>>, Vec<Vec<MsiLocusRecord>>);
                let (chrom_pairs, chrom_msi): ChromTargetScan =
                    chrom_targets
                        .par_iter()
                        .enumerate()
                        .map(|(local_i, t)| {
                            let tid = (start_tid + local_i) as u32;
                            let slice = &cseq[(t.padded_start - 1) as usize..t.padded_end as usize];
                            let mut mins = Vec::with_capacity(slice.len() / (w / 2).max(1) + 4);
                            for_each_minimizer(slice, k, w, hash_bits, |m| {
                                mins.push((m.hash, PackedSeedHit::pack(tid, m.pos, m.is_rc, false)));
                            });
                            let msi_hits: Vec<MsiLocusRecord> =
                                find_microsatellites_in_seq(slice, msi_flank)
                                    .into_iter()
                                    .map(|h| MsiLocusRecord {
                                        target_id: tid,
                                        chrom_id: cid,
                                        genomic_start: t.padded_start + h.local_start,
                                        local_start: h.local_start,
                                        repeat_bp: h.repeat_bp,
                                        motif_len: h.motif_len,
                                        ref_copies: h.ref_copies,
                                        motif: h.motif,
                                        _pad: 0,
                                    })
                                    .collect();
                            (mins, msi_hits)
                        })
                        .unzip();

                for v in chrom_pairs {
                    target_raw_pairs.extend(v);
                }
                for v in chrom_msi {
                    msi_loci.extend(v);
                }
            }
        }

        let num_targets = (target_records.len() as u32) - first_target;
        chrom_records.push(ChromRecord {
            name: pool.intern(cname),
            length: clen,
            first_target,
            num_targets,
            _pad: 0,
        });
        masked_per_chrom.push(chrom_masked);
        Ok(())
    })?;

    if !raw_by_chrom.is_empty() {
        let mut missing: Vec<(&String, usize)> =
            raw_by_chrom.iter().map(|(k, v)| (k, v.len())).collect();
        missing.sort_by(|a, b| a.0.cmp(b.0));
        let total_missing_iv: usize = missing.iter().map(|&(_, n)| n).sum();
        let preview: Vec<&str> = missing.iter().take(5).map(|&(k, _)| k.as_str()).collect();
        eprintln!(
            "[spurfowl index] WARNING: dropped {total_missing_iv} target interval(s) across {} chromosome(s) absent from FASTA (e.g. {})",
            missing.len(),
            preview.join(", ")
        );
    }
    if dropped_oob_intervals > 0 {
        eprintln!(
            "[spurfowl index] WARNING: dropped {dropped_oob_intervals} target interval(s) starting beyond chromosome length"
        );
    }
    if target_records.is_empty() {
        return Err(SpurfowlError::Config(
            "no targets matched any chromosome in the reference FASTA".into(),
        ));
    }
    msi_loci.sort_unstable_by_key(|m| (m.chrom_id, m.genomic_start));

    // Build target minimizer table (2-pass counting scatter + SoA u32 keys & inline 1-hit slots!)
    let (
        target_bucket_bits,
        target_min_bucket_offsets,
        target_min_keys,
        mut target_min_slots,
        target_min_postings,
    ) = build_minimizer_table(target_raw_pairs, cfg.max_target_occ, hash_bits)?;

    // Pass 2: Stream chrom-by-chrom across non-target genome gaps to extract true homologous
    // paralog/pseudogene competitive decoys requiring >= decoy_min_hits distinct low-copy
    // minimizers matching the EXACT SAME target_id within `cluster_span` bp!
    let mut decoy_records: Vec<DecoyRecord> = Vec::new();
    let mut decoy_seq_2bit: Vec<u8> = Vec::new();
    let mut total_decoy_bp: u64 = 0;
    let mut decoy_raw_pairs: Vec<(u64, PackedSeedHit)> = Vec::new();

    if cfg.enable_decoys && !target_min_keys.is_empty() {
        let decoy_max_occ = cfg.decoy_max_target_occ.max(1);
        let t_bmask = (1u64 << target_bucket_bits) - 1;
        let bloom_words = (target_min_keys.len() * 12 / 64)
            .next_power_of_two()
            .clamp(1024, 1 << 22);
        let bloom_mask = (bloom_words - 1) as u64;
        let mut bloom = vec![0u64; bloom_words];
        let mut num_low_occ = 0usize;
        let num_tb = 1usize << target_bucket_bits;
        for b_idx in 0..num_tb {
            let s = target_min_bucket_offsets[b_idx] as usize;
            let e = target_min_bucket_offsets[b_idx + 1] as usize;
            for pos in s..e {
                let slot = target_min_slots[pos];
                let occ = if !slot.is_multi() {
                    1usize
                } else {
                    let (p0, p1) = slot.multi_range();
                    p1 - p0
                };
                if occ <= decoy_max_occ {
                    let h = ((target_min_keys[pos] as u64) << target_bucket_bits) | (b_idx as u64);
                    let idx = (h & bloom_mask) as usize;
                    bloom[idx] |= (1u64 << ((h >> 12) & 63))
                        | (1u64 << ((h >> 22) & 63))
                        | (1u64 << ((h >> 30) & 63));
                    num_low_occ += 1;
                }
            }
        }

        let edge_pad = (k - 1) as u32;
        let min_hits = cfg.decoy_min_hits.max(1);
        let cluster_span = cfg.decoy_cluster_span_bp;
        let decoy_pad = cfg.decoy_pad_bp as u32;
        let tile_overlap = cluster_span.saturating_add(decoy_pad);

        if num_low_occ > 0 {
            stream_chroms(&mut |cname: &str, cseq: &[u8]| {
                let Some(&cid) = chrom_name_to_id.get(cname) else {
                    return Ok(());
                };
                let clen = cseq.len() as u32;
                if clen < k as u32 {
                    return Ok(());
                }
                let masked: Vec<(u32, u32)> = masked_per_chrom[cid as usize]
                    .iter()
                    .map(|&(s, e)| {
                        (
                            s.saturating_sub(edge_pad).max(1),
                            e.saturating_add(edge_pad).min(clen),
                        )
                    })
                    .collect();
                let merged_mask = merge_u32_intervals(masked);
                let gaps = unmasked_gaps(&merged_mask, clen);
                let mut gap_tiles: Vec<(u32, u32)> = Vec::new();
                for (gs, ge) in gaps {
                    if ge.saturating_sub(gs) + 1 < k as u32 {
                        continue;
                    }
                    let mut cur = gs;
                    while cur <= ge {
                        let tile_end = cur.saturating_add(GAP_TILE_BP as u32 - 1).min(ge);
                        gap_tiles.push((cur, tile_end));
                        if tile_end == ge {
                            break;
                        }
                        cur = tile_end.saturating_sub(tile_overlap).max(cur + 1);
                    }
                }

                let raw_wins: Vec<(u32, u32)> = gap_tiles
                    .par_iter()
                    .flat_map(|&(gs, ge)| {
                        let slice = &cseq[(gs - 1) as usize..ge as usize];
                        let mut hits: Vec<(u32, u64, smallvec::SmallVec<[u32; 4]>)> = Vec::new();
                        for_each_minimizer(slice, k, w, hash_bits, |m| {
                            let b_idx = (m.hash & bloom_mask) as usize;
                            let mask = (1u64 << ((m.hash >> 12) & 63))
                                | (1u64 << ((m.hash >> 22) & 63))
                                | (1u64 << ((m.hash >> 30) & 63));
                            if (bloom[b_idx] & mask) != mask {
                                return;
                            }
                            let tb = (m.hash & t_bmask) as usize;
                            let key_lo = (m.hash >> target_bucket_bits) as u32;
                            let bs = target_min_bucket_offsets[tb] as usize;
                            let be = target_min_bucket_offsets[tb + 1] as usize;
                            if let Ok(pos) = target_min_keys[bs..be].binary_search(&key_lo) {
                                let slot = target_min_slots[bs + pos];
                                let mut tids: smallvec::SmallVec<[u32; 4]> = smallvec::SmallVec::new();
                                if !slot.is_multi() {
                                    tids.push(slot.inline_hit().contig_id());
                                } else {
                                    let (p0, p1) = slot.multi_range();
                                    if p1 - p0 <= decoy_max_occ {
                                        for p in &target_min_postings[p0..p1] {
                                            let tid = p.contig_id();
                                            if !tids.contains(&tid) {
                                                tids.push(tid);
                                            }
                                        }
                                    }
                                }
                                if !tids.is_empty() {
                                    hits.push((gs + m.pos, m.hash, tids));
                                }
                            }
                        });
                        if hits.len() < min_hits {
                            return Vec::new();
                        }
                        // Coalesce sliding-window clusters requiring >= min_hits *distinct* hashes
                        // hitting the EXACT SAME target_id within `cluster_span` bp!
                        let mut tile_wins: Vec<(u32, u32)> = Vec::new();
                        let mut left = 0usize;
                        let mut distinct_hash_cnt: FxHashMap<u64, u32> = FxHashMap::default();
                        let mut same_target_cnt: FxHashMap<u32, u32> = FxHashMap::default();
                        for right in 0..hits.len() {
                            let h_r = hits[right].1;
                            let c_r = distinct_hash_cnt.entry(h_r).or_insert(0);
                            *c_r += 1;
                            if *c_r == 1 {
                                for &tid in &hits[right].2 {
                                    *same_target_cnt.entry(tid).or_insert(0) += 1;
                                }
                            }
                            while hits[right].0.saturating_sub(hits[left].0) > cluster_span {
                                let h_l = hits[left].1;
                                if let Some(c_l) = distinct_hash_cnt.get_mut(&h_l) {
                                    *c_l -= 1;
                                    if *c_l == 0 {
                                        distinct_hash_cnt.remove(&h_l);
                                        for &tid in &hits[left].2 {
                                            if let Some(tc) = same_target_cnt.get_mut(&tid) {
                                                *tc -= 1;
                                                if *tc == 0 {
                                                    same_target_cnt.remove(&tid);
                                                }
                                            }
                                        }
                                    }
                                }
                                left += 1;
                            }
                            if same_target_cnt.values().any(|&c| c as usize >= min_hits) {
                                let ws = hits[left].0.saturating_sub(decoy_pad).max(gs);
                                let we = hits[right]
                                    .0
                                    .saturating_add(k as u32 - 1)
                                    .saturating_add(decoy_pad)
                                    .min(ge);
                                if let Some(last) = tile_wins.last_mut() {
                                    if ws <= last.1.saturating_add(1) {
                                        last.1 = last.1.max(we);
                                        continue;
                                    }
                                }
                                tile_wins.push((ws, we));
                            }
                        }
                        tile_wins
                    })
                    .collect();

                if raw_wins.is_empty() {
                    return Ok(());
                }
                let merged = merge_u32_intervals(raw_wins);
                let start_did = decoy_records.len();
                for (ws, we) in merged {
                    let slice = &cseq[(ws - 1) as usize..we as usize];
                    for (rs, re) in split_unambiguous_runs(slice, k) {
                        let sub = &slice[rs..re];
                        let seq_offset = pack_2bit_append(sub, &mut decoy_seq_2bit);
                        let len = sub.len() as u32;
                        total_decoy_bp += len as u64;
                        decoy_records.push(DecoyRecord {
                            seq_offset,
                            chrom_id: cid,
                            genomic_start: ws + rs as u32,
                            len,
                            _pad: 0,
                        });
                    }
                }

                // Index decoy minimizers for this chromosome while `cseq` is in memory
                let chrom_decoys = &decoy_records[start_did..];
                let chrom_dpairs: Vec<Vec<(u64, PackedSeedHit)>> = chrom_decoys
                    .par_iter()
                    .enumerate()
                    .map(|(li, d)| {
                        let did = (start_did + li) as u32;
                        let slice = &cseq
                            [(d.genomic_start - 1) as usize..(d.genomic_start - 1 + d.len) as usize];
                        let mut local = Vec::with_capacity(slice.len() / (w / 2).max(1) + 4);
                        for_each_minimizer(slice, k, w, hash_bits, |m| {
                            local.push((m.hash, PackedSeedHit::pack(did, m.pos, m.is_rc, true)));
                        });
                        local
                    })
                    .collect();
                for v in chrom_dpairs {
                    decoy_raw_pairs.extend(v);
                }
                Ok(())
            })?;
        }
    }

    let (
        decoy_bucket_bits,
        decoy_min_bucket_offsets,
        decoy_min_keys,
        decoy_min_slots,
        decoy_min_postings,
    ) = build_minimizer_table(decoy_raw_pairs, cfg.max_decoy_occ, hash_bits)?;

    // Mark `SLOT_HAS_DECOY_BIT` on every target slot whose hash exists in `decoy_min_keys`
    // AND build the compact per-256bp-tile `TargetDecoyBitmap` (~54 KB on human WES) so unique
    // exons skip decoy lookup completely with zero paralog loss!
    let total_decoy_tiles = (total_padded_bp as usize).div_ceil(DECOY_TILE_BP);
    let mut target_decoy_bitmap = if !decoy_min_keys.is_empty() {
        vec![0u8; total_decoy_tiles.div_ceil(8)]
    } else {
        Vec::new()
    };
    if !decoy_min_keys.is_empty() {
        let mut tile_hits = vec![0u8; total_decoy_tiles];
        let num_b = 1usize << target_bucket_bits;
        let d_bmask = (1u64 << decoy_bucket_bits) - 1;
        for b_idx in 0..num_b {
            let s = target_min_bucket_offsets[b_idx] as usize;
            let e = target_min_bucket_offsets[b_idx + 1] as usize;
            for pos in s..e {
                let full_hash = ((target_min_keys[pos] as u64) << target_bucket_bits) | (b_idx as u64);
                let db = (full_hash & d_bmask) as usize;
                let dk = (full_hash >> decoy_bucket_bits) as u32;
                let ds = decoy_min_bucket_offsets[db] as usize;
                let de = decoy_min_bucket_offsets[db + 1] as usize;
                if decoy_min_keys[ds..de].binary_search(&dk).is_ok() {
                    let slot = &mut target_min_slots[pos];
                    slot.set_has_decoy();
                    if !slot.is_multi() {
                        let hit = slot.inline_hit();
                        let t = &target_records[hit.contig_id() as usize];
                        let tile = ((t.depth_offset + hit.local_offset() as u64) as usize) / DECOY_TILE_BP;
                        if tile < tile_hits.len() {
                            tile_hits[tile] = tile_hits[tile].saturating_add(1);
                        }
                    } else {
                        let (p0, p1) = slot.multi_range();
                        for &hit in &target_min_postings[p0..p1] {
                            let t = &target_records[hit.contig_id() as usize];
                            let tile = ((t.depth_offset + hit.local_offset() as u64) as usize) / DECOY_TILE_BP;
                            if tile < tile_hits.len() {
                                tile_hits[tile] = tile_hits[tile].saturating_add(1);
                            }
                        }
                    }
                }
            }
        }
        // Mark a 256-bp tile whenever it has >=2 decoy-shared minimizers (or adjacent tiles share
        // >=1+1 across a tile edge). Only smear ±1 neighbor tiles (768 bp) for dense paralog/
        // pseudogene blocks (hit_here >= 4) so isolated intronic Alu edges in ±200 bp padding do
        // not falsely smear adjacent clean coding exons.
        for t in &mut target_records {
            if t.seq_len == 0 {
                continue;
            }
            let t0 = (t.depth_offset as usize) / DECOY_TILE_BP;
            let t1 = ((t.depth_offset + t.seq_len as u64 - 1) as usize) / DECOY_TILE_BP;
            let mut any = false;
            for (tile, &hit_here) in tile_hits.iter().enumerate().take(t1 + 1).skip(t0) {
                let hit_prev = if tile > t0 { tile_hits[tile - 1] } else { 0 };
                let hit_next = if tile < t1 { tile_hits[tile + 1] } else { 0 };
                if hit_here >= 4 {
                    any = true;
                    let lo = tile.saturating_sub(1).max(t0);
                    let hi = (tile + 1).min(t1);
                    for mark in lo..=hi {
                        target_decoy_bitmap[mark >> 3] |= 1u8 << (mark & 7);
                    }
                } else if hit_here >= 2 || (hit_here >= 1 && (hit_prev >= 1 || hit_next >= 1)) {
                    any = true;
                    target_decoy_bitmap[tile >> 3] |= 1u8 << (tile & 7);
                }
            }
            if any {
                t.flags |= TargetRecord::FLAG_HAS_DECOY;
            }
        }
    }

    let num_target_keys = target_min_keys.len() as u64;
    let num_target_postings = target_min_postings.len() as u64;
    let num_decoy_keys = decoy_min_keys.len() as u64;
    let num_decoy_postings = decoy_min_postings.len() as u64;

    let mut header = IndexHeader::zeroed();
    header.magic = SIDX_MAGIC;
    header.format_version = SIDX_VERSION;
    header.flags = FLAG_HAS_SECTION_CRC32
        | FLAG_HAS_AMBIG_RUNS
        | if !decoy_records.is_empty() { FLAG_HAS_DECOYS } else { 0 }
        | if !msi_loci.is_empty() { FLAG_HAS_MSI_LOCI } else { 0 }
        | if !target_decoy_bitmap.is_empty() { FLAG_HAS_DECOY_BITMAP } else { 0 };
    header.minimizer_k = cfg.minimizer_k as u16;
    header.minimizer_w = cfg.minimizer_w as u16;
    header.hash_bits = hash_bits as u16;
    header.target_bucket_bits = target_bucket_bits;
    header.decoy_bucket_bits = decoy_bucket_bits;
    header.target_pad_bp = cfg.target_pad_bp as u16;
    header.max_target_occ = cfg.max_target_occ as u16;
    header.max_decoy_occ = cfg.max_decoy_occ as u16;
    header.num_chroms = chrom_records.len() as u32;
    header.num_targets = target_records.len() as u32;
    header.num_core_intervals = core_intervals.len() as u32;
    header.num_decoys = decoy_records.len() as u32;
    header.num_msi_loci = msi_loci.len() as u32;
    header.total_padded_bp = total_padded_bp;
    header.total_core_bp = total_core_bp;
    header.total_decoy_bp = total_decoy_bp;
    header.num_target_keys = num_target_keys;
    header.num_target_postings = num_target_postings;
    header.num_decoy_keys = num_decoy_keys;
    header.num_decoy_postings = num_decoy_postings;

    let stats = IndexBuildStats {
        num_chroms: chrom_records.len(),
        num_targets: target_records.len(),
        num_core_intervals: core_intervals.len(),
        total_core_bp,
        total_padded_bp,
        num_target_keys,
        num_target_postings,
        num_decoys: decoy_records.len(),
        total_decoy_bp,
        num_decoy_keys,
        num_decoy_postings,
        num_msi_loci: msi_loci.len(),
    };

    let mut buffers = IndexBuffers {
        header,
        string_pool: pool.buf,
        chroms: chrom_records,
        targets: target_records,
        target_core_bitmap,
        core_intervals,
        target_seq_2bit,
        target_min_bucket_offsets,
        target_min_keys,
        target_min_slots,
        target_min_postings,
        decoys: decoy_records,
        decoy_seq_2bit,
        decoy_min_bucket_offsets,
        decoy_min_keys,
        decoy_min_slots,
        decoy_min_postings,
        msi_loci,
        target_decoy_bitmap,
        target_ambig_runs,
    };

    write_sidx(out_path, &mut buffers)?;
    Ok(stats)
}

type MinimizerTableBuild = (
    u16,
    Vec<u32>,
    Vec<u32>,
    Vec<MinSlot>,
    Vec<PackedSeedHit>,
);

/// Build a zero-copy cache-compact SoA minimizer bucket table (`u32` offsets + `u32` keys +
/// 8-byte `MinSlot`) using 2-pass counting scatter (zero per-bucket `Vec` heap allocations!)
/// and inline 1-hit slots (zero posting-array read for unique minimizers!).
fn build_minimizer_table(
    mut pairs: Vec<(u64, PackedSeedHit)>,
    max_occ: usize,
    hash_bits: u32,
) -> Result<MinimizerTableBuild> {
    if pairs.is_empty() {
        return Ok((1, vec![0, 0, 0], Vec::new(), Vec::new(), Vec::new()));
    }
    pairs.par_sort_unstable_by_key(|&(h, hit)| (h, hit.0));

    // Group runs of equal hashes, deduplicating identical hits & filtering > max_occ
    let max_occ = max_occ.min(u16::MAX as usize);
    let mut keys: Vec<(u64, usize, usize)> = Vec::new();
    let mut i = 0usize;
    let n = pairs.len();
    while i < n {
        let h = pairs[i].0;
        let mut j = i + 1;
        while j < n && pairs[j].0 == h {
            j += 1;
        }
        let cnt = j - i;
        if cnt <= max_occ {
            keys.push((h, i, cnt));
        }
        i = j;
    }

    if keys.len() > u32::MAX as usize {
        return Err(SpurfowlError::InvalidIndex(
            "minimizer key count overflows u32 bucket offsets".into(),
        ));
    }

    let min_bits = hash_bits.saturating_sub(32).max(6);
    let desired_bits = (keys.len().max(64) / 2).next_power_of_two().trailing_zeros();
    let bucket_bits = desired_bits.clamp(min_bits, 22) as u16;
    let num_buckets = 1usize << bucket_bits;
    let bucket_mask = (num_buckets - 1) as u64;

    // Pass 1: count entries per bucket (flat u32 array, zero per-bucket Vecs!)
    let mut offsets = vec![0u32; num_buckets + 1];
    for &(h, _, _) in &keys {
        let b = (h & bucket_mask) as usize;
        offsets[b + 1] += 1;
    }
    for b in 0..num_buckets {
        offsets[b + 1] += offsets[b];
    }

    // Pass 2: scatter SoA `bucket_keys: Vec<u32>` + `bucket_slots: Vec<MinSlot>` directly!
    // Because `keys` is strictly ascending in full hash `h`, every bucket slice is strictly
    // ascending in `key_lo = (h >> bucket_bits)` by construction (no per-bucket sort needed!).
    let total_keys = offsets[num_buckets] as usize;
    let mut bucket_keys = vec![0u32; total_keys];
    let mut bucket_slots = vec![MinSlot::zeroed(); total_keys];
    let mut write_pos = offsets[..num_buckets].to_vec();
    let mut postings: Vec<PackedSeedHit> = Vec::new();

    for &(h, start, cnt) in &keys {
        let b = (h & bucket_mask) as usize;
        let key_lo = (h >> bucket_bits) as u32;
        let slot_idx = write_pos[b] as usize;
        write_pos[b] += 1;

        bucket_keys[slot_idx] = key_lo;
        if cnt == 1 {
            bucket_slots[slot_idx] = MinSlot::inline(pairs[start].1, false);
        } else {
            let p_off_u64 = postings.len() as u64;
            if p_off_u64 > u32::MAX as u64 {
                return Err(SpurfowlError::InvalidIndex(
                    "minimizer postings overflow u32 offset".into(),
                ));
            }
            for &(_, hit) in &pairs[start..start + cnt] {
                postings.push(hit);
            }
            bucket_slots[slot_idx] = MinSlot::multi(p_off_u64 as u32, cnt as u16, false);
        }
    }

    #[cfg(debug_assertions)]
    for b in 0..num_buckets {
        let s = offsets[b] as usize;
        let e = offsets[b + 1] as usize;
        debug_assert!(bucket_keys[s..e].windows(2).all(|w| w[0] < w[1]));
    }

    Ok((bucket_bits, offsets, bucket_keys, bucket_slots, postings))
}

fn merge_u32_intervals(mut intervals: Vec<(u32, u32)>) -> Vec<(u32, u32)> {
    if intervals.is_empty() {
        return intervals;
    }
    intervals.sort_unstable();
    let mut merged = Vec::with_capacity(intervals.len());
    let mut cur = intervals[0];
    for &(s, e) in &intervals[1..] {
        if s <= cur.1.saturating_add(1) {
            cur.1 = cur.1.max(e);
        } else {
            merged.push(cur);
            cur = (s, e);
        }
    }
    merged.push(cur);
    merged
}

fn unmasked_gaps(masked: &[(u32, u32)], chrom_len: u32) -> Vec<(u32, u32)> {
    if chrom_len == 0 {
        return Vec::new();
    }
    let mut gaps = Vec::with_capacity(masked.len() + 1);
    let mut cursor = 1u32;
    for &(ms, me) in masked {
        if cursor < ms {
            gaps.push((cursor, ms - 1));
        }
        if me >= chrom_len {
            return gaps;
        }
        cursor = me + 1;
    }
    if cursor <= chrom_len {
        gaps.push((cursor, chrom_len));
    }
    gaps
}

fn split_unambiguous_runs(seq: &[u8], min_len: usize) -> Vec<(usize, usize)> {
    let mut runs = Vec::new();
    let mut i = 0usize;
    let n = seq.len();
    while i < n {
        while i < n && is_ambiguous(seq[i]) {
            i += 1;
        }
        let s = i;
        while i < n && !is_ambiguous(seq[i]) {
            i += 1;
        }
        if i - s >= min_len {
            runs.push((s, i));
        }
    }
    runs
}
