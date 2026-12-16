//! Zero-copy GENCODE ORF / `c.` & `p.` HGVS / canonical splice-site (`±1-2 bp`, `±3-20 bp`) /
//! 50-nt EJC NMD & Lindeboom `NMD_Escape` variant annotator.
//!
//! Reconstructs canonical coding transcripts directly from GTF2.2 paired with `.sidx`'s
//! 2-bit packed `TargetSeq2Bit` (zero external genome FASTA needed at runtime!).

use crate::error::{Result, SpurfowlError};
use crate::index::build::extract_gtf_attr;
use crate::index::MmapIndex;
use crate::seq::{canonical_chrom, complement_base};
use flate2::read::MultiGzDecoder;
use rustc_hash::FxHashMap;
use std::fs::File;
use std::io::{BufRead, BufReader, Read};
use std::path::Path;

#[derive(Copy, Clone, Debug, Eq, PartialEq)]
pub enum CodingConsequence {
    Synonymous,
    Missense,
    NonsensePtc,
    FrameshiftPtc,
    FrameshiftNoStop,
    InframeDel,
    InframeIns,
    StartLost,
    StopLost,
    SpliceSiteCanonical,
    SpliceRegion,
    Utr5,
    Utr3,
    NonCoding,
    Intronic,
    Intergenic,
}

impl CodingConsequence {
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Synonymous => "Synonymous",
            Self::Missense => "Missense",
            Self::NonsensePtc => "Nonsense_PTC",
            Self::FrameshiftPtc => "Frameshift_PTC",
            Self::FrameshiftNoStop => "Frameshift_NoStop",
            Self::InframeDel => "Inframe_Del",
            Self::InframeIns => "Inframe_Ins",
            Self::StartLost => "Start_Lost",
            Self::StopLost => "Stop_Lost",
            Self::SpliceSiteCanonical => "Splice_Site_Canonical",
            Self::SpliceRegion => "Splice_Region",
            Self::Utr5 => "5UTR",
            Self::Utr3 => "3UTR",
            Self::NonCoding => "NonCoding",
            Self::Intronic => "Intronic",
            Self::Intergenic => "Intergenic",
        }
    }

    #[inline]
    pub const fn is_ptc(self) -> bool {
        matches!(self, Self::NonsensePtc | Self::FrameshiftPtc)
    }

    #[inline]
    pub const fn is_nonsynonymous_coding(self) -> bool {
        matches!(
            self,
            Self::Missense
                | Self::NonsensePtc
                | Self::FrameshiftPtc
                | Self::FrameshiftNoStop
                | Self::InframeDel
                | Self::InframeIns
                | Self::StartLost
                | Self::StopLost
                | Self::SpliceSiteCanonical
        )
    }

    #[inline]
    const fn severity(self) -> u8 {
        match self {
            Self::FrameshiftPtc => 15,
            Self::NonsensePtc => 14,
            Self::SpliceSiteCanonical => 13,
            Self::StartLost | Self::StopLost => 12,
            Self::FrameshiftNoStop => 11,
            Self::InframeDel | Self::InframeIns => 10,
            Self::Missense => 9,
            Self::SpliceRegion => 7,
            Self::Synonymous => 6,
            Self::Utr5 | Self::Utr3 => 4,
            Self::NonCoding => 3,
            Self::Intronic => 2,
            Self::Intergenic => 0,
        }
    }
}

#[derive(Copy, Clone, Debug, Eq, PartialEq)]
pub enum NmdEscape {
    None,
    StartProximal,
    LongExon,
    StartProximalAndLongExon,
    LastExonOr50nt,
    Na,
}

impl NmdEscape {
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::None => "None",
            Self::StartProximal => "Start_Proximal",
            Self::LongExon => "Long_Exon",
            Self::StartProximalAndLongExon => "Start_Proximal;Long_Exon",
            Self::LastExonOr50nt => "Last_Exon_50nt",
            Self::Na => "NA",
        }
    }
}

#[derive(Clone, Debug)]
pub struct VariantOrfAnnotation {
    pub gene_name: String,
    pub transcript_id: String,
    pub consequence: CodingConsequence,
    pub hgvsc: String,
    pub hgvsp: String,
    pub is_nmd_sensitive: bool,
    pub nmd_escape: NmdEscape,
}

impl Default for VariantOrfAnnotation {
    fn default() -> Self {
        Self {
            gene_name: ".".to_owned(),
            transcript_id: ".".to_owned(),
            consequence: CodingConsequence::Intergenic,
            hgvsc: ".".to_owned(),
            hgvsp: ".".to_owned(),
            is_nmd_sensitive: false,
            nmd_escape: NmdEscape::Na,
        }
    }
}

#[derive(Clone, Debug)]
struct CanonicalTx {
    gene_name: String,
    tx_id: String,
    is_pos: bool,
    is_mito: bool,
    tx_start: u32,
    tx_end: u32,
    /// Exons in 5'->3' transcript order as 1-based inclusive genomic intervals.
    exons_tx_order: Vec<(u32, u32)>,
    /// Cumulative 0-based nucleotide offsets in `tx_seq`.
    exon_tx_offsets: Vec<usize>,
    /// Spliced 5'->3' transcript sequence reconstructed from `.sidx`.
    tx_seq: Vec<u8>,
    cds_start_tx: Option<usize>,
    cds_end_tx: Option<usize>,
}

/// Fast per-chromosome interval index of canonical transcripts for DNA variant ORF/HGVS annotation.
pub struct OrfAnnotator {
    by_chrom: Vec<Vec<CanonicalTx>>,
    pub num_coding_txs: usize,
    pub num_total_txs: usize,
}

struct RawTx {
    chrom_id: u32,
    gene_name: String,
    tx_id: String,
    is_pos: bool,
    is_mane_select: bool,
    is_ensembl_canonical: bool,
    exons: Vec<(u32, u32)>,
    cds: Vec<(u32, u32)>,
}

impl OrfAnnotator {
    pub fn empty(num_chroms: usize) -> Self {
        Self {
            by_chrom: vec![Vec::new(); num_chroms],
            num_coding_txs: 0,
            num_total_txs: 0,
        }
    }

    /// Build canonical transcript models from a GTF2.2 file (plain or `.gz`) using `.sidx`'s
    /// 2-bit target sequences (zero genome FASTA required!).
    pub fn from_gtf(gtf_path: &Path, idx: &MmapIndex) -> Result<Self> {
        let mut f = File::open(gtf_path).map_err(|e| SpurfowlError::io_path(gtf_path, e))?;
        let mut magic = [0u8; 2];
        let n = f.read(&mut magic).map_err(|e| SpurfowlError::io_path(gtf_path, e))?;
        let is_gz = n >= 2 && magic == [0x1f, 0x8b];
        let f2 = File::open(gtf_path).map_err(|e| SpurfowlError::io_path(gtf_path, e))?;
        let reader: Box<dyn BufRead> = if is_gz {
            Box::new(BufReader::with_capacity(256 * 1024, MultiGzDecoder::new(f2)))
        } else {
            Box::new(BufReader::with_capacity(256 * 1024, f2))
        };

        let mut chrom_map: FxHashMap<String, u32> = FxHashMap::default();
        for (i, c) in idx.chroms().iter().enumerate() {
            chrom_map.insert(canonical_chrom(idx.str_of(c.name)), i as u32);
        }

        let mut txs: FxHashMap<String, RawTx> = FxHashMap::default();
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
            let _src = cols.next();
            let feat = match cols.next() {
                Some(f) => f,
                None => continue,
            };
            if feat != "transcript" && feat != "exon" && feat != "CDS" && feat != "stop_codon" {
                continue;
            }
            let start: u32 = match cols.next().and_then(|v| v.parse().ok()) {
                Some(v) => v,
                None => continue,
            };
            let end: u32 = match cols.next().and_then(|v| v.parse().ok()) {
                Some(v) if v >= start => v,
                _ => continue,
            };
            let _score = cols.next();
            let strand = cols.next().unwrap_or("+");
            let _frame = cols.next();
            let attrs = cols.next().unwrap_or("");

            let canon = canonical_chrom(chrom_raw);
            let cid = match chrom_map.get(&canon) {
                Some(&id) => id,
                None => continue,
            };
            let tx_id = match extract_gtf_attr(attrs, "transcript_id") {
                Some(t) => t,
                None => continue,
            };
            let gene_name = extract_gtf_attr(attrs, "gene_name")
                .or_else(|| extract_gtf_attr(attrs, "gene_id"))
                .unwrap_or_else(|| tx_id.clone());
            let is_mane = attrs.contains("MANE_Select");
            let is_canon = attrs.contains("Ensembl_canonical");

            let entry = txs.entry(tx_id.clone()).or_insert_with(|| RawTx {
                chrom_id: cid,
                gene_name,
                tx_id,
                is_pos: strand != "-",
                is_mane_select: is_mane,
                is_ensembl_canonical: is_canon,
                exons: Vec::new(),
                cds: Vec::new(),
            });
            if is_mane {
                entry.is_mane_select = true;
            }
            if is_canon {
                entry.is_ensembl_canonical = true;
            }
            if feat == "exon" {
                entry.exons.push((start, end));
            } else if feat == "CDS" || feat == "stop_codon" {
                // Include GENCODE `stop_codon` alongside `CDS` so `StopLost` variants are detected!
                entry.cds.push((start, end));
            }
        }

        // Select one canonical transcript per (chrom_id, gene_name):
        // strictly prioritize MANE_Select > Ensembl_canonical > longest CDS > longest exons > deterministic tx_id
        let mut best_per_gene: FxHashMap<(u32, String), RawTx> = FxHashMap::default();
        for (_, mut rt) in txs {
            if rt.exons.is_empty() && !rt.cds.is_empty() {
                rt.exons = merge_adjacent_intervals(&rt.cds);
            }
            if rt.exons.is_empty() {
                continue;
            }
            let key = (rt.chrom_id, rt.gene_name.clone());
            let new_cds_len: u32 = rt.cds.iter().map(|&(s, e)| e - s + 1).sum();
            let new_exon_len: u32 = rt.exons.iter().map(|&(s, e)| e - s + 1).sum();
            let replace = match best_per_gene.get(&key) {
                None => true,
                Some(old) => {
                    let old_cds_len: u32 = old.cds.iter().map(|&(s, e)| e - s + 1).sum();
                    let old_exon_len: u32 = old.exons.iter().map(|&(s, e)| e - s + 1).sum();
                    (
                        rt.is_mane_select,
                        rt.is_ensembl_canonical,
                        new_cds_len,
                        new_exon_len,
                        std::cmp::Reverse(&rt.tx_id),
                    ) > (
                        old.is_mane_select,
                        old.is_ensembl_canonical,
                        old_cds_len,
                        old_exon_len,
                        std::cmp::Reverse(&old.tx_id),
                    )
                }
            };
            if replace {
                best_per_gene.insert(key, rt);
            }
        }

        let mut by_chrom = vec![Vec::new(); idx.chroms().len()];
        let mut num_coding = 0usize;
        let mut num_total = 0usize;

        // Keep only canonical transcripts intersecting at least one `.sidx` target (full interval overlap!)
        let all_targets = idx.targets();
        let all_chroms = idx.chroms();
        for (_, mut rt) in best_per_gene {
            if rt.exons.is_empty() && !rt.cds.is_empty() {
                rt.exons = merge_adjacent_intervals(&rt.cds);
            }
            if rt.exons.is_empty() {
                continue;
            }
            rt.exons.sort_unstable();
            rt.exons.dedup();
            let c_rec = &all_chroms[rt.chrom_id as usize];
            let c_tgts = &all_targets[c_rec.first_target as usize
                ..(c_rec.first_target + c_rec.num_targets) as usize];
            let overlaps_target = rt.exons.iter().any(|&(es, ee)| {
                let p = c_tgts.partition_point(|t| t.padded_end < es);
                p < c_tgts.len() && c_tgts[p].padded_start <= ee
            });
            if !overlaps_target {
                continue;
            }
            let tx_start = rt.exons.first().unwrap().0;
            let tx_end = rt.exons.last().unwrap().1;
            let mut exons_tx_order = rt.exons;
            if !rt.is_pos {
                exons_tx_order.reverse();
            }

            let mut exon_tx_offsets = Vec::with_capacity(exons_tx_order.len() + 1);
            let mut tx_seq = Vec::new();
            exon_tx_offsets.push(0);
            let mut exon_buf = Vec::new();
            for &(es, ee) in &exons_tx_order {
                let exon_len = (ee.saturating_sub(es) + 1) as usize;
                exon_buf.clear();
                exon_buf.resize(exon_len, b'N');
                // Fast per-exon slice unpacking from overlapping targets (respects N-base ambig mask!)
                let mut ti = c_tgts.partition_point(|t| t.padded_end < es);
                while ti < c_tgts.len() && c_tgts[ti].padded_start <= ee {
                    let global_tid = c_rec.first_target + ti as u32;
                    let t = &c_tgts[ti];
                    let ov_s = es.max(t.padded_start);
                    let ov_e = ee.min(t.padded_end);
                    if ov_s <= ov_e {
                        let dst_s = (ov_s - es) as usize;
                        let local_s = ov_s - t.padded_start;
                        let n_bp = (ov_e - ov_s + 1) as usize;
                        for k in 0..n_bp {
                            exon_buf[dst_s + k] = idx.target_base(global_tid, local_s + k as u32);
                        }
                    }
                    ti += 1;
                }
                if rt.is_pos {
                    tx_seq.extend_from_slice(&exon_buf);
                } else {
                    for &b in exon_buf.iter().rev() {
                        tx_seq.push(complement_base(b));
                    }
                }
                exon_tx_offsets.push(tx_seq.len());
            }

            let (cds_start_tx, cds_end_tx) = if !rt.cds.is_empty() {
                let cds_min = rt.cds.iter().map(|x| x.0).min().unwrap();
                let cds_max = rt.cds.iter().map(|x| x.1).max().unwrap();
                let (g_start, g_end) = if rt.is_pos {
                    (cds_min, cds_max)
                } else {
                    (cds_max, cds_min)
                };
                let cs = genomic_to_tx_offset(g_start, rt.is_pos, &exons_tx_order, &exon_tx_offsets);
                let ce = genomic_to_tx_offset(g_end, rt.is_pos, &exons_tx_order, &exon_tx_offsets)
                    .map(|v| v + 1);
                if cs.is_some() && ce.is_some() {
                    num_coding += 1;
                }
                (cs, ce)
            } else {
                (None, None)
            };

            num_total += 1;
            let cname = idx.chrom_name(rt.chrom_id);
            let is_mito = cname.eq_ignore_ascii_case("chrM") || cname.eq_ignore_ascii_case("MT");
            by_chrom[rt.chrom_id as usize].push(CanonicalTx {
                gene_name: rt.gene_name,
                tx_id: rt.tx_id,
                is_pos: rt.is_pos,
                is_mito,
                tx_start,
                tx_end,
                exons_tx_order,
                exon_tx_offsets,
                tx_seq,
                cds_start_tx,
                cds_end_tx,
            });
        }

        for list in &mut by_chrom {
            list.sort_unstable_by(|a, b| {
                (a.tx_start, a.tx_end, &a.tx_id).cmp(&(b.tx_start, b.tx_end, &b.tx_id))
            });
        }

        Ok(Self {
            by_chrom,
            num_coding_txs: num_coding,
            num_total_txs: num_total,
        })
    }

    /// Annotate a variant `(chrom_id, pos_1based, ref_allele, alt_allele)` with gene, transcript,
    /// coding consequence, `c.` HGVS, `p.` HGVS, canonical/extended splice-site, and 50-nt EJC NMD.
    pub fn annotate(
        &self,
        chrom_id: u32,
        pos: u32,
        ref_allele: &[u8],
        alt_allele: &[u8],
    ) -> VariantOrfAnnotation {
        let txs = match self.by_chrom.get(chrom_id as usize) {
            Some(v) => v,
            None => return VariantOrfAnnotation::default(),
        };

        let span_end = pos.saturating_add(ref_allele.len().saturating_sub(1) as u32);
        let mut best: Option<VariantOrfAnnotation> = None;
        for tx in txs {
            if span_end + 20 < tx.tx_start || pos > tx.tx_end + 20 {
                continue;
            }
            let ann = annotate_on_tx(tx, pos, ref_allele, alt_allele);
            let take = match &best {
                None => true,
                Some(prev) => ann.consequence.severity() > prev.consequence.severity(),
            };
            if take {
                best = Some(ann);
            }
        }
        best.unwrap_or_default()
    }
}

fn genomic_to_tx_offset(
    pos: u32,
    is_pos: bool,
    exons: &[(u32, u32)],
    offsets: &[usize],
) -> Option<usize> {
    for (i, &(es, ee)) in exons.iter().enumerate() {
        if pos >= es && pos <= ee {
            let local = if is_pos {
                (pos - es) as usize
            } else {
                (ee - pos) as usize
            };
            return Some(offsets[i] + local);
        }
    }
    None
}

fn annotate_on_tx(
    tx: &CanonicalTx,
    pos: u32,
    ref_allele: &[u8],
    alt_allele: &[u8],
) -> VariantOrfAnnotation {
    let mut out = VariantOrfAnnotation {
        gene_name: tx.gene_name.clone(),
        transcript_id: tx.tx_id.clone(),
        consequence: CodingConsequence::Intronic,
        hgvsc: ".".to_owned(),
        hgvsp: ".".to_owned(),
        is_nmd_sensitive: false,
        nmd_escape: NmdEscape::Na,
    };

    // Check canonical splice-site overlap across the ENTIRE variant span [pos ..= pos + ref_len - 1]
    // (catches exonic-anchor deletions removing +1/+2 GT or intronic -3 deletions removing -2/-1 AG!)
    let span_end = pos.saturating_add(ref_allele.len().saturating_sub(1) as u32);
    let mut min_splice_dist = u32::MAX;
    let mut best_signed: i32 = 0;
    let mut best_boundary_tx_off: usize = 0;

    for (ei, &(es, ee)) in tx.exons_tx_order.iter().enumerate() {
        let has_left_intron = if tx.is_pos { ei > 0 } else { ei + 1 < tx.exons_tx_order.len() };
        let has_right_intron = if tx.is_pos { ei + 1 < tx.exons_tx_order.len() } else { ei > 0 };

        if has_left_intron && pos < es {
            // Closest intronic base of variant span to left splice boundary `es`
            let closest = span_end.min(es - 1);
            let d = es - closest;
            if d < min_splice_dist {
                min_splice_dist = d;
                best_signed = if tx.is_pos { -(d as i32) } else { d as i32 };
                best_boundary_tx_off = if tx.is_pos {
                    tx.exon_tx_offsets[ei]
                } else {
                    tx.exon_tx_offsets[ei + 1].saturating_sub(1)
                };
            }
        }
        if has_right_intron && span_end > ee {
            let closest = pos.max(ee + 1);
            let d = closest - ee;
            if d < min_splice_dist {
                min_splice_dist = d;
                best_signed = if tx.is_pos { d as i32 } else { -(d as i32) };
                best_boundary_tx_off = if tx.is_pos {
                    tx.exon_tx_offsets[ei + 1].saturating_sub(1)
                } else {
                    tx.exon_tx_offsets[ei]
                };
            }
        }
    }

    let tx_pos_opt = genomic_to_tx_offset(pos, tx.is_pos, &tx.exons_tx_order, &tx.exon_tx_offsets);
    if min_splice_dist <= 2 || tx_pos_opt.is_none() {
        if min_splice_dist <= 20 {
            // Only promote `±1-2 bp` to `SpliceSiteCanonical` if the intron flanks coding exons!
            let is_coding_intron = if let (Some(cs), Some(ce)) = (tx.cds_start_tx, tx.cds_end_tx) {
                best_boundary_tx_off >= cs
                    && best_boundary_tx_off < ce
                    && ((best_signed > 0 && best_boundary_tx_off + 1 < ce)
                        || (best_signed < 0 && best_boundary_tx_off > cs))
            } else {
                false
            };
            out.consequence = if min_splice_dist <= 2 && is_coding_intron {
                CodingConsequence::SpliceSiteCanonical
            } else {
                CodingConsequence::SpliceRegion
            };
            if let (Some(cs), Some(ce)) = (tx.cds_start_tx, tx.cds_end_tx) {
                let r_o = orient_allele(ref_allele, tx.is_pos);
                let a_o = orient_allele(alt_allele, tx.is_pos);
                let sign = if best_signed >= 0 { "+" } else { "" };
                let anchor = if best_boundary_tx_off >= ce {
                    format!("*{}", best_boundary_tx_off - ce + 1)
                } else if best_boundary_tx_off < cs {
                    format!("-{}", cs - best_boundary_tx_off)
                } else {
                    format!("{}", best_boundary_tx_off - cs + 1)
                };
                out.hgvsc = if r_o.len() == 1 && a_o.len() == 1 {
                    format!("c.{anchor}{sign}{best_signed}{}>{}", r_o[0] as char, a_o[0] as char)
                } else if a_o.len() == 1 && r_o.len() > 1 {
                    format!("c.{anchor}{sign}{best_signed}del")
                } else if r_o.len() == 1 && a_o.len() > 1 {
                    let ins = if tx.is_pos { &a_o[1..] } else { &a_o[..a_o.len() - 1] };
                    format!("c.{anchor}{sign}{best_signed}ins{}", String::from_utf8_lossy(ins))
                } else {
                    format!("c.{anchor}{sign}{best_signed}delins{}", String::from_utf8_lossy(&a_o))
                };
            }
        }
        return out;
    }

    let tx_pos = tx_pos_opt.unwrap();
    let (Some(cds_start), Some(cds_end)) = (tx.cds_start_tx, tx.cds_end_tx) else {
        out.consequence = CodingConsequence::NonCoding;
        return out;
    };

    let r_len = ref_allele.len();
    let a_len = alt_allele.len();

    // Orient alleles to 5'->3' transcript strand
    let (mut_start_tx, r_tx, a_tx) = if tx.is_pos {
        (tx_pos, ref_allele.to_vec(), alt_allele.to_vec())
    } else {
        // On minus strand, genomic [pos .. pos + r_len) maps to tx [tx_pos - (r_len - 1) ..= tx_pos].
        // Guard against terminal-exon deletions extending past the 5' start of exon 1 (`r_len - 1 > tx_pos`).
        if r_len.saturating_sub(1) > tx_pos {
            out.consequence = CodingConsequence::SpliceRegion;
            return out;
        }
        let start = tx_pos - (r_len - 1);
        (
            start,
            orient_allele(ref_allele, false),
            orient_allele(alt_allele, false),
        )
    };
    let mut_end_tx = mut_start_tx + r_len; // exclusive end on reference transcript

    // Determine whether the ACTUAL mutated bases overlap CDS [cds_start, cds_end)
    // (catches 5' UTR-anchored deletions removing ATG and 3' UTR-anchored minus-strand deletions removing stop codon,
    // while keeping minus-strand pure insertions strictly upstream of c.1 in 5' UTR!).
    let (eff_s, eff_e) = if a_len == 1 && r_len > 1 {
        if tx.is_pos {
            (mut_start_tx + 1, mut_end_tx)
        } else {
            (mut_start_tx, mut_end_tx.saturating_sub(1))
        }
    } else {
        (mut_start_tx, mut_end_tx)
    };
    let pure_ins_before_cds =
        !tx.is_pos && r_len == 1 && a_len > 1 && mut_start_tx == cds_start;
    let pure_ins_after_cds =
        tx.is_pos && r_len == 1 && a_len > 1 && mut_start_tx + 1 >= cds_end;

    if pure_ins_before_cds {
        out.consequence = CodingConsequence::Utr5;
        out.hgvsc = format!("c.-1_1ins{}", String::from_utf8_lossy(&a_tx[..a_len - 1]));
        return out;
    }
    if pure_ins_after_cds {
        out.consequence = CodingConsequence::Utr3;
        out.hgvsc = format!("c.*1_*2ins{}", String::from_utf8_lossy(&a_tx[1..]));
        return out;
    }
    if eff_e <= cds_start {
        out.consequence = CodingConsequence::Utr5;
        let dist = cds_start - eff_s;
        out.hgvsc = if r_len == 1 && a_len == 1 {
            format!("c.-{dist}{}>{}", r_tx[0] as char, a_tx[0] as char)
        } else {
            format!("c.-{dist}")
        };
        return out;
    }
    if eff_s >= cds_end {
        out.consequence = CodingConsequence::Utr3;
        let dist = eff_s - cds_end + 1;
        out.hgvsc = if r_len == 1 && a_len == 1 {
            format!("c.*{dist}{}>{}", r_tx[0] as char, a_tx[0] as char)
        } else {
            format!("c.*{dist}")
        };
        return out;
    }

    // Variant intersects CDS!
    let fmt_cpos = |tx_off: usize| -> String {
        if tx_off < cds_start {
            format!("-{}", cds_start - tx_off)
        } else if tx_off >= cds_end {
            format!("*{}", tx_off - cds_end + 1)
        } else {
            format!("{}", tx_off - cds_start + 1)
        }
    };

    out.hgvsc = if r_len == 1 && a_len == 1 {
        format!("c.{}{}>{}", fmt_cpos(mut_start_tx), r_tx[0] as char, a_tx[0] as char)
    } else if r_len == a_len {
        format!(
            "c.{}_{}delins{}",
            fmt_cpos(mut_start_tx),
            fmt_cpos(mut_start_tx + r_len - 1),
            String::from_utf8_lossy(&a_tx)
        )
    } else if a_len == 1 && r_len > 1 {
        // Pure VCF deletion: apply HGVS 3'-rule right-shift in transcript orientation!
        let del_bp = r_len - 1;
        let mut del_s_off = if tx.is_pos { mut_start_tx + 1 } else { mut_start_tx };
        while del_s_off + del_bp < tx.tx_seq.len()
            && tx.tx_seq[del_s_off] != b'N'
            && tx.tx_seq[del_s_off] == tx.tx_seq[del_s_off + del_bp]
        {
            del_s_off += 1;
        }
        let del_e_off = del_s_off + del_bp - 1;
        if del_bp == 1 {
            format!("c.{}del", fmt_cpos(del_s_off))
        } else {
            format!("c.{}_{}del", fmt_cpos(del_s_off), fmt_cpos(del_e_off))
        }
    } else if r_len == 1 && a_len > 1 {
        // Pure VCF insertion: apply HGVS 3'-rule right-shift & emit `dup` when duplicating preceding bases!
        let mut ins_seq: Vec<u8> = if tx.is_pos {
            a_tx[1..].to_vec()
        } else {
            a_tx[..a_len - 1].to_vec()
        };
        let mut ins_pos = if tx.is_pos { mut_start_tx + 1 } else { mut_start_tx };
        while ins_pos < tx.tx_seq.len()
            && !ins_seq.is_empty()
            && tx.tx_seq[ins_pos] != b'N'
            && tx.tx_seq[ins_pos] == ins_seq[0]
        {
            let first = ins_seq.remove(0);
            ins_seq.push(first);
            ins_pos += 1;
        }
        let ilen = ins_seq.len();
        if ilen > 0
            && ins_pos >= ilen
            && !ins_seq.contains(&b'N')
            && tx.tx_seq[ins_pos - ilen..ins_pos] == ins_seq[..]
        {
            if ilen == 1 {
                format!("c.{}dup", fmt_cpos(ins_pos - 1))
            } else {
                format!("c.{}_{}dup", fmt_cpos(ins_pos - ilen), fmt_cpos(ins_pos - 1))
            }
        } else {
            format!(
                "c.{}_{}ins{}",
                fmt_cpos(ins_pos.saturating_sub(1)),
                fmt_cpos(ins_pos),
                String::from_utf8_lossy(&ins_seq)
            )
        }
    } else {
        format!(
            "c.{}_{}delins{}",
            fmt_cpos(mut_start_tx),
            fmt_cpos(mut_start_tx + r_len - 1),
            String::from_utf8_lossy(&a_tx)
        )
    };

    // Build mutated transcript sequence
    if mut_start_tx + r_tx.len() > tx.tx_seq.len() {
        out.consequence = if mut_start_tx < cds_end {
            CodingConsequence::StopLost
        } else {
            CodingConsequence::Utr3
        };
        return out;
    }
    let mut mut_tx = Vec::with_capacity(tx.tx_seq.len() + a_tx.len());
    mut_tx.extend_from_slice(&tx.tx_seq[..mut_start_tx]);
    mut_tx.extend_from_slice(&a_tx);
    mut_tx.extend_from_slice(&tx.tx_seq[mut_start_tx + r_tx.len()..]);

    let delta_len = a_len as isize - r_len as isize;
    // If edit started in 5' UTR and deleted into CDS (removing ATG), shift effective mut_cds_start
    let mut_cds_start = if mut_start_tx < cds_start {
        if eff_e > cds_start {
            // Start codon was directly disrupted by a 5' UTR-anchored deletion!
            out.consequence = CodingConsequence::StartLost;
            out.hgvsp = "p.M1?".to_owned();
            return out;
        }
        (cds_start as isize + delta_len).max(0) as usize
    } else {
        cds_start
    };
    let ref_cds = &tx.tx_seq[cds_start..cds_end.min(tx.tx_seq.len())];
    let mut_cds = &mut_tx[mut_cds_start.min(mut_tx.len())..];
    let ref_prot = translate_cds(ref_cds, tx.is_mito);
    let mut_prot = translate_cds(mut_cds, tx.is_mito);

    let cds_off = mut_start_tx.saturating_sub(cds_start);
    let aa_idx = cds_off / 3;

    if delta_len != 0 && delta_len.rem_euclid(3) != 0 {
        // Frameshift!
        let mut first_diff = 0usize;
        while first_diff < ref_prot.len()
            && first_diff < mut_prot.len()
            && ref_prot[first_diff] == mut_prot[first_diff]
        {
            first_diff += 1;
        }
        // Synonymous stop-codon frameshift (e.g. TGA -> TAA frame change leaving protein identical)
        if first_diff == ref_prot.len() && ref_prot == mut_prot {
            let last_aa = ref_prot.last().copied().unwrap_or(b'*') as char;
            out.consequence = CodingConsequence::Synonymous;
            out.hgvsp = format!("p.{last_aa}{}=", ref_prot.len());
            return out;
        }
        let ref_aa = ref_prot.get(first_diff).copied().unwrap_or(b'X');
        if first_diff == 0 && ref_aa == b'M' {
            out.consequence = CodingConsequence::StartLost;
            out.hgvsp = "p.M1?".to_owned();
            return out;
        }
        if ref_aa == b'*' {
            out.consequence = CodingConsequence::StopLost;
            let m_aa = mut_prot.get(first_diff).copied().unwrap_or(b'X') as char;
            out.hgvsp = format!("p.*{}{m_aa}ext*?", first_diff + 1);
            return out;
        }
        if let Some(stop_rel) = mut_prot[first_diff..].iter().position(|&aa| aa == b'*') {
            out.consequence = CodingConsequence::FrameshiftPtc;
            out.hgvsp = format!("p.{}{}fs*{}", ref_aa as char, first_diff + 1, stop_rel + 1);
            let ptc_tx_pos = mut_cds_start + (first_diff + stop_rel) * 3;
            let (nmd, esc) = classify_nmd_50nt(tx, mut_cds_start, ptc_tx_pos, mut_start_tx, delta_len);
            out.is_nmd_sensitive = nmd;
            out.nmd_escape = esc;
        } else {
            out.consequence = CodingConsequence::FrameshiftNoStop;
            out.hgvsp = format!("p.{}{}fs*?", ref_aa as char, first_diff + 1);
        }
        return out;
    }

    if delta_len == 0 && r_len == 1 {
        let r_aa = ref_prot.get(aa_idx).copied().unwrap_or(b'X');
        let m_aa = mut_prot.get(aa_idx).copied().unwrap_or(b'X');
        if r_aa == m_aa {
            out.consequence = CodingConsequence::Synonymous;
            out.hgvsp = format!("p.{}{}=", r_aa as char, aa_idx + 1);
        } else if aa_idx == 0 && r_aa == b'M' {
            out.consequence = CodingConsequence::StartLost;
            out.hgvsp = format!("p.M1{}", m_aa as char);
        } else if r_aa == b'*' {
            out.consequence = CodingConsequence::StopLost;
            out.hgvsp = format!("p.*{}{}", aa_idx + 1, m_aa as char);
        } else if m_aa == b'*' {
            out.consequence = CodingConsequence::NonsensePtc;
            out.hgvsp = format!("p.{}{}*", r_aa as char, aa_idx + 1);
            let ptc_tx_pos = cds_start + aa_idx * 3;
            let (nmd, esc) = classify_nmd_50nt(tx, cds_start, ptc_tx_pos, mut_start_tx, 0);
            out.is_nmd_sensitive = nmd;
            out.nmd_escape = esc;
        } else {
            out.consequence = CodingConsequence::Missense;
            out.hgvsp = format!("p.{}{}{}", r_aa as char, aa_idx + 1, m_aa as char);
        }
        return out;
    }

    // In-frame indel or MNV (e.g. BRAF V600K, EGFR E746_A750del, ERBB2 ex20ins)
    let mut first_diff = 0usize;
    while first_diff < ref_prot.len()
        && first_diff < mut_prot.len()
        && ref_prot[first_diff] == mut_prot[first_diff]
    {
        first_diff += 1;
    }
    if ref_prot == mut_prot {
        let idx_s = aa_idx.min(ref_prot.len().saturating_sub(1));
        let r_aa = ref_prot.get(idx_s).copied().unwrap_or(b'X') as char;
        out.consequence = CodingConsequence::Synonymous;
        out.hgvsp = format!("p.{r_aa}{}=", idx_s + 1);
        return out;
    }
    // Check StartLost / StopLost / newly created NonsensePTC across MNV and in-frame indels!
    if first_diff == 0 && ref_prot.first() == Some(&b'M') && mut_prot.first() != Some(&b'M') {
        out.consequence = CodingConsequence::StartLost;
        let m0 = mut_prot.first().copied().unwrap_or(b'?') as char;
        out.hgvsp = format!("p.M1{m0}");
        return out;
    }
    if ref_prot.get(first_diff) == Some(&b'*') {
        out.consequence = CodingConsequence::StopLost;
        let m_aa = mut_prot.get(first_diff).copied().unwrap_or(b'X') as char;
        out.hgvsp = format!("p.*{}{m_aa}", first_diff + 1);
        return out;
    }
    // Trim common suffix between `ref_prot[first_diff..]` and `mut_prot[first_diff..]`
    let mut r_tail = ref_prot.len();
    let mut m_tail = mut_prot.len();
    while r_tail > first_diff && m_tail > first_diff && ref_prot[r_tail - 1] == mut_prot[m_tail - 1]
    {
        r_tail -= 1;
        m_tail -= 1;
    }
    // If a premature stop codon `*` was introduced inside the altered region (before ref stop)
    if let Some(stop_rel) = mut_prot[first_diff..m_tail].iter().position(|&aa| aa == b'*') {
        let stop_aa = first_diff + stop_rel;
        if ref_prot.get(stop_aa) != Some(&b'*') {
            out.consequence = CodingConsequence::NonsensePtc;
            let r_aa = ref_prot.get(stop_aa).copied().unwrap_or(b'X') as char;
            out.hgvsp = format!("p.{r_aa}{}*", stop_aa + 1);
            let ptc_tx_pos = mut_cds_start + stop_aa * 3;
            let (nmd, esc) = classify_nmd_50nt(tx, mut_cds_start, ptc_tx_pos, mut_start_tx, delta_len);
            out.is_nmd_sensitive = nmd;
            out.nmd_escape = esc;
            return out;
        }
    }

    if delta_len == 0 {
        // MNV affecting 1 or more codons
        out.consequence = CodingConsequence::Missense;
        if r_tail <= first_diff + 1 && m_tail <= first_diff + 1 {
            let r_aa = ref_prot.get(first_diff).copied().unwrap_or(b'X') as char;
            let m_aa = mut_prot.get(first_diff).copied().unwrap_or(b'X') as char;
            out.hgvsp = format!("p.{r_aa}{}{m_aa}", first_diff + 1);
        } else {
            let r1 = ref_prot.get(first_diff).copied().unwrap_or(b'X') as char;
            let r_last = r_tail.saturating_sub(1).max(first_diff);
            let r2 = ref_prot.get(r_last).copied().unwrap_or(b'X') as char;
            let m_str = String::from_utf8_lossy(&mut_prot[first_diff..m_tail]);
            out.hgvsp = format!("p.{r1}{}_{r2}{}delins{m_str}", first_diff + 1, r_last + 1);
        }
    } else if delta_len < 0 {
        out.consequence = CodingConsequence::InframeDel;
        let a1 = ref_prot.get(first_diff).copied().unwrap_or(b'X') as char;
        let del_last = r_tail.saturating_sub(1).max(first_diff);
        let a2 = ref_prot.get(del_last).copied().unwrap_or(b'X') as char;
        if m_tail > first_diff {
            // Codon-splitting deletion creating a delins at the protein level!
            let m_str = String::from_utf8_lossy(&mut_prot[first_diff..m_tail]);
            if del_last == first_diff {
                out.hgvsp = format!("p.{a1}{}delins{m_str}", first_diff + 1);
            } else {
                out.hgvsp = format!("p.{a1}{}_{a2}{}delins{m_str}", first_diff + 1, del_last + 1);
            }
        } else if del_last == first_diff {
            out.hgvsp = format!("p.{a1}{}del", first_diff + 1);
        } else {
            out.hgvsp = format!("p.{a1}{}_{a2}{}del", first_diff + 1, del_last + 1);
        }
    } else {
        out.consequence = CodingConsequence::InframeIns;
        let ins_str = String::from_utf8_lossy(&mut_prot[first_diff..m_tail]);
        if r_tail > first_diff {
            // Codon-splitting insertion creating protein delins
            let a1 = ref_prot.get(first_diff).copied().unwrap_or(b'X') as char;
            let del_last = r_tail.saturating_sub(1);
            if del_last == first_diff {
                out.hgvsp = format!("p.{a1}{}delins{ins_str}", first_diff + 1);
            } else {
                let a2 = ref_prot.get(del_last).copied().unwrap_or(b'X') as char;
                out.hgvsp = format!("p.{a1}{}_{a2}{}delins{ins_str}", first_diff + 1, del_last + 1);
            }
        } else if first_diff > 0 && first_diff < ref_prot.len() {
            // Standard HGVS flanking insertion: p.{prev_aa}{pos_prev}_{next_aa}{pos_next}ins{seq}
            let prev_aa = ref_prot[first_diff - 1] as char;
            let next_aa = ref_prot[first_diff] as char;
            out.hgvsp = format!("p.{prev_aa}{}_{next_aa}{}ins{ins_str}", first_diff, first_diff + 1);
        } else {
            let a1 = ref_prot.get(first_diff).copied().unwrap_or(b'X') as char;
            out.hgvsp = format!("p.{a1}{}ins{ins_str}", first_diff + 1);
        }
    }

    out
}

/// Merge overlapping or immediately adjacent (`s <= prev_e + 1`) 1-based inclusive intervals
/// (e.g. GENCODE `CDS` + `stop_codon` when building exons from CDS-only GTFs).
fn merge_adjacent_intervals(intervals: &[(u32, u32)]) -> Vec<(u32, u32)> {
    let mut sorted = intervals.to_vec();
    sorted.sort_unstable();
    let mut out: Vec<(u32, u32)> = Vec::with_capacity(sorted.len());
    for (s, e) in sorted {
        if let Some(last) = out.last_mut() {
            if s <= last.1.saturating_add(1) {
                last.1 = last.1.max(e);
                continue;
            }
        }
        out.push((s, e));
    }
    out
}

/// 50-nt EJC NMD rule + Lindeboom NMD_Escape classifier (evaluated in mutated transcript coordinates!).
fn classify_nmd_50nt(
    tx: &CanonicalTx,
    cds_start: usize,
    ptc_tx_pos: usize,
    mut_start_tx: usize,
    delta_len: isize,
) -> (bool, NmdEscape) {
    let n_exons = tx.exons_tx_order.len();
    if n_exons <= 1 {
        return (false, NmdEscape::LastExonOr50nt);
    }
    let shift_off = |off: usize| -> usize {
        if mut_start_tx < off {
            (off as isize + delta_len).max(0) as usize
        } else {
            off
        }
    };
    let last_ejc = shift_off(tx.exon_tx_offsets[n_exons - 1]);
    if ptc_tx_pos + 50 >= last_ejc {
        return (false, NmdEscape::LastExonOr50nt);
    }
    let start_proximal = ptc_tx_pos.saturating_sub(cds_start) < 150;
    let mut in_long_exon = false;
    for i in 0..n_exons {
        let ex_s = shift_off(tx.exon_tx_offsets[i]);
        let ex_e = shift_off(tx.exon_tx_offsets[i + 1]);
        if ptc_tx_pos >= ex_s && ptc_tx_pos < ex_e {
            let ex_len = ex_e - ex_s;
            if ex_len > 407 {
                in_long_exon = true;
            }
            break;
        }
    }
    let esc = match (start_proximal, in_long_exon) {
        (true, true) => NmdEscape::StartProximalAndLongExon,
        (true, false) => NmdEscape::StartProximal,
        (false, true) => NmdEscape::LongExon,
        (false, false) => NmdEscape::None,
    };
    (true, esc)
}

fn orient_allele(seq: &[u8], is_pos: bool) -> Vec<u8> {
    if is_pos {
        seq.to_vec()
    } else {
        seq.iter().rev().map(|&b| complement_base(b)).collect()
    }
}

fn translate_cds(seq: &[u8], is_mito: bool) -> Vec<u8> {
    let mut out = Vec::with_capacity(seq.len() / 3);
    let mut i = 0usize;
    while i + 3 <= seq.len() {
        let aa = translate_codon(seq[i], seq[i + 1], seq[i + 2], is_mito);
        out.push(aa);
        if aa == b'*' {
            break;
        }
        i += 3;
    }
    out
}

#[inline]
fn translate_codon(b0: u8, b1: u8, b2: u8, is_mito: bool) -> u8 {
    let c0 = base_idx(b0);
    let c1 = base_idx(b1);
    let c2 = base_idx(b2);
    if c0 >= 4 || c1 >= 4 || c2 >= 4 {
        return b'X';
    }
    // Standard Nuclear (Table 1) vs Vertebrate Mitochondrial (Table 2: TGA->W, ATA->M, AGA/AGG->*)
    const STD_TABLE: &[u8; 64] = b"KNKNTTTTRSRSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*Y*YSSSS*CWCLFLF";
    const MITO_TABLE: &[u8; 64] = b"KNKNTTTT*S*SMIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*Y*YSSSSWCWCLFLF";
    let idx = (c0 << 4) | (c1 << 2) | c2;
    if is_mito {
        MITO_TABLE[idx]
    } else {
        STD_TABLE[idx]
    }
}

#[inline]
fn base_idx(b: u8) -> usize {
    match b {
        b'A' | b'a' => 0,
        b'C' | b'c' => 1,
        b'G' | b'g' => 2,
        b'T' | b't' | b'U' | b'u' => 3,
        _ => 4,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_mitochondrial_vs_nuclear_genetic_code() {
        // Nuclear Table 1
        assert_eq!(translate_codon(b'T', b'G', b'A', false), b'*');
        assert_eq!(translate_codon(b'A', b'T', b'A', false), b'I');
        assert_eq!(translate_codon(b'A', b'G', b'A', false), b'R');
        assert_eq!(translate_codon(b'A', b'G', b'G', false), b'R');
        // Vertebrate Mitochondrial Table 2 (chrM / MT)
        assert_eq!(translate_codon(b'T', b'G', b'A', true), b'W');
        assert_eq!(translate_codon(b'A', b'T', b'A', true), b'M');
        assert_eq!(translate_codon(b'A', b'G', b'A', true), b'*');
        assert_eq!(translate_codon(b'A', b'G', b'G', true), b'*');
        // Unchanged codons
        assert_eq!(translate_codon(b'A', b'T', b'G', true), b'M');
        assert_eq!(translate_codon(b'T', b'A', b'A', true), b'*');
    }
}
