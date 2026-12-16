//! Builder for `.sann` v1 companion DNA annotation, Panel-of-Normals, cell-line fingerprint,
//! and human-subtracted microbial/viral/cross-species screening databases.

use crate::error::{Result, SpurfowlError};
use crate::index::build::for_each_fasta_chrom;
use crate::index::MmapIndex;
use crate::microbial::{
    for_each_sampled_canonical_kmer, is_informative_kmer, DEFAULT_MICROBIAL_K,
    DEFAULT_MICROBIAL_STRIDE_SHIFT,
};
use crate::seq::{base_to_2bit, canonical_chrom};
use crate::sann::format::{
    pack_microbial_entry, write_sann, AnnChromRecord, AnnHeader, CellLineGenotype, CellLineRecord,
    FpSnpRecord, GnomadSnpRecord, HotspotRecord, MaskedRegionKind, MaskedRegionRecord,
    MicrobialCategory, MicrobialTaxonRecord, PonSiteRecord, StrRef, SannBuffers, FP_FLAG_CHRX,
    GNOMAD_FLAG_COMMON_BAF, GNOMAD_FLAG_POP_BALANCED, HOTSPOT_FLAG_CANCER_HOTSPOT,
    HOTSPOT_FLAG_CLINVAR_PATH, HOTSPOT_FLAG_INDEL, HOTSPOT_FLAG_TSG_NMD_RESCUE,
};
use bytemuck::Zeroable;
use flate2::read::MultiGzDecoder;
use rustc_hash::FxHashMap;
use std::fs::File;
use std::io::{BufRead, BufReader, Read};
use std::path::{Path, PathBuf};

/// Configuration for `spurfowl build-db`.
#[derive(Clone, Debug)]
pub struct BuildDbConfig {
    pub sidx_path: Option<PathBuf>,
    pub fasta_path: Option<PathBuf>,
    pub gnomad_path: Option<PathBuf>,
    pub min_gnomad_af: f32,
    pub common_baf_min_af: f32,
    pub clinvar_path: Option<PathBuf>,
    pub hotspots_path: Option<PathBuf>,
    pub pon_path: Option<PathBuf>,
    pub fp_snps_path: Option<PathBuf>,
    pub cell_lines_meta_path: Option<PathBuf>,
    pub cell_lines_gt_path: Option<PathBuf>,
    pub masked_regions_path: Option<PathBuf>,
    pub include_builtin_masks: bool,
    pub microbial_manifest_path: Option<PathBuf>,
    pub microbial_stride_shift: u8,
}

impl Default for BuildDbConfig {
    fn default() -> Self {
        Self {
            sidx_path: None,
            fasta_path: None,
            gnomad_path: None,
            min_gnomad_af: 1e-4,
            common_baf_min_af: 0.01,
            clinvar_path: None,
            hotspots_path: None,
            pon_path: None,
            fp_snps_path: None,
            cell_lines_meta_path: None,
            cell_lines_gt_path: None,
            masked_regions_path: None,
            include_builtin_masks: true,
            microbial_manifest_path: None,
            microbial_stride_shift: DEFAULT_MICROBIAL_STRIDE_SHIFT,
        }
    }
}

#[derive(Clone, Debug, Default)]
pub struct BuildDbStats {
    pub num_chroms: usize,
    pub num_gnomad_snps: usize,
    pub num_hotspots: usize,
    pub num_pon_sites: usize,
    pub num_fp_snps: usize,
    pub num_cell_lines: usize,
    pub num_masked_regions: usize,
    pub num_microbial_taxa: usize,
    pub num_microbial_kmers: usize,
}

struct Pool {
    buf: Vec<u8>,
    map: FxHashMap<String, StrRef>,
}

impl Pool {
    fn new() -> Self {
        Self {
            buf: Vec::with_capacity(64 * 1024),
            map: FxHashMap::default(),
        }
    }

    fn intern(&mut self, s: &str) -> StrRef {
        if let Some(&r) = self.map.get(s) {
            return r;
        }
        let offset = self.buf.len() as u32;
        self.buf.extend_from_slice(s.as_bytes());
        let r = StrRef {
            offset,
            len: s.len() as u32,
        };
        self.map.insert(s.to_owned(), r);
        r
    }
}

struct ChromRegistry {
    map: FxHashMap<String, u32>,
    records: Vec<AnnChromRecord>,
}

impl ChromRegistry {
    fn new() -> Self {
        Self {
            map: FxHashMap::default(),
            records: Vec::new(),
        }
    }

    fn get_or_insert(&mut self, raw: &str, pool: &mut Pool) -> u32 {
        let canon = canonical_chrom(raw);
        if let Some(&id) = self.map.get(&canon) {
            return id;
        }
        let id = self.records.len() as u32;
        let name = pool.intern(&canon);
        self.records.push(AnnChromRecord { name });
        self.map.insert(canon, id);
        id
    }
}

fn open_maybe_gz(path: &Path) -> Result<Box<dyn BufRead>> {
    let mut f = File::open(path)?;
    let mut magic = [0u8; 2];
    let n = f.read(&mut magic)?;
    let is_gz = n >= 2 && magic == [0x1f, 0x8b];
    let f2 = File::open(path)?;
    if is_gz {
        Ok(Box::new(BufReader::with_capacity(
            256 * 1024,
            MultiGzDecoder::new(f2),
        )))
    } else {
        Ok(Box::new(BufReader::with_capacity(256 * 1024, f2)))
    }
}

/// Built-in GRCh38 biological/problematic masks (HLA/MHC, major paralog/Ig/TCR loci).
fn builtin_grch38_masks() -> &'static [(&'static str, u32, u32, MaskedRegionKind, &'static str)] {
    &[
        ("chr6", 28_510_120, 33_480_577, MaskedRegionKind::HlaMhc, "MHC_HLA"),
        ("chr14", 105_586_437, 106_879_844, MaskedRegionKind::SegDupParalog, "IGH_locus"),
        ("chr2", 88_857_361, 90_235_368, MaskedRegionKind::SegDupParalog, "IGK_locus"),
        ("chr22", 22_026_076, 22_922_913, MaskedRegionKind::SegDupParalog, "IGL_locus"),
        ("chr7", 142_299_011, 142_813_287, MaskedRegionKind::SegDupParalog, "TRB_locus"),
        ("chr11", 1_990_000, 2_890_000, MaskedRegionKind::Imprinted, "IGF2_H19_imprinted"),
        ("chr15", 23_600_000, 25_600_000, MaskedRegionKind::Imprinted, "SNRPN_imprinted"),
    ]
}

/// Compile open-license tracks into a `.sann` v1 file.
pub fn build_sann_from_files(out_path: &Path, cfg: &BuildDbConfig) -> Result<BuildDbStats> {
    let idx_opt = match &cfg.sidx_path {
        Some(p) => Some(MmapIndex::open(p)?),
        None => None,
    };

    let mut pool = Pool::new();
    let mut chroms = ChromRegistry::new();

    if let Some(ref idx) = idx_opt {
        for c in idx.chroms() {
            chroms.get_or_insert(idx.str_of(c.name), &mut pool);
        }
    }

    // 1. gnomAD SNPs (VCF or TSV: chrom pos ref alt af_popmax)
    let mut gnomad_snps: Vec<GnomadSnpRecord> = Vec::new();
    if let Some(ref p) = cfg.gnomad_path {
        let reader = open_maybe_gz(p)?;
        for line_res in reader.lines() {
            let line = line_res?;
            let s = line.trim();
            if s.is_empty() || s.starts_with('#') || s.starts_with("chrom\t") || s.starts_with("CHROM\t") {
                continue;
            }
            let cols: Vec<&str> = s.split('\t').collect();
            if cols.len() < 5 {
                continue;
            }
            // Detect VCF (8+ cols) vs TSV (5 cols: chrom pos ref alt af)
            let is_vcf = cols.len() >= 8;
            let pos: u32 = match cols[1].parse() {
                Ok(v) => v,
                Err(_) => continue,
            };
            let chrom = cols[0];
            if is_vcf {
                let flt = cols[6];
                if flt != "PASS" && flt != "." {
                    continue;
                }
                let ref_s = cols[3];
                if ref_s.len() != 1 {
                    continue;
                }
                let rb = base_to_2bit(ref_s.as_bytes()[0]);
                if rb > 3 {
                    continue;
                }
                let info = cols[7];
                let popmax_vals: Vec<&str> = parse_vcf_info_str(info, "AF_popmax")
                    .map(|v| v.split(',').collect())
                    .unwrap_or_default();
                let af_vals: Vec<&str> = parse_vcf_info_str(info, "AF")
                    .map(|v| v.split(',').collect())
                    .unwrap_or_default();
                for (ai, alt_s) in cols[4].split(',').enumerate() {
                    // Per-allele fallback: if `AF_popmax` is `.` or missing, fall back to `AF`!
                    let af: f32 = popmax_vals
                        .get(ai)
                        .and_then(|s| s.parse::<f32>().ok())
                        .or_else(|| af_vals.get(ai).and_then(|s| s.parse::<f32>().ok()))
                        .unwrap_or(0.0);
                    if alt_s.len() != 1 || af < cfg.min_gnomad_af {
                        continue;
                    }
                    let ab = base_to_2bit(alt_s.as_bytes()[0]);
                    if ab > 3 || rb == ab {
                        continue;
                    }
                    if let Some(ref idx) = idx_opt {
                        if idx.find_chrom_id(chrom).and_then(|tid| idx.find_target_at(tid, pos)).is_none() {
                            continue;
                        }
                    }
                    let cid = chroms.get_or_insert(chrom, &mut pool);
                    let mut flags = 0u32;
                    if af >= cfg.common_baf_min_af && af <= (1.0 - cfg.common_baf_min_af) {
                        flags |= GNOMAD_FLAG_COMMON_BAF;
                    }
                    if (0.05..=0.50).contains(&af) {
                        flags |= GNOMAD_FLAG_POP_BALANCED;
                    }
                    gnomad_snps.push(GnomadSnpRecord::new(cid, pos, af, rb, ab, flags));
                }
                continue;
            }
            let (ref_s, alt_s, af) = (cols[2], cols[3], cols[4].parse::<f32>().unwrap_or(0.0));
            if ref_s.len() != 1 || alt_s.len() != 1 || af < cfg.min_gnomad_af {
                continue;
            }
            let rb = base_to_2bit(ref_s.as_bytes()[0]);
            let ab = base_to_2bit(alt_s.as_bytes()[0]);
            if rb > 3 || ab > 3 || rb == ab {
                continue;
            }
            if let Some(ref idx) = idx_opt {
                if idx.find_chrom_id(chrom).and_then(|tid| idx.find_target_at(tid, pos)).is_none() {
                    continue;
                }
            }
            let cid = chroms.get_or_insert(chrom, &mut pool);
            let mut flags = 0u32;
            if af >= cfg.common_baf_min_af && af <= (1.0 - cfg.common_baf_min_af) {
                flags |= GNOMAD_FLAG_COMMON_BAF;
            }
            if (0.05..=0.50).contains(&af) {
                flags |= GNOMAD_FLAG_POP_BALANCED;
            }
            gnomad_snps.push(GnomadSnpRecord::new(cid, pos, af, rb, ab, flags));
        }
    }
    gnomad_snps.sort_unstable_by_key(|r| (r.chrom_id, r.pos, r.alleles_flags & 0x0F));
    gnomad_snps.dedup_by(|a, b| a.chrom_id == b.chrom_id && a.pos == b.pos && (a.alleles_flags & 0x0F) == (b.alleles_flags & 0x0F));

    // 2. ClinVar & Cancer Hotspots
    let mut hotspots: Vec<HotspotRecord> = Vec::new();
    if let Some(ref p) = cfg.clinvar_path {
        let reader = open_maybe_gz(p)?;
        for line_res in reader.lines() {
            let line = line_res?;
            let s = line.trim();
            if s.is_empty() || s.starts_with('#') {
                continue;
            }
            let cols: Vec<&str> = s.split('\t').collect();
            if cols.len() < 8 {
                continue;
            }
            let info = cols[7];
            // Parse exact CLNSIG field (never match CLNSIGCONF conflicting-benign entries!)
            let is_clinvar_path = parse_vcf_info_str(info, "CLNSIG").is_some_and(|sig| {
                sig.split(['|', ',', '/'])
                    .any(|tok| matches!(tok.trim(), "Pathogenic" | "Likely_pathogenic"))
            });
            if !is_clinvar_path {
                continue;
            }
            let pos: u32 = match cols[1].parse() {
                Ok(v) => v,
                Err(_) => continue,
            };
            let cid = chroms.get_or_insert(cols[0], &mut pool);
            let ref_seq = pool.intern(cols[3]);
            let gene_s = parse_vcf_info_str(info, "GENEINFO")
                .and_then(|g| g.split(':').next().map(str::to_owned))
                .unwrap_or_else(|| ".".to_owned());
            let gene_name = pool.intern(&gene_s);
            let label = pool.intern("ClinVar_Pathogenic");
            for alt_s in cols[4].split(',') {
                if alt_s.is_empty() || alt_s == "." || alt_s == "*" {
                    continue;
                }
                let alt_seq = pool.intern(alt_s);
                let mut flags = HOTSPOT_FLAG_CLINVAR_PATH;
                if cols[3].len() != alt_s.len() {
                    flags |= HOTSPOT_FLAG_INDEL;
                }
                hotspots.push(HotspotRecord {
                    chrom_id: cid,
                    pos,
                    ref_seq,
                    alt_seq,
                    gene_name,
                    label,
                    flags,
                    _pad: 0,
                });
            }
        }
    }
    if let Some(ref p) = cfg.hotspots_path {
        let reader = open_maybe_gz(p)?;
        for line_res in reader.lines() {
            let line = line_res?;
            let s = line.trim();
            if s.is_empty() || s.starts_with('#') || s.starts_with("chrom\t") {
                continue;
            }
            let cols: Vec<&str> = s.split('\t').collect();
            if cols.len() < 4 {
                continue;
            }
            let pos: u32 = match cols[1].parse() {
                Ok(v) => v,
                Err(_) => continue,
            };
            let cid = chroms.get_or_insert(cols[0], &mut pool);
            let ref_seq = pool.intern(cols[2]);
            let alt_seq = pool.intern(cols[3]);
            let gene_name = pool.intern(cols.get(4).copied().unwrap_or("."));
            let label = pool.intern(cols.get(5).copied().unwrap_or("CancerHotspot"));
            let mut flags = HOTSPOT_FLAG_CANCER_HOTSPOT;
            if cols[2].len() != cols[3].len() {
                flags |= HOTSPOT_FLAG_INDEL;
            }
            if cols.get(6).is_some_and(|v| v.contains("TSG") || v.contains("NMD")) {
                flags |= HOTSPOT_FLAG_TSG_NMD_RESCUE;
            }
            hotspots.push(HotspotRecord {
                chrom_id: cid,
                pos,
                ref_seq,
                alt_seq,
                gene_name,
                label,
                flags,
                _pad: 0,
            });
        }
    }
    hotspots.sort_unstable_by_key(|h| (h.chrom_id, h.pos));

    // 3. Panel of Normals (PoN) sites (VCF or TSV: chrom pos ref alt [count])
    let mut pon_sites: Vec<PonSiteRecord> = Vec::new();
    if let Some(ref p) = cfg.pon_path {
        let reader = open_maybe_gz(p)?;
        for line_res in reader.lines() {
            let line = line_res?;
            let s = line.trim();
            if s.is_empty() || s.starts_with('#') || s.starts_with("chrom\t") {
                continue;
            }
            let cols: Vec<&str> = s.split('\t').collect();
            if cols.len() < 4 {
                continue;
            }
            let (chrom, pos_s, ref_s, alts_raw, cnt) = if cols.len() >= 8 {
                (cols[0], cols[1], cols[3], cols[4], 2u32)
            } else {
                let c = cols.get(4).and_then(|v| v.parse().ok()).unwrap_or(2u32);
                (cols[0], cols[1], cols[2], cols[3], c)
            };
            let pos: u32 = match pos_s.parse() {
                Ok(v) => v,
                Err(_) => continue,
            };
            let cid = chroms.get_or_insert(chrom, &mut pool);
            let ref_id = pool.intern(ref_s);
            for alt_s in alts_raw.split(',') {
                if alt_s.is_empty() || alt_s == "." || alt_s == "*" {
                    continue;
                }
                pon_sites.push(PonSiteRecord {
                    chrom_id: cid,
                    pos,
                    ref_seq: ref_id,
                    alt_seq: pool.intern(alt_s),
                    pon_count: cnt,
                    _pad: 0,
                });
            }
        }
    }
    pon_sites.sort_unstable_by_key(|p| (p.chrom_id, p.pos));

    // 4. Fingerprint SNPs & Cell-Line Genotype Matrix
    let mut fp_snps: Vec<FpSnpRecord> = Vec::new();
    let mut fp_key_to_idx: FxHashMap<(u32, u32), usize> = FxHashMap::default();
    if let Some(ref p) = cfg.fp_snps_path {
        let reader = open_maybe_gz(p)?;
        for line_res in reader.lines() {
            let line = line_res?;
            let s = line.trim();
            if s.is_empty() || s.starts_with('#') || s.starts_with("chrom\t") {
                continue;
            }
            let cols: Vec<&str> = s.split('\t').collect();
            if cols.len() < 4 {
                continue;
            }
            let pos: u32 = match cols[1].parse() {
                Ok(v) => v,
                Err(_) => continue,
            };
            if cols[2].len() != 1 || cols[3].len() != 1 {
                continue;
            }
            let rb = base_to_2bit(cols[2].as_bytes()[0]);
            let ab = base_to_2bit(cols[3].as_bytes()[0]);
            if rb > 3 || ab > 3 || rb == ab {
                continue;
            }
            let maf = cols.get(4).and_then(|v| v.parse().ok()).unwrap_or(0.35f32);
            let canon = canonical_chrom(cols[0]);
            let cid = chroms.get_or_insert(&canon, &mut pool);
            let flags = if canon == "chrX" { FP_FLAG_CHRX } else { 0 };
            if fp_key_to_idx.insert((cid, pos), fp_snps.len()).is_none() {
                fp_snps.push(FpSnpRecord::new(cid, pos, maf, rb, ab, flags));
            }
        }
    }

    let mut cell_lines: Vec<CellLineRecord> = Vec::new();
    let mut cell_line_genotypes: Vec<u8> = Vec::new();
    if let Some(ref gt_path) = cfg.cell_lines_gt_path {
        let mut meta_map: FxHashMap<String, (String, String, String)> = FxHashMap::default();
        if let Some(ref mp) = cfg.cell_lines_meta_path {
            let r = open_maybe_gz(mp)?;
            for (li, line_res) in r.lines().enumerate() {
                let line = line_res?;
                if li == 0 || line.trim().is_empty() {
                    continue;
                }
                let cols: Vec<String> = if line.contains('\t') {
                    line.split('\t').map(|v| v.trim().trim_matches('"').to_owned()).collect()
                } else {
                    split_csv_fields(&line)
                };
                if cols.len() >= 3 {
                    let id = cols[0].clone();
                    let name = cols[1].clone();
                    let pid = cols.get(2).cloned().unwrap_or_default();
                    let lin = cols.get(3).cloned().unwrap_or_default();
                    meta_map.insert(id, (name, pid, lin));
                }
            }
        }

        // Wide TSV: chrom pos ref alt sample1 sample2 ...
        let reader = open_maybe_gz(gt_path)?;
        let mut lines_iter = reader.lines();
        if let Some(Ok(hdr_line)) = lines_iter.next() {
            let hdr_cols: Vec<&str> = hdr_line.trim().split('\t').collect();
            if hdr_cols.len() >= 5 {
                let sample_ids = &hdr_cols[4..];
                for &sid in sample_ids {
                    let (name, pid, lin) = meta_map
                        .get(sid)
                        .cloned()
                        .unwrap_or_else(|| (sid.to_owned(), sid.to_owned(), "Unknown".to_owned()));
                    cell_lines.push(CellLineRecord {
                        model_id: pool.intern(sid),
                        name: pool.intern(&name),
                        patient_id: pool.intern(&pid),
                        lineage: pool.intern(&lin),
                        synonyms: pool.intern("."),
                        flags: 0,
                        _pad: 0,
                    });
                }

                // Collect rows first so fp_snps can be auto-populated if fp_snps_path was omitted
                let mut gt_rows: Vec<(usize, Vec<CellLineGenotype>)> = Vec::new();
                for line_res in lines_iter {
                    let line = line_res?;
                    let s = line.trim();
                    if s.is_empty() || s.starts_with('#') {
                        continue;
                    }
                    let cols: Vec<&str> = s.split('\t').collect();
                    if cols.len() < 4 + sample_ids.len() {
                        continue;
                    }
                    let pos: u32 = match cols[1].parse() {
                        Ok(v) => v,
                        Err(_) => continue,
                    };
                    let canon = canonical_chrom(cols[0]);
                    let cid = chroms.get_or_insert(&canon, &mut pool);
                    let snp_idx = match fp_key_to_idx.get(&(cid, pos)) {
                        Some(&idx) => idx,
                        None => {
                            if cols[2].len() != 1 || cols[3].len() != 1 {
                                continue;
                            }
                            let rb = base_to_2bit(cols[2].as_bytes()[0]);
                            let ab = base_to_2bit(cols[3].as_bytes()[0]);
                            if rb > 3 || ab > 3 || rb == ab {
                                continue;
                            }
                            let idx = fp_snps.len();
                            let flags = if canon == "chrX" { FP_FLAG_CHRX } else { 0 };
                            fp_snps.push(FpSnpRecord::new(cid, pos, 0.35, rb, ab, flags));
                            fp_key_to_idx.insert((cid, pos), idx);
                            idx
                        }
                    };
                    let mut gts = Vec::with_capacity(sample_ids.len());
                    for &cell in &cols[4..4 + sample_ids.len()] {
                        let gt = match cell.trim() {
                            "0" | "0/0" | "0|0" => CellLineGenotype::HomRef,
                            "1" | "0/1" | "1/0" | "0|1" | "1|0" => CellLineGenotype::Het,
                            "2" | "1/1" | "1|1" => CellLineGenotype::HomAlt,
                            _ => CellLineGenotype::Missing,
                        };
                        gts.push(gt);
                    }
                    gt_rows.push((snp_idx, gts));
                }

                let bytes_per_line = fp_snps.len().div_ceil(4);
                cell_line_genotypes = vec![0xFFu8; cell_lines.len() * bytes_per_line];
                for (snp_idx, gts) in gt_rows {
                    let byte_i = snp_idx >> 2;
                    let shift = (snp_idx & 3) * 2;
                    for (cl_i, gt) in gts.into_iter().enumerate() {
                        let slot = cl_i * bytes_per_line + byte_i;
                        cell_line_genotypes[slot] &= !(0x03u8 << shift);
                        cell_line_genotypes[slot] |= (gt as u8) << shift;
                    }
                }
            }
        }
    }

    // 5. Masked regions
    let mut masked_regions: Vec<MaskedRegionRecord> = Vec::new();
    if cfg.include_builtin_masks {
        for &(ch, s, e, kind, label) in builtin_grch38_masks() {
            let cid = chroms.get_or_insert(ch, &mut pool);
            masked_regions.push(MaskedRegionRecord {
                chrom_id: cid,
                start: s,
                end: e,
                kind: kind as u32,
                label: pool.intern(label),
            });
        }
    }
    if let Some(ref p) = cfg.masked_regions_path {
        let reader = open_maybe_gz(p)?;
        for line_res in reader.lines() {
            let line = line_res?;
            let s = line.trim();
            if s.is_empty() || s.starts_with('#') {
                continue;
            }
            let cols: Vec<&str> = s.split('\t').collect();
            if cols.len() < 3 {
                continue;
            }
            let start: u32 = match cols[1].parse() {
                Ok(v) => v,
                Err(_) => continue,
            };
            let end: u32 = match cols[2].parse() {
                Ok(v) if v > start => v,
                _ => continue,
            };
            let cid = chroms.get_or_insert(cols[0], &mut pool);
            let label = pool.intern(cols.get(3).copied().unwrap_or("Custom_Mask"));
            masked_regions.push(MaskedRegionRecord {
                chrom_id: cid,
                start: start.saturating_add(1),
                end,
                kind: MaskedRegionKind::Custom as u32,
                label,
            });
        }
    }
    // Sort and coalesce overlapping masked regions per chromosome (preserving highest-priority kind)
    // so `MmapAnn::is_masked` runs in strict O(log M) binary search!
    masked_regions.sort_unstable_by_key(|r| (r.chrom_id, r.start, r.end, r.kind));
    let mut merged_masks: Vec<MaskedRegionRecord> = Vec::with_capacity(masked_regions.len());
    for r in masked_regions {
        if let Some(last) = merged_masks.last_mut() {
            if last.chrom_id == r.chrom_id && r.start <= last.end.saturating_add(1) {
                last.end = last.end.max(r.end);
                if r.kind < last.kind {
                    last.kind = r.kind;
                    last.label = r.label;
                }
                continue;
            }
        }
        merged_masks.push(r);
    }
    let masked_regions = merged_masks;

    // 6. Human-subtracted Microbial / Viral / Mouse-PDX k-mer panel
    let mut microbial_taxa: Vec<MicrobialTaxonRecord> = Vec::new();
    let mut microbial_kmers: Vec<u64> = Vec::new();
    let k = DEFAULT_MICROBIAL_K as usize;
    let stride_shift = cfg.microbial_stride_shift.min(12);
    let stride_mask = (1u64 << stride_shift) - 1;

    if let Some(ref manifest_path) = cfg.microbial_manifest_path {
        if cfg.fasta_path.is_none() {
            return Err(SpurfowlError::Config(
                "--fasta is required with --microbial-manifest so human-colliding k-mers are subtracted".into(),
            ));
        }
        let manifest_dir = manifest_path.parent().unwrap_or_else(|| Path::new("."));
        let reader = open_maybe_gz(manifest_path)?;
        let mut kmer_owner: FxHashMap<u64, u16> = FxHashMap::default();
        let mut taxon_cats: Vec<MicrobialCategory> = Vec::new();

        // Load compact microbial panel k-mers FIRST (~50-200 MB), then stream human FASTA to subtract!
        for line_res in reader.lines() {
            let line = line_res?;
            let s = line.trim();
            if s.is_empty() || s.starts_with('#') || s.starts_with("Name\t") {
                continue;
            }
            let cols: Vec<&str> = s.split('\t').collect();
            if cols.len() < 4 {
                continue;
            }
            let name = cols[0].trim();
            let cat = MicrobialCategory::parse_label(cols[1]).ok_or_else(|| {
                SpurfowlError::Parse(format!("unknown microbial category: {}", cols[1]))
            })?;
            let acc = cols[2].trim();
            let raw_fp = Path::new(cols[3].trim());
            let fp = if raw_fp.is_absolute() {
                raw_fp.to_path_buf()
            } else {
                manifest_dir.join(raw_fp)
            };
            if microbial_taxa.len() >= crate::sann::format::TAXON_SHARED_MYCOPLASMA as usize {
                return Err(SpurfowlError::Config(
                    "microbial manifest exceeds maximum supported taxa (16368)".into(),
                ));
            }
            let taxon_id = microbial_taxa.len() as u16;
            microbial_taxa.push(MicrobialTaxonRecord {
                name: pool.intern(name),
                accession: pool.intern(acc),
                category: cat as u32,
                unique_kmer_count: 0,
            });
            taxon_cats.push(cat);

            for_each_fasta_chrom(&fp, |_, seq| {
                for_each_sampled_canonical_kmer(&seq, k, stride_mask, |km| {
                    if !is_informative_kmer(km, k) {
                        return;
                    }
                    match kmer_owner.get_mut(&km) {
                        None => {
                            kmer_owner.insert(km, taxon_id);
                        }
                        Some(existing) => {
                            if *existing != taxon_id {
                                let same_cat = (*existing < taxon_cats.len() as u16
                                    && taxon_cats[*existing as usize] == cat)
                                    || *existing == cat.shared_taxon_code();
                                *existing = if same_cat {
                                    cat.shared_taxon_code()
                                } else {
                                    u16::MAX
                                };
                            }
                        }
                    }
                });
                Ok(())
            })?;
        }

        // Stream human reference FASTA chrom-by-chrom to subtract colliding k-mers in O(1) RAM!
        if let Some(ref fa) = cfg.fasta_path {
            if !kmer_owner.is_empty() {
                for_each_fasta_chrom(fa, |cname, seq| {
                    if cname.eq_ignore_ascii_case("chrEBV")
                        || cname.eq_ignore_ascii_case("EBV")
                        || cname.starts_with("NC_007605")
                    {
                        return Ok(());
                    }
                    for_each_sampled_canonical_kmer(&seq, k, stride_mask, |km| {
                        kmer_owner.remove(&km);
                    });
                    Ok(())
                })?;
            }
        }

        microbial_kmers.reserve(kmer_owner.len());
        for (km, owner) in kmer_owner {
            if owner == u16::MAX {
                continue;
            }
            if (owner as usize) < microbial_taxa.len() {
                microbial_taxa[owner as usize].unique_kmer_count += 1;
            }
            microbial_kmers.push(pack_microbial_entry(km, owner));
        }
        microbial_kmers.sort_unstable();
    }

    let mut header = AnnHeader::zeroed();
    header.num_chroms = chroms.records.len() as u32;
    header.num_gnomad_snps = gnomad_snps.len() as u32;
    header.num_hotspots = hotspots.len() as u32;
    header.num_pon_sites = pon_sites.len() as u32;
    header.num_fp_snps = fp_snps.len() as u32;
    header.num_cell_lines = cell_lines.len() as u32;
    header.num_masked_regions = masked_regions.len() as u32;
    header.num_microbial_taxa = microbial_taxa.len() as u32;
    header.microbial_k = DEFAULT_MICROBIAL_K;
    header.microbial_stride_shift = stride_shift;
    header.num_microbial_kmers = microbial_kmers.len() as u64;

    let stats = BuildDbStats {
        num_chroms: chroms.records.len(),
        num_gnomad_snps: gnomad_snps.len(),
        num_hotspots: hotspots.len(),
        num_pon_sites: pon_sites.len(),
        num_fp_snps: fp_snps.len(),
        num_cell_lines: cell_lines.len(),
        num_masked_regions: masked_regions.len(),
        num_microbial_taxa: microbial_taxa.len(),
        num_microbial_kmers: microbial_kmers.len(),
    };

    let mut buffers = SannBuffers {
        header,
        string_pool: pool.buf,
        chroms: chroms.records,
        gnomad_snps,
        hotspots,
        pon_sites,
        fp_snps,
        cell_lines,
        cell_line_genotypes,
        masked_regions,
        microbial_taxa,
        microbial_kmers,
    };

    write_sann(out_path, &mut buffers)?;
    Ok(stats)
}

fn parse_vcf_info_str<'a>(info: &'a str, key: &str) -> Option<&'a str> {
    let pat = format!("{key}=");
    for tok in info.split(';') {
        if let Some(rest) = tok.strip_prefix(&pat) {
            return Some(rest);
        }
    }
    None
}

/// RFC-4180 CSV row splitter supporting quoted fields containing commas and escaped `""`.
fn split_csv_fields(line: &str) -> Vec<String> {
    let mut out = Vec::new();
    let mut cur = String::new();
    let mut chars = line.chars().peekable();
    let mut in_quotes = false;
    while let Some(c) = chars.next() {
        if in_quotes {
            if c == '"' {
                if chars.peek() == Some(&'"') {
                    chars.next();
                    cur.push('"');
                } else {
                    in_quotes = false;
                }
            } else {
                cur.push(c);
            }
        } else {
            match c {
                '"' => in_quotes = true,
                ',' => {
                    out.push(cur.trim().to_owned());
                    cur.clear();
                }
                _ => cur.push(c),
            }
        }
    }
    out.push(cur.trim().to_owned());
    out
}
