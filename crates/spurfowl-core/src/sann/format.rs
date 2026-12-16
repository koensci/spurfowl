//! Binary `.sann` v1 container format: 64-byte-aligned sections, `bytemuck::Pod`
//! zero-copy structs, header + per-section CRC32 verification, `memmap2` reader, and
//! startup `.sann` <-> `.sidx` coordinate binding.

use crate::error::{Result, SpurfowlError};
use crate::index::MmapIndex;
use crate::seq::{canonical_chrom, decode_base_2bit};
use bytemuck::{Pod, Zeroable};
use memmap2::Mmap;
use rustc_hash::FxHashMap;
use std::fs::File;
use std::io::{BufWriter, Seek, Write};
use std::path::Path;

pub const SANN_MAGIC: [u8; 8] = *b"SPURAN01";
pub const SANN_VERSION: u32 = 1;
pub const SECTION_ALIGN: u64 = 64;

pub const FLAG_HAS_SECTION_CRC32: u32 = 1 << 0;
pub const FLAG_HAS_CELL_LINES: u32 = 1 << 1;
pub const FLAG_HAS_MICROBIAL: u32 = 1 << 2;
pub const FLAG_HAS_PON: u32 = 1 << 3;

pub const TAXON_SHARED_MYCOPLASMA: u16 = 0x3FF0;
pub const TAXON_SHARED_VIRUS: u16 = 0x3FF1;
pub const TAXON_SHARED_CROSS_SPECIES: u16 = 0x3FF2;
pub const TAXON_SHARED_BACTERIA: u16 = 0x3FF3;
pub const MICROBIAL_TAXON_MASK: u64 = 0x3FFF;
pub const MICROBIAL_TAXON_BITS: u32 = 14;

pub const GNOMAD_FLAG_COMMON_BAF: u32 = 1 << 4;
pub const GNOMAD_FLAG_POP_BALANCED: u32 = 1 << 5;

pub const FP_FLAG_CHRX: u32 = 1 << 4;

pub const HOTSPOT_FLAG_CLINVAR_PATH: u32 = 1 << 0;
pub const HOTSPOT_FLAG_CANCER_HOTSPOT: u32 = 1 << 1;
pub const HOTSPOT_FLAG_CIVIC: u32 = 1 << 2;
pub const HOTSPOT_FLAG_TSG_NMD_RESCUE: u32 = 1 << 3;
pub const HOTSPOT_FLAG_INDEL: u32 = 1 << 4;

#[repr(u32)]
#[derive(Copy, Clone, Debug, Eq, PartialEq, Hash)]
pub enum MicrobialCategory {
    Mycoplasma = 0,
    Virus = 1,
    CrossSpecies = 2,
    BacteriaOther = 3,
}

impl MicrobialCategory {
    #[inline]
    pub const fn from_u32(v: u32) -> Self {
        match v {
            0 => Self::Mycoplasma,
            1 => Self::Virus,
            2 => Self::CrossSpecies,
            _ => Self::BacteriaOther,
        }
    }

    #[inline]
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Mycoplasma => "Mycoplasma",
            Self::Virus => "Virus",
            Self::CrossSpecies => "Cross_Species",
            Self::BacteriaOther => "Bacteria_Other",
        }
    }

    #[inline]
    pub const fn shared_taxon_code(self) -> u16 {
        match self {
            Self::Mycoplasma => TAXON_SHARED_MYCOPLASMA,
            Self::Virus => TAXON_SHARED_VIRUS,
            Self::CrossSpecies => TAXON_SHARED_CROSS_SPECIES,
            Self::BacteriaOther => TAXON_SHARED_BACTERIA,
        }
    }

    pub fn parse_label(s: &str) -> Option<Self> {
        let lower = s.trim().to_ascii_lowercase();
        if lower.starts_with("myco") || lower.contains("mollicut") || lower.contains("acholeplasma") {
            Some(Self::Mycoplasma)
        } else if lower.starts_with("vir") {
            Some(Self::Virus)
        } else if lower.starts_with("cross")
            || lower.contains("mouse")
            || lower.contains("mus")
            || lower.contains("dros")
            || lower.contains("pdx")
        {
            Some(Self::CrossSpecies)
        } else if lower.starts_with("bact") || lower.starts_with("other") {
            Some(Self::BacteriaOther)
        } else {
            None
        }
    }
}

#[inline]
pub const fn pack_microbial_entry(canon_kmer: u64, taxon_code: u16) -> u64 {
    (canon_kmer << MICROBIAL_TAXON_BITS) | ((taxon_code as u64) & MICROBIAL_TAXON_MASK)
}

#[inline]
pub const fn unpack_microbial_kmer(entry: u64) -> u64 {
    entry >> MICROBIAL_TAXON_BITS
}

#[inline]
pub const fn unpack_microbial_taxon(entry: u64) -> u16 {
    (entry & MICROBIAL_TAXON_MASK) as u16
}

#[repr(u32)]
#[derive(Copy, Clone, Debug, Eq, PartialEq, Hash)]
pub enum AnnSectionTag {
    StringPool = 1,
    Chroms = 2,
    GnomadSnps = 3,
    Hotspots = 4,
    PonSites = 5,
    FpSnps = 6,
    CellLines = 7,
    CellLineGenotypes = 8,
    MaskedRegions = 9,
    MicrobialTaxa = 10,
    MicrobialKmers = 11,
}

impl AnnSectionTag {
    pub const COUNT: usize = 11;

    pub fn from_u32(v: u32) -> Option<Self> {
        match v {
            1 => Some(Self::StringPool),
            2 => Some(Self::Chroms),
            3 => Some(Self::GnomadSnps),
            4 => Some(Self::Hotspots),
            5 => Some(Self::PonSites),
            6 => Some(Self::FpSnps),
            7 => Some(Self::CellLines),
            8 => Some(Self::CellLineGenotypes),
            9 => Some(Self::MaskedRegions),
            10 => Some(Self::MicrobialTaxa),
            11 => Some(Self::MicrobialKmers),
            _ => None,
        }
    }
}

#[repr(C)]
#[derive(Copy, Clone, Debug, Pod, Zeroable)]
pub struct StrRef {
    pub offset: u32,
    pub len: u32,
}

#[repr(C)]
#[derive(Copy, Clone, Debug, Pod, Zeroable)]
pub struct AnnHeader {
    pub magic: [u8; 8],
    pub format_version: u32,
    pub flags: u32,
    pub section_count: u32,
    pub num_chroms: u32,
    pub num_gnomad_snps: u32,
    pub num_hotspots: u32,
    pub num_pon_sites: u32,
    pub num_fp_snps: u32,
    pub num_cell_lines: u32,
    pub num_masked_regions: u32,
    pub num_microbial_taxa: u32,
    pub microbial_k: u8,
    pub microbial_stride_shift: u8,
    pub _pad0: u16,
    pub num_microbial_kmers: u64,
    pub header_crc32: u32,
    pub _reserved: [u32; 5],
}

#[repr(C)]
#[derive(Copy, Clone, Debug, Pod, Zeroable)]
pub struct AnnSectionEntry {
    pub tag: u32,
    pub crc32: u32,
    pub byte_offset: u64,
    pub byte_len: u64,
    pub elem_count: u64,
}

#[repr(C)]
#[derive(Copy, Clone, Debug, Pod, Zeroable)]
pub struct AnnChromRecord {
    pub name: StrRef,
}

/// gnomAD population SNP record (used for germline AF priors, somatic germline filtering,
/// VerifyBamID/ContEst cross-sample contamination, and CNV het-BAF).
#[repr(C)]
#[derive(Copy, Clone, Debug, Pod, Zeroable)]
pub struct GnomadSnpRecord {
    pub chrom_id: u32,
    pub pos: u32,
    pub af_popmax: f32,
    /// Bits `[0..2]` = ref 2-bit, `[2..4]` = alt 2-bit, `[4..]` = `GNOMAD_FLAG_*`.
    pub alleles_flags: u32,
}

impl GnomadSnpRecord {
    #[inline]
    pub const fn new(chrom_id: u32, pos: u32, af_popmax: f32, ref_2b: u8, alt_2b: u8, flags: u32) -> Self {
        Self {
            chrom_id,
            pos,
            af_popmax,
            alleles_flags: ((ref_2b as u32) & 0x03) | (((alt_2b as u32) & 0x03) << 2) | (flags & !0x0F),
        }
    }

    #[inline]
    pub const fn ref_base(&self) -> u8 {
        decode_base_2bit((self.alleles_flags & 0x03) as u8)
    }

    #[inline]
    pub const fn alt_base(&self) -> u8 {
        decode_base_2bit(((self.alleles_flags >> 2) & 0x03) as u8)
    }

    #[inline]
    pub const fn is_common_baf(&self) -> bool {
        (self.alleles_flags & GNOMAD_FLAG_COMMON_BAF) != 0
    }
}

/// Curated hotspot / pathogenic variant record (ClinVar, CancerHotspots, COSMIC, CIViC).
#[repr(C)]
#[derive(Copy, Clone, Debug, Pod, Zeroable)]
pub struct HotspotRecord {
    pub chrom_id: u32,
    pub pos: u32,
    pub ref_seq: StrRef,
    pub alt_seq: StrRef,
    pub gene_name: StrRef,
    pub label: StrRef,
    pub flags: u32,
    pub _pad: u32,
}

/// Panel-of-Normals (PoN) recurrent artifact record.
#[repr(C)]
#[derive(Copy, Clone, Debug, Pod, Zeroable)]
pub struct PonSiteRecord {
    pub chrom_id: u32,
    pub pos: u32,
    pub ref_seq: StrRef,
    pub alt_seq: StrRef,
    pub pon_count: u32,
    pub _pad: u32,
}

/// Cell-line / cohort fingerprinting SNP record.
#[repr(C)]
#[derive(Copy, Clone, Debug, Pod, Zeroable)]
pub struct FpSnpRecord {
    pub chrom_id: u32,
    pub pos: u32,
    pub maf: f32,
    pub alleles_flags: u32,
}

impl FpSnpRecord {
    #[inline]
    pub const fn new(chrom_id: u32, pos: u32, maf: f32, ref_2b: u8, alt_2b: u8, flags: u32) -> Self {
        Self {
            chrom_id,
            pos,
            maf,
            alleles_flags: ((ref_2b as u32) & 0x03) | (((alt_2b as u32) & 0x03) << 2) | (flags & !0x0F),
        }
    }

    #[inline]
    pub const fn ref_base(&self) -> u8 {
        decode_base_2bit((self.alleles_flags & 0x03) as u8)
    }

    #[inline]
    pub const fn alt_base(&self) -> u8 {
        decode_base_2bit(((self.alleles_flags >> 2) & 0x03) as u8)
    }

    #[inline]
    pub const fn is_chrx(&self) -> bool {
        (self.alleles_flags & FP_FLAG_CHRX) != 0
    }
}

#[repr(u8)]
#[derive(Copy, Clone, Debug, Eq, PartialEq)]
pub enum CellLineGenotype {
    HomRef = 0,
    Het = 1,
    HomAlt = 2,
    Missing = 3,
}

impl CellLineGenotype {
    #[inline]
    pub const fn from_2bit(v: u8) -> Self {
        match v & 0x03 {
            0 => Self::HomRef,
            1 => Self::Het,
            2 => Self::HomAlt,
            _ => Self::Missing,
        }
    }
}

#[repr(C)]
#[derive(Copy, Clone, Debug, Pod, Zeroable)]
pub struct CellLineRecord {
    pub model_id: StrRef,
    pub name: StrRef,
    pub patient_id: StrRef,
    pub lineage: StrRef,
    pub synonyms: StrRef,
    pub flags: u32,
    pub _pad: u32,
}

#[repr(u32)]
#[derive(Copy, Clone, Debug, Eq, PartialEq)]
pub enum MaskedRegionKind {
    HlaMhc = 0,
    SegDupParalog = 1,
    LowComplexity = 2,
    Imprinted = 3,
    Custom = 4,
}

#[repr(C)]
#[derive(Copy, Clone, Debug, Pod, Zeroable)]
pub struct MaskedRegionRecord {
    pub chrom_id: u32,
    pub start: u32,
    pub end: u32,
    pub kind: u32,
    pub label: StrRef,
}

#[repr(C)]
#[derive(Copy, Clone, Debug, Pod, Zeroable)]
pub struct MicrobialTaxonRecord {
    pub name: StrRef,
    pub accession: StrRef,
    pub category: u32,
    pub unique_kmer_count: u32,
}

pub struct SannBuffers {
    pub header: AnnHeader,
    pub string_pool: Vec<u8>,
    pub chroms: Vec<AnnChromRecord>,
    pub gnomad_snps: Vec<GnomadSnpRecord>,
    pub hotspots: Vec<HotspotRecord>,
    pub pon_sites: Vec<PonSiteRecord>,
    pub fp_snps: Vec<FpSnpRecord>,
    pub cell_lines: Vec<CellLineRecord>,
    pub cell_line_genotypes: Vec<u8>,
    pub masked_regions: Vec<MaskedRegionRecord>,
    pub microbial_taxa: Vec<MicrobialTaxonRecord>,
    pub microbial_kmers: Vec<u64>,
}

pub fn compute_ann_header_crc32(hdr: &AnnHeader) -> u32 {
    let mut copy = *hdr;
    copy.header_crc32 = 0;
    crc32fast::hash(bytemuck::bytes_of(&copy))
}

fn align_up(v: u64, align: u64) -> u64 {
    (v + (align - 1)) & !(align - 1)
}

pub fn write_sann(path: &Path, buffers: &mut SannBuffers) -> Result<()> {
    let file = File::create(path)?;
    let mut w = BufWriter::with_capacity(256 * 1024, file);

    let sections: [(AnnSectionTag, &[u8], u64); AnnSectionTag::COUNT] = [
        (AnnSectionTag::StringPool, &buffers.string_pool, buffers.string_pool.len() as u64),
        (AnnSectionTag::Chroms, bytemuck::cast_slice(&buffers.chroms), buffers.chroms.len() as u64),
        (AnnSectionTag::GnomadSnps, bytemuck::cast_slice(&buffers.gnomad_snps), buffers.gnomad_snps.len() as u64),
        (AnnSectionTag::Hotspots, bytemuck::cast_slice(&buffers.hotspots), buffers.hotspots.len() as u64),
        (AnnSectionTag::PonSites, bytemuck::cast_slice(&buffers.pon_sites), buffers.pon_sites.len() as u64),
        (AnnSectionTag::FpSnps, bytemuck::cast_slice(&buffers.fp_snps), buffers.fp_snps.len() as u64),
        (AnnSectionTag::CellLines, bytemuck::cast_slice(&buffers.cell_lines), buffers.cell_lines.len() as u64),
        (AnnSectionTag::CellLineGenotypes, &buffers.cell_line_genotypes, buffers.cell_line_genotypes.len() as u64),
        (AnnSectionTag::MaskedRegions, bytemuck::cast_slice(&buffers.masked_regions), buffers.masked_regions.len() as u64),
        (AnnSectionTag::MicrobialTaxa, bytemuck::cast_slice(&buffers.microbial_taxa), buffers.microbial_taxa.len() as u64),
        (AnnSectionTag::MicrobialKmers, bytemuck::cast_slice(&buffers.microbial_kmers), buffers.microbial_kmers.len() as u64),
    ];

    buffers.header.magic = SANN_MAGIC;
    buffers.header.format_version = SANN_VERSION;
    buffers.header.section_count = AnnSectionTag::COUNT as u32;
    buffers.header.flags |= FLAG_HAS_SECTION_CRC32;
    if !buffers.cell_lines.is_empty() {
        buffers.header.flags |= FLAG_HAS_CELL_LINES;
    }
    if !buffers.microbial_kmers.is_empty() {
        buffers.header.flags |= FLAG_HAS_MICROBIAL;
    }
    if !buffers.pon_sites.is_empty() {
        buffers.header.flags |= FLAG_HAS_PON;
    }
    buffers.header.header_crc32 = compute_ann_header_crc32(&buffers.header);

    let hdr_bytes = bytemuck::bytes_of(&buffers.header);
    let tbl_len = (AnnSectionTag::COUNT * std::mem::size_of::<AnnSectionEntry>()) as u64;
    let mut cur_off = align_up(hdr_bytes.len() as u64 + tbl_len, SECTION_ALIGN);

    let mut entries = Vec::with_capacity(AnnSectionTag::COUNT);
    for &(tag, bytes, count) in &sections {
        entries.push(AnnSectionEntry {
            tag: tag as u32,
            crc32: crc32fast::hash(bytes),
            byte_offset: cur_off,
            byte_len: bytes.len() as u64,
            elem_count: count,
        });
        cur_off = align_up(cur_off + bytes.len() as u64, SECTION_ALIGN);
    }

    w.write_all(hdr_bytes)?;
    w.write_all(bytemuck::cast_slice(&entries))?;

    let zeros = [0u8; 64];
    for (i, &(_, bytes, _)) in sections.iter().enumerate() {
        let pos = w.stream_position()?;
        let target_off = entries[i].byte_offset;
        if target_off > pos {
            w.write_all(&zeros[..(target_off - pos) as usize])?;
        }
        w.write_all(bytes)?;
    }
    w.flush()?;
    Ok(())
}

/// Zero-copy memory-mapped `.sann` v1 database.
pub struct MmapAnn {
    mmap: Mmap,
    header: AnnHeader,
    sections: [AnnSectionEntry; AnnSectionTag::COUNT],
}

impl MmapAnn {
    pub fn open(path: &Path) -> Result<Self> {
        let file = File::open(path).map_err(|e| SpurfowlError::io_path(path, e))?;
        // SAFETY: `.sann` files are immutable read-only artifacts once written; header magic,
        // version, section alignment/bounds, sort order, and CRC32 checksums are verified below.
        #[allow(unsafe_code)]
        let mmap = unsafe { Mmap::map(&file).map_err(|e| SpurfowlError::io_path(path, e))? };
        Self::from_mmap(mmap)
    }

    fn from_mmap(mmap: Mmap) -> Result<Self> {
        let raw: &[u8] = &mmap;
        let hdr_len = std::mem::size_of::<AnnHeader>();
        if raw.len() < hdr_len {
            return Err(SpurfowlError::InvalidDb("file smaller than AnnHeader".into()));
        }
        let header: AnnHeader = *bytemuck::try_from_bytes(&raw[..hdr_len])
            .map_err(|e| SpurfowlError::InvalidDb(format!("header cast error: {e}")))?;
        if header.magic != SANN_MAGIC {
            return Err(SpurfowlError::InvalidDb("bad magic (expected SPURAN01)".into()));
        }
        if header.format_version != SANN_VERSION {
            return Err(SpurfowlError::InvalidDb(format!(
                "unsupported .sann version {}",
                header.format_version
            )));
        }
        if header.header_crc32 != compute_ann_header_crc32(&header) {
            return Err(SpurfowlError::InvalidDb("header CRC32 mismatch".into()));
        }
        let n_sec = header.section_count as usize;
        if n_sec != AnnSectionTag::COUNT {
            return Err(SpurfowlError::InvalidDb(format!("unexpected section count {n_sec}")));
        }
        let tbl_end = hdr_len + n_sec * std::mem::size_of::<AnnSectionEntry>();
        if raw.len() < tbl_end {
            return Err(SpurfowlError::InvalidDb("truncated section table".into()));
        }
        let table: &[AnnSectionEntry] = bytemuck::try_cast_slice(&raw[hdr_len..tbl_end])
            .map_err(|e| SpurfowlError::InvalidDb(format!("section table cast error: {e}")))?;
        let mut sections = [AnnSectionEntry::zeroed(); AnnSectionTag::COUNT];
        let mut seen = [false; AnnSectionTag::COUNT];
        for e in table {
            let tag = AnnSectionTag::from_u32(e.tag)
                .ok_or_else(|| SpurfowlError::InvalidDb(format!("unknown section tag {}", e.tag)))?;
            let slot = (tag as usize) - 1;
            if seen[slot] {
                return Err(SpurfowlError::InvalidDb(format!("duplicate section {:?}", tag)));
            }
            seen[slot] = true;
            let end = e
                .byte_offset
                .checked_add(e.byte_len)
                .ok_or_else(|| SpurfowlError::InvalidDb("section offset overflow".into()))?;
            if (end as usize) > raw.len() {
                return Err(SpurfowlError::InvalidDb(format!("section {:?} past EOF", tag)));
            }
            if (header.flags & FLAG_HAS_SECTION_CRC32) != 0 {
                let got = crc32fast::hash(&raw[e.byte_offset as usize..end as usize]);
                if got != e.crc32 {
                    return Err(SpurfowlError::InvalidDb(format!("section {:?} CRC32 mismatch", tag)));
                }
            }
            sections[slot] = *e;
        }
        if !seen.iter().all(|&s| s) {
            return Err(SpurfowlError::InvalidDb("missing required section(s)".into()));
        }

        fn check_sec<T: Pod>(raw: &[u8], e: &AnnSectionEntry, tag: AnnSectionTag) -> Result<()> {
            let align = std::mem::align_of::<T>() as u64;
            let sz = std::mem::size_of::<T>() as u64;
            if !e.byte_offset.is_multiple_of(align) || (sz > 0 && !e.byte_len.is_multiple_of(sz)) {
                return Err(SpurfowlError::InvalidDb(format!("section {:?} alignment/size error", tag)));
            }
            bytemuck::try_cast_slice::<u8, T>(
                &raw[e.byte_offset as usize..(e.byte_offset + e.byte_len) as usize],
            )
            .map_err(|err| SpurfowlError::InvalidDb(format!("section {:?} cast failed: {err}", tag)))?;
            Ok(())
        }
        check_sec::<AnnChromRecord>(raw, &sections[AnnSectionTag::Chroms as usize - 1], AnnSectionTag::Chroms)?;
        check_sec::<GnomadSnpRecord>(raw, &sections[AnnSectionTag::GnomadSnps as usize - 1], AnnSectionTag::GnomadSnps)?;
        check_sec::<HotspotRecord>(raw, &sections[AnnSectionTag::Hotspots as usize - 1], AnnSectionTag::Hotspots)?;
        check_sec::<PonSiteRecord>(raw, &sections[AnnSectionTag::PonSites as usize - 1], AnnSectionTag::PonSites)?;
        check_sec::<FpSnpRecord>(raw, &sections[AnnSectionTag::FpSnps as usize - 1], AnnSectionTag::FpSnps)?;
        check_sec::<CellLineRecord>(raw, &sections[AnnSectionTag::CellLines as usize - 1], AnnSectionTag::CellLines)?;
        check_sec::<MaskedRegionRecord>(raw, &sections[AnnSectionTag::MaskedRegions as usize - 1], AnnSectionTag::MaskedRegions)?;
        check_sec::<MicrobialTaxonRecord>(raw, &sections[AnnSectionTag::MicrobialTaxa as usize - 1], AnnSectionTag::MicrobialTaxa)?;
        check_sec::<u64>(raw, &sections[AnnSectionTag::MicrobialKmers as usize - 1], AnnSectionTag::MicrobialKmers)?;

        let ann = Self {
            mmap,
            header,
            sections,
        };
        let pool_len = ann.section_bytes(AnnSectionTag::StringPool).len();
        let chk_str = |r: StrRef| -> Result<()> {
            let end = (r.offset as usize)
                .checked_add(r.len as usize)
                .ok_or_else(|| SpurfowlError::InvalidDb("StrRef overflow".into()))?;
            if end > pool_len {
                return Err(SpurfowlError::InvalidDb("StrRef out of StringPool bounds".into()));
            }
            Ok(())
        };
        let num_chroms = ann.chroms().len() as u32;
        if header.num_chroms != num_chroms
            || header.num_gnomad_snps as usize != ann.gnomad_snps().len()
            || header.num_hotspots as usize != ann.hotspots().len()
            || header.num_pon_sites as usize != ann.pon_sites().len()
            || header.num_fp_snps as usize != ann.fp_snps().len()
            || header.num_cell_lines as usize != ann.cell_lines().len()
            || header.num_masked_regions as usize != ann.masked_regions().len()
            || header.num_microbial_taxa as usize != ann.microbial_taxa().len()
            || header.num_microbial_kmers as usize != ann.microbial_kmers().len()
        {
            return Err(SpurfowlError::InvalidDb("header element counts do not match section lengths".into()));
        }
        for c in ann.chroms() { chk_str(c.name)?; }
        for g in ann.gnomad_snps() {
            if g.chrom_id >= num_chroms {
                return Err(SpurfowlError::InvalidDb("gnomad chrom_id out of bounds".into()));
            }
        }
        for w in ann.gnomad_snps().windows(2) {
            if (w[0].chrom_id, w[0].pos) > (w[1].chrom_id, w[1].pos) {
                return Err(SpurfowlError::InvalidDb("gnomad_snps not sorted by (chrom_id, pos)".into()));
            }
        }
        for h in ann.hotspots() {
            if h.chrom_id >= num_chroms {
                return Err(SpurfowlError::InvalidDb("hotspot chrom_id out of bounds".into()));
            }
            chk_str(h.ref_seq)?; chk_str(h.alt_seq)?; chk_str(h.gene_name)?; chk_str(h.label)?;
        }
        for w in ann.hotspots().windows(2) {
            if (w[0].chrom_id, w[0].pos) > (w[1].chrom_id, w[1].pos) {
                return Err(SpurfowlError::InvalidDb("hotspots not sorted by (chrom_id, pos)".into()));
            }
        }
        for p in ann.pon_sites() {
            if p.chrom_id >= num_chroms {
                return Err(SpurfowlError::InvalidDb("pon chrom_id out of bounds".into()));
            }
            chk_str(p.ref_seq)?; chk_str(p.alt_seq)?;
        }
        for w in ann.pon_sites().windows(2) {
            if (w[0].chrom_id, w[0].pos) > (w[1].chrom_id, w[1].pos) {
                return Err(SpurfowlError::InvalidDb("pon_sites not sorted by (chrom_id, pos)".into()));
            }
        }
        for fp in ann.fp_snps() {
            if fp.chrom_id >= num_chroms {
                return Err(SpurfowlError::InvalidDb("fp_snp chrom_id out of bounds".into()));
            }
        }
        for cl in ann.cell_lines() { chk_str(cl.model_id)?; chk_str(cl.name)?; chk_str(cl.patient_id)?; chk_str(cl.lineage)?; chk_str(cl.synonyms)?; }
        for m in ann.masked_regions() {
            if m.chrom_id >= num_chroms {
                return Err(SpurfowlError::InvalidDb("masked_region chrom_id out of bounds".into()));
            }
            chk_str(m.label)?;
        }
        for w in ann.masked_regions().windows(2) {
            if (w[0].chrom_id, w[0].start) > (w[1].chrom_id, w[1].start) {
                return Err(SpurfowlError::InvalidDb("masked_regions not sorted by (chrom_id, start)".into()));
            }
        }
        for t in ann.microbial_taxa() { chk_str(t.name)?; chk_str(t.accession)?; }
        for w in ann.microbial_kmers().windows(2) {
            if w[0] > w[1] {
                return Err(SpurfowlError::InvalidDb("microbial_kmers not sorted".into()));
            }
        }
        if header.microbial_stride_shift > 12
            || (!ann.microbial_kmers().is_empty() && !(15..=25).contains(&header.microbial_k))
        {
            return Err(SpurfowlError::InvalidDb("invalid microbial k or stride_shift".into()));
        }
        let need_gt_bytes = ann
            .cell_lines()
            .len()
            .checked_mul(ann.fp_snps().len().div_ceil(4))
            .ok_or_else(|| SpurfowlError::InvalidDb("CellLineGenotypes size overflow".into()))?;
        if ann.cell_line_genotypes().len() < need_gt_bytes {
            return Err(SpurfowlError::InvalidDb("CellLineGenotypes section truncated".into()));
        }
        Ok(ann)
    }

    #[inline]
    fn section_bytes(&self, tag: AnnSectionTag) -> &[u8] {
        let e = &self.sections[(tag as usize) - 1];
        &self.mmap[e.byte_offset as usize..(e.byte_offset + e.byte_len) as usize]
    }

    #[inline]
    pub fn header(&self) -> &AnnHeader {
        &self.header
    }

    #[inline]
    pub fn str_of(&self, r: StrRef) -> &str {
        let pool = self.section_bytes(AnnSectionTag::StringPool);
        let s = r.offset as usize;
        let e = s + r.len as usize;
        std::str::from_utf8(&pool[s..e]).unwrap_or("")
    }

    #[inline]
    pub fn chroms(&self) -> &[AnnChromRecord] {
        bytemuck::cast_slice(self.section_bytes(AnnSectionTag::Chroms))
    }

    #[inline]
    pub fn chrom_name(&self, chrom_id: u32) -> &str {
        self.str_of(self.chroms()[chrom_id as usize].name)
    }

    #[inline]
    pub fn gnomad_snps(&self) -> &[GnomadSnpRecord] {
        bytemuck::cast_slice(self.section_bytes(AnnSectionTag::GnomadSnps))
    }

    #[inline]
    pub fn hotspots(&self) -> &[HotspotRecord] {
        bytemuck::cast_slice(self.section_bytes(AnnSectionTag::Hotspots))
    }

    #[inline]
    pub fn pon_sites(&self) -> &[PonSiteRecord] {
        bytemuck::cast_slice(self.section_bytes(AnnSectionTag::PonSites))
    }

    #[inline]
    pub fn fp_snps(&self) -> &[FpSnpRecord] {
        bytemuck::cast_slice(self.section_bytes(AnnSectionTag::FpSnps))
    }

    #[inline]
    pub fn cell_lines(&self) -> &[CellLineRecord] {
        bytemuck::cast_slice(self.section_bytes(AnnSectionTag::CellLines))
    }

    #[inline]
    pub fn cell_line_genotypes(&self) -> &[u8] {
        self.section_bytes(AnnSectionTag::CellLineGenotypes)
    }

    /// Read the 2-bit packed reference genotype of `cell_line_idx` at `fp_snp_idx`.
    #[inline]
    pub fn cell_line_gt(&self, cell_line_idx: usize, fp_snp_idx: usize) -> CellLineGenotype {
        let n_snps = self.fp_snps().len();
        let bytes_per_line = n_snps.div_ceil(4);
        let row = &self.cell_line_genotypes()[cell_line_idx * bytes_per_line..];
        let byte = row[fp_snp_idx >> 2];
        CellLineGenotype::from_2bit((byte >> ((fp_snp_idx & 3) * 2)) & 0x03)
    }

    #[inline]
    pub fn masked_regions(&self) -> &[MaskedRegionRecord] {
        bytemuck::cast_slice(self.section_bytes(AnnSectionTag::MaskedRegions))
    }

    #[inline]
    pub fn microbial_taxa(&self) -> &[MicrobialTaxonRecord] {
        bytemuck::cast_slice(self.section_bytes(AnnSectionTag::MicrobialTaxa))
    }

    #[inline]
    pub fn microbial_kmers(&self) -> &[u64] {
        bytemuck::cast_slice(self.section_bytes(AnnSectionTag::MicrobialKmers))
    }

    /// Binary-search gnomAD SNPs at `(ann_chrom_id, pos)`.
    pub fn find_gnomad(&self, ann_chrom_id: u32, pos: u32) -> &[GnomadSnpRecord] {
        let snps = self.gnomad_snps();
        let s = snps.partition_point(|r| (r.chrom_id, r.pos) < (ann_chrom_id, pos));
        let mut e = s;
        while e < snps.len() && snps[e].chrom_id == ann_chrom_id && snps[e].pos == pos {
            e += 1;
        }
        &snps[s..e]
    }

    /// Binary-search curated hotspots at `(ann_chrom_id, pos)`.
    pub fn find_hotspots(&self, ann_chrom_id: u32, pos: u32) -> &[HotspotRecord] {
        let hs = self.hotspots();
        let s = hs.partition_point(|r| (r.chrom_id, r.pos) < (ann_chrom_id, pos));
        let mut e = s;
        while e < hs.len() && hs[e].chrom_id == ann_chrom_id && hs[e].pos == pos {
            e += 1;
        }
        &hs[s..e]
    }

    /// Binary-search Panel-of-Normals sites at `(ann_chrom_id, pos)`.
    pub fn find_pon(&self, ann_chrom_id: u32, pos: u32) -> &[PonSiteRecord] {
        let ps = self.pon_sites();
        let s = ps.partition_point(|r| (r.chrom_id, r.pos) < (ann_chrom_id, pos));
        let mut e = s;
        while e < ps.len() && ps[e].chrom_id == ann_chrom_id && ps[e].pos == pos {
            e += 1;
        }
        &ps[s..e]
    }

    /// O(log M) binary-search check if `(ann_chrom_id, pos)` falls inside a sorted, disjoint
    /// masked region (HLA/MHC, segdup, low-complexity, custom).
    pub fn is_masked(&self, ann_chrom_id: u32, pos: u32) -> Option<MaskedRegionKind> {
        let regs = self.masked_regions();
        if regs.is_empty() {
            return None;
        }
        // `masked_regions` is sorted by `(chrom_id, start)` and disjoint per chromosome.
        let p = regs.partition_point(|r| (r.chrom_id, r.end) < (ann_chrom_id, pos));
        if p < regs.len() {
            let r = &regs[p];
            if r.chrom_id == ann_chrom_id && pos >= r.start && pos <= r.end {
                return Some(match r.kind {
                    0 => MaskedRegionKind::HlaMhc,
                    1 => MaskedRegionKind::SegDupParalog,
                    2 => MaskedRegionKind::LowComplexity,
                    3 => MaskedRegionKind::Imprinted,
                    _ => MaskedRegionKind::Custom,
                });
            }
        }
        None
    }
}

/// Runtime coordinate binding between `.sidx` chromosome IDs and `.sann` chromosome IDs.
#[derive(Clone, Debug)]
pub struct SannBinding {
    pub sidx_to_ann: Vec<Option<u32>>,
    pub ann_to_sidx: Vec<Option<u32>>,
    pub ref_checked: usize,
    pub ref_mismatches: usize,
}

/// Bind `.sann` chromosomes to `.sidx` chromosomes and verify REF-base compatibility.
pub fn bind_sann_to_sidx(ann: &MmapAnn, idx: &MmapIndex) -> SannBinding {
    let mut ann_name_to_id: FxHashMap<String, u32> = FxHashMap::default();
    for (i, c) in ann.chroms().iter().enumerate() {
        ann_name_to_id.insert(canonical_chrom(ann.str_of(c.name)), i as u32);
    }

    let mut sidx_to_ann = vec![None; idx.chroms().len()];
    let mut ann_to_sidx = vec![None; ann.chroms().len()];

    for (tid, c) in idx.chroms().iter().enumerate() {
        let canon = canonical_chrom(idx.str_of(c.name));
        if let Some(&aid) = ann_name_to_id.get(&canon) {
            sidx_to_ann[tid] = Some(aid);
            ann_to_sidx[aid as usize] = Some(tid as u32);
        }
    }

    // Spot-check REF-base compatibility on gnomAD and fingerprint SNPs overlapping targets
    let mut ref_checked = 0usize;
    let mut ref_mismatches = 0usize;
    for s in ann.gnomad_snps().iter().step_by(1.max(ann.gnomad_snps().len() / 5000)) {
        if let Some(tid) = ann_to_sidx.get(s.chrom_id as usize).copied().flatten() {
            if let Some(rb) = idx.ref_base_at(tid, s.pos) {
                ref_checked += 1;
                if rb != s.ref_base() {
                    ref_mismatches += 1;
                }
            }
        }
    }
    for fp in ann.fp_snps() {
        if let Some(tid) = ann_to_sidx.get(fp.chrom_id as usize).copied().flatten() {
            if let Some(rb) = idx.ref_base_at(tid, fp.pos) {
                ref_checked += 1;
                if rb != fp.ref_base() {
                    ref_mismatches += 1;
                }
            }
        }
    }

    SannBinding {
        sidx_to_ann,
        ann_to_sidx,
        ref_checked,
        ref_mismatches,
    }
}
