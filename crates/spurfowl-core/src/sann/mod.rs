//! `.sann` v1 zero-copy `mmap` companion DNA annotation, Panel-of-Normals, cell-line
//! fingerprint, and microbial/viral/mouse-PDX screening database.

pub mod build;
pub mod format;

pub use build::{build_sann_from_files, BuildDbConfig, BuildDbStats};
pub use format::{
    bind_sann_to_sidx, pack_microbial_entry, unpack_microbial_kmer, unpack_microbial_taxon,
    write_sann, AnnChromRecord, AnnHeader, AnnSectionEntry, AnnSectionTag, CellLineGenotype,
    CellLineRecord, FpSnpRecord, GnomadSnpRecord, HotspotRecord, MaskedRegionKind,
    MaskedRegionRecord, MicrobialCategory, MicrobialTaxonRecord, MmapAnn, PonSiteRecord, StrRef,
    SannBinding, SannBuffers, GNOMAD_FLAG_COMMON_BAF, HOTSPOT_FLAG_CANCER_HOTSPOT,
    HOTSPOT_FLAG_CLINVAR_PATH, HOTSPOT_FLAG_TSG_NMD_RESCUE, SANN_MAGIC, SANN_VERSION,
};
