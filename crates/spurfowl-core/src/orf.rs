//! Zero-FASTA GENCODE ORF / `c.` & `p.` HGVS / canonical splice-site (`±1-2 bp`, `±3-20 bp`) /
//! 50-nt EJC NMD & Lindeboom `NMD_Escape` variant annotator backed by `genomics-anno::orf`
//! (with Loris's pipelined multi-threaded `.gtf.gz` slab parser).

pub use genomics_anno::orf::{
    translate_cds, CodingConsequence, ExonSeqProvider, NmdEscape, VariantOrfAnnotation,
};

use crate::error::Result;
use crate::index::MmapIndex;
use std::path::Path;

/// Zero-FASTA `.sidx` v3 exon sequence provider for [`genomics_anno::orf::OrfAnnotator`].
///
/// Extracts overlapping target bases from `.sidx` 2-bit `TargetSeq2Bit` (respecting `TargetAmbigRuns`),
/// filling uncovered off-target UTR/flank bases with `N` so partially captured WES genes retain full
/// CDS HGVS `c.` & `p.` annotation.
pub struct SidxExonProvider<'a> {
    idx: &'a MmapIndex,
}

impl<'a> SidxExonProvider<'a> {
    #[inline]
    pub const fn new(idx: &'a MmapIndex) -> Self {
        Self { idx }
    }
}

impl ExonSeqProvider for SidxExonProvider<'_> {
    fn tx_overlaps(&self, chrom_id: u32, exons: &[(u32, u32)]) -> bool {
        let Some(c_rec) = self.idx.chroms().get(chrom_id as usize) else {
            return false;
        };
        let all_targets = self.idx.targets();
        let c_tgts = &all_targets[c_rec.first_target as usize
            ..(c_rec.first_target + c_rec.num_targets) as usize];
        if c_tgts.is_empty() {
            return false;
        }
        for &(es, ee) in exons {
            let ti = c_tgts.partition_point(|t| t.padded_end < es);
            if ti < c_tgts.len() && c_tgts[ti].padded_start <= ee {
                return true;
            }
        }
        false
    }

    fn exon_covered(&self, chrom_id: u32, start_1based: u32, end_1based: u32) -> bool {
        (chrom_id as usize) < self.idx.chroms().len()
            && start_1based > 0
            && start_1based <= end_1based
    }

    fn extract_exon_seq(
        &self,
        chrom_id: u32,
        start_1based: u32,
        end_1based: u32,
        out: &mut Vec<u8>,
    ) -> bool {
        let Some(c_rec) = self.idx.chroms().get(chrom_id as usize) else {
            return false;
        };
        if start_1based == 0 || start_1based > end_1based {
            return false;
        }
        let exon_len = (end_1based.saturating_sub(start_1based) + 1) as usize;
        out.clear();
        out.resize(exon_len, b'N');

        let all_targets = self.idx.targets();
        let c_tgts = &all_targets[c_rec.first_target as usize
            ..(c_rec.first_target + c_rec.num_targets) as usize];
        let mut ti = c_tgts.partition_point(|t| t.padded_end < start_1based);
        while ti < c_tgts.len() && c_tgts[ti].padded_start <= end_1based {
            let global_tid = c_rec.first_target + ti as u32;
            let t = &c_tgts[ti];
            let ov_s = start_1based.max(t.padded_start);
            let ov_e = end_1based.min(t.padded_end);
            if ov_s <= ov_e {
                let dst_s = (ov_s - start_1based) as usize;
                let local_s = ov_s - t.padded_start;
                let n_bp = (ov_e - ov_s + 1) as usize;
                for k in 0..n_bp {
                    out[dst_s + k] = self.idx.target_base(global_tid, local_s + k as u32);
                }
            }
            ti += 1;
        }
        true
    }
}

/// Fast per-chromosome interval index of canonical transcripts for DNA variant ORF/HGVS annotation.
pub struct OrfAnnotator {
    inner: genomics_anno::orf::OrfAnnotator,
    pub num_coding_txs: usize,
    pub num_total_txs: usize,
}

impl OrfAnnotator {
    pub fn empty(num_chroms: usize) -> Self {
        Self {
            inner: genomics_anno::orf::OrfAnnotator::empty(num_chroms),
            num_coding_txs: 0,
            num_total_txs: 0,
        }
    }

    /// Build canonical transcript models from a GTF2.2 file (plain or `.gz`) using `.sidx`'s
    /// 2-bit target sequences (zero genome FASTA required!).
    pub fn from_gtf(gtf_path: &Path, idx: &MmapIndex) -> Result<Self> {
        let chrom_names: Vec<&str> = idx
            .chroms()
            .iter()
            .map(|c| idx.str_of(c.name))
            .collect();
        let provider = SidxExonProvider::new(idx);
        let n_threads = rayon::current_num_threads().clamp(1, 4);
        let inner = genomics_anno::orf::OrfAnnotator::from_gtf(
            gtf_path,
            &chrom_names,
            &provider,
            n_threads,
            None,
        )?;
        let mut num_coding_txs = 0usize;
        let mut num_total_txs = 0usize;
        for cid in 0..chrom_names.len() as u32 {
            let txs = inner.canonical_txs(cid);
            num_total_txs += txs.len();
            num_coding_txs += txs.iter().filter(|t| t.cds_start_tx.is_some()).count();
        }
        Ok(Self {
            inner,
            num_coding_txs,
            num_total_txs,
        })
    }

    /// Annotate a variant `(chrom_id, pos_1based, ref_allele, alt_allele)` with gene, canonical
    /// transcript, coding consequence, 3'-shifted HGVS `c.` & `p.`, and 50-nt EJC NMD escape.
    #[inline]
    pub fn annotate(
        &self,
        chrom_id: u32,
        pos: u32,
        ref_allele: &[u8],
        alt_allele: &[u8],
    ) -> VariantOrfAnnotation {
        self.inner.annotate(chrom_id, pos, ref_allele, alt_allele)
    }
}

#[cfg(test)]
mod tests {
    use genomics_anno::orf::translate_codon;

    #[test]
    fn test_mitochondrial_vs_nuclear_genetic_code() {
        assert_eq!(translate_codon(b'T', b'G', b'A', false), b'*');
        assert_eq!(translate_codon(b'T', b'G', b'A', true), b'W');
        assert_eq!(translate_codon(b'A', b'T', b'A', false), b'I');
        assert_eq!(translate_codon(b'A', b'T', b'A', true), b'M');
        assert_eq!(translate_codon(b'A', b'G', b'A', false), b'R');
        assert_eq!(translate_codon(b'A', b'G', b'A', true), b'*');
        assert_eq!(translate_codon(b'A', b'G', b'G', false), b'R');
        assert_eq!(translate_codon(b'A', b'G', b'G', true), b'*');
    }
}
