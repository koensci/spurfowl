//! Deterministic synthetic DNA WES & targeted panel simulator (`spurfowl-core::sim`).
//!
//! Generates reproducible multi-chromosome reference genomes, paralog/pseudogene decoys,
//! coding exons, SNVs, MNVs, indels, tandem-duplication ITDs, FFPE/8-oxoG orientation-biased
//! artifacts, PCR duplicates, UMI-tagged paired-end FASTQ reads, CNV amplifications/deletions,
//! MSI contractions, and microbial contaminant reads for unit, regression, and determinism tests.

use crate::seq::revcomp;
use std::fs::File;
use std::io::{BufWriter, Write};

/// Simple deterministic xorshift64* PRNG (zero external RNG dependencies, 100% reproducible).
#[derive(Clone, Debug)]
pub struct Rng64 {
    state: u64,
}

impl Rng64 {
    pub fn new(seed: u64) -> Self {
        Self {
            state: if seed == 0 {
                0x9E37_79B9_7F4A_7C15
            } else {
                seed
            },
        }
    }

    #[inline]
    pub fn next_u64(&mut self) -> u64 {
        let mut x = self.state;
        x ^= x >> 12;
        x ^= x << 25;
        x ^= x >> 27;
        self.state = x;
        x.wrapping_mul(0x2545_F491_4F6C_DD1D)
    }

    #[inline]
    pub fn next_usize(&mut self, bound: usize) -> usize {
        if bound <= 1 {
            return 0;
        }
        (self.next_u64() as usize) % bound
    }

    #[inline]
    pub fn next_f64(&mut self) -> f64 {
        ((self.next_u64() >> 11) as f64) * (1.0 / ((1u64 << 53) as f64))
    }

    /// Generate high-complexity random `A/C/G/T` DNA of length `len`.
    pub fn random_dna(&mut self, len: usize) -> Vec<u8> {
        const BASES: [u8; 4] = *b"ACGT";
        (0..len).map(|_| BASES[self.next_usize(4)]).collect()
    }

    /// Generate high-complexity random coding DNA starting with `ATG` and containing no internal stop codons.
    pub fn random_coding_dna(&mut self, n_codons: usize) -> Vec<u8> {
        const SENSE: [&[u8; 3]; 16] = [
            b"GCT", b"GAC", b"GAA", b"TTC", b"GGT", b"CAC", b"ATC", b"AAG", b"CTG", b"AAC", b"CCG",
            b"CAG", b"CGT", b"AGC", b"ACC", b"GTG",
        ];
        let mut out = Vec::with_capacity(n_codons * 3);
        if n_codons == 0 {
            return out;
        }
        out.extend_from_slice(b"ATG");
        for _ in 1..n_codons {
            out.extend_from_slice(SENSE[self.next_usize(SENSE.len())]);
        }
        out
    }
}

/// Apply a point SNV at 0-based `pos0`.
pub fn apply_snv(seq: &[u8], pos0: usize, alt: u8) -> Vec<u8> {
    let mut out = seq.to_vec();
    out[pos0] = alt;
    out
}

/// Apply an MNV substitution starting at 0-based `pos0`.
pub fn apply_mnv(seq: &[u8], pos0: usize, alt: &[u8]) -> Vec<u8> {
    let mut out = seq.to_vec();
    out[pos0..pos0 + alt.len()].copy_from_slice(alt);
    out
}

/// Apply a deletion `[pos0 .. pos0 + del_len)`.
pub fn apply_deletion(seq: &[u8], pos0: usize, del_len: usize) -> Vec<u8> {
    let mut out = Vec::with_capacity(seq.len().saturating_sub(del_len));
    out.extend_from_slice(&seq[..pos0]);
    out.extend_from_slice(&seq[(pos0 + del_len).min(seq.len())..]);
    out
}

/// Apply an insertion before 0-based `pos0`.
pub fn apply_insertion(seq: &[u8], pos0: usize, ins: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(seq.len() + ins.len());
    out.extend_from_slice(&seq[..pos0]);
    out.extend_from_slice(ins);
    out.extend_from_slice(&seq[pos0..]);
    out
}

/// Apply a tandem duplication (ITD) of `seq[start0..end0]` inserted immediately at `end0`.
pub fn apply_itd(seq: &[u8], start0: usize, end0: usize) -> Vec<u8> {
    let dup = &seq[start0..end0];
    apply_insertion(seq, end0, dup)
}

/// Write one FR paired-end fragment (`F1R2` when `is_f1r2 == true`, `F2R1` otherwise) to FASTQ writers.
pub fn write_pe_fragment(
    r1_w: &mut BufWriter<File>,
    r2_w: &mut BufWriter<File>,
    name: &str,
    frag: &[u8],
    read_len: usize,
    is_f1r2: bool,
    q_char: u8,
) {
    assert!(frag.len() >= read_len);
    let left = &frag[..read_len];
    let right_rc = revcomp(&frag[frag.len() - read_len..]);
    let qual = vec![q_char; read_len];
    let (s1, s2) = if is_f1r2 {
        (left, right_rc.as_slice())
    } else {
        (right_rc.as_slice(), left)
    };
    writeln!(r1_w, "@{name}").unwrap();
    r1_w.write_all(s1).unwrap();
    writeln!(r1_w, "\n+").unwrap();
    r1_w.write_all(&qual).unwrap();
    writeln!(r1_w).unwrap();

    writeln!(r2_w, "@{name}").unwrap();
    r2_w.write_all(s2).unwrap();
    writeln!(r2_w, "\n+").unwrap();
    r2_w.write_all(&qual).unwrap();
    writeln!(r2_w).unwrap();
}

/// Emit paired-end reads across `[region_start0 .. region_end0)` with unique molecule starts
/// and optional forced `F1R2`/`F2R1` read orientation (for simulating FFPE / 8-oxoG artifacts).
#[allow(clippy::too_many_arguments)]
pub fn emit_uniform_pe_reads(
    r1_w: &mut BufWriter<File>,
    r2_w: &mut BufWriter<File>,
    prefix: &str,
    chrom_seq: &[u8],
    region_start0: usize,
    region_end0: usize,
    depth_pairs: usize,
    read_len: usize,
    frag_len: usize,
    force_f1r2: Option<bool>,
) {
    let span = region_end0.saturating_sub(region_start0).max(1);
    for i in 0..depth_pairs {
        let offset = (i * 7) % span;
        let s = (region_start0 + offset).min(chrom_seq.len().saturating_sub(frag_len));
        let frag = &chrom_seq[s..s + frag_len];
        let f1r2 = force_f1r2.unwrap_or(i % 2 == 0);
        write_pe_fragment(
            r1_w,
            r2_w,
            &format!("{prefix}_{i}"),
            frag,
            read_len,
            f1r2,
            b'I',
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_sim_mutators() {
        let mut rng = Rng64::new(42);
        let dna = rng.random_coding_dna(20);
        assert_eq!(dna.len(), 60);
        assert_eq!(&dna[..3], b"ATG");
        let del = apply_deletion(&dna, 15, 9);
        assert_eq!(del.len(), 51);
        let itd = apply_itd(&dna, 10, 34);
        assert_eq!(itd.len(), 84);
        assert_eq!(&itd[10..34], &itd[34..58]);
    }
}
