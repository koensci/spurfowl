//! DNA sequence primitives (re-exported from `genomics-core::seq`) plus WES microsatellite scanning.

pub use genomics_core::seq::{
    append_normalized, append_revcomp_normalized, base_to_2bit, canonical_chrom, complement_base,
    decode_base_2bit, extract_minimizers_into, for_each_minimizer,
    get_2bit_byte_ascii as get_2bit_ascii, get_2bit_byte_val as get_2bit_val, hash_kmer,
    homopolymer_run_at, is_ambiguous, is_bijective_hash, is_clean_upper_acgt, mix64,
    pack_2bit_bytes_append as pack_2bit_append, revcomp, unpack_2bit_bytes_into as unpack_2bit_into,
    Minimizer, ASCII_NORM, ASCII_RC_NORM, ASCII_TO_2BIT, TWOBIT_TO_ASCII,
};

/// Unpack `len` bases starting at `base_offset` into a newly allocated `Vec<u8>`.
pub fn unpack_2bit(packed: &[u8], base_offset: u64, len: usize) -> Vec<u8> {
    let mut out = Vec::with_capacity(len);
    unpack_2bit_into(packed, base_offset, len, &mut out);
    out
}

/// A detected microsatellite (homopolymer or short tandem repeat) inside a target sequence.
#[derive(Copy, Clone, Debug, Eq, PartialEq)]
pub struct MicrosatHit {
    pub local_start: u32,
    pub repeat_bp: u16,
    pub motif_len: u8,
    pub ref_copies: u8,
    pub motif: [u8; 3],
}

/// Scan a DNA sequence for informative microsatellite loci suitable for MSIsensor-pro style
/// instability profiling (homopolymers `>= 10 bp`, dinucleotide `>= 12 bp`, trinucleotide `>= 15 bp`),
/// requiring at least `flank_bp` unambiguous flanking bases on both sides.
pub fn find_microsatellites_in_seq(seq: &[u8], flank_bp: usize) -> Vec<MicrosatHit> {
    let mut hits = Vec::new();
    let n = seq.len();
    if n < 2 * flank_bp + 10 {
        return hits;
    }
    let mut i = flank_bp;
    let limit = n.saturating_sub(flank_bp);
    while i < limit {
        let mut matched: Option<MicrosatHit> = None;
        let mut overlong_skip: usize = 0;
        for motif_len in 1usize..=3 {
            let min_bp = match motif_len {
                1 => 10usize,
                2 => 12usize,
                _ => 15usize,
            };
            if i + min_bp > limit {
                continue;
            }
            let unit = &seq[i..i + motif_len];
            if unit.iter().any(|&b| is_ambiguous(b)) {
                continue;
            }
            // Never start mid-run: if the preceding motif_len bases match `unit`, this is not a run boundary!
            if i >= motif_len
                && (0..motif_len).all(|m| {
                    ASCII_NORM[seq[i - motif_len + m] as usize] == ASCII_NORM[unit[m] as usize]
                })
            {
                continue;
            }
            if motif_len >= 2
                && unit
                    .iter()
                    .all(|&b| ASCII_NORM[b as usize] == ASCII_NORM[unit[0] as usize])
            {
                continue;
            }
            let mut end = i + motif_len;
            while end + motif_len <= limit {
                let mut same = true;
                for m in 0..motif_len {
                    if ASCII_NORM[seq[end + m] as usize] != ASCII_NORM[unit[m] as usize] {
                        same = false;
                        break;
                    }
                }
                if same {
                    end += motif_len;
                } else {
                    break;
                }
            }
            let tract_bp = end - i;
            if tract_bp > 60 {
                overlong_skip = overlong_skip.max(end);
                continue;
            }
            if tract_bp >= min_bp {
                let left_clean = !seq[i - flank_bp..i].iter().any(|&b| is_ambiguous(b));
                let right_clean = !seq[end..end + flank_bp].iter().any(|&b| is_ambiguous(b));
                let right_continues = end + motif_len <= seq.len()
                    && (0..motif_len).all(|m| {
                        ASCII_NORM[seq[end + m] as usize] == ASCII_NORM[unit[m] as usize]
                    });
                if left_clean && right_clean && !right_continues {
                    let mut motif = [0u8; 3];
                    for m in 0..motif_len {
                        motif[m] = ASCII_NORM[unit[m] as usize];
                    }
                    matched = Some(MicrosatHit {
                        local_start: i as u32,
                        repeat_bp: tract_bp as u16,
                        motif_len: motif_len as u8,
                        ref_copies: (tract_bp / motif_len) as u8,
                        motif,
                    });
                    break;
                }
            }
        }
        if let Some(hit) = matched {
            let advance = hit.repeat_bp as usize + flank_bp;
            hits.push(hit);
            i += advance;
        } else if overlong_skip > i {
            i = overlong_skip;
        } else {
            i += 1;
        }
    }
    hits
}

#[cfg(test)]
mod tests {
    use super::*;
    use genomics_core::seq::for_each_minimizer_deque;

    #[test]
    fn test_2bit_roundtrip() {
        let seq = b"ACGTACGTTTGCAACGTA";
        let mut packed = Vec::new();
        let off = pack_2bit_append(seq, &mut packed);
        assert_eq!(off, 0);
        let unpacked = unpack_2bit(&packed, off, seq.len());
        assert_eq!(unpacked, seq);
        for (i, &b) in seq.iter().enumerate() {
            assert_eq!(get_2bit_ascii(&packed, i as u64), b);
        }
    }

    #[test]
    fn test_swar_w8_matches_deque_exact() {
        let seq = b"ACGTTGCATGCAATGCGCTAGCTGATCGATGCTAGCTAGCATCGATCGTACGATCGATCGATCGATGCTAGCTA";
        for &(k, hb) in &[(17usize, 34u32), (17, 38), (19, 38), (19, 42), (21, 42)] {
            let mut swar = Vec::new();
            for_each_minimizer(seq, k, 8, hb, |m| swar.push(m));
            let mut dq = Vec::new();
            for_each_minimizer_deque(seq, k, 8, hb, |m| dq.push(m));
            assert_eq!(swar, dq, "mismatch for k={k}, hb={hb}");
            assert!(!swar.is_empty());
        }
    }

    #[test]
    fn test_swar_w8_chunked_long_matches_deque_exact() {
        let mut x = 0x9E37_79B9_7F4A_7C15u64;
        let bases = *b"ACGT";
        let mut seq = Vec::with_capacity(75_000);
        for _ in 0..75_000 {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            seq.push(bases[(x & 3) as usize]);
        }
        let mut swar = Vec::new();
        for_each_minimizer(&seq, 19, 8, 38, |m| swar.push(m));
        let mut dq = Vec::new();
        for_each_minimizer_deque(&seq, 19, 8, 38, |m| dq.push(m));
        assert_eq!(swar, dq, "chunked SWAR must match deque bit-for-bit on 75 kb");
    }

    #[test]
    fn test_find_microsatellites() {
        let seq = b"ACGTTGCAATCGAAAAAAAAAAAACGTAGCATCGATCGACACACACACACACGTCAGTCAGT";
        let hits = find_microsatellites_in_seq(seq, 8);
        assert_eq!(hits.len(), 2);
        assert_eq!(hits[0].motif_len, 1);
        assert_eq!(hits[0].repeat_bp, 12);
        assert_eq!(hits[1].motif_len, 2);
        assert_eq!(hits[1].repeat_bp, 14);
    }
}
