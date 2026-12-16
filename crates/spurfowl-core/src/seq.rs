//! DNA sequence primitives: 2-bit packing/unpacking, reverse complement, bijective
//! k-mer hashing, const-specialized macro-inlined 8-wide SWAR minimizer extraction,
//! and homopolymer/STR repeat scanning.

use std::collections::VecDeque;

/// Lookup table mapping ASCII byte -> 2-bit DNA value (`A=0, C=1, G=2, T/U=3`, else `0xFF`).
pub const ASCII_TO_2BIT: [u8; 256] = {
    let mut lut = [0xFFu8; 256];
    lut[b'A' as usize] = 0;
    lut[b'a' as usize] = 0;
    lut[b'C' as usize] = 1;
    lut[b'c' as usize] = 1;
    lut[b'G' as usize] = 2;
    lut[b'g' as usize] = 2;
    lut[b'T' as usize] = 3;
    lut[b't' as usize] = 3;
    lut[b'U' as usize] = 3;
    lut[b'u' as usize] = 3;
    lut
};

/// Lookup table mapping 2-bit value (`0..=3`) -> uppercase ASCII base.
pub const TWOBIT_TO_ASCII: [u8; 4] = *b"ACGT";

/// Lookup table mapping ASCII byte -> uppercase normalized ASCII (`A/C/G/T`, else `N`).
pub const ASCII_NORM: [u8; 256] = {
    let mut lut = [b'N'; 256];
    lut[b'A' as usize] = b'A';
    lut[b'a' as usize] = b'A';
    lut[b'C' as usize] = b'C';
    lut[b'c' as usize] = b'C';
    lut[b'G' as usize] = b'G';
    lut[b'g' as usize] = b'G';
    lut[b'T' as usize] = b'T';
    lut[b't' as usize] = b'T';
    lut[b'U' as usize] = b'T';
    lut[b'u' as usize] = b'T';
    lut
};

/// Lookup table mapping ASCII byte -> uppercase complement (`A<->T`, `C<->G`, else `N`).
pub const ASCII_RC_NORM: [u8; 256] = {
    let mut lut = [b'N'; 256];
    lut[b'A' as usize] = b'T';
    lut[b'a' as usize] = b'T';
    lut[b'C' as usize] = b'G';
    lut[b'c' as usize] = b'G';
    lut[b'G' as usize] = b'C';
    lut[b'g' as usize] = b'C';
    lut[b'T' as usize] = b'A';
    lut[b't' as usize] = b'A';
    lut[b'U' as usize] = b'A';
    lut[b'u' as usize] = b'A';
    lut
};

/// Lookup table: `0` for clean uppercase `A/C/G/T`, `1` for any other byte.
const NOT_CLEAN_UPPER_ACGT: [u8; 256] = {
    let mut lut = [1u8; 256];
    lut[b'A' as usize] = 0;
    lut[b'C' as usize] = 0;
    lut[b'G' as usize] = 0;
    lut[b'T' as usize] = 0;
    lut
};

#[inline]
pub fn base_to_2bit(b: u8) -> u8 {
    ASCII_TO_2BIT[b as usize]
}

#[inline]
pub const fn decode_base_2bit(v: u8) -> u8 {
    TWOBIT_TO_ASCII[(v & 0x03) as usize]
}

#[inline]
pub fn is_ambiguous(b: u8) -> bool {
    ASCII_TO_2BIT[b as usize] == 0xFF
}

#[inline]
pub fn complement_base(b: u8) -> u8 {
    ASCII_RC_NORM[b as usize]
}

#[inline]
pub fn is_clean_upper_acgt(seq: &[u8]) -> bool {
    let mut bad = 0u8;
    for &b in seq {
        bad |= NOT_CLEAN_UPPER_ACGT[b as usize];
    }
    bad == 0
}

/// Lookup table mapping packed 2-bit byte -> 4 uppercase ASCII bases (1 KB, L1-resident).
const BYTE_TO_4ASCII: [[u8; 4]; 256] = {
    let mut lut = [[b'A'; 4]; 256];
    let mut b = 0usize;
    while b < 256 {
        lut[b] = [
            TWOBIT_TO_ASCII[b & 3],
            TWOBIT_TO_ASCII[(b >> 2) & 3],
            TWOBIT_TO_ASCII[(b >> 4) & 3],
            TWOBIT_TO_ASCII[(b >> 6) & 3],
        ];
        b += 1;
    }
    lut
};

/// Append uppercase-normalized sequence (`A/C/G/T/N`) to `dst`. Returns `true` if any `N` was seen.
pub fn append_normalized(seq: &[u8], dst: &mut Vec<u8>) -> bool {
    let start = dst.len();
    dst.resize(start + seq.len(), 0);
    let out = &mut dst[start..];
    let mut ambig = 0u8;
    for (slot, &b) in out.iter_mut().zip(seq.iter()) {
        let nb = ASCII_NORM[b as usize];
        *slot = nb;
        ambig |= u8::from(nb == b'N');
    }
    ambig != 0
}

/// Append uppercase reverse-complemented (`A/C/G/T/N`) sequence to `dst`. Returns `true` if any `N` was seen.
pub fn append_revcomp_normalized(seq: &[u8], dst: &mut Vec<u8>) -> bool {
    let start = dst.len();
    dst.resize(start + seq.len(), 0);
    let out = &mut dst[start..];
    let mut ambig = 0u8;
    for (slot, &b) in out.iter_mut().zip(seq.iter().rev()) {
        let cb = ASCII_RC_NORM[b as usize];
        *slot = cb;
        ambig |= u8::from(cb == b'N');
    }
    ambig != 0
}

/// Return uppercase reverse complement of `seq`.
pub fn revcomp(seq: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(seq.len());
    append_revcomp_normalized(seq, &mut out);
    out
}

/// Canonical chromosome name normalization (`1..22, X, Y, M/MT` -> `chr1..chr22, chrX, chrY, chrM`).
pub fn canonical_chrom(raw: &str) -> String {
    let s = raw.trim();
    if s.eq_ignore_ascii_case("MT")
        || s.eq_ignore_ascii_case("chrMT")
        || s.eq_ignore_ascii_case("M")
    {
        return "chrM".to_owned();
    }
    if s.len() >= 3 && s.as_bytes()[..3].eq_ignore_ascii_case(b"chr") {
        let rest = &s[3..];
        if rest.eq_ignore_ascii_case("MT") || rest.eq_ignore_ascii_case("M") {
            return "chrM".to_owned();
        }
        if rest.eq_ignore_ascii_case("X") {
            return "chrX".to_owned();
        }
        if rest.eq_ignore_ascii_case("Y") {
            return "chrY".to_owned();
        }
        return format!("chr{rest}");
    }
    let is_plain_std = matches!(s, "X" | "Y" | "x" | "y")
        || (!s.is_empty() && s.len() <= 2 && s.bytes().all(|b| b.is_ascii_digit()));
    if is_plain_std {
        format!("chr{}", s.to_ascii_uppercase())
    } else {
        s.to_owned()
    }
}

/// Pack ASCII DNA into 2-bit bytes (4 bases/byte, LSB-first within each byte), appending to `dst`.
pub fn pack_2bit_append(seq: &[u8], dst: &mut Vec<u8>) -> u64 {
    let start_base = (dst.len() as u64) * 4;
    let extra_bytes = seq.len().div_ceil(4);
    dst.reserve(extra_bytes);
    let mut i = 0usize;
    let n = seq.len();
    while i + 4 <= n {
        let b0 = safe_2bit(seq[i]);
        let b1 = safe_2bit(seq[i + 1]);
        let b2 = safe_2bit(seq[i + 2]);
        let b3 = safe_2bit(seq[i + 3]);
        dst.push(b0 | (b1 << 2) | (b2 << 4) | (b3 << 6));
        i += 4;
    }
    if i < n {
        let mut byte = 0u8;
        let mut shift = 0u32;
        while i < n {
            byte |= safe_2bit(seq[i]) << shift;
            shift += 2;
            i += 1;
        }
        dst.push(byte);
    }
    start_base
}

#[inline]
fn safe_2bit(b: u8) -> u8 {
    let v = ASCII_TO_2BIT[b as usize];
    if v == 0xFF { 0 } else { v }
}

/// Read a single 2-bit base (`0..=3`) at `base_offset` inside a packed 2-bit byte slice.
#[inline]
pub fn get_2bit_val(packed: &[u8], base_offset: u64) -> u8 {
    let byte = packed[(base_offset >> 2) as usize];
    (byte >> ((base_offset & 3) * 2)) & 0x03
}

/// Read a single uppercase ASCII base (`A/C/G/T`) at `base_offset` inside a packed 2-bit slice.
#[inline]
pub fn get_2bit_ascii(packed: &[u8], base_offset: u64) -> u8 {
    TWOBIT_TO_ASCII[get_2bit_val(packed, base_offset) as usize]
}

/// Unpack `len` bases starting at `base_offset` from `packed` into `dst` (clearing `dst` first).
pub fn unpack_2bit_into(packed: &[u8], base_offset: u64, len: usize, dst: &mut Vec<u8>) {
    dst.clear();
    if len == 0 {
        return;
    }
    dst.resize(len, 0);
    let out = dst.as_mut_slice();
    let mut pos = base_offset;
    let mut wi = 0usize;
    while wi < len && (pos & 3) != 0 {
        out[wi] = get_2bit_ascii(packed, pos);
        pos += 1;
        wi += 1;
    }
    let mut byte_idx = (pos >> 2) as usize;
    while wi + 4 <= len {
        let quad = BYTE_TO_4ASCII[packed[byte_idx] as usize];
        out[wi..wi + 4].copy_from_slice(&quad);
        byte_idx += 1;
        wi += 4;
    }
    if wi < len {
        let quad = BYTE_TO_4ASCII[packed[byte_idx] as usize];
        let rem = len - wi;
        out[wi..len].copy_from_slice(&quad[..rem]);
    }
}

/// Unpack `len` bases starting at `base_offset` into a newly allocated `Vec<u8>`.
pub fn unpack_2bit(packed: &[u8], base_offset: u64, len: usize) -> Vec<u8> {
    let mut out = Vec::with_capacity(len);
    unpack_2bit_into(packed, base_offset, len, &mut out);
    out
}

/// Deterministic SplitMix64 finalizer for uniform bit diffusion.
#[inline]
pub const fn mix64(mut x: u64) -> u64 {
    x = (x ^ (x >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    x ^ (x >> 31)
}

/// Returns `true` if `hash_bits >= 2 * k`, making the k-mer mixer bijective (zero hash collisions).
#[inline]
pub const fn is_bijective_hash(k: usize, hash_bits: u32) -> bool {
    (2 * k) as u32 <= hash_bits && hash_bits <= 54
}

/// Fast invertible bit-mixer mapping a canonical k-mer into `hash_bits` (`<= 54`) bits.
#[inline]
pub fn hash_kmer(canon: u64, hash_bits: u32) -> u64 {
    debug_assert!((16..=54).contains(&hash_bits));
    let mask = (1u64 << hash_bits) - 1;
    let s1 = hash_bits / 2;
    let s2 = (hash_bits / 2).saturating_sub(4).max(1);
    mix_bits_hoisted(canon & mask, mask, s1, s2)
}

#[inline(always)]
fn mix_bits_34(mut x: u64) -> u64 {
    const MASK: u64 = (1u64 << 34) - 1;
    x &= MASK;
    x ^= x >> 17;
    x = x.wrapping_mul(0x3C79_AC49_2BA7_B653) & MASK;
    x ^= x >> 13;
    x = x.wrapping_mul(0x1C69_B3F7_4AC4_AE35) & MASK;
    x ^= x >> 17;
    x
}

#[inline(always)]
fn mix_bits_38(mut x: u64) -> u64 {
    const MASK: u64 = (1u64 << 38) - 1;
    x &= MASK;
    x ^= x >> 19;
    x = x.wrapping_mul(0x3C79_AC49_2BA7_B653) & MASK;
    x ^= x >> 15;
    x = x.wrapping_mul(0x1C69_B3F7_4AC4_AE35) & MASK;
    x ^= x >> 19;
    x
}

#[inline(always)]
fn mix_bits_42(mut x: u64) -> u64 {
    const MASK: u64 = (1u64 << 42) - 1;
    x &= MASK;
    x ^= x >> 21;
    x = x.wrapping_mul(0x3C79_AC49_2BA7_B653) & MASK;
    x ^= x >> 17;
    x = x.wrapping_mul(0x1C69_B3F7_4AC4_AE35) & MASK;
    x ^= x >> 21;
    x
}

#[inline(always)]
fn mix_bits_hoisted(mut x: u64, mask: u64, s1: u32, s2: u32) -> u64 {
    x ^= x >> s1;
    x = x.wrapping_mul(0x3C79_AC49_2BA7_B653) & mask;
    x ^= x >> s2;
    x = x.wrapping_mul(0x1C69_B3F7_4AC4_AE35) & mask;
    x ^= x >> s1;
    x
}

/// One extracted minimizer with its hash, 0-based position in the source sequence, and strand.
#[derive(Copy, Clone, Debug, Eq, PartialEq)]
pub struct Minimizer {
    pub hash: u64,
    pub pos: u32,
    pub is_rc: bool,
}

/// Pack `(hash <= 48 bits, local_idx < 32768, is_rc)` so `u64::min` implements exact
/// `(hash ASC, pos DESC)` rightmost tie-breaking.
#[inline(always)]
fn pack_min_key(hash: u64, pos: u32, is_rc: bool) -> u64 {
    debug_assert!(pos < 32768);
    (hash << 16) | (((32767 - pos) as u64) << 1) | (is_rc as u64)
}

#[inline(always)]
fn compress_2bit_per_byte(x: u64) -> u64 {
    let x1 = (x | (x >> 6)) & 0x000F_000F_000F_000F;
    let x2 = (x1 | (x1 >> 12)) & 0x0000_00FF_0000_00FF;
    (x2 | (x2 >> 24)) & 0xFFFF
}

/// Decode 8 clean ASCII DNA bytes (`A/C/G/T`, upper or lowercase) in parallel via SWAR into:
/// - `p8`: MSB-first packed 16-bit forward bases `(c0<<14) | ... | c7`
/// - `r8`: LSB-first packed 16-bit complement bases `(3^c0) | ... | ((3^c7)<<14)`
#[inline(always)]
fn decode_8_swar(chunk: &[u8; 8]) -> (u64, u64) {
    let raw_le = u64::from_le_bytes(*chunk);
    let raw_be = u64::from_be_bytes(*chunk);
    let v_be = (raw_be >> 1) & 0x0303_0303_0303_0303;
    let code_be = v_be ^ ((v_be >> 1) & 0x0101_0101_0101_0101);
    let p8 = compress_2bit_per_byte(code_be);

    let v_le = (raw_le >> 1) & 0x0303_0303_0303_0303;
    let code_le = v_le ^ ((v_le >> 1) & 0x0101_0101_0101_0101);
    let comp_le = code_le ^ 0x0303_0303_0303_0303;
    let r8 = compress_2bit_per_byte(comp_le);
    (p8, r8)
}

/// Macro-inlined 8-wide rolling minimizer block step (zero `[u64; 8]` ABI boundary).
/// Updates `ring` in place and emits each distinct window minimum directly to `$emit`.
macro_rules! step_8_wide_w8 {
    (
        $fwd:expr,
        $rc:expr,
        $ch:expr,
        $idx:expr,
        $base_offset:expr,
        $kmer_mask:expr,
        $rc_shift2:expr,
        $hash_bits_const:expr,
        $hash_mask:expr,
        $s1:expr,
        $s2:expr,
        $ring:expr,
        $cur_min:expr,
        $last_emitted_pos:expr,
        $emit:expr
    ) => {{
        let (p8, r8) = decode_8_swar($ch);
        let fw = ($fwd << 16) | p8;
        let rw = $rc | (r8 << $rc_shift2);
        $fwd = fw & $kmer_mask;
        $rc = (rw >> 16) & $kmer_mask;

        macro_rules! lane {
            ($f_shift:expr, $r_shift:expr, $j:expr) => {{
                let fi = (fw >> $f_shift) & $kmer_mask;
                let ri = (rw >> $r_shift) & $kmer_mask;
                let is_rc = ri < fi;
                let canon = if is_rc { ri } else { fi };
                let h = if $hash_bits_const == 34 {
                    mix_bits_34(canon)
                } else if $hash_bits_const == 38 {
                    mix_bits_38(canon)
                } else if $hash_bits_const == 42 {
                    mix_bits_42(canon)
                } else {
                    mix_bits_hoisted(canon & $hash_mask, $hash_mask, $s1, $s2)
                };
                let pos_j = $idx + $j;
                let slot = pos_j & 7;
                let evicted = $ring[slot];
                let new_k = pack_min_key(h, pos_j as u32, is_rc);
                $ring[slot] = new_k;
                if evicted == $cur_min {
                    $cur_min = ($ring[0].min($ring[1]))
                        .min($ring[2].min($ring[3]))
                        .min(($ring[4].min($ring[5])).min($ring[6].min($ring[7])));
                } else if new_k < $cur_min {
                    $cur_min = new_k;
                }
                if pos_j >= 7 {
                    let min_k = $cur_min;
                    let best_local = 32767 - ((min_k >> 1) & 32767) as u32;
                    let abs_pos = $base_offset + best_local;
                    if abs_pos != $last_emitted_pos {
                        $last_emitted_pos = abs_pos;
                        $emit(Minimizer {
                            hash: min_k >> 16,
                            pos: abs_pos,
                            is_rc: (min_k & 1) != 0,
                        });
                    }
                }
            }};
        }

        lane!(14, 2, 0);
        lane!(12, 4, 1);
        lane!(10, 6, 2);
        lane!(8, 8, 3);
        lane!(6, 10, 4);
        lane!(4, 12, 5);
        lane!(2, 14, 6);
        lane!(0, 16, 7);
    }};
}

/// Stream all unique minimizers `(hash, pos, is_rc)` from `seq` into `f`, breaking cleanly at `N`.
///
/// Uses a const-specialized macro-inlined **8-wide SWAR fast path** when `w == 8`, `k <= 24`,
/// and `hash_bits <= 48`, with an exact O(n) monotonic-deque fallback for arbitrary `(k, w)`.
pub fn for_each_minimizer(
    seq: &[u8],
    k: usize,
    w: usize,
    hash_bits: u32,
    mut f: impl FnMut(Minimizer),
) {
    debug_assert!((5..=27).contains(&k) && k % 2 == 1, "k must be odd in 5..=27");
    debug_assert!(w >= 1);
    if seq.len() < k {
        return;
    }

    let mut start = 0usize;
    let n = seq.len();
    while start < n {
        while start < n && is_ambiguous(seq[start]) {
            start += 1;
        }
        let mut end = start;
        while end < n && !is_ambiguous(seq[end]) {
            end += 1;
        }
        if end - start >= k {
            let sub = &seq[start..end];
            if w == 8 && k <= 24 && hash_bits <= 48 && sub.len() >= k + 7 {
                if sub.len() <= 30_000 {
                    dispatch_clean_w8_swar(sub, start as u32, k, hash_bits, &mut f);
                } else {
                    // Chunk long unambiguous stretches into 30,000-bp overlapping windows so
                    // Pass-2 whole-genome decoy scanning uses the 8-wide SWAR fast path!
                    const CHUNK_LEN: usize = 30_000;
                    let overlap = k + 7 - 1; // exact w=8 window span minus 1 k-mer step
                    let step = CHUNK_LEN - overlap;
                    let mut off = 0usize;
                    let mut last_abs = u32::MAX;
                    while off < sub.len() {
                        let c_end = (off + CHUNK_LEN).min(sub.len());
                        let chunk = &sub[off..c_end];
                        if chunk.len() >= k + 7 {
                            dispatch_clean_w8_swar(chunk, (start + off) as u32, k, hash_bits, &mut |m| {
                                if m.pos != last_abs {
                                    last_abs = m.pos;
                                    f(m);
                                }
                            });
                        }
                        if c_end == sub.len() {
                            break;
                        }
                        off += step;
                    }
                }
            } else {
                extract_clean_deque(sub, start as u32, k, w, hash_bits, &mut f);
            }
        }
        start = end;
    }
}

/// Collect minimizers from `seq` into `dst` (clearing `dst` first).
pub fn extract_minimizers_into(
    seq: &[u8],
    k: usize,
    w: usize,
    hash_bits: u32,
    dst: &mut Vec<Minimizer>,
) {
    dst.clear();
    for_each_minimizer(seq, k, w, hash_bits, |m| dst.push(m));
}

#[inline]
fn dispatch_clean_w8_swar(
    seq: &[u8],
    base_offset: u32,
    k: usize,
    hash_bits: u32,
    f: &mut impl FnMut(Minimizer),
) {
    match (hash_bits, k) {
        (38, 19) => extract_clean_w8_swar_const::<38, 19>(seq, base_offset, k, hash_bits, f),
        (34, 17) => extract_clean_w8_swar_const::<34, 17>(seq, base_offset, k, hash_bits, f),
        (38, 17) => extract_clean_w8_swar_const::<38, 17>(seq, base_offset, k, hash_bits, f),
        (42, 21) => extract_clean_w8_swar_const::<42, 21>(seq, base_offset, k, hash_bits, f),
        (42, 19) => extract_clean_w8_swar_const::<42, 19>(seq, base_offset, k, hash_bits, f),
        _ => extract_clean_w8_swar_const::<0, 0>(seq, base_offset, k, hash_bits, f),
    }
}

/// Const-specialized macro-inlined 8-wide SWAR streaming minimizer extractor (`w == 8`).
fn extract_clean_w8_swar_const<const HASH_BITS: u32, const K: usize>(
    seq: &[u8],
    base_offset: u32,
    k_rt: usize,
    hash_bits_rt: u32,
    f: &mut impl FnMut(Minimizer),
) {
    let k = if K != 0 { K } else { k_rt };
    let hash_bits = if HASH_BITS != 0 { HASH_BITS } else { hash_bits_rt };
    let n_kmers = seq.len() - k + 1;
    let kmer_mask = (1u64 << (2 * k)) - 1;
    let rc_shift = (2 * (k - 1)) as u32;
    let rc_shift2 = (2 * k) as u32;
    let hash_mask = (1u64 << hash_bits) - 1;
    let s1 = hash_bits / 2;
    let s2 = (hash_bits / 2).saturating_sub(4).max(1);

    let mut fwd = 0u64;
    let mut rc = 0u64;
    for &b in &seq[..k - 1] {
        let c = ASCII_TO_2BIT[b as usize] as u64;
        fwd = (fwd << 2) | c;
        rc = (rc >> 2) | ((3 ^ c) << rc_shift);
    }

    let mut ring = [u64::MAX; 8];
    let mut cur_min = u64::MAX;
    let mut last_emitted_pos = u32::MAX;
    let mut idx = 0usize;

    while idx + 8 <= n_kmers {
        let ch: &[u8; 8] = seq[idx + k - 1..idx + k + 7].try_into().unwrap();
        step_8_wide_w8!(
            fwd,
            rc,
            ch,
            idx,
            base_offset,
            kmer_mask,
            rc_shift2,
            HASH_BITS,
            hash_mask,
            s1,
            s2,
            ring,
            cur_min,
            last_emitted_pos,
            f
        );
        idx += 8;
    }

    while idx < n_kmers {
        let c = ASCII_TO_2BIT[seq[idx + k - 1] as usize] as u64;
        fwd = ((fwd << 2) | c) & kmer_mask;
        rc = (rc >> 2) | ((3 ^ c) << rc_shift);
        let is_rc = rc < fwd;
        let canon = if is_rc { rc } else { fwd };
        let h = if HASH_BITS == 34 {
            mix_bits_34(canon)
        } else if HASH_BITS == 38 {
            mix_bits_38(canon)
        } else if HASH_BITS == 42 {
            mix_bits_42(canon)
        } else {
            mix_bits_hoisted(canon & hash_mask, hash_mask, s1, s2)
        };
        let slot = idx & 7;
        let evicted = ring[slot];
        let new_k = pack_min_key(h, idx as u32, is_rc);
        ring[slot] = new_k;
        if evicted == cur_min {
            cur_min = (ring[0].min(ring[1]))
                .min(ring[2].min(ring[3]))
                .min((ring[4].min(ring[5])).min(ring[6].min(ring[7])));
        } else if new_k < cur_min {
            cur_min = new_k;
        }
        if idx >= 7 {
            let min_k = cur_min;
            let best_local = 32767 - ((min_k >> 1) & 32767) as u32;
            let abs_pos = base_offset + best_local;
            if abs_pos != last_emitted_pos {
                last_emitted_pos = abs_pos;
                f(Minimizer {
                    hash: min_k >> 16,
                    pos: abs_pos,
                    is_rc: (min_k & 1) != 0,
                });
            }
        }
        idx += 1;
    }
}

/// Exact O(n) monotonic-deque minimizer extraction on an unambiguous ACGT segment.
fn extract_clean_deque(
    seq: &[u8],
    base_offset: u32,
    k: usize,
    w: usize,
    hash_bits: u32,
    f: &mut impl FnMut(Minimizer),
) {
    let n_kmers = seq.len() - k + 1;
    let kmer_mask = (1u64 << (2 * k)) - 1;
    let rc_shift = (2 * (k - 1)) as u32;

    let mut fwd = 0u64;
    let mut rc = 0u64;
    for &b in &seq[..k - 1] {
        let c = ASCII_TO_2BIT[b as usize] as u64;
        fwd = (fwd << 2) | c;
        rc = (rc >> 2) | ((3 ^ c) << rc_shift);
    }

    let mut dq: VecDeque<Minimizer> = VecDeque::with_capacity(w + 1);
    let mut last_emitted_pos = u32::MAX;

    for i in 0..n_kmers {
        let c = ASCII_TO_2BIT[seq[i + k - 1] as usize] as u64;
        fwd = ((fwd << 2) | c) & kmer_mask;
        rc = (rc >> 2) | ((3 ^ c) << rc_shift);
        let is_rc = rc < fwd;
        let canon = if is_rc { rc } else { fwd };
        let h = match hash_bits {
            34 => mix_bits_34(canon),
            38 => mix_bits_38(canon),
            42 => mix_bits_42(canon),
            _ => hash_kmer(canon, hash_bits),
        };
        let cur = Minimizer {
            hash: h,
            pos: base_offset + i as u32,
            is_rc,
        };
        while let Some(back) = dq.back() {
            if back.hash >= cur.hash {
                dq.pop_back();
            } else {
                break;
            }
        }
        dq.push_back(cur);

        let win_min_pos = base_offset + (i + 1).saturating_sub(w) as u32;
        while let Some(front) = dq.front() {
            if front.pos < win_min_pos {
                dq.pop_front();
            } else {
                break;
            }
        }

        if i + 1 >= w || (n_kmers < w && i + 1 == n_kmers) {
            if let Some(&best) = dq.front() {
                if best.pos != last_emitted_pos {
                    last_emitted_pos = best.pos;
                    f(best);
                }
            }
        }
    }
}

/// Measure longest homopolymer run length intersecting or immediately adjacent to `pos` in `seq`.
pub fn homopolymer_run_at(seq: &[u8], pos: usize) -> u32 {
    if pos >= seq.len() {
        return 0;
    }
    let check_run = |idx: usize| -> u32 {
        let b = ASCII_NORM[seq[idx] as usize];
        if b == b'N' {
            return 0;
        }
        let mut l = idx;
        while l > 0 && ASCII_NORM[seq[l - 1] as usize] == b {
            l -= 1;
        }
        let mut r = idx + 1;
        while r < seq.len() && ASCII_NORM[seq[r] as usize] == b {
            r += 1;
        }
        (r - l) as u32
    };
    let mut best = check_run(pos);
    if pos + 1 < seq.len() {
        best = best.max(check_run(pos + 1));
    }
    if pos > 0 {
        best = best.max(check_run(pos - 1));
    }
    best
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
            dispatch_clean_w8_swar(seq, 5, k, hb, &mut |m| swar.push(m));
            let mut dq = Vec::new();
            extract_clean_deque(seq, 5, k, 8, hb, &mut |m| dq.push(m));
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
        extract_clean_deque(&seq, 0, 19, 8, 38, &mut |m| dq.push(m));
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
