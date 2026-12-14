//! L1-friendly open-addressing minimizer seeding and diagonal clustering across `.sidx`
//! padded targets (with inline 1-hit fast path) and competitive decoys, plus paired `R1 ∩ R2`
//! target intersection prioritization before extension.

use crate::index::{MinimizerLookup, MmapIndex, PackedSeedHit};
use crate::seq::{extract_minimizers_into, Minimizer};

const INIT_TABLE_CAP: usize = 64;
const FIB_HASH_U64: u64 = 0x9E37_79B9_7F4A_7C15;
const EMPTY_KEY: u64 = u64::MAX;

/// One ranked candidate `(contig_id, is_rc, diag)` seed cluster.
#[derive(Copy, Clone, Debug)]
pub struct SeedCandidate {
    pub contig_id: u32,
    pub is_rc: bool,
    /// Representative anchor diagonal: `ref_pos as i32 - q_pos_oriented as i32`.
    pub diag: i32,
    /// Number of distinct minimizer hits supporting this cluster.
    pub hit_count: u16,
    /// True if any seed hit in this cluster differed in exact diagonal (suggesting an indel).
    pub has_diag_shift: bool,
    /// True if paired `R1 ∩ R2` intersection confirmed a concordant mate on this chromosome.
    pub pair_boosted: bool,
}

#[derive(Copy, Clone)]
struct TableSlot {
    /// Packed `(contig_id: 24, is_rc: 1, diag_bucket: 32)` or `EMPTY_KEY`.
    key: u64,
    diag_min: i32,
    diag_max: i32,
    hit_count: u16,
    _pad: u16,
}

impl Default for TableSlot {
    fn default() -> Self {
        Self {
            key: EMPTY_KEY,
            diag_min: 0,
            diag_max: 0,
            hit_count: 0,
            _pad: 0,
        }
    }
}

/// L1-resident open-addressed seed-cluster aggregator (zero per-read heap allocations in steady state).
struct OpenSeedTable {
    slots: Vec<TableSlot>,
    used_indices: Vec<u32>,
    cap_mask: usize,
}

impl Default for OpenSeedTable {
    fn default() -> Self {
        Self {
            slots: vec![TableSlot::default(); INIT_TABLE_CAP],
            used_indices: Vec::with_capacity(32),
            cap_mask: INIT_TABLE_CAP - 1,
        }
    }
}

impl OpenSeedTable {
    #[inline]
    fn clear(&mut self) {
        for &idx in &self.used_indices {
            self.slots[idx as usize].key = EMPTY_KEY;
        }
        self.used_indices.clear();
    }

    #[inline]
    fn grow(&mut self) {
        let new_cap = self.slots.len() * 2;
        let new_mask = new_cap - 1;
        let mut new_slots = vec![TableSlot::default(); new_cap];
        let mut new_used = Vec::with_capacity(self.used_indices.len());
        for &old_idx in &self.used_indices {
            let s = self.slots[old_idx as usize];
            let mut h = ((s.key.wrapping_mul(FIB_HASH_U64)) >> 32) as usize & new_mask;
            while new_slots[h].key != EMPTY_KEY {
                h = (h + 1) & new_mask;
            }
            new_slots[h] = s;
            new_used.push(h as u32);
        }
        self.slots = new_slots;
        self.used_indices = new_used;
        self.cap_mask = new_mask;
    }

    #[inline]
    fn insert(&mut self, contig_id: u32, is_rc: bool, diag: i32) {
        // Bucket width = 32 bp (matches ±24 bp Gotoh band cleanly)
        let diag_bucket = ((diag >> 5) as u32) as u64;
        let key = ((contig_id as u64) << 33) | ((is_rc as u64) << 32) | diag_bucket;
        if (self.used_indices.len() + 1) * 2 > self.slots.len() {
            self.grow();
        }
        let mut idx = ((key.wrapping_mul(FIB_HASH_U64)) >> 32) as usize & self.cap_mask;
        loop {
            let slot = &mut self.slots[idx];
            if slot.key == EMPTY_KEY {
                slot.key = key;
                slot.diag_min = diag;
                slot.diag_max = diag;
                slot.hit_count = 1;
                self.used_indices.push(idx as u32);
                return;
            }
            if slot.key == key {
                slot.hit_count = slot.hit_count.saturating_add(1);
                if diag < slot.diag_min {
                    slot.diag_min = diag;
                }
                if diag > slot.diag_max {
                    slot.diag_max = diag;
                }
                return;
            }
            idx = (idx + 1) & self.cap_mask;
        }
    }

    fn drain_ranked(&self, max_candidates: usize, out: &mut Vec<SeedCandidate>) {
        out.clear();
        let mut max_hits = 0u16;
        if self.used_indices.len() > 32 {
            for &idx in &self.used_indices {
                let hc = self.slots[idx as usize].hit_count;
                if hc > max_hits {
                    max_hits = hc;
                }
            }
        }
        let min_keep: u16 = if max_hits >= 5 { 2 } else { 1 };
        out.reserve(self.used_indices.len().min(max_candidates * 2));
        for &idx in &self.used_indices {
            let s = self.slots[idx as usize];
            if s.hit_count < min_keep {
                continue;
            }
            let contig_id = (s.key >> 33) as u32;
            let is_rc = ((s.key >> 32) & 1) != 0;
            let mid_diag = s.diag_min + (s.diag_max - s.diag_min) / 2;
            out.push(SeedCandidate {
                contig_id,
                is_rc,
                diag: mid_diag,
                hit_count: s.hit_count,
                has_diag_shift: s.diag_max != s.diag_min,
                pair_boosted: false,
            });
        }
        // Merge adjacent 32-bp diagonal buckets on the same (contig_id, is_rc) within <= 24 bp
        if out.len() > 1 {
            out.sort_unstable_by_key(|c| (c.contig_id, c.is_rc, c.diag));
            let mut w = 0usize;
            for r in 1..out.len() {
                if out[r].contig_id == out[w].contig_id
                    && out[r].is_rc == out[w].is_rc
                    && (out[r].diag - out[w].diag) <= 24
                {
                    let total = out[w].hit_count.saturating_add(out[r].hit_count);
                    if out[r].hit_count > out[w].hit_count {
                        out[w].diag = out[r].diag;
                    }
                    out[w].hit_count = total;
                    out[w].has_diag_shift = true;
                } else {
                    w += 1;
                    out[w] = out[r];
                }
            }
            out.truncate(w + 1);
        }

        out.sort_unstable_by(|a, b| {
            b.hit_count
                .cmp(&a.hit_count)
                .then_with(|| a.contig_id.cmp(&b.contig_id))
                .then_with(|| a.diag.cmp(&b.diag))
        });
        if out.len() > max_candidates {
            out.truncate(max_candidates);
        }
    }
}

/// Reusable per-thread L1-friendly seeding buffers (zero heap allocation in steady state).
#[derive(Default)]
pub struct SeedScratch {
    pub mins: Vec<Minimizer>,
    table: OpenSeedTable,
    pub target_candidates: Vec<SeedCandidate>,
    pub decoy_candidates: Vec<SeedCandidate>,
    pub saw_decoy_collision: bool,
    pub decoy_collision_hits: u16,
    pub unique_inline_only: bool,
}

impl SeedScratch {
    pub fn clear(&mut self) {
        self.mins.clear();
        self.table.clear();
        self.target_candidates.clear();
        self.decoy_candidates.clear();
        self.saw_decoy_collision = false;
        self.decoy_collision_hits = 0;
        self.unique_inline_only = true;
    }
}

#[inline]
fn record_hit_into_table(
    table: &mut OpenSeedTable,
    p: PackedSeedHit,
    m: Minimizer,
    read_len: i32,
    k: i32,
) {
    let read_is_rc = m.is_rc ^ p.is_rc();
    let q_pos = if !read_is_rc {
        m.pos as i32
    } else {
        read_len - (m.pos as i32) - k
    };
    let diag = (p.local_offset() as i32) - q_pos;
    table.insert(p.contig_id(), read_is_rc, diag);
}

/// Extract minimizers from `fwd_seq` and cluster target seed hits via L1 open-addressing table.
pub fn collect_target_seeds(
    idx: &MmapIndex,
    fwd_seq: &[u8],
    max_candidates: usize,
    scratch: &mut SeedScratch,
) {
    scratch.clear();
    let hdr = idx.header();
    let k = hdr.minimizer_k as usize;
    let w = hdr.minimizer_w as usize;
    let hash_bits = hdr.hash_bits as u32;
    let read_len = fwd_seq.len() as i32;

    if fwd_seq.len() < k {
        return;
    }

    extract_minimizers_into(fwd_seq, k, w, hash_bits, &mut scratch.mins);
    if scratch.mins.is_empty() {
        return;
    }

    let k_i32 = k as i32;
    for &m in &scratch.mins {
        if let Some(lookup) = idx.lookup_target_minimizer(m.hash) {
            if lookup.has_decoy() {
                scratch.saw_decoy_collision = true;
                scratch.decoy_collision_hits = scratch.decoy_collision_hits.saturating_add(1);
            }
            match lookup {
                MinimizerLookup::Inline { hit, .. } => {
                    record_hit_into_table(&mut scratch.table, hit, m, read_len, k_i32);
                }
                MinimizerLookup::Multi { postings, .. } => {
                    scratch.unique_inline_only = false;
                    for &p in postings {
                        record_hit_into_table(&mut scratch.table, p, m, read_len, k_i32);
                    }
                }
            }
        }
    }

    scratch.table.drain_ranked(max_candidates, &mut scratch.target_candidates);
}

/// Prioritize `R1 ∩ R2` concordant target intersections BEFORE expensive extension!
/// Any candidate on `R1` whose `(chrom_id, opposite_strand)` has a mate candidate on `R2`
/// within `max_insert_size + 400 bp` is promoted to the front of both candidate lists.
pub fn boost_paired_target_intersection(
    idx: &MmapIndex,
    s1: &mut SeedScratch,
    s2: &mut SeedScratch,
    max_insert_size: u32,
) {
    if s1.target_candidates.is_empty() || s2.target_candidates.is_empty() {
        return;
    }
    let targets = idx.targets();
    let span_lim = max_insert_size.saturating_add(400);
    let mut any_boost = false;

    for c1 in &mut s1.target_candidates {
        let t1 = &targets[c1.contig_id as usize];
        let pos1 = (t1.padded_start as i64 + c1.diag as i64).max(0) as u32;
        for c2 in &mut s2.target_candidates {
            if c1.is_rc == c2.is_rc {
                continue;
            }
            let t2 = &targets[c2.contig_id as usize];
            if t1.chrom_id != t2.chrom_id {
                continue;
            }
            let pos2 = (t2.padded_start as i64 + c2.diag as i64).max(0) as u32;
            if pos1.abs_diff(pos2) <= span_lim {
                c1.pair_boosted = true;
                c2.pair_boosted = true;
                any_boost = true;
            }
        }
    }

    if any_boost {
        s1.target_candidates.sort_unstable_by(|a, b| {
            b.pair_boosted
                .cmp(&a.pair_boosted)
                .then_with(|| b.hit_count.cmp(&a.hit_count))
                .then_with(|| a.contig_id.cmp(&b.contig_id))
        });
        s2.target_candidates.sort_unstable_by(|a, b| {
            b.pair_boosted
                .cmp(&a.pair_boosted)
                .then_with(|| b.hit_count.cmp(&a.hit_count))
                .then_with(|| a.contig_id.cmp(&b.contig_id))
        });
    }
}

/// Collect and cluster competitive decoy seed hits using the already-extracted `scratch.mins`.
pub fn collect_decoy_seeds(
    idx: &MmapIndex,
    read_len: usize,
    max_candidates: usize,
    scratch: &mut SeedScratch,
) {
    scratch.table.clear();
    scratch.decoy_candidates.clear();
    if idx.decoys().is_empty() || scratch.mins.is_empty() {
        return;
    }
    let k_i32 = idx.header().minimizer_k as i32;
    let rlen = read_len as i32;

    for &m in &scratch.mins {
        if let Some(lookup) = idx.lookup_decoy_minimizer(m.hash) {
            match lookup {
                MinimizerLookup::Inline { hit, .. } => {
                    record_hit_into_table(&mut scratch.table, hit, m, rlen, k_i32);
                }
                MinimizerLookup::Multi { postings, .. } => {
                    for &p in postings {
                        record_hit_into_table(&mut scratch.table, p, m, rlen, k_i32);
                    }
                }
            }
        }
    }

    scratch.table.drain_ranked(max_candidates, &mut scratch.decoy_candidates);
}

/// Prioritize concordant `R1 ∩ R2` decoy pairs (same `decoy_id`, opposite strands, within
/// `max_insert_size + 400 bp`) BEFORE running decoy extension!
pub fn boost_paired_decoy_intersection(
    s1: &mut SeedScratch,
    s2: &mut SeedScratch,
    max_insert_size: u32,
) {
    if s1.decoy_candidates.is_empty() || s2.decoy_candidates.is_empty() {
        return;
    }
    let span_lim = max_insert_size.saturating_add(400);
    let mut any_boost = false;
    for c1 in &mut s1.decoy_candidates {
        for c2 in &mut s2.decoy_candidates {
            if c1.contig_id == c2.contig_id
                && c1.is_rc != c2.is_rc
                && c1.diag.abs_diff(c2.diag) <= span_lim
            {
                c1.pair_boosted = true;
                c2.pair_boosted = true;
                any_boost = true;
            }
        }
    }
    if any_boost {
        s1.decoy_candidates.sort_unstable_by(|a, b| {
            b.pair_boosted
                .cmp(&a.pair_boosted)
                .then_with(|| b.hit_count.cmp(&a.hit_count))
                .then_with(|| a.contig_id.cmp(&b.contig_id))
        });
        s2.decoy_candidates.sort_unstable_by(|a, b| {
            b.pair_boosted
                .cmp(&a.pair_boosted)
                .then_with(|| b.hit_count.cmp(&a.hit_count))
                .then_with(|| a.contig_id.cmp(&b.contig_id))
        });
    }
}
