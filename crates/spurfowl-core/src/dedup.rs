//! Single-pass streaming PCR & optical duplicate collapsing backed by `genomics-core::umi`.

pub use genomics_core::umi::{
    extract_umi_hash, paired_fragment_key, single_fragment_key, sum_base_qual, ShardedKeySet,
    UmiMode,
};

/// 256-way sharded streaming PCR/optical duplicate filter.
pub struct StreamingDeduper {
    keys: Option<ShardedKeySet>,
    pub enabled: bool,
    pub total_fragments: u64,
    pub duplicate_fragments: u64,
    pub umi_tagged_fragments: u64,
}

impl StreamingDeduper {
    pub fn new(enabled: bool) -> Self {
        Self {
            keys: if enabled {
                Some(ShardedKeySet::new())
            } else {
                None
            },
            enabled,
            total_fragments: 0,
            duplicate_fragments: 0,
            umi_tagged_fragments: 0,
        }
    }

    /// Test and record a canonical fragment key.
    /// Returns `true` if **unique**, `false` if a **PCR/optical duplicate**.
    #[inline]
    pub fn accept(&mut self, key: u64, has_umi: bool) -> bool {
        self.total_fragments += 1;
        if has_umi {
            self.umi_tagged_fragments += 1;
        }
        let Some(keys) = self.keys.as_mut() else {
            return true;
        };
        if keys.insert(key) {
            true
        } else {
            self.duplicate_fragments += 1;
            false
        }
    }

    /// Record a duplicate already eliminated during in-wave best-BQ selection.
    #[inline]
    pub fn record_skipped_duplicate(&mut self, has_umi: bool) {
        self.total_fragments += 1;
        self.duplicate_fragments += 1;
        if has_umi {
            self.umi_tagged_fragments += 1;
        }
    }

    #[inline]
    pub fn duplicate_rate(&self) -> f64 {
        if self.total_fragments == 0 {
            0.0
        } else {
            self.duplicate_fragments as f64 / self.total_fragments as f64
        }
    }

    pub fn unique_count(&self) -> usize {
        self.keys.as_ref().map_or(0, ShardedKeySet::len)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_umi_extraction() {
        assert_ne!(
            extract_umi_hash(b"@INST:1:FC:1:1101:100:200:ACGTACGT 1:N:0:1", UmiMode::ColonSuffix),
            0
        );
        assert_eq!(
            extract_umi_hash(b"@READ1_TGCATGCA", UmiMode::UnderscoreSuffix),
            extract_umi_hash(b"@READ2 RX:Z:TGCATGCA", UmiMode::HeaderTag)
        );
        assert_eq!(extract_umi_hash(b"@READ1_TGCATGCA", UmiMode::None), 0);
    }

    #[test]
    fn test_streaming_dedup_sharded() {
        let mut d = StreamingDeduper::new(true);
        let k1 = paired_fragment_key(0, 1000, 1250, true, 0);
        let k2 = paired_fragment_key(0, 1000, 1250, true, 0);
        let k3 = paired_fragment_key(0, 1000, 1250, false, 0);
        assert!(d.accept(k1, false));
        assert!(!d.accept(k2, false));
        assert!(d.accept(k3, false));
        assert_eq!(d.total_fragments, 3);
        assert_eq!(d.duplicate_fragments, 1);
        assert_eq!(d.unique_count(), 2);
    }
}
