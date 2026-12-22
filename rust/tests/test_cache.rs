//! Unit tests for Zopfli's longest match cache storage and retrieval operations.

use zopfli_rs::cache::{ZOPFLI_CACHE_LENGTH, ZopfliLongestMatchCache};

#[test]
fn test_cache_init() {
    let blocksize = 100;
    let cache = ZopfliLongestMatchCache::new(blocksize);
    assert_eq!(cache.length.len(), blocksize);
    assert_eq!(cache.dist.len(), blocksize);
    assert_eq!(cache.sublen.len(), 8 * 3 * blocksize);

    for &len in &cache.length {
        assert_eq!(len, 1);
    }
    for &d in &cache.dist {
        assert_eq!(d, 0);
    }
    for &s in &cache.sublen {
        assert_eq!(s, 0);
    }
}

#[test]
fn test_sublen_to_cache_and_back() {
    let blocksize = 10;
    let mut cache = ZopfliLongestMatchCache::new(blocksize);

    // Create a mock sublen array
    // Length is 259.
    let mut sublen = vec![0u16; 259];
    sublen[3] = 10;
    sublen[4] = 10;
    sublen[5] = 15;
    sublen[6] = 20;
    sublen[7] = 20;
    sublen[8] = 20;
    sublen[9] = 25;

    let pos = 2;
    let length = 9;

    cache.sublen_to_cache(&sublen, pos, length);

    assert_eq!(cache.max_cached_sublen(pos, length), 9);

    let mut restored_sublen = vec![0u16; 259];
    cache.cache_to_sublen(pos, length, &mut restored_sublen);

    // In original C Zopfli, the cache recreation loop starts populating sublen from index 0
    // even though the minimum match length is 3. Thus, restored_sublen[0..=2] get filled with
    // the distance of the first cached length (which is 10).
    assert_eq!(restored_sublen[0], 10);
    assert_eq!(restored_sublen[1], 10);
    assert_eq!(restored_sublen[2], 10);

    assert_eq!(restored_sublen[3], 10);
    assert_eq!(restored_sublen[4], 10);
    assert_eq!(restored_sublen[5], 15);
    assert_eq!(restored_sublen[6], 20);
    assert_eq!(restored_sublen[7], 20);
    assert_eq!(restored_sublen[8], 20);
    assert_eq!(restored_sublen[9], 25);
}

#[test]
fn test_sublen_to_cache_wrapping_pos_does_not_corrupt_entry_zero() {
    let mut cache = ZopfliLongestMatchCache::new(2);
    let mut sublen0 = vec![0u16; 259];
    sublen0[3..=6].fill(42);
    cache.sublen_to_cache(&sublen0, 0, 6);
    let entry0_before = cache.sublen[..ZOPFLI_CACHE_LENGTH * 3].to_vec();

    let mut sublen_bad = vec![0u16; 259];
    sublen_bad[3..=9].fill(99);
    // With ZOPFLI_CACHE_LENGTH == 8, `8 * (1 << (usize::BITS - 3))` wraps to 0.
    let wrapping_pos = 1usize << (usize::BITS - 3);
    cache.sublen_to_cache(&sublen_bad, wrapping_pos, 9);

    assert_eq!(&cache.sublen[..ZOPFLI_CACHE_LENGTH * 3], &entry0_before[..]);
}

#[test]
fn test_cache_to_sublen_wrapping_pos_is_noop() {
    let mut cache = ZopfliLongestMatchCache::new(2);
    let mut sublen0 = vec![0u16; 259];
    sublen0[3..=6].fill(42);
    cache.sublen_to_cache(&sublen0, 0, 6);

    let wrapping_pos = 1usize << (usize::BITS - 3);
    let mut restored = vec![0u16; 259];
    cache.cache_to_sublen(wrapping_pos, 6, &mut restored);

    assert!(restored.iter().all(|&dist| dist == 0));
}

#[test]
fn test_max_cached_sublen_wrapping_pos_returns_zero() {
    let mut cache = ZopfliLongestMatchCache::new(2);
    let mut sublen0 = vec![0u16; 259];
    sublen0[3..=6].fill(42);
    cache.sublen_to_cache(&sublen0, 0, 6);

    let wrapping_pos = 1usize << (usize::BITS - 3);
    assert_eq!(cache.max_cached_sublen(wrapping_pos, 6), 0);
}

#[test]
fn test_cache_end_index_overflow_does_not_panic() {
    let mut cache = ZopfliLongestMatchCache::new(2);
    let mut sublen0 = vec![0u16; 259];
    sublen0[3..=6].fill(42);
    cache.sublen_to_cache(&sublen0, 0, 6);
    let entry0_before = cache.sublen[..ZOPFLI_CACHE_LENGTH * 3].to_vec();

    // `entry_start = pos * (ZOPFLI_CACHE_LENGTH * 3)` does not overflow,
    // but `entry_start + ZOPFLI_CACHE_LENGTH * 3` overflows `usize`.
    let near_max_pos = usize::MAX / (ZOPFLI_CACHE_LENGTH * 3);
    let mut sublen_bad = vec![0u16; 259];
    sublen_bad[3..=9].fill(99);
    cache.sublen_to_cache(&sublen_bad, near_max_pos, 9);
    assert_eq!(&cache.sublen[..ZOPFLI_CACHE_LENGTH * 3], &entry0_before[..]);

    assert_eq!(cache.max_cached_sublen(near_max_pos, 6), 0);

    let mut restored = vec![0u16; 259];
    cache.cache_to_sublen(near_max_pos, 6, &mut restored);
    assert!(restored.iter().all(|&dist| dist == 0));
}

#[test]
#[should_panic(expected = "sublen buffer size overflow")]
fn test_cache_new_overflow_panics() {
    let overflowing_blocksize = usize::MAX / (ZOPFLI_CACHE_LENGTH * 3) + 1;
    let _ = ZopfliLongestMatchCache::new(overflowing_blocksize);
}
