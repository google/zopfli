//! Unit tests for block splitting helpers.

use zopfli_rs::blocksplitter::split_simple;

#[test]
fn test_split_simple_basic() {
    let data = vec![0u8; 1000];
    assert_eq!(split_simple(&data, 0, 1000, 256), vec![0, 256, 512, 768]);
}

#[test]
fn test_split_simple_empty_or_zero_step() {
    let data = vec![0u8; 16];
    assert!(split_simple(&data, 0, 16, 0).is_empty());
    assert!(split_simple(&[], 0, 16, 4).is_empty());
    assert!(split_simple(&data, 8, 8, 4).is_empty());
    assert!(split_simple(&data, 12, 8, 4).is_empty());
}

#[test]
fn test_split_simple_large_step_near_usize_max() {
    let half_range = 1usize << (usize::BITS - 1);
    assert_eq!(split_simple(&[0], 0, usize::MAX, half_range), vec![0, half_range]);
}

#[test]
fn test_split_simple_step_overflowing_from_nonzero_start() {
    assert_eq!(split_simple(&[0, 1, 2], 1, 3, usize::MAX), vec![1]);
}

#[test]
fn test_split_simple_start_near_usize_max() {
    assert_eq!(split_simple(&[0], usize::MAX - 2, usize::MAX, 4), vec![usize::MAX - 2]);
    assert_eq!(split_simple(&[0], usize::MAX - 1, usize::MAX, 1), vec![usize::MAX - 1]);
}
