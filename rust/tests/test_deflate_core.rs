//! Unit tests for the DEFLATE stream coding and low-level bit writing engine.

use zopfli_rs::deflate::{deflate, deflate_part};
use zopfli_rs::util::{BlockType, SafeOptions};

#[test]
fn test_deflate_empty_input() {
    let options = SafeOptions::default();
    let mut out = Vec::new();
    let mut bp = 0u8;

    // Deflating an empty input should succeed
    let res = deflate(&options, BlockType::DynamicTree, true, b"", &mut bp, &mut out);
    assert!(res.is_ok());
    // Out size should be > 0 because it writes at least the end-of-block/empty-block sequence
    assert!(!out.is_empty());
}

#[test]
fn test_deflate_uncompressed_basic() {
    let options = SafeOptions::default();
    let mut out = Vec::new();
    let mut bp = 0u8;

    let input = b"Hello DEFLATE uncompressed!";
    let res = deflate(&options, BlockType::Uncompressed, true, input, &mut bp, &mut out);
    assert!(res.is_ok());
    assert!(out.len() > input.len());
}

#[test]
fn test_deflate_fixed_tree_basic() {
    let options = SafeOptions::default();
    let mut out = Vec::new();
    let mut bp = 0u8;

    let input = b"Hello DEFLATE fixed tree! Hello DEFLATE fixed tree! Hello DEFLATE fixed tree!";
    let res = deflate(&options, BlockType::FixedTree, true, input, &mut bp, &mut out);
    assert!(res.is_ok());
    assert!(!out.is_empty());
}

#[test]
fn test_deflate_dynamic_tree_basic() {
    let options = SafeOptions::default();
    let mut out = Vec::new();
    let mut bp = 0u8;

    let input = b"Hello DEFLATE dynamic tree! Repeat Hello DEFLATE dynamic tree! Again and again!";
    let res = deflate(&options, BlockType::DynamicTree, true, input, &mut bp, &mut out);
    assert!(res.is_ok());
    assert!(!out.is_empty());
}

#[test]
fn test_deflate_splits_at_256kib_macroblock() {
    let options = SafeOptions {
        numiterations: 1,
        ..Default::default()
    };
    let input = vec![0x5Au8; 262_145];

    let mut whole_out = Vec::new();
    let mut whole_bp = 0u8;
    deflate(&options, BlockType::Uncompressed, true, &input, &mut whole_bp, &mut whole_out)
        .unwrap();

    let mut split_out = Vec::new();
    let mut split_bp = 0u8;
    deflate_part(
        &options,
        BlockType::Uncompressed,
        false,
        &input,
        0,
        262_144,
        &mut split_bp,
        &mut split_out,
    )
    .unwrap();
    deflate_part(
        &options,
        BlockType::Uncompressed,
        true,
        &input,
        262_144,
        262_145,
        &mut split_bp,
        &mut split_out,
    )
    .unwrap();

    assert_eq!(whole_bp, split_bp);
    assert!(
        whole_out == split_out,
        "deflate output did not match 256 KiB macroblock split (whole_len={}, split_len={})",
        whole_out.len(),
        split_out.len(),
    );
}

#[test]
fn test_deflate_negative_numiterations_runs_no_iteration() {
    let input = b"Hello DEFLATE dynamic tree! Repeat Hello DEFLATE dynamic tree! Again and again!";
    let deflate_with = |numiterations| {
        let options = SafeOptions { numiterations, ..SafeOptions::default() };
        let mut out = Vec::new();
        let mut bp = 0u8;
        deflate(&options, BlockType::DynamicTree, true, input, &mut bp, &mut out).unwrap();
        out
    };
    assert_eq!(deflate_with(-1), deflate_with(0));
}
