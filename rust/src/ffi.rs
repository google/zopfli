//! C-compatible FFI bindings for Zopfli.

#![allow(non_camel_case_types)]

use std::cmp;
use std::ffi::c_int;
use std::mem::ManuallyDrop;
use std::ops::{Index, IndexMut};
use std::panic;
use std::process;
use std::ptr;
use std::slice;

use crate::deflate::{deflate, deflate_part, OutBuffer};
use crate::gzip_container::gzip_compress;
use crate::lz77::Lz77StoreView;
use crate::squeeze;
use crate::util::{BlockType, SafeOptions, NUM_D, NUM_LL};
use crate::zlib_container::zlib_compress;

/// C-compatible representation of Zopfli options.
#[repr(C)]
#[derive(Debug, Clone, Copy)]
pub struct CZopfliOptions {
    /// Verbose option.
    pub verbose: c_int,
    /// Verbose more option.
    pub verbose_more: c_int,
    /// Number of iterations.
    pub numiterations: c_int,
    /// Enable block splitting.
    pub blocksplitting: c_int,
    /// Left for backwards compatibility.
    pub blocksplittinglast: c_int,
    /// Maximum blocks.
    pub blocksplittingmax: c_int,
}

impl CZopfliOptions {
    /// Safe converter from C struct to safe Rust Options structure.
    pub fn to_safe(&self) -> SafeOptions {
        SafeOptions {
            verbose: self.verbose != 0,
            verbose_more: self.verbose_more != 0,
            numiterations: cmp::max(0, self.numiterations),
            blocksplitting: self.blocksplitting != 0,
            blocksplittinglast: self.blocksplittinglast != 0,
            blocksplittingmax: cmp::max(0, self.blocksplittingmax),
        }
    }
}

impl Default for CZopfliOptions {
    fn default() -> Self {
        Self {
            verbose: 0,
            verbose_more: 0,
            numiterations: 15,
            blocksplitting: 1,
            blocksplittinglast: 0,
            blocksplittingmax: 15,
        }
    }
}

/// C-compatible representation of output formats.
#[repr(i32)]
#[derive(Debug, Copy, Clone, PartialEq, Eq)]
pub enum CZopfliFormat {
    /// Gzip output format.
    ZOPFLI_FORMAT_GZIP = 0,
    /// Zlib output format.
    ZOPFLI_FORMAT_ZLIB = 1,
    /// Deflate output format.
    ZOPFLI_FORMAT_DEFLATE = 2,
}

/// C-compatible representation of `ZopfliLZ77Store`.
#[repr(C)]
#[derive(Debug, Copy, Clone)]
pub struct CZopfliLZ77Store {
    /// Literal symbols or length values.
    pub litlens: *mut u16,
    /// Distances (0 indicates literal).
    pub dists: *mut u16,
    /// Size of `litlens` and `dists` arrays.
    pub size: libc::size_t,
    /// Reference to the original data.
    pub data: *const u8,
    /// Position in data where each LZ77 command begins.
    pub pos: *mut libc::c_uint,
    /// Cumulative counts of literal/length symbols.
    pub ll_counts: *mut libc::c_uint,
    /// Cumulative counts of distance symbols.
    pub d_counts: *mut libc::c_uint,
}

impl CZopfliLZ77Store {
    /// Borrows the C-compatible `CZopfliLZ77Store` as a safe `Lz77StoreView` without copying.
    ///
    /// # Safety
    ///
    /// When `self.size > 0`:
    /// - `self.litlens` and `self.dists` must be non-null and valid for reads of `self.size`
    ///   elements.
    /// - If non-null, `self.pos` must be valid for reads of `self.size` elements.
    /// - If non-null, `self.ll_counts` and `self.d_counts` must be valid for reads of
    ///   `NUM_LL * self.size.div_ceil(NUM_LL)` and `NUM_D * self.size.div_ceil(NUM_D)` elements,
    ///   respectively.
    /// - Every non-null buffer pointer above must be properly aligned for its element type, point
    ///   to initialized elements within a single allocated object, and have a total byte length
    ///   `count * size_of::<T>() <= isize::MAX` (with the rounded counts not overflowing `usize`).
    /// - All non-null pointed-to buffers must remain live and unmutated for the entire returned
    ///   lifetime `'a`.
    pub unsafe fn as_view<'a>(&self) -> Lz77StoreView<'a> {
        if self.size == 0 {
            return Lz77StoreView::empty();
        }

        // SAFETY: `self.size > 0`; by `as_view`'s `# Safety` contract, `self.litlens` and
        // `self.dists` are non-null, aligned, valid for reads of `self.size` initialized elements
        // within a single allocation (`<= isize::MAX` bytes), and unmutated for `'a`.
        let (litlens, dists) = unsafe {
            (
                slice_from_c_raw_parts(self.litlens, self.size),
                slice_from_c_raw_parts(self.dists, self.size),
            )
        };

        let pos = if !self.pos.is_null() {
            // SAFETY: `self.pos` is non-null (checked above); by `as_view`'s `# Safety` contract
            // it is aligned, valid for reads of `self.size` initialized elements within a single
            // allocation (`<= isize::MAX` bytes), and unmutated for `'a`.
            unsafe { slice_from_c_raw_parts(self.pos, self.size) }
        } else {
            &[]
        };

        let ll_num = NUM_LL;
        let ll_size = ll_num * self.size.div_ceil(ll_num);
        let d_num = NUM_D;
        let d_size = d_num * self.size.div_ceil(d_num);

        let ll_counts = if !self.ll_counts.is_null() && ll_size > 0 {
            // SAFETY: `self.ll_counts` is non-null and `ll_size > 0` (checked above); by
            // `as_view`'s `# Safety` contract it is aligned, valid for reads of `ll_size`
            // initialized elements within a single allocation (`<= isize::MAX` bytes), and
            // unmutated for `'a`.
            unsafe { slice_from_c_raw_parts(self.ll_counts, ll_size) }
        } else {
            &[]
        };

        let d_counts = if !self.d_counts.is_null() && d_size > 0 {
            // SAFETY: `self.d_counts` is non-null and `d_size > 0` (checked above); by
            // `as_view`'s `# Safety` contract it is aligned, valid for reads of `d_size`
            // initialized elements within a single allocation (`<= isize::MAX` bytes), and
            // unmutated for `'a`.
            unsafe { slice_from_c_raw_parts(self.d_counts, d_size) }
        } else {
            &[]
        };

        Lz77StoreView {
            litlens,
            dists,
            pos,
            data: &[],
            ll_counts,
            d_counts,
        }
    }
}

/// A growable buffer wrapper managing C-allocated (`libc::malloc`/`libc::realloc`) memory.
///
/// Note: Does not implement `Drop` to preserve caller-owned memory on early exit or panic;
/// ownership must be explicitly returned to C callers via `into_raw`.
struct CBuffer {
    ptr: *mut u8,
    len: usize,
    capacity: usize,
}

impl CBuffer {
    /// Takes ownership of an existing C-allocated buffer and initialized length.
    ///
    /// # Safety
    ///
    /// The caller must ensure that:
    /// - `ptr` is the base pointer (not an interior pointer) of a live allocation from
    ///   `libc::malloc`, `libc::calloc`, or `libc::realloc` of at least `len` bytes;
    /// - the first `len` bytes at `ptr` are initialized, and `len <= isize::MAX as usize`;
    /// - ownership of the allocation passes to the returned `CBuffer`: nothing else reads,
    ///   writes, or frees it until `into_raw` hands it back.
    unsafe fn from_raw(ptr: *mut u8, len: usize) -> Self {
        // Conservative initial capacity: assumes only `len` bytes are allocated.
        // Any append operation will immediately reallocate to a known power-of-two capacity.
        Self { ptr, len, capacity: len }
    }

    /// Takes ownership of a C caller's output array `(*out, outsize)`.
    ///
    /// If `outsize` is 0, `*out` is not read (it may be uninitialized) and the buffer starts
    /// empty, as in C's `ZOPFLI_APPEND_DATA`, which mallocs a new array when the size is 0.
    /// Returns `None` if `outsize > 0` and `*out` is null.
    ///
    /// # Safety
    ///
    /// If `outsize > 0` and `*out` is non-null, `*out` and `outsize` must satisfy the contract of
    /// [`CBuffer::from_raw`].
    unsafe fn from_c_output(out: &*mut u8, outsize: usize) -> Option<Self> {
        if outsize == 0 {
            return Some(Self { ptr: ptr::null_mut(), len: 0, capacity: 0 });
        }
        if out.is_null() {
            return None;
        }
        // SAFETY: `outsize > 0` and `*out` is non-null (checked above), so the caller guarantees
        // the contract of `from_raw`.
        Some(unsafe { Self::from_raw(*out, outsize) })
    }

    /// Appends slice bytes, reallocating via `libc::realloc` when capacity is exceeded.
    fn extend_from_slice(&mut self, data: &[u8]) {
        if data.is_empty() {
            return;
        }
        let new_len = self.len.checked_add(data.len()).unwrap_or_else(|| process::abort());
        if new_len > self.capacity {
            let new_cap = new_len.checked_next_power_of_two().unwrap_or_else(|| process::abort());
            // SAFETY: `self.ptr` is either null or was allocated via malloc/realloc,
            // and `new_cap > 0`.
            let new_ptr = unsafe {
                if self.len == 0 {
                    libc::malloc(new_cap) as *mut u8
                } else {
                    libc::realloc(self.ptr as *mut libc::c_void, new_cap) as *mut u8
                }
            };
            if new_ptr.is_null() {
                process::abort();
            }
            self.ptr = new_ptr;
            self.capacity = new_cap;
        }
        // SAFETY: `self.ptr` has capacity for `new_len`, source and dest do not overlap.
        unsafe {
            ptr::copy_nonoverlapping(data.as_ptr(), self.ptr.add(self.len), data.len());
        }
        self.len = new_len;
    }

    /// Returns a shared slice of the initialized bytes.
    fn as_slice(&self) -> &[u8] {
        if self.len == 0 || self.ptr.is_null() {
            &[]
        } else {
            // SAFETY: `self.ptr` is valid for reads of `self.len` bytes.
            unsafe { slice::from_raw_parts(self.ptr, self.len) }
        }
    }

    /// Returns a mutable slice of the initialized bytes.
    fn as_mut_slice(&mut self) -> &mut [u8] {
        if self.len == 0 || self.ptr.is_null() {
            &mut []
        } else {
            // SAFETY: `self.ptr` is valid for writes of `self.len` bytes, and `&mut self`
            // is exclusive.
            unsafe { slice::from_raw_parts_mut(self.ptr, self.len) }
        }
    }

    /// Relinquishes ownership back to the C caller pointers.
    fn into_raw(self, out: &mut *mut u8, outsize: &mut libc::size_t) {
        let this = ManuallyDrop::new(self);
        *out = this.ptr;
        *outsize = this.len;
    }
}

impl OutBuffer for CBuffer {
    fn push(&mut self, byte: u8) {
        self.extend_from_slice(&[byte]);
    }

    fn len(&self) -> usize {
        self.len
    }
}

impl Index<usize> for CBuffer {
    type Output = u8;

    fn index(&self, index: usize) -> &u8 {
        &self.as_slice()[index]
    }
}

impl IndexMut<usize> for CBuffer {
    fn index_mut(&mut self, index: usize) -> &mut u8 {
        &mut self.as_mut_slice()[index]
    }
}

/// Initializes Zopfli options with standard default values.
///
/// For C callers:
/// - If `options` is non-null, it must point to a valid, aligned writeable memory region for
///   `CZopfliOptions`.
#[unsafe(no_mangle)]
pub extern "C" fn Rust_ZopfliInitOptions(options: Option<&mut CZopfliOptions>) {
    if let Some(options) = options {
        *options = CZopfliOptions::default();
    }
}

/// Initializes a `CZopfliLZ77Store`.
///
/// For C callers:
/// - If `store` is non-null, it must point to a valid, aligned writeable memory region for
///   `CZopfliLZ77Store`.
#[unsafe(no_mangle)]
pub extern "C" fn Rust_ZopfliInitLZ77Store(
    data: *const u8,
    store: Option<&mut CZopfliLZ77Store>,
) {
    if let Some(store) = store {
        *store = CZopfliLZ77Store {
            litlens: ptr::null_mut(),
            dists: ptr::null_mut(),
            size: 0,
            data,
            pos: ptr::null_mut(),
            ll_counts: ptr::null_mut(),
            d_counts: ptr::null_mut(),
        };
    }
}

/// Frees a pointer allocated via `libc::malloc`/`libc::realloc` and sets it to null.
///
/// # Safety
///
/// If `*ptr` is non-null, it must have been allocated via `libc::malloc`/`realloc`
/// and not yet freed.
unsafe fn free_c_ptr<T>(ptr: &mut *mut T) {
    if !(*ptr).is_null() {
        // SAFETY: `*ptr` was allocated via `libc::malloc`/`realloc` per caller contract.
        unsafe {
            libc::free(*ptr as *mut libc::c_void);
        }
        *ptr = ptr::null_mut();
    }
}

/// Frees internal dynamically allocated memory in a `CZopfliLZ77Store`.
///
/// # Safety
///
/// - `store` must point to a valid `CZopfliLZ77Store` whose internal buffer pointers were
///   allocated via `libc::malloc`/`libc::realloc` (or are null).
/// - The pointers must not have been previously freed.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn Rust_ZopfliCleanLZ77Store(store: Option<&mut CZopfliLZ77Store>) {
    if let Some(store) = store {
        // SAFETY: Pointers were allocated via malloc/realloc per caller contract.
        unsafe {
            free_c_ptr(&mut store.litlens);
            free_c_ptr(&mut store.dists);
            free_c_ptr(&mut store.pos);
            free_c_ptr(&mut store.ll_counts);
            free_c_ptr(&mut store.d_counts);
        }
        store.size = 0;
    }
}

/// Helper to handle safe conversion, raw slice access, and output allocation for compression.
///
/// # Safety
///
/// The caller must uphold the contract of [`Rust_ZopfliCompress`].
#[inline(always)]
unsafe fn compress_helper<F>(
    options: Option<&CZopfliOptions>,
    in_data: *const u8,
    insize: libc::size_t,
    out: Option<&mut *mut u8>,
    outsize: Option<&mut libc::size_t>,
    compress_fn: F,
) where
    F: FnOnce(&SafeOptions, &[u8], &mut CBuffer) -> Result<(), crate::error::Error>
        + std::panic::UnwindSafe,
{
    let (Some(options), Some(out), Some(outsize)) = (options, out, outsize) else {
        return;
    };
    if insize > 0 && in_data.is_null() {
        return;
    }
    // SAFETY: If `*outsize > 0` and `*out` is non-null, the contract of `Rust_ZopfliCompress`
    // makes `*out` the base pointer of a live malloc allocation of at least
    // `*outsize <= isize::MAX` initialized bytes that nothing else accesses during the call.
    let Some(mut c_buffer) = (unsafe { CBuffer::from_c_output(out, *outsize) }) else {
        return;
    };

    // SAFETY: `in_data` is non-null if `insize > 0` (checked above), so the contract of
    // `Rust_ZopfliCompress` makes it point to `insize <= isize::MAX` initialized bytes in one
    // allocation that are not modified during the call.
    let data_slice = unsafe { slice_from_c_raw_parts(in_data, insize) };
    let old_len = c_buffer.len;

    // Appends directly to the caller's buffer, as C does, so that verbose output reports the
    // same sizes. The compressors only append, so on failure truncating to `old_len` restores
    // the original contents.
    let caught = panic::catch_unwind(panic::AssertUnwindSafe(|| {
        compress_fn(&options.to_safe(), data_slice, &mut c_buffer)
    }));
    if !matches!(caught, Ok(Ok(()))) {
        c_buffer.len = old_len;
    }
    // The buffer may have been reallocated even on failure, so always hand it back. If
    // `*outsize` was 0, `*out` is set to null or to a new allocation.
    c_buffer.into_raw(out, outsize);
}

/// Compresses per deflate specification and appends the compressed result to the output.
///
/// # Safety
///
/// This is the contract of every function here that appends to a C output array
/// (`*out`, `*outsize`); the others link to it. The caller must ensure that:
/// - `in_data`: if `insize` is 0, `in_data` is not read. Otherwise, if `in_data` is null, the
///   function returns without writing anything; if not, it points to `insize` initialized
///   bytes in one live allocation, `insize <= isize::MAX as usize`, and these bytes are not
///   modified during the call.
/// - `*out` and `*outsize`, if `out` and `outsize` are `Some` and `*outsize > 0`: if `*out` is
///   null, the function returns without writing anything; if not, `*out` is the base pointer
///   of a live `libc::malloc`, `libc::calloc`, or `libc::realloc` allocation of at least
///   `*outsize` initialized bytes, `*outsize <= isize::MAX as usize`, nothing else accesses or
///   frees that allocation during the call, and it does not overlap `in_data[..insize]`.
/// - If `*outsize` is 0, `*out` may be uninitialized: it is not read.
/// - `options`, `out`, `outsize` (and `bp` for the deflate functions), when `Some`, point to
///   valid values that do not overlap each other, `in_data[..insize]`, or the `*out`
///   allocation.
///
/// If `options`, `out`, or `outsize` is `None`, or on an early return above, nothing is
/// written. Otherwise `*out` and `*outsize` are overwritten with the output array, which the
/// caller owns and must free with `libc::free`. If compression fails (for example, an invalid
/// `output_type`), the array keeps its previous contents; if `*outsize` was 0, `*out` is set
/// to null or to an allocation that the caller must free.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn Rust_ZopfliCompress(
    options: Option<&CZopfliOptions>,
    output_type: libc::c_int,
    in_data: *const u8,
    insize: libc::size_t,
    out: Option<&mut *mut u8>,
    outsize: Option<&mut libc::size_t>,
) {
    let compress_fn = |opts: &SafeOptions, data: &[u8], buffer: &mut CBuffer| {
        match output_type {
            0 => gzip_compress(opts, data, buffer),
            1 => zlib_compress(opts, data, buffer),
            2 => {
                let mut bp = 0u8;
                deflate(
                    opts,
                    BlockType::DynamicTree,
                    /* final_block= */ true,
                    data,
                    &mut bp,
                    buffer,
                )
            }
            _ => Err(crate::error::Error::TooFewMaxBits),
        }
    };

    // SAFETY: The caller upholds the contract above, which is also `compress_helper`'s.
    unsafe {
        compress_helper(options, in_data, insize, out, outsize, compress_fn);
    }
}

/// Compresses the input data into the gzip format and appends it to the output.
///
/// # Safety
///
/// The caller must uphold the contract of [`Rust_ZopfliCompress`].
#[unsafe(no_mangle)]
pub unsafe extern "C" fn Rust_ZopfliGzipCompress(
    options: Option<&CZopfliOptions>,
    in_data: *const u8,
    insize: libc::size_t,
    out: Option<&mut *mut u8>,
    outsize: Option<&mut libc::size_t>,
) {
    // SAFETY: The caller upholds the contract of `Rust_ZopfliCompress`, which is also
    // `compress_helper`'s.
    unsafe {
        compress_helper(options, in_data, insize, out, outsize, gzip_compress);
    }
}

/// Compresses the input data into the zlib format and appends it to the output.
///
/// # Safety
///
/// The caller must uphold the contract of [`Rust_ZopfliCompress`].
#[unsafe(no_mangle)]
pub unsafe extern "C" fn Rust_ZopfliZlibCompress(
    options: Option<&CZopfliOptions>,
    in_data: *const u8,
    insize: libc::size_t,
    out: Option<&mut *mut u8>,
    outsize: Option<&mut libc::size_t>,
) {
    // SAFETY: The caller upholds the contract of `Rust_ZopfliCompress`, which is also
    // `compress_helper`'s.
    unsafe {
        compress_helper(options, in_data, insize, out, outsize, zlib_compress);
    }
}

/// Helper to handle bit-level deflate appending and output buffer reallocation across FFI.
///
/// # Safety
///
/// The caller must uphold the contract of [`Rust_ZopfliDeflate`], with `in_len` as the input
/// length.
#[allow(clippy::too_many_arguments)]
#[inline(always)]
unsafe fn deflate_helper<F>(
    options: Option<&CZopfliOptions>,
    btype: libc::c_int,
    in_data: *const u8,
    in_len: libc::size_t,
    bp: Option<&mut u8>,
    out: Option<&mut *mut u8>,
    outsize: Option<&mut libc::size_t>,
    deflate_fn: F,
) where
    F: FnOnce(
            &SafeOptions,
            BlockType,
            &[u8],
            &mut u8,
            &mut CBuffer,
        ) -> Result<(), crate::error::Error>
        + std::panic::UnwindSafe,
{
    let (Some(options), Some(bp), Some(out), Some(outsize)) = (options, bp, out, outsize) else {
        return;
    };
    if in_len > 0 && in_data.is_null() {
        return;
    }
    // SAFETY: If `*outsize > 0` and `*out` is non-null, the contract of `Rust_ZopfliDeflate`
    // makes `*out` the base pointer of a live malloc allocation of at least
    // `*outsize <= isize::MAX` initialized bytes that nothing else accesses during the call.
    let Some(mut c_buffer) = (unsafe { CBuffer::from_c_output(out, *outsize) }) else {
        return;
    };

    let block_type = match btype {
        0 => BlockType::Uncompressed,
        1 => BlockType::FixedTree,
        _ => BlockType::DynamicTree,
    };

    // SAFETY: `in_data` is non-null if `in_len > 0` (checked above), so the contract of
    // `Rust_ZopfliDeflate` makes it point to `in_len <= isize::MAX` initialized bytes in one
    // allocation that are not modified during the call.
    let in_slice = unsafe { slice_from_c_raw_parts(in_data, in_len) };
    let old_bp = *bp;
    let old_len = c_buffer.len;
    let old_last = c_buffer.as_slice().last().copied();

    let caught = panic::catch_unwind(panic::AssertUnwindSafe(|| -> Result<u8, ()> {
        let safe_opts = options.to_safe();
        let mut local_bp = old_bp;

        let res = deflate_fn(&safe_opts, block_type, in_slice, &mut local_bp, &mut c_buffer);
        if res.is_err() {
            return Err(());
        }

        Ok(local_bp)
    }));

    if let Ok(Ok(new_bp)) = caught {
        *bp = new_bp;
    } else {
        c_buffer.len = old_len;
        if let Some(last_byte) = old_last {
            c_buffer.as_mut_slice()[old_len - 1] = last_byte;
        }
    }
    c_buffer.into_raw(out, outsize);
}

/// Deflates data per the deflate specification and appends the result to the output.
///
/// # Safety
///
/// The caller must uphold the contract of [`Rust_ZopfliCompress`], and if `bp` is `Some`,
/// `*bp` must contain a bit offset in `0..=7`. If `bp` is `None`, nothing is written.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn Rust_ZopfliDeflate(
    options: Option<&CZopfliOptions>,
    btype: libc::c_int,
    final_block: libc::c_int,
    in_data: *const u8,
    insize: libc::size_t,
    bp: Option<&mut u8>,
    out: Option<&mut *mut u8>,
    outsize: Option<&mut libc::size_t>,
) {
    let deflate_fn = |opts: &SafeOptions,
                      bt: BlockType,
                      data: &[u8],
                      local_bp: &mut u8,
                      buffer: &mut CBuffer| {
        deflate(opts, bt, final_block != 0, data, local_bp, buffer)
    };

    // SAFETY: The caller upholds the contract above, which is also `deflate_helper`'s.
    unsafe {
        deflate_helper(options, btype, in_data, insize, bp, out, outsize, deflate_fn);
    }
}

/// Deflates a part of the input data, allowing specification of start and end byte with `instart`
/// and `inend`.
///
/// # Safety
///
/// The caller must uphold the contract of [`Rust_ZopfliCompress`] with `inend` as the input
/// length (`insize`), and if `bp` is `Some`, `*bp` must contain a bit offset in `0..=7`. If
/// `instart > inend` or `bp` is `None`, nothing is written.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn Rust_ZopfliDeflatePart(
    options: Option<&CZopfliOptions>,
    btype: libc::c_int,
    final_block: libc::c_int,
    in_data: *const u8,
    instart: libc::size_t,
    inend: libc::size_t,
    bp: Option<&mut u8>,
    out: Option<&mut *mut u8>,
    outsize: Option<&mut libc::size_t>,
) {
    if instart > inend {
        return;
    }

    let deflate_fn = |opts: &SafeOptions,
                      bt: BlockType,
                      data: &[u8],
                      local_bp: &mut u8,
                      buffer: &mut CBuffer| {
        deflate_part(opts, bt, final_block != 0, data, instart, inend, local_bp, buffer)
    };

    // SAFETY: `instart <= inend` (checked above), and the caller upholds the contract above,
    // which is `deflate_helper`'s with `inend` as the input length.
    unsafe {
        deflate_helper(options, btype, in_data, inend, bp, out, outsize, deflate_fn);
    }
}

/// Calculates block size in bits.
///
/// # Safety
///
/// - If `lz77` is `Some`, its internal buffer pointers must satisfy the safety invariants
///   required by `CZopfliLZ77Store::as_view` for the duration of this call (`litlens` and `dists`
///   valid for reads of `lz77.size` elements; `pos`, `ll_counts`, and `d_counts` either null or
///   valid for reads).
/// - `lstart` and `lend` must satisfy `lstart <= lend <= lz77.size`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn Rust_ZopfliCalculateBlockSize(
    lz77: Option<&CZopfliLZ77Store>,
    lstart: libc::size_t,
    lend: libc::size_t,
    btype: libc::c_int,
) -> libc::c_double {
    let Some(lz77) = lz77 else {
        return 0.0;
    };
    if lstart > lend || lend > lz77.size {
        return 0.0;
    }
    // Like C, any btype other than 0 and 1 is sized as a dynamic block.
    let block_type = match btype {
        0 | 1 => btype,
        _ => 2,
    };
    if block_type == 0 && lstart < lend && lz77.pos.is_null() {
        return 0.0;
    }
    let caught = panic::catch_unwind(panic::AssertUnwindSafe(|| -> f64 {
        // SAFETY: `lz77` satisfies `CZopfliLZ77Store::as_view`'s `# Safety` contract for the
        // duration of this call per the caller contract, and `view` does not escape.
        let view = unsafe { lz77.as_view() };
        squeeze::calculate_block_size(&view, lstart, lend, block_type)
    }));
    caught.unwrap_or(0.0)
}

/// Calculates block size in bits, automatically using the best btype.
///
/// # Safety
///
/// - If `lz77` is `Some`, its internal buffer pointers must satisfy the safety invariants
///   required by `CZopfliLZ77Store::as_view` for the duration of this call (`litlens` and `dists`
///   valid for reads of `lz77.size` elements; `pos`, `ll_counts`, and `d_counts` either null or
///   valid for reads).
/// - `lstart` and `lend` must satisfy `lstart <= lend <= lz77.size`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn Rust_ZopfliCalculateBlockSizeAutoType(
    lz77: Option<&CZopfliLZ77Store>,
    lstart: libc::size_t,
    lend: libc::size_t,
) -> libc::c_double {
    let Some(lz77) = lz77 else {
        return 0.0;
    };
    if lstart > lend || lend > lz77.size {
        return 0.0;
    }
    if lstart < lend && lz77.pos.is_null() {
        return 0.0;
    }
    let caught = panic::catch_unwind(panic::AssertUnwindSafe(|| -> f64 {
        // SAFETY: `lz77` satisfies `CZopfliLZ77Store::as_view`'s `# Safety` contract for the
        // duration of this call per the caller contract, and `view` does not escape.
        let view = unsafe { lz77.as_view() };
        squeeze::calculate_block_size_auto_type(&view, lstart, lend)
    }));
    caught.unwrap_or(0.0)
}

/// Calculates the CRC32 checksum of the provided data buffer.
///
/// # Safety
///
/// `data` must be valid for reads of `size` bytes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn Rust_ZopfliCRC32(data: *const u8, size: libc::size_t) -> libc::c_ulong {
    // SAFETY: `data` validity guaranteed by caller safety contract.
    let slice = unsafe { slice_from_c_raw_parts(data, size) };
    if slice.is_empty() {
        return 0;
    }
    crate::checksum::crc32(slice) as libc::c_ulong
}

/// Calculates the Adler32 checksum of the provided data buffer.
///
/// # Safety
///
/// `data` must be valid for reads of `size` bytes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn Rust_ZopfliAdler32(data: *const u8, size: libc::size_t) -> libc::c_uint {
    // SAFETY: `data` validity guaranteed by caller safety contract.
    let slice = unsafe { slice_from_c_raw_parts(data, size) };
    if slice.is_empty() {
        return 1;
    }
    crate::checksum::adler32(slice) as libc::c_uint
}

/// Frees a buffer previously allocated by Zopfli FFI functions.
///
/// # Safety
///
/// `buffer` must be null or previously allocated by `libc::malloc`/`libc::realloc` and not freed.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn zopfli_free_buffer(buffer: *mut u8) {
    if !buffer.is_null() {
        // SAFETY: `buffer` was allocated via malloc/realloc per caller contract.
        unsafe {
            libc::free(buffer as *mut libc::c_void);
        }
    }
}

/// Helper to create a slice from a raw C pointer and element count.
///
/// Returns an empty slice when `size == 0` (even if `ptr` is null).
/// Panics if `size > 0` and either `ptr` is null or `size * size_of::<T>()` exceeds
/// `isize::MAX as usize` (which aborts when unwinding across `extern "C"`).
///
/// # Safety
///
/// - If `size > 0`, `ptr` must be properly aligned and valid for reads of `size` initialized
///   elements of type `T` within a single allocated object, and remain live and unmutated for
///   `'a`.
/// - If `size > 0` and `ptr` is null, or `size * size_of::<T>()` exceeds `isize::MAX as usize`,
///   this function panics.
pub unsafe fn slice_from_c_raw_parts<'a, T>(ptr: *const T, size: libc::size_t) -> &'a [T] {
    if size == 0 {
        &[]
    } else {
        assert!(
            !ptr.is_null(),
            "slice_from_c_raw_parts: ptr must be non-null when size > 0"
        );
        assert!(
            size.checked_mul(size_of::<T>())
                .is_some_and(|bytes| bytes <= isize::MAX as usize),
            "slice_from_c_raw_parts: total byte size exceeds isize::MAX"
        );
        // SAFETY: `ptr` is non-null (asserted), `size * size_of::<T>() <= isize::MAX` (asserted),
        // and per caller contract `ptr` is aligned and valid for reads of `size` initialized
        // elements within a single allocated object and unmutated for `'a`.
        unsafe { slice::from_raw_parts(ptr, size) }
    }
}
