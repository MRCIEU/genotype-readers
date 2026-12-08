//! Reader for PLINK 2 `.pgen` genotype files, through plink2's pgenlib (vendored, compiled by
//! `build.rs`).
//!
//! Supported: biallelic `.pgen` files in any of pgenlib's storage modes, with or without
//! dosages. Multiallelic files are rejected when opened.
//!
//! ```no_run
//! use pgen::{Codes, PgenFile};
//!
//! let file = PgenFile::open("data.pgen", None)?;   // sample count from the header
//! let mut reader = file.reader()?;                  // one per thread
//! let mut dosage = vec![0.0; file.sample_count() as usize];
//! for v in 0..file.variant_count() {
//!     // ALT dosages; hard calls without a dosage give 0/1/2; missing gives NaN
//!     reader.read_dosages(v, 1, &Codes::counts(f64::NAN), &mut dosage)?;
//! }
//! # Ok::<(), pgen::Error>(())
//! ```
//!
//! A [`PgenFile`] can be shared between threads (`&PgenFile` is `Sync`); each thread makes its
//! own [`Reader`].

use std::ffi::{c_char, CStr, CString};
use std::fmt;
use std::marker::PhantomData;
use std::path::Path;
use std::ptr::NonNull;

mod ffi {
    use std::ffi::{c_char, c_int};

    #[repr(C)]
    pub struct PgenShimFile {
        _private: [u8; 0],
    }
    #[repr(C)]
    pub struct PgenShimReader {
        _private: [u8; 0],
    }

    unsafe extern "C" {
        pub fn pgen_shim_open(path: *const c_char, sample_ct: u32, err: *mut c_char, errlen: usize) -> *mut PgenShimFile;
        pub fn pgen_shim_variant_ct(f: *const PgenShimFile) -> u32;
        pub fn pgen_shim_sample_ct(f: *const PgenShimFile) -> u32;
        pub fn pgen_shim_dosage_present(f: *const PgenShimFile) -> c_int;
        pub fn pgen_shim_hardcall_phase_present(f: *const PgenShimFile) -> c_int;
        pub fn pgen_shim_close(f: *mut PgenShimFile);
        pub fn pgen_shim_reader_new(f: *mut PgenShimFile, err: *mut c_char, errlen: usize) -> *mut PgenShimReader;
        pub fn pgen_shim_reader_free(r: *mut PgenShimReader);
        pub fn pgen_shim_read_dosages(
            r: *mut PgenShimReader,
            variant_idx: u32,
            allele_idx: u32,
            table: *const f64,
            out: *mut f64,
            err: *mut c_char,
            errlen: usize,
        ) -> c_int;
        pub fn pgen_shim_read_hardcalls(
            r: *mut PgenShimReader,
            variant_idx: u32,
            allele_idx: u32,
            table: *const f64,
            out: *mut f64,
            err: *mut c_char,
            errlen: usize,
        ) -> c_int;
    }
}

/// An error from pgenlib or from invalid arguments.
#[derive(Debug, Clone)]
pub struct Error(String);

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}", self.0)
    }
}

impl std::error::Error for Error {}

pub type Result<T> = std::result::Result<T, Error>;

const ERRLEN: usize = 512;

fn err_from(buf: &[c_char; ERRLEN]) -> Error {
    let msg = unsafe { CStr::from_ptr(buf.as_ptr()) }.to_string_lossy().trim().to_string();
    Error(if msg.is_empty() { "unknown pgenlib error".into() } else { msg })
}

/// Values written for hard calls: `count[k]` for k copies of the chosen allele (0, 1, 2), and
/// `missing` for a missing genotype. Laid out as pgenlib's 16-pair lookup table.
///
/// On x86-64, pgenlib reads the table with aligned 16-byte SSE2 loads (its own tables are
/// declared `ALIGNV16`), so it must be 16-byte aligned; an `[f64; 32]` alone is only 8-byte
/// aligned, which crashes with SIGSEGV whenever the table lands on an odd multiple of 8.
#[derive(Clone, Debug)]
#[repr(C, align(16))]
pub struct Codes {
    table: [f64; 32],
}

impl Codes {
    pub fn new(count: [f64; 3], missing: f64) -> Codes {
        // pgenlib's PAIR_TABLE16(a, b, c, d): entry (lo, hi) for every pair of 2-bit codes
        let v = [count[0], count[1], count[2], missing];
        let mut table = [0.0; 32];
        for hi in 0..4 {
            for lo in 0..4 {
                table[2 * (4 * hi + lo)] = v[lo];
                table[2 * (4 * hi + lo) + 1] = v[hi];
            }
        }
        Codes { table }
    }

    /// 0, 1, 2 copies of the chosen allele, and `missing` for missing genotypes.
    pub fn counts(missing: f64) -> Codes {
        Codes::new([0.0, 1.0, 2.0], missing)
    }
}

/// An open `.pgen` file.
pub struct PgenFile {
    ptr: NonNull<ffi::PgenShimFile>,
}

// The file information is read-only after opening; readers keep their own state and file handle.
unsafe impl Send for PgenFile {}
unsafe impl Sync for PgenFile {}

impl PgenFile {
    /// Opens a `.pgen` file. `sample_count` is the number of samples (from the `.psam`); with
    /// `None` it is taken from the file header (the files plink2 writes all have it).
    pub fn open(path: impl AsRef<Path>, sample_count: Option<u32>) -> Result<PgenFile> {
        let p = path.as_ref();
        let c = CString::new(p.to_string_lossy().as_bytes()).map_err(|_| Error("path contains a NUL byte".into()))?;
        let mut err = [0 as c_char; ERRLEN];
        let ptr = unsafe { ffi::pgen_shim_open(c.as_ptr(), sample_count.unwrap_or(u32::MAX), err.as_mut_ptr(), ERRLEN) };
        match NonNull::new(ptr) {
            Some(ptr) => Ok(PgenFile { ptr }),
            None => Err(Error(format!("{}: {}", p.display(), err_from(&err)))),
        }
    }

    pub fn variant_count(&self) -> u32 {
        unsafe { ffi::pgen_shim_variant_ct(self.ptr.as_ptr()) }
    }

    pub fn sample_count(&self) -> u32 {
        unsafe { ffi::pgen_shim_sample_ct(self.ptr.as_ptr()) }
    }

    /// Whether any variant stores dosages (pgenlib's global dosage flag).
    pub fn dosage_present(&self) -> bool {
        unsafe { ffi::pgen_shim_dosage_present(self.ptr.as_ptr()) != 0 }
    }

    /// Whether any variant stores phased hard calls.
    pub fn hardcall_phase_present(&self) -> bool {
        unsafe { ffi::pgen_shim_hardcall_phase_present(self.ptr.as_ptr()) != 0 }
    }

    /// A reader for one thread.
    pub fn reader(&self) -> Result<Reader<'_>> {
        let mut err = [0 as c_char; ERRLEN];
        let ptr = unsafe { ffi::pgen_shim_reader_new(self.ptr.as_ptr(), err.as_mut_ptr(), ERRLEN) };
        match NonNull::new(ptr) {
            Some(ptr) => Ok(Reader { ptr, n: self.sample_count() as usize, _file: PhantomData }),
            None => Err(err_from(&err)),
        }
    }
}

impl Drop for PgenFile {
    fn drop(&mut self) {
        unsafe { ffi::pgen_shim_close(self.ptr.as_ptr()) }
    }
}

/// Reads variants of a [`PgenFile`]; one per thread.
pub struct Reader<'a> {
    ptr: NonNull<ffi::PgenShimReader>,
    n: usize,
    _file: PhantomData<&'a PgenFile>,
}

unsafe impl Send for Reader<'_> {}

impl Reader<'_> {
    fn check(&self, out: &[f64]) -> Result<()> {
        if out.len() != self.n {
            return Err(Error(format!("output has {} entries; the file has {} samples", out.len(), self.n)));
        }
        Ok(())
    }

    /// Dosages of allele `allele` (0 = REF, 1 = ALT) for variant `variant` (0-based), for all
    /// samples: the stored dosage where there is one (a multiple of 1/16384), otherwise the
    /// value `codes` gives for the hard call. pgenlib's PgrGet1D + Dosage16ToDoubles.
    pub fn read_dosages(&mut self, variant: u32, allele: u32, codes: &Codes, out: &mut [f64]) -> Result<()> {
        self.check(out)?;
        let mut err = [0 as c_char; ERRLEN];
        let rc = unsafe {
            ffi::pgen_shim_read_dosages(self.ptr.as_ptr(), variant, allele, codes.table.as_ptr(), out.as_mut_ptr(), err.as_mut_ptr(), ERRLEN)
        };
        if rc != 0 { Err(err_from(&err)) } else { Ok(()) }
    }

    /// Hard calls only (dosages are ignored), as `codes` values. pgenlib's PgrGet1 +
    /// GenoarrLookup16x8bx2.
    pub fn read_hardcalls(&mut self, variant: u32, allele: u32, codes: &Codes, out: &mut [f64]) -> Result<()> {
        self.check(out)?;
        let mut err = [0 as c_char; ERRLEN];
        let rc = unsafe {
            ffi::pgen_shim_read_hardcalls(self.ptr.as_ptr(), variant, allele, codes.table.as_ptr(), out.as_mut_ptr(), err.as_mut_ptr(), ERRLEN)
        };
        if rc != 0 { Err(err_from(&err)) } else { Ok(()) }
    }
}

impl Drop for Reader<'_> {
    fn drop(&mut self) {
        unsafe { ffi::pgen_shim_reader_free(self.ptr.as_ptr()) }
    }
}

#[cfg(test)]
mod tests {
    use super::Codes;

    #[test]
    fn pair_table_layout() {
        // PAIR_TABLE16(a, b, c, d) = {a,a, b,a, c,a, d,a, a,b, b,b, ...}
        let c = Codes::new([10.0, 11.0, 12.0], 13.0);
        assert_eq!(&c.table[..8], &[10.0, 10.0, 11.0, 10.0, 12.0, 10.0, 13.0, 10.0]);
        assert_eq!(&c.table[8..12], &[10.0, 11.0, 11.0, 11.0]);
        assert_eq!(&c.table[30..], &[13.0, 13.0]);
    }

    #[test]
    fn table_is_16_byte_aligned() {
        // pgenlib reads it with aligned SSE2 loads on x86-64; check copies at varied offsets
        struct Padded {
            _pad: u64,
            codes: Codes,
        }
        let c = Codes::counts(f64::NAN);
        let p = Padded { _pad: 0, codes: c.clone() };
        let boxed = vec![c.clone(), c.clone(), c];
        for t in [&p.codes, &boxed[0], &boxed[1], &boxed[2]] {
            assert_eq!(t.table.as_ptr() as usize % 16, 0);
        }
    }
}
