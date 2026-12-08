//! Reader and writer for [BGEN](https://www.chg.ox.ac.uk/~gav/bgen_format/) genotype files.
//!
//! Supported: BGEN v1.2/v1.3 with layout 2 — any number of bits per probability (1–32),
//! phased or unphased data, any ploidy (up to 63), any number of alleles, missing samples,
//! uncompressed, zlib-compressed (feature `zlib`, using libdeflate) or zstd-compressed (feature
//! `zstd`) genotype blocks, sample identifier blocks, `.sample` files, and `.bgi` index files
//! (feature `bgi`). Layout 1 (BGEN v1.1) is not supported.
//!
//! ```no_run
//! use bgen::{BgenReader, GenotypeBuffer};
//!
//! let reader = BgenReader::open("example.bgen")?;
//! let mut buf = GenotypeBuffer::new();
//! let mut dosage = vec![0.0; reader.n_samples()];
//! for v in reader.variants() {
//!     let v = v?;
//!     let g = reader.read_genotypes(&v, &mut buf)?;
//!     g.dosages(&mut dosage)?; // expected count of the second allele
//!     println!("{} {}:{} mean dosage {}", v.rsid, v.chrom, v.position,
//!              dosage.iter().filter(|d| !d.is_nan()).sum::<f64>() / dosage.len() as f64);
//! }
//! # Ok::<(), bgen::Error>(())
//! ```
//!
//! The reader uses positioned reads, so one `&BgenReader` can be shared between threads, each
//! with its own [`GenotypeBuffer`].

mod error;
mod genotypes;
#[cfg(feature = "bgi")]
mod index;
mod reader;
mod sample;
mod writer;

pub use error::{Error, Result};
pub use genotypes::{n_genotypes, Genotypes, Probabilities};
#[cfg(feature = "bgi")]
pub use index::{read_index, IndexEntry};
pub use reader::{BgenReader, Compression, GenotypeBuffer, Header, Variant, Variants};
pub use sample::SampleFile;
pub use writer::{round_distribution, BgenWriter, GenotypeSpec, VariantSpec, WriterOptions};
