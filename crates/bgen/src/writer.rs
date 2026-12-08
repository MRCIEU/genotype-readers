//! Writing BGEN files (v1.2, layout 2).

use crate::error::{Error, Result};
use crate::genotypes::n_genotypes;
use crate::reader::Compression;
use std::fs::File;
use std::io::{BufWriter, Seek, SeekFrom, Write};
use std::path::Path;

/// Options for a new file.
#[derive(Clone, Debug)]
pub struct WriterOptions {
    pub compression: Compression,
    /// Sample identifiers to store in the file (optional; one per sample).
    pub sample_ids: Option<Vec<String>>,
    /// Contents of the header's free data area.
    pub free_data: Vec<u8>,
}

impl Default for WriterOptions {
    fn default() -> Self {
        WriterOptions { compression: Compression::Zlib, sample_ids: None, free_data: Vec::new() }
    }
}

/// A variant's identifying data.
pub struct VariantSpec<'a> {
    pub id: &'a str,
    pub rsid: &'a str,
    pub chrom: &'a str,
    pub position: u32,
    pub alleles: &'a [&'a str],
}

/// Genotype probabilities of one variant, for all samples.
///
/// `probabilities` holds each sample's full distributions (including the last value of each),
/// concatenated in sample order, laid out as [`crate::Genotypes::probabilities`] returns them:
/// for unphased data, C(Z+K−1, K−1) values per sample; for phased data, K values for each of
/// the Z haplotypes. Missing samples contribute their usual number of values, which are ignored.
pub struct GenotypeSpec<'a> {
    pub ploidy: &'a [u8],
    pub missing: &'a [bool],
    pub phased: bool,
    /// Bits per stored probability, 1–32.
    pub bits: u8,
    pub probabilities: &'a [f64],
}

/// Writes a BGEN file. Call [`BgenWriter::finish`] at the end; it writes the variant count
/// into the header.
pub struct BgenWriter<W: Write + Seek> {
    w: W,
    n_samples: u32,
    n_variants: u32,
    compression: Compression,
    packed: Vec<u8>,
    block: Vec<u8>,
    #[cfg(feature = "zlib")]
    deflater: Option<libdeflater::Compressor>,
}

impl BgenWriter<BufWriter<File>> {
    pub fn create(path: impl AsRef<Path>, n_samples: u32, opts: WriterOptions) -> Result<Self> {
        BgenWriter::new(BufWriter::new(File::create(path)?), n_samples, opts)
    }
}

fn len_u16(s: &str, what: &str) -> Result<u16> {
    u16::try_from(s.len()).map_err(|_| Error::Invalid(format!("{what} longer than 65535 bytes")))
}

impl<W: Write + Seek> BgenWriter<W> {
    pub fn new(mut w: W, n_samples: u32, opts: WriterOptions) -> Result<Self> {
        let lh = 20 + opts.free_data.len() as u32;
        let mut sib = Vec::new();
        if let Some(ids) = &opts.sample_ids {
            if ids.len() != n_samples as usize {
                return Err(Error::Invalid("number of sample identifiers differs from n_samples".into()));
            }
            for id in ids {
                sib.extend_from_slice(&len_u16(id, "sample identifier")?.to_le_bytes());
                sib.extend_from_slice(id.as_bytes());
            }
        }
        let lsi = if opts.sample_ids.is_some() { 8 + sib.len() as u32 } else { 0 };
        let comp = match opts.compression {
            Compression::None => 0,
            Compression::Zlib => {
                if !cfg!(feature = "zlib") {
                    return Err(Error::Compression("the `zlib` feature is not enabled".into()));
                }
                1
            }
            Compression::Zstd => {
                if !cfg!(feature = "zstd") {
                    return Err(Error::Compression("the `zstd` feature is not enabled".into()));
                }
                2
            }
        };
        let flags: u32 = comp | (2 << 2) | if opts.sample_ids.is_some() { 1 << 31 } else { 0 };
        w.write_all(&(lh + lsi).to_le_bytes())?;
        w.write_all(&lh.to_le_bytes())?;
        w.write_all(&0u32.to_le_bytes())?; // variant count, filled in by finish()
        w.write_all(&n_samples.to_le_bytes())?;
        w.write_all(b"bgen")?;
        w.write_all(&opts.free_data)?;
        w.write_all(&flags.to_le_bytes())?;
        if opts.sample_ids.is_some() {
            w.write_all(&lsi.to_le_bytes())?;
            w.write_all(&n_samples.to_le_bytes())?;
            w.write_all(&sib)?;
        }
        Ok(BgenWriter {
            w,
            n_samples,
            n_variants: 0,
            compression: opts.compression,
            packed: Vec::new(),
            block: Vec::new(),
            #[cfg(feature = "zlib")]
            deflater: None,
        })
    }

    pub fn write_variant(&mut self, v: &VariantSpec, g: &GenotypeSpec) -> Result<()> {
        let n = self.n_samples as usize;
        let k = v.alleles.len();
        if k < 1 || k > u16::MAX as usize {
            return Err(Error::Invalid("a variant needs between 1 and 65535 alleles".into()));
        }
        if g.ploidy.len() != n || g.missing.len() != n {
            return Err(Error::Invalid("ploidy and missing must have one entry per sample".into()));
        }
        if !(1..=32).contains(&g.bits) {
            return Err(Error::Invalid("bits must be between 1 and 32".into()));
        }
        // genotype block, uncompressed
        let (pmin, pmax) = (g.ploidy.iter().copied().min().unwrap_or(0), g.ploidy.iter().copied().max().unwrap_or(0));
        let mut blk = std::mem::take(&mut self.block);
        blk.clear();
        blk.extend_from_slice(&self.n_samples.to_le_bytes());
        blk.extend_from_slice(&(k as u16).to_le_bytes());
        blk.push(pmin);
        blk.push(pmax);
        for i in 0..n {
            if g.ploidy[i] > 63 {
                return Err(Error::Invalid("ploidy must be at most 63".into()));
            }
            blk.push(g.ploidy[i] | if g.missing[i] { 0x80 } else { 0 });
        }
        blk.push(g.phased as u8);
        blk.push(g.bits);
        self.pack(g, k)?;
        blk.extend_from_slice(&self.packed);

        // variant identifying data
        let mut h = Vec::with_capacity(64);
        for (s, what) in [(v.id, "variant id"), (v.rsid, "rsid"), (v.chrom, "chromosome")] {
            h.extend_from_slice(&len_u16(s, what)?.to_le_bytes());
            h.extend_from_slice(s.as_bytes());
        }
        h.extend_from_slice(&v.position.to_le_bytes());
        h.extend_from_slice(&(k as u16).to_le_bytes());
        for a in v.alleles {
            h.extend_from_slice(&(a.len() as u32).to_le_bytes());
            h.extend_from_slice(a.as_bytes());
        }
        self.w.write_all(&h)?;
        match self.compression {
            Compression::None => {
                self.w.write_all(&(blk.len() as u32).to_le_bytes())?;
                self.w.write_all(&blk)?;
            }
            Compression::Zlib => {
                let c = self.zlib(&blk)?;
                self.w.write_all(&(c.len() as u32 + 4).to_le_bytes())?;
                self.w.write_all(&(blk.len() as u32).to_le_bytes())?;
                self.w.write_all(&c)?;
            }
            Compression::Zstd => {
                let c = zstd_compress(&blk)?;
                self.w.write_all(&(c.len() as u32 + 4).to_le_bytes())?;
                self.w.write_all(&(blk.len() as u32).to_le_bytes())?;
                self.w.write_all(&c)?;
            }
        }
        self.block = blk;
        self.n_variants = self.n_variants.checked_add(1).ok_or_else(|| Error::Invalid("too many variants".into()))?;
        Ok(())
    }

    /// Writes the variant count into the header and returns the underlying writer.
    pub fn finish(mut self) -> Result<W> {
        self.w.flush()?;
        self.w.seek(SeekFrom::Start(8))?;
        self.w.write_all(&self.n_variants.to_le_bytes())?;
        self.w.seek(SeekFrom::End(0))?;
        self.w.flush()?;
        Ok(self.w)
    }

    /// Rounds and bit-packs the probabilities into `self.packed`.
    fn pack(&mut self, g: &GenotypeSpec, k: usize) -> Result<()> {
        let max = ((1u64 << g.bits) - 1) as f64;
        let mut pk = BitPacker { out: std::mem::take(&mut self.packed), acc: 0, nacc: 0 };
        pk.out.clear();
        let mut pos = 0usize;
        let mut ints: Vec<u64> = Vec::new();
        let mut fracs: Vec<(f64, usize)> = Vec::new();
        for i in 0..g.ploidy.len() {
            let z = g.ploidy[i] as usize;
            let (groups, size) = if g.phased { (z, k) } else { (1, n_genotypes(z, k)) };
            for _ in 0..groups {
                let p = g
                    .probabilities
                    .get(pos..pos + size)
                    .ok_or_else(|| Error::Invalid("too few probabilities for the given ploidies".into()))?;
                pos += size;
                if g.missing[i] {
                    for _ in 0..size - 1 {
                        pk.push(0, g.bits);
                    }
                    continue;
                }
                round_distribution(p, max, &mut ints, &mut fracs)?;
                for &v in &ints[..size - 1] {
                    pk.push(v, g.bits);
                }
            }
        }
        if pos != g.probabilities.len() {
            return Err(Error::Invalid("more probabilities than the given ploidies need".into()));
        }
        pk.finish();
        self.packed = pk.out;
        Ok(())
    }

    #[allow(unused_variables)]
    fn zlib(&mut self, data: &[u8]) -> Result<Vec<u8>> {
        #[cfg(feature = "zlib")]
        {
            let c = self
                .deflater
                .get_or_insert_with(|| libdeflater::Compressor::new(libdeflater::CompressionLvl::default()));
            let mut out = vec![0u8; c.zlib_compress_bound(data.len())];
            let n = c.zlib_compress(data, &mut out).map_err(|e| Error::Compression(format!("{e:?}")))?;
            out.truncate(n);
            Ok(out)
        }
        #[cfg(not(feature = "zlib"))]
        Err(Error::Compression("the `zlib` feature is not enabled".into()))
    }
}

#[allow(unused_variables)]
fn zstd_compress(data: &[u8]) -> Result<Vec<u8>> {
    #[cfg(feature = "zstd")]
    {
        zstd::bulk::compress(data, 0).map_err(|e| Error::Compression(e.to_string()))
    }
    #[cfg(not(feature = "zstd"))]
    Err(Error::Compression("the `zstd` feature is not enabled".into()))
}

/// Rounds a probability distribution to integers summing to `max` = 2^bits − 1, as the BGEN
/// specification describes: scale, round down, then add 1 to the entries with the largest
/// fractional parts until the sum is `max`.
pub fn round_distribution(p: &[f64], max: f64, ints: &mut Vec<u64>, fracs: &mut Vec<(f64, usize)>) -> Result<()> {
    let sum: f64 = p.iter().sum();
    if p.iter().any(|&x| !x.is_finite() || x < 0.0) || (sum - 1.0).abs() > 1e-6 {
        return Err(Error::Invalid(format!("probabilities must be non-negative and sum to 1 (got {p:?})")));
    }
    ints.clear();
    fracs.clear();
    let mut total = 0u64;
    for (j, &x) in p.iter().enumerate() {
        let s = x / sum * max;
        let f = s.floor();
        ints.push(f as u64);
        total += f as u64;
        fracs.push((s - f, j));
    }
    let short = (max as u64).saturating_sub(total) as usize;
    fracs.sort_by(|a, b| b.0.total_cmp(&a.0).then(a.1.cmp(&b.1)));
    for &(_, j) in fracs.iter().take(short) {
        ints[j] += 1;
    }
    Ok(())
}

struct BitPacker {
    out: Vec<u8>,
    acc: u64,
    nacc: u32,
}

impl BitPacker {
    #[inline]
    fn push(&mut self, v: u64, bits: u8) {
        self.acc |= v << self.nacc;
        self.nacc += bits as u32;
        while self.nacc >= 8 {
            self.out.push(self.acc as u8);
            self.acc >>= 8;
            self.nacc -= 8;
        }
    }
    fn finish(&mut self) {
        if self.nacc > 0 {
            self.out.push(self.acc as u8);
            self.acc = 0;
            self.nacc = 0;
        }
    }
}
