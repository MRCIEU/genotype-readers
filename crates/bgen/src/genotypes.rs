//! Decoding layout-2 genotype probability data.
//!
//! For each sample the block stores probabilities as `bits`-bit integers (bit-packed, least
//! significant bit first), each divided by 2^bits − 1. The last probability of each
//! distribution is not stored; it is one minus the sum of the others:
//! - unphased data: one distribution over the C(Z+K−1, K−1) unordered genotypes of a sample
//!   with ploidy Z and K alleles, in colexicographic order of the allele counts (for two
//!   alleles: 0, 1, …, Z copies of the second allele);
//! - phased data: one distribution over the K alleles for each of the Z haplotypes.

use crate::error::{format_err, Error, Result};
use crate::reader::Cursor;

/// A decoded view of one variant's genotype data (borrowing a [`crate::GenotypeBuffer`]).
pub struct Genotypes<'a> {
    n_samples: usize,
    n_alleles: usize,
    ploidy_min: u8,
    ploidy_max: u8,
    ploidy: &'a [u8],
    phased: bool,
    bits: u8,
    probs: &'a [u8],
}

/// Probabilities for all samples of a variant: `values[offsets[i]..offsets[i + 1]]` are sample
/// i's, including the last (implied) value of each distribution. Missing samples have NaN.
#[derive(Default, Debug, Clone)]
pub struct Probabilities {
    pub values: Vec<f64>,
    pub offsets: Vec<usize>,
}

impl Probabilities {
    pub fn sample(&self, i: usize) -> &[f64] {
        &self.values[self.offsets[i]..self.offsets[i + 1]]
    }
}

/// Number of unordered genotypes for ploidy `z` and `k` alleles: C(z + k − 1, k − 1).
pub fn n_genotypes(z: usize, k: usize) -> usize {
    let (n, r) = (z + k - 1, k - 1);
    let r = r.min(n - r);
    let mut c: u128 = 1;
    for i in 0..r {
        c = c * (n - i) as u128 / (i + 1) as u128;
    }
    c as usize
}

/// Reads bit-packed little-endian values.
struct BitReader<'a> {
    b: &'a [u8],
    pos: usize, // in bits
}

impl<'a> BitReader<'a> {
    #[inline]
    fn read(&mut self, bits: u8) -> u32 {
        let byte = self.pos >> 3;
        let shift = (self.pos & 7) as u32;
        let mut w = [0u8; 8];
        let end = (byte + 8).min(self.b.len());
        w[..end - byte].copy_from_slice(&self.b[byte..end]);
        let v = (u64::from_le_bytes(w) >> shift) & ((1u64 << bits) - 1);
        self.pos += bits as usize;
        v as u32
    }
}

impl<'a> Genotypes<'a> {
    pub(crate) fn parse(data: &'a [u8], n_samples: u32, n_alleles: usize) -> Result<Genotypes<'a>> {
        let trunc = |_| Error::Format("truncated genotype data".into());
        let mut c = Cursor::new(data);
        let n = c.u32().map_err(trunc)?;
        if n != n_samples {
            return format_err(format!("genotype data has {n} samples, header has {n_samples}"));
        }
        let k = c.u16().map_err(trunc)? as usize;
        if k != n_alleles {
            return format_err(format!("genotype data has {k} alleles, variant has {n_alleles}"));
        }
        let ploidy_min = c.u8().map_err(trunc)?;
        let ploidy_max = c.u8().map_err(trunc)?;
        let ploidy = c.bytes(n as usize).map_err(trunc)?;
        let phased = match c.u8().map_err(trunc)? {
            0 => false,
            1 => true,
            x => return format_err(format!("invalid phased flag {x}")),
        };
        let bits = c.u8().map_err(trunc)?;
        if !(1..=32).contains(&bits) {
            return format_err(format!("invalid number of bits per probability: {bits}"));
        }
        let probs = &data[c.pos..];
        Ok(Genotypes { n_samples: n as usize, n_alleles: k, ploidy_min, ploidy_max, ploidy, phased, bits, probs })
    }

    pub fn n_samples(&self) -> usize {
        self.n_samples
    }
    pub fn n_alleles(&self) -> usize {
        self.n_alleles
    }
    /// Minimum and maximum ploidy, as stated in the block.
    pub fn ploidy_range(&self) -> (u8, u8) {
        (self.ploidy_min, self.ploidy_max)
    }
    pub fn is_phased(&self) -> bool {
        self.phased
    }
    /// Bits per stored probability (1–32).
    pub fn bits(&self) -> u8 {
        self.bits
    }
    /// Ploidy of sample `i`.
    pub fn ploidy(&self, i: usize) -> u8 {
        self.ploidy[i] & 0x3F
    }
    /// Whether sample `i` is missing.
    pub fn is_missing(&self, i: usize) -> bool {
        self.ploidy[i] & 0x80 != 0
    }
    /// The raw ploidy/missingness bytes (bit 7: missing; bits 0–5: ploidy).
    pub fn ploidy_bytes(&self) -> &'a [u8] {
        self.ploidy
    }
    /// The raw bit-packed probability data, for callers with their own fast decoding.
    pub fn raw_probabilities(&self) -> &'a [u8] {
        self.probs
    }

    /// Number of probabilities for sample `i`, including the implied last ones.
    pub fn n_probabilities(&self, i: usize) -> usize {
        let z = self.ploidy(i) as usize;
        if self.phased { z * self.n_alleles } else { n_genotypes(z, self.n_alleles) }
    }

    fn n_stored(&self, i: usize) -> usize {
        let z = self.ploidy(i) as usize;
        if self.phased { z * (self.n_alleles - 1) } else { n_genotypes(z, self.n_alleles) - 1 }
    }

    fn check_length(&self) -> Result<()> {
        let total_bits: usize = (0..self.n_samples).map(|i| self.n_stored(i)).sum::<usize>() * self.bits as usize;
        if self.probs.len() < total_bits.div_ceil(8) {
            return format_err("genotype probability data is shorter than its header implies");
        }
        Ok(())
    }

    /// Decodes all probabilities. The implied last value of each distribution is
    /// 1 − (sum of the stored ones), floored at 0. Missing samples get NaN.
    pub fn probabilities(&self, out: &mut Probabilities) -> Result<()> {
        self.check_length()?;
        let scale = 1.0 / ((1u64 << self.bits) - 1) as f64;
        out.values.clear();
        out.offsets.clear();
        out.offsets.push(0);
        let mut r = BitReader { b: self.probs, pos: 0 };
        let k = self.n_alleles;
        for i in 0..self.n_samples {
            let z = self.ploidy(i) as usize;
            let missing = self.is_missing(i);
            let (groups, stored_per) = if self.phased { (z, k - 1) } else { (1, n_genotypes(z, k) - 1) };
            for _ in 0..groups {
                let mut sum = 0.0;
                for _ in 0..stored_per {
                    let p = r.read(self.bits) as f64 * scale;
                    sum += p;
                    out.values.push(if missing { f64::NAN } else { p });
                }
                out.values.push(if missing { f64::NAN } else { (1.0 - sum).max(0.0) });
            }
            out.offsets.push(out.values.len());
        }
        Ok(())
    }

    /// Expected count of the second allele for each sample of a biallelic variant (any
    /// ploidy, phased or not). Missing samples get NaN. `out` must have one entry per sample.
    pub fn dosages(&self, out: &mut [f64]) -> Result<()> {
        if self.n_alleles != 2 {
            return Err(Error::Invalid(format!("dosages need a biallelic variant (this one has {} alleles)", self.n_alleles)));
        }
        if out.len() != self.n_samples {
            return Err(Error::Invalid("output length differs from the number of samples".into()));
        }
        self.check_length()?;
        let scale = 1.0 / ((1u64 << self.bits) - 1) as f64;
        let mut r = BitReader { b: self.probs, pos: 0 };
        for (i, o) in out.iter_mut().enumerate() {
            let z = self.ploidy(i) as usize;
            let mut d = 0.0;
            if self.phased {
                // one stored value per haplotype: P(first allele); second allele = 1 − that
                for _ in 0..z {
                    let p = r.read(self.bits) as f64 * scale;
                    d += (1.0 - p).max(0.0);
                }
            } else {
                // genotypes 0..z copies of the second allele; the last is implied
                let mut sum = 0.0;
                for j in 0..z {
                    let p = r.read(self.bits) as f64 * scale;
                    sum += p;
                    d += j as f64 * p;
                }
                d += z as f64 * (1.0 - sum).max(0.0);
            }
            *o = if self.is_missing(i) { f64::NAN } else { d };
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn genotype_counts() {
        assert_eq!(n_genotypes(2, 2), 3);
        assert_eq!(n_genotypes(1, 2), 2);
        assert_eq!(n_genotypes(2, 3), 6);
        assert_eq!(n_genotypes(3, 2), 4);
        assert_eq!(n_genotypes(2, 8), 36);
        assert_eq!(n_genotypes(4, 2), 5);
    }

    #[test]
    fn bit_reader() {
        // values 5 (3 bits), 1 (3 bits), 300 (9 bits), packed LSB first
        let v: u64 = 5 | (1 << 3) | (300 << 6);
        let b = v.to_le_bytes();
        let mut r = BitReader { b: &b[..2], pos: 0 };
        assert_eq!(r.read(3), 5);
        assert_eq!(r.read(3), 1);
        assert_eq!(r.read(9), 300);
    }
}
