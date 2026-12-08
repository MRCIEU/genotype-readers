//! Writer tests: re-encoding the reference example files reproduces their probability bytes
//! exactly, and random data round-trips within one quantisation step.

use bgen::{
    round_distribution, BgenReader, BgenWriter, Compression, GenotypeBuffer, GenotypeSpec, Probabilities, VariantSpec,
    WriterOptions,
};
use std::io::Cursor;
use std::path::PathBuf;

fn data(name: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/data").join(name)
}

fn compressions() -> Vec<Compression> {
    let mut c = vec![Compression::None];
    if cfg!(feature = "zlib") {
        c.push(Compression::Zlib);
    }
    if cfg!(feature = "zstd") {
        c.push(Compression::Zstd);
    }
    c
}

/// Re-encodes every variant of `file` and checks the new file decodes to the same variants,
/// with byte-identical packed probabilities.
fn reencode(file: &str) {
    let r = BgenReader::open(data(file)).unwrap();
    let n = r.n_samples();
    let mut buf = GenotypeBuffer::new();
    let mut pr = Probabilities::default();
    for comp in compressions() {
        let opts = WriterOptions { compression: comp, sample_ids: r.sample_ids().map(|s| s.to_vec()), free_data: vec![] };
        let mut w = BgenWriter::new(Cursor::new(Vec::new()), n as u32, opts).unwrap();
        let mut originals = Vec::new();
        for v in r.variants() {
            let v = v.unwrap();
            let g = r.read_genotypes(&v, &mut buf).unwrap();
            g.probabilities(&mut pr).unwrap();
            let ploidy: Vec<u8> = (0..n).map(|i| g.ploidy(i)).collect();
            let missing: Vec<bool> = (0..n).map(|i| g.is_missing(i)).collect();
            // missing samples decode as NaN; give the writer any valid numbers (they are ignored)
            let probs: Vec<f64> = pr.values.iter().map(|x| if x.is_nan() { 0.0 } else { *x }).collect();
            let alleles: Vec<&str> = v.alleles.iter().map(|s| s.as_str()).collect();
            w.write_variant(
                &VariantSpec { id: &v.id, rsid: &v.rsid, chrom: &v.chrom, position: v.position, alleles: &alleles },
                &GenotypeSpec { ploidy: &ploidy, missing: &missing, phased: g.is_phased(), bits: g.bits(), probabilities: &probs },
            )
            .unwrap();
            originals.push((v.clone(), g.raw_probabilities().to_vec(), g.ploidy_bytes().to_vec(), g.bits(), g.is_phased()));
        }
        let bytes = w.finish().unwrap().into_inner();
        let path = std::env::temp_dir().join(format!("bgen-test-{}-{comp:?}-{}.bgen", std::process::id(), file));
        std::fs::write(&path, &bytes).unwrap();
        let r2 = BgenReader::open(&path).unwrap();
        assert_eq!(r2.header().n_variants as usize, originals.len());
        assert_eq!(r2.header().compression, comp);
        assert_eq!(r2.sample_ids(), r.sample_ids());
        let mut buf2 = GenotypeBuffer::new();
        for (v2, (v, raw, ploidy, bits, phased)) in r2.variants().map(|v| v.unwrap()).zip(&originals) {
            assert_eq!((&v2.id, &v2.rsid, &v2.chrom, v2.position, &v2.alleles), (&v.id, &v.rsid, &v.chrom, v.position, &v.alleles));
            let g2 = r2.read_genotypes(&v2, &mut buf2).unwrap();
            assert_eq!((g2.bits(), g2.is_phased()), (*bits, *phased));
            assert_eq!(g2.ploidy_bytes(), &ploidy[..]);
            assert_eq!(g2.raw_probabilities(), &raw[..], "{file} {comp:?} {}: packed probabilities differ", v.rsid);
        }
        std::fs::remove_file(&path).ok();
    }
}

#[test]
fn reencoding_reference_files_is_byte_identical() {
    reencode("example.8bits.bgen");
    reencode("example.3bits.bgen");
    reencode("haplotypes.bgen");
    for b in 1..=32 {
        reencode(&format!("complex.{b}bits.bgen"));
    }
}

/// Small deterministic generator, so the tests need no extra crates.
struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }
    fn unif(&mut self) -> f64 {
        (self.next() >> 11) as f64 / (1u64 << 53) as f64
    }
    fn below(&mut self, n: u64) -> u64 {
        self.next() % n
    }
}

fn random_distribution(rng: &mut Rng, size: usize) -> Vec<f64> {
    let mut p: Vec<f64> = (0..size).map(|_| rng.unif().powi(3)).collect();
    if rng.below(4) == 0 {
        p.iter_mut().for_each(|x| *x = 0.0);
        let j = rng.below(size as u64) as usize;
        p[j] = 1.0; // a certain call
    }
    let s: f64 = p.iter().sum();
    if s == 0.0 {
        p[0] = 1.0;
        return p;
    }
    p.iter_mut().for_each(|x| *x /= s);
    p
}

#[test]
fn random_data_round_trips() {
    let mut rng = Rng(0x2545F4914F6CDD1D);
    let n = 37;
    for case in 0..60 {
        let bits = [1u8, 2, 3, 7, 8, 12, 16, 24, 31, 32][case % 10];
        let phased = case % 3 == 0;
        let comp = compressions()[case % compressions().len()];
        let mut w = BgenWriter::new(Cursor::new(Vec::new()), n as u32, WriterOptions { compression: comp, ..Default::default() }).unwrap();
        let mut truth = Vec::new();
        for vi in 0..5 {
            let k = 2 + rng.below(3) as usize;
            let ploidy: Vec<u8> = (0..n).map(|_| rng.below(5) as u8).collect();
            let missing: Vec<bool> = (0..n).map(|_| rng.below(10) == 0).collect();
            let mut probs = Vec::new();
            for &z in &ploidy {
                let (groups, size) = if phased { (z as usize, k) } else { (1, bgen::n_genotypes(z as usize, k)) };
                for _ in 0..groups {
                    probs.extend(random_distribution(&mut rng, size));
                }
            }
            let alleles: Vec<String> = (0..k).map(|a| "ACGT"[a % 4..a % 4 + 1].repeat(1 + a / 4)).collect();
            let alleles: Vec<&str> = alleles.iter().map(|s| s.as_str()).collect();
            let name = format!("v{case}_{vi}");
            w.write_variant(
                &VariantSpec { id: &name, rsid: &name, chrom: "7", position: 1000 + vi, alleles: &alleles },
                &GenotypeSpec { ploidy: &ploidy, missing: &missing, phased, bits, probabilities: &probs },
            )
            .unwrap();
            truth.push((ploidy, missing, probs, k));
        }
        let bytes = w.finish().unwrap().into_inner();
        let path = std::env::temp_dir().join(format!("bgen-random-{}-{case}.bgen", std::process::id()));
        std::fs::write(&path, &bytes).unwrap();
        let r = BgenReader::open(&path).unwrap();
        let mut buf = GenotypeBuffer::new();
        let mut pr = Probabilities::default();
        let tol = 1.0 / ((1u64 << bits) - 1) as f64 + 1e-12;
        for (v, (ploidy, missing, probs, k)) in r.variants().map(|v| v.unwrap()).zip(&truth) {
            assert_eq!(v.alleles.len(), *k);
            let g = r.read_genotypes(&v, &mut buf).unwrap();
            assert_eq!(g.is_phased(), phased);
            g.probabilities(&mut pr).unwrap();
            let mut pos = 0;
            for i in 0..n {
                assert_eq!(g.ploidy(i), ploidy[i]);
                assert_eq!(g.is_missing(i), missing[i]);
                let got = pr.sample(i);
                let want = &probs[pos..pos + got.len()];
                pos += got.len();
                for (a, b) in got.iter().zip(want) {
                    if missing[i] {
                        assert!(a.is_nan());
                    } else {
                        assert!((a - b).abs() <= tol * (got.len() as f64), "case {case}: {got:?} vs {want:?}");
                    }
                }
            }
            assert_eq!(pos, probs.len());
        }
        std::fs::remove_file(&path).ok();
    }
}

#[test]
fn rounding_sums_to_max() {
    let mut rng = Rng(42);
    let (mut ints, mut fracs) = (Vec::new(), Vec::new());
    for _ in 0..10_000 {
        let size = 2 + rng.below(8) as usize;
        let p = random_distribution(&mut rng, size);
        for bits in [1u8, 4, 8, 16, 32] {
            let max = ((1u64 << bits) - 1) as f64;
            round_distribution(&p, max, &mut ints, &mut fracs).unwrap();
            assert_eq!(ints.iter().sum::<u64>(), max as u64);
            for (x, &v) in p.iter().zip(ints.iter()) {
                assert!((v as f64 - x * max).abs() < 1.0 + 1e-9);
            }
        }
    }
    assert!(round_distribution(&[0.5, 0.6], 255.0, &mut ints, &mut fracs).is_err());
    assert!(round_distribution(&[-0.1, 1.1], 255.0, &mut ints, &mut fracs).is_err());
}
