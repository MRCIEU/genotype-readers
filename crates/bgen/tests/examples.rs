//! Tests against the example files of the reference BGEN implementation (tests/data, from
//! https://enkre.net/cgi-bin/code/bgen, Boost Software License; see tests/data/LICENSE_1_0.txt).

use bgen::{BgenReader, Error, GenotypeBuffer, Probabilities, SampleFile};
use std::path::PathBuf;

fn data(name: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/data").join(name)
}

/// example.gen: chrom snpid rsid pos allele1 allele2, then 3 probabilities per sample.
fn read_gen() -> Vec<(String, String, u32, Vec<String>, Vec<f64>)> {
    std::fs::read_to_string(data("example.gen"))
        .unwrap()
        .lines()
        .map(|l| {
            let f: Vec<&str> = l.split_whitespace().collect();
            let probs = f[6..].iter().map(|x| x.parse::<f64>().unwrap()).collect();
            (f[1].to_string(), f[2].to_string(), f[3].parse().unwrap(), vec![f[4].to_string(), f[5].to_string()], probs)
        })
        .collect()
}

#[test]
fn example_files_match_gen_at_every_bit_depth() {
    let gen_rows = read_gen();
    for bits in [1u8, 2, 3, 5, 8, 11, 16, 23, 32] {
        let r = BgenReader::open(data(&format!("example.{bits}bits.bgen"))).unwrap();
        let n = r.n_samples();
        assert_eq!(n, 500);
        let tol = 1.0 / ((1u64 << bits) - 1) as f64 + 1e-5;
        let mut buf = GenotypeBuffer::new();
        let mut pr = Probabilities::default();
        let mut dos = vec![0.0; n];
        let variants: Vec<_> = r.variants().collect::<Result<_, _>>().unwrap();
        assert_eq!(variants.len(), gen_rows.len(), "{bits} bits");
        for (v, (snpid, rsid, pos, alleles, probs)) in variants.iter().zip(&gen_rows) {
            assert_eq!((&v.id, &v.rsid, v.position, &v.alleles), (snpid, rsid, *pos, alleles));
            let g = r.read_genotypes(v, &mut buf).unwrap();
            assert_eq!(g.bits(), bits);
            assert!(!g.is_phased());
            g.probabilities(&mut pr).unwrap();
            g.dosages(&mut dos).unwrap();
            for i in 0..n {
                let want = &probs[3 * i..3 * i + 3];
                let got = pr.sample(i);
                assert_eq!(got.len(), 3);
                if g.is_missing(i) {
                    assert!(got.iter().all(|x| x.is_nan()) && dos[i].is_nan());
                    assert!(want.iter().all(|&x| x == 0.0), "missing sample with non-zero .gen probabilities");
                    continue;
                }
                // the .gen values do not always sum exactly to 1; the reference writer scales
                // them to sum to 1 before rounding, then stores the first two (the third is
                // implied as 1 − the others)
                let total: f64 = want.iter().sum();
                for j in 0..2 {
                    assert!((got[j] - want[j] / total).abs() <= tol, "{bits} bits, {} sample {i}: {got:?} vs {want:?}", v.rsid);
                }
                assert!((got[2] - (1.0 - got[0] - got[1]).max(0.0)).abs() < 1e-12);
                assert!((dos[i] - (got[1] + 2.0 * got[2])).abs() < 1e-12);
            }
        }
    }
}

/// One VCF sample field from complex.vcf: ploidy, phased, probabilities.
fn parse_vcf_sample(fmt: &str, field: &str) -> (u8, bool, Vec<f64>) {
    let (gt, p) = field.split_once(':').unwrap();
    let phased = fmt.ends_with("HP");
    let ploidy = gt.split(['/', '|']).count() as u8;
    (ploidy, phased, p.split(',').map(|x| x.parse().unwrap()).collect())
}

#[test]
fn complex_files_match_vcf() {
    let vcf = std::fs::read_to_string(data("complex.vcf")).unwrap();
    let rows: Vec<Vec<&str>> = vcf.lines().filter(|l| !l.starts_with('#')).map(|l| l.split('\t').collect()).collect();
    let mut files = vec!["complex.bgen".to_string()];
    files.extend((1..=32).map(|b| format!("complex.{b}bits.bgen")));
    for f in files {
        let r = BgenReader::open(data(&f)).unwrap();
        assert_eq!(r.sample_ids().unwrap(), ["sample_0", "sample_1", "sample_2", "sample_3"]);
        let mut buf = GenotypeBuffer::new();
        let mut pr = Probabilities::default();
        let variants: Vec<_> = r.variants().collect::<Result<_, _>>().unwrap();
        assert_eq!(variants.len(), rows.len(), "{f}");
        for (v, row) in variants.iter().zip(&rows) {
            assert_eq!(v.position, row[1].parse::<u32>().unwrap(), "{f}");
            assert!(row[2].split(',').any(|id| id == v.rsid), "{f}: {} not in {}", v.rsid, row[2]);
            let mut alleles = vec![row[3].to_string()];
            alleles.extend(row[4].split(',').map(String::from));
            assert_eq!(v.alleles, alleles, "{f}");
            let g = r.read_genotypes(v, &mut buf).unwrap();
            g.probabilities(&mut pr).unwrap();
            for i in 0..4 {
                let (ploidy, phased, want) = parse_vcf_sample(row[8], row[9 + i]);
                assert_eq!(g.ploidy(i), ploidy, "{f} {} sample {i}", v.rsid);
                if (0..4).any(|s| g.ploidy(s) > 1) {
                    // for ploidy 1, phased and unphased data are stored identically
                    assert_eq!(g.is_phased(), phased, "{f} {}", v.rsid);
                }
                assert!(!g.is_missing(i));
                let got = pr.sample(i);
                assert_eq!(got.len(), want.len(), "{f} {} sample {i}", v.rsid);
                for (a, b) in got.iter().zip(&want) {
                    assert!((a - b).abs() < 1e-12, "{f} {} sample {i}: {got:?} vs {want:?}", v.rsid);
                }
            }
        }
    }
}

#[test]
fn phased_haplotypes_match_haps() {
    let haps = std::fs::read_to_string(data("haplotypes.haps")).unwrap();
    let r = BgenReader::open(data("haplotypes.bgen")).unwrap();
    let mut buf = GenotypeBuffer::new();
    let mut pr = Probabilities::default();
    let mut dos = vec![0.0; r.n_samples()];
    let variants: Vec<_> = r.variants().collect::<Result<_, _>>().unwrap();
    let lines: Vec<&str> = haps.lines().collect();
    assert_eq!(variants.len(), lines.len());
    for (v, l) in variants.iter().zip(lines) {
        let f: Vec<&str> = l.split_whitespace().collect();
        assert_eq!((v.id.as_str(), v.rsid.as_str()), (f[1], f[2]));
        let h: Vec<u8> = f[6..].iter().map(|x| x.parse().unwrap()).collect();
        let g = r.read_genotypes(v, &mut buf).unwrap();
        assert!(g.is_phased());
        g.probabilities(&mut pr).unwrap();
        g.dosages(&mut dos).unwrap();
        for i in 0..r.n_samples() {
            let want: Vec<f64> = h[2 * i..2 * i + 2].iter().flat_map(|&a| if a == 0 { [1.0, 0.0] } else { [0.0, 1.0] }).collect();
            assert_eq!(pr.sample(i), &want[..], "{} sample {i}", v.rsid);
            assert_eq!(dos[i], (h[2 * i] + h[2 * i + 1]) as f64);
        }
    }
}

#[test]
fn layout_1_is_reported_as_unsupported() {
    let r = BgenReader::open(data("example.v11.bgen")).unwrap();
    assert_eq!(r.header().layout, 1);
    match r.variants().next() {
        Some(Err(Error::Unsupported(_))) => {}
        other => panic!("expected an Unsupported error, got {other:?}"),
    }
}

#[test]
fn sample_files() {
    let s = SampleFile::read(data("example.sample")).unwrap();
    assert_eq!(s.columns[0], "ID_1");
    assert_eq!(s.rows.len(), 500);
    assert_eq!(s.ids().next().unwrap(), ("sample_001", None));
    let s = SampleFile::read(data("complex.sample")).unwrap();
    assert_eq!(s.rows.len(), 4);
}

#[cfg(feature = "bgi")]
#[test]
fn bgi_index_matches_file() {
    for f in ["example.8bits.bgen", "complex.bgen"] {
        let r = BgenReader::open(data(f)).unwrap();
        let idx = bgen::read_index(data(&format!("{f}.bgi"))).unwrap();
        let variants: Vec<_> = r.variants().collect::<Result<_, _>>().unwrap();
        assert_eq!(idx.len(), variants.len(), "{f}");
        for (e, v) in idx.iter().zip(&variants) {
            assert_eq!(e.file_start_position, v.offset, "{f}");
            assert_eq!(e.size_in_bytes, v.next_offset - v.offset, "{f}");
            assert_eq!((e.rsid.as_str(), e.position), (v.rsid.as_str(), v.position), "{f}");
            assert_eq!(r.variant_at(e.file_start_position).unwrap(), *v);
        }
    }
}
