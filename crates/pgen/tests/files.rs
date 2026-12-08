//! Tests against .pgen files written by plink2 and plink2's own VCF export of them
//! (tests/data/README.md).

use pgen::{Codes, PgenFile};
use std::path::PathBuf;

fn data(name: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/data").join(name)
}

const MISSING: f64 = -3.0;

/// Per variant, per sample: (hard call as ALT count or MISSING, dosage DS or MISSING).
fn read_vcf(name: &str) -> Vec<Vec<(f64, f64)>> {
    let text = std::fs::read_to_string(data(name)).unwrap();
    text.lines()
        .filter(|l| !l.starts_with('#'))
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            let fmt: Vec<&str> = f[8].split(':').collect();
            let ds_col = fmt.iter().position(|&x| x == "DS");
            f[9..]
                .iter()
                .map(|s| {
                    let parts: Vec<&str> = s.split(':').collect();
                    let gt = match parts[0] {
                        "0/0" | "0|0" => 0.0,
                        "0/1" | "1/0" | "0|1" | "1|0" => 1.0,
                        "1/1" | "1|1" => 2.0,
                        _ => MISSING,
                    };
                    let ds = match ds_col.map(|c| parts[c]) {
                        Some(".") | None => MISSING,
                        Some(x) => x.parse().unwrap(),
                    };
                    (gt, ds)
                })
                .collect()
        })
        .collect()
}

#[test]
fn dosages_match_plink2() {
    let f = PgenFile::open(data("dosage.pgen"), Some(500)).unwrap();
    assert_eq!((f.variant_count(), f.sample_count()), (199, 500));
    assert!(f.dosage_present());
    assert!(!f.hardcall_phase_present());
    let truth = read_vcf("dosage_truth.vcf");
    assert_eq!(truth.len(), 199);
    let mut r = f.reader().unwrap();
    let (mut ds, mut hc, mut refd) = (vec![0.0; 500], vec![0.0; 500], vec![0.0; 500]);
    let codes = Codes::counts(MISSING);
    let mut n_dosage_only = 0;
    for (v, row) in truth.iter().enumerate() {
        let v = v as u32;
        r.read_dosages(v, 1, &codes, &mut ds).unwrap();
        r.read_hardcalls(v, 1, &codes, &mut hc).unwrap();
        r.read_dosages(v, 0, &codes, &mut refd).unwrap();
        for (i, &(gt, want)) in row.iter().enumerate() {
            if want == MISSING {
                assert_eq!(ds[i], MISSING, "variant {v} sample {i}");
            } else {
                // plink2 prints dosages (multiples of 1/16384) to about 5 decimals
                assert!((ds[i] - want).abs() < 5e-5, "variant {v} sample {i}: {} vs {want}", ds[i]);
                assert!((ds[i] + refd[i] - 2.0).abs() < 1e-12, "REF + ALT dosage = 2");
                assert_eq!((ds[i] * 16384.0).round(), ds[i] * 16384.0, "dosage is a multiple of 1/16384");
            }
            assert_eq!(hc[i], gt, "hard call, variant {v} sample {i}");
            n_dosage_only += (gt == MISSING && want != MISSING) as usize;
        }
    }
    assert!(n_dosage_only > 0, "the data has dosages without a hard call");
}

#[test]
fn hardcall_file_matches_plink2() {
    let f = PgenFile::open(data("hardcall.pgen"), None).unwrap();
    assert_eq!((f.variant_count(), f.sample_count()), (199, 500));
    assert!(!f.dosage_present());
    let truth = read_vcf("hardcall_truth.vcf");
    let mut r = f.reader().unwrap();
    let (mut ds, mut hc) = (vec![0.0; 500], vec![0.0; 500]);
    let codes = Codes::counts(MISSING);
    for (v, row) in truth.iter().enumerate() {
        r.read_dosages(v as u32, 1, &codes, &mut ds).unwrap();
        r.read_hardcalls(v as u32, 1, &codes, &mut hc).unwrap();
        for (i, &(gt, _)) in row.iter().enumerate() {
            assert_eq!(hc[i], gt, "variant {v} sample {i}");
            assert_eq!(ds[i], gt, "without dosages, read_dosages gives the hard calls");
        }
    }
}

#[test]
fn custom_codes() {
    let f = PgenFile::open(data("hardcall.pgen"), None).unwrap();
    let mut r = f.reader().unwrap();
    let (mut a, mut b) = (vec![0.0; 500], vec![0.0; 500]);
    r.read_hardcalls(0, 1, &Codes::counts(MISSING), &mut a).unwrap();
    r.read_hardcalls(0, 1, &Codes::new([10.0, 20.0, 30.0], f64::NAN), &mut b).unwrap();
    for i in 0..500 {
        if a[i] == MISSING {
            assert!(b[i].is_nan());
        } else {
            assert_eq!(b[i], 10.0 + 10.0 * a[i]);
        }
    }
}

#[test]
fn readers_in_threads_agree() {
    let f = PgenFile::open(data("dosage.pgen"), None).unwrap();
    let codes = Codes::counts(MISSING);
    let read_all = |f: &PgenFile| {
        let mut r = f.reader().unwrap();
        let mut out = vec![0.0; 500];
        let mut all = Vec::new();
        for v in 0..f.variant_count() {
            r.read_dosages(v, 1, &codes, &mut out).unwrap();
            all.extend_from_slice(&out);
        }
        all
    };
    let want = read_all(&f);
    std::thread::scope(|s| {
        let handles: Vec<_> = (0..4).map(|_| s.spawn(|| read_all(&f))).collect();
        for h in handles {
            assert_eq!(h.join().unwrap(), want);
        }
    });
}

/// Readers created at the same moment on several threads, as the first readers of a freshly opened
/// file: pgenlib's PgrInit hands the file's shared handle to the first reader without locking, so
/// two of them could share (and both close) one FILE*. The shim closes that handle when opening.
#[test]
fn first_readers_created_concurrently() {
    let codes = Codes::counts(MISSING);
    let want = {
        let f = PgenFile::open(data("dosage.pgen"), None).unwrap();
        let mut r = f.reader().unwrap();
        let mut out = vec![0.0; 500];
        let mut all = Vec::new();
        for v in 0..f.variant_count() {
            r.read_dosages(v, 1, &codes, &mut out).unwrap();
            all.extend_from_slice(&out);
        }
        all
    };
    for _ in 0..300 {
        let f = PgenFile::open(data("dosage.pgen"), None).unwrap();
        let start = std::sync::Barrier::new(16);
        std::thread::scope(|s| {
            let handles: Vec<_> = (0..16)
                .map(|_| {
                    s.spawn(|| {
                        start.wait();
                        let mut r = f.reader().unwrap();
                        let mut out = vec![0.0; 500];
                        let mut all = Vec::new();
                        for v in 0..f.variant_count() {
                            r.read_dosages(v, 1, &codes, &mut out).unwrap();
                            all.extend_from_slice(&out);
                        }
                        all
                    })
                })
                .collect();
            for h in handles {
                assert_eq!(h.join().unwrap(), want);
            }
        });
    }
}

#[test]
fn errors() {
    let e = PgenFile::open(data("no-such-file.pgen"), None).err().expect("missing file is an error");
    assert!(e.to_string().contains("no-such-file.pgen"));
    let e = PgenFile::open(data("dosage.pvar"), None).err().expect("a text file is not a .pgen");
    assert!(!e.to_string().is_empty());
    let f = PgenFile::open(data("dosage.pgen"), None).unwrap();
    let mut r = f.reader().unwrap();
    assert!(r.read_dosages(0, 1, &Codes::counts(MISSING), &mut vec![0.0; 499]).is_err());
    assert!(r.read_dosages(199, 1, &Codes::counts(MISSING), &mut vec![0.0; 500]).is_err());
}
