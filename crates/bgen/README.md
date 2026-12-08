# bgen

A Rust reader and writer for [BGEN](https://www.chg.ox.ac.uk/~gav/bgen_format/) genotype files,
the format used for the imputed data of large biobanks.

Supported:
- BGEN v1.2/v1.3 with layout 2: any number of bits per probability (1–32), phased or unphased
  data, ploidy up to 63, any number of alleles, missing samples.
- Uncompressed genotype blocks; zlib-compressed blocks (feature `zlib`, on by default, using
  libdeflate); zstd-compressed blocks (feature `zstd`, on by default).
- Sample identifier blocks, `.sample` files with one or two identifier columns, and `.bgi` index
  files (feature `bgi`, which compiles in SQLite).
- Writing files, with the probability rounding described in the BGEN specification.

Not supported: layout 1 (BGEN v1.1). Opening such a file works, but reading its variants returns
`Error::Unsupported`.

## Use

```rust
use bgen::{BgenReader, GenotypeBuffer, Probabilities};

let reader = BgenReader::open("data.bgen")?;
let mut buf = GenotypeBuffer::new();       // reusable; one per thread
let mut probs = Probabilities::default();
let mut dosage = vec![0.0; reader.n_samples()];
for v in reader.variants() {
    let v = v?;                             // id, rsid, chrom, position, alleles
    let g = reader.read_genotypes(&v, &mut buf)?;
    g.probabilities(&mut probs)?;           // all probabilities, NaN for missing samples
    g.dosages(&mut dosage)?;                // biallelic: expected count of the second allele
}
# Ok::<(), bgen::Error>(())
```

- **Threads:** the reader uses positioned reads, so a `&BgenReader` can be shared between
  threads, each with its own `GenotypeBuffer`.
- **Selected variants:** `BgenReader::variant_at(offset)` reads the variant at an offset, for
  example one from `read_index` (feature `bgi`).
- **Custom fast paths:** `Genotypes::raw_probabilities()` and `ploidy_bytes()` give the decoded
  block's raw bytes, for callers that convert probabilities to dosages with their own
  arithmetic.

## Writing

```rust
use bgen::{BgenWriter, Compression, GenotypeSpec, VariantSpec, WriterOptions};

let mut w = BgenWriter::create("out.bgen", 2, WriterOptions { compression: Compression::Zlib, ..Default::default() })?;
w.write_variant(
    &VariantSpec { id: "snp1", rsid: "rs1", chrom: "1", position: 1000, alleles: &["A", "G"] },
    &GenotypeSpec { ploidy: &[2, 2], missing: &[false, false], phased: false, bits: 8,
                    probabilities: &[0.9, 0.1, 0.0, 0.0, 0.2, 0.8] },
)?;
w.finish()?;
# Ok::<(), bgen::Error>(())
```

## Testing

`tests/` checks the reader against the example files of the reference implementation:
- `example.{1..32}bits.bgen` against `example.gen`;
- `complex.{1..32}bits.bgen` (phased and unphased data, ploidy 1–4, up to 8 alleles) against
  `complex.vcf`;
- `haplotypes.bgen` against `haplotypes.haps`;
- the `.bgi` indexes.

It also checks the writer:
- re-encoding the reference files gives byte-identical probability data at every bit depth and
  with every compression;
- random files round-trip within one quantisation step.

The test files come from the reference BGEN implementation
(https://enkre.net/cgi-bin/code/bgen, v1.1.7), under the Boost Software License; see
`tests/data/LICENSE_1_0.txt`. They are used only by the tests.

## Licence

MIT OR Apache-2.0, at your option. Copyright (c) 2026 The University of Bristol.
