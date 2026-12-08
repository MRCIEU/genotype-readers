# genotype-readers

Rust crates for reading genotype files:

- [`pgen`](crates/pgen): a reader for PLINK 2 `.pgen` files, through pgenlib (PLINK 2's own
  `.pgen` library, vendored and compiled in). Needs a C++11 compiler.
- [`bgen`](crates/bgen): a reader and writer for BGEN v1.2/v1.3 (layout 2) files, with
  zlib/zstd-compressed blocks and `.bgi` indexes.

They are not on crates.io; use them as git dependencies:

```toml
[dependencies]
pgen = { git = "https://github.com/MRCIEU/genotype-readers.git" }
bgen = { git = "https://github.com/MRCIEU/genotype-readers.git" }
```

Each crate's README describes its API and tests. Run the tests with `cargo test --workspace --all-features`.

## Licence

The crates' own code is under the MIT License or the Apache License 2.0, at your option
(`LICENSE-MIT`, `LICENSE-APACHE`). Copyright (c) 2026 The University of Bristol.

The `pgen` crate includes pgenlib, which is under the GNU Lesser General Public License, version 3
or later, so the crate as built is under "(MIT OR Apache-2.0) AND LGPL-3.0-or-later". pgenlib is
linked statically: a program that distributes it must let its users relink it with a modified
pgenlib (see `crates/pgen/README.md`). `NOTICE` reproduces the notices of all third-party code.
