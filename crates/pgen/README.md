# pgen

A Rust reader for PLINK 2 `.pgen` genotype files. It wraps pgenlib, PLINK 2's own `.pgen`
library, which is vendored in `pgenlib/` and compiled by `build.rs` with the `cc` crate. You
need a C++11 compiler.

Supported: biallelic `.pgen` files in any of pgenlib's storage modes, hard calls and dosages.
Multiallelic files are rejected when opened.

```rust
use pgen::{Codes, PgenFile};

let file = PgenFile::open("data.pgen", None)?;   // or Some(sample count from the .psam)
let mut reader = file.reader()?;                  // one per thread
let mut dosage = vec![0.0; file.sample_count() as usize];
let codes = Codes::counts(f64::NAN);              // hard calls 0/1/2, missing NaN
for v in 0..file.variant_count() {
    reader.read_dosages(v, 1, &codes, &mut dosage)?;   // ALT dosages
}
# Ok::<(), pgen::Error>(())
```

- **Reading dosages:** `read_dosages` uses pgenlib's `PgrGet1D` and `Dosage16ToDoubles`. Where
  a dosage is stored, it gives that dosage, a multiple of 1/16384. Otherwise it gives the value
  `codes` assigns to the hard call.
- **Reading hard calls:** `read_hardcalls` ignores dosages (`PgrGet1` and
  `GenoarrLookup16x8bx2`).
- **Threads:** a `PgenFile` can be shared between threads, each with its own `Reader`. Each
  reader opens the file itself and allocates only what these two calls need.
- **SIMD:** pgenlib chooses its SIMD instructions at compile time. It uses SSE2 on x86-64 (more
  if the target enables it), and SIMDe's portable versions elsewhere.

`.pvar` and `.psam` files are plain text and are not parsed here.

## Testing

`tests/` reads `.pgen` files that plink2 wrote with and without dosages, and compares the
results with plink2's own VCF export of the same files. It checks:
- dosages;
- hard calls;
- REF dosage = 2 − ALT dosage;
- custom codes;
- readers in several threads;
- errors.

The tests pass on Linux and macOS, on arm64 and on x86-64.

## Licence

- **The Rust code and the C interface** (`shim/`) are under MIT OR Apache-2.0, at your option.
  Copyright (c) 2026 The University of Bristol.
- **pgenlib** (`pgenlib/include`, `pgenlib/pgenlib_ffi_support.*`) is part of PLINK 2.0,
  Copyright (C) 2005-2024 Shaun Purcell and Christopher Chang. It is distributed under the GNU
  Lesser General Public License, version 3 or later; see `pgenlib/COPYING.LESSER` and
  `pgenlib/COPYING`. It was taken unmodified from the copy bundled with regenie v4.1.3.1.
- **SIMDe** (`pgenlib/simde`) is MIT, with parts under CC0-1.0.

The crate as built is therefore under "(MIT OR Apache-2.0) AND LGPL-3.0-or-later". Because pgenlib
is linked statically, a program that distributes it must also let users relink it with a
modified pgenlib, for example by making its own source available.
