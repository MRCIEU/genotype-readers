//! Compiles the vendored pgenlib (plink2's .pgen library, LGPL-3.0-or-later) and the C shim.
//! pgenlib chooses SIMD instructions at compile time: SSE2 (or more, if the target enables
//! it) on x86-64, and SIMDe's portable versions elsewhere.

fn main() {
    let mut b = cc::Build::new();
    b.cpp(true)
        .std("c++11")
        .include("pgenlib/include")
        .include("pgenlib")
        .include("pgenlib/simde")
        .define("NDEBUG", None)
        .warnings(false)
        .flag_if_supported("-Wno-unused-parameter")
        .flag_if_supported("-Wno-sign-compare")
        .files([
            "pgenlib/include/plink2_base.cc",
            "pgenlib/include/plink2_bits.cc",
            "pgenlib/include/pgenlib_misc.cc",
            "pgenlib/include/pgenlib_read.cc",
            "pgenlib/pgenlib_ffi_support.cpp",
            "shim/pgen_shim.cc",
        ]);
    b.compile("pgenlib");
    println!("cargo:rerun-if-changed=pgenlib");
    println!("cargo:rerun-if-changed=shim");
}
