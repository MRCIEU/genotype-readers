// C interface to plink2's pgenlib for the `pgen` Rust crate.
//
// One `PgenShimFile` (opened once, shared read-only between threads) and one `PgenShimReader`
// per thread. Decoding follows the pgenlibr wrapper (as bundled with regenie): PgrGet1D and
// Dosage16ToDoubles for dosages, PgrGet1 and GenoarrLookup16x8bx2 for hard calls, with
// genotype codes 0, 1, 2 and missing mapped through a caller-given table.
//
// Copyright (c) 2026 The University of Bristol. MIT OR Apache-2.0 (this file only; pgenlib
// itself is LGPL-3.0-or-later).

#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "pgenlib_read.h"
#include "pgenlib_ffi_support.h"

namespace {

void set_err(char* err, size_t errlen, const char* msg) {
  if (err && errlen) {
    snprintf(err, errlen, "%s", msg);
  }
}

}  // namespace

extern "C" {

struct PgenShimFile {
  plink2::PgenFileInfo info;
  unsigned char* pgfi_alloc;
  uint32_t max_vrec_width;
  uintptr_t pgr_alloc_cacheline_ct;
  char* path;
};

struct PgenShimReader {
  PgenShimFile* file;
  plink2::PgenReader state;
  unsigned char* alloc;
  plink2::PgrSampleSubsetIndex pssi;
  uintptr_t* sample_include;  // unused: the reader always reads all samples
  uintptr_t* genovec;
  uintptr_t* dosage_present;
  uint16_t* dosage_main;
};

// Opens a .pgen file. `sample_ct` is the number of samples (from the .psam), or UINT32_MAX to
// take it from the file header. Only biallelic files are supported, as in regenie.
PgenShimFile* pgen_shim_open(const char* path, uint32_t sample_ct, char* err, size_t errlen) {
  PgenShimFile* f = static_cast<PgenShimFile*>(calloc(1, sizeof(PgenShimFile)));
  if (!f) {
    set_err(err, errlen, "out of memory");
    return nullptr;
  }
  plink2::PreinitPgfi(&f->info);
  plink2::PgenHeaderCtrl header_ctrl;
  uintptr_t pgfi_alloc_cacheline_ct;
  char errstr[plink2::kPglErrstrBufBlen];
  if (plink2::PgfiInitPhase1(path, nullptr, UINT32_MAX, sample_ct, &header_ctrl, &f->info, &pgfi_alloc_cacheline_ct, errstr) != plink2::kPglRetSuccess) {
    set_err(err, errlen, &errstr[7]);  // skip pgenlib's "Error: " prefix
    plink2::PglErr r = plink2::kPglRetSuccess;
    plink2::CleanupPgfi(&f->info, &r);
    free(f);
    return nullptr;
  }
  if (header_ctrl & 0x30) {
    set_err(err, errlen, "the .pgen stores allele counts (multiallelic variants), which are not supported");
    plink2::PglErr r = plink2::kPglRetSuccess;
    plink2::CleanupPgfi(&f->info, &r);
    free(f);
    return nullptr;
  }
  f->info.max_allele_ct = 2;
  if ((header_ctrl & 0xc0) == 0xc0) {
    // explicit nonref flags: pgenlib needs a buffer for them
    const uintptr_t ctl = plink2::DivUp(f->info.raw_variant_ct, plink2::kBitsPerWord);
    f->info.nonref_flags = static_cast<uintptr_t*>(calloc(ctl + 1, sizeof(uintptr_t)));
  }
  if (plink2::cachealigned_malloc(pgfi_alloc_cacheline_ct * plink2::kCacheline, &f->pgfi_alloc)) {
    set_err(err, errlen, "out of memory");
    plink2::PglErr r = plink2::kPglRetSuccess;
    plink2::CleanupPgfi(&f->info, &r);
    free(f->info.nonref_flags);
    free(f);
    return nullptr;
  }
  if (plink2::PgfiInitPhase2(header_ctrl, 1, 0, 0, 0, f->info.raw_variant_ct, &f->max_vrec_width, &f->info, f->pgfi_alloc,
                             &f->pgr_alloc_cacheline_ct, errstr) != plink2::kPglRetSuccess) {
    set_err(err, errlen, &errstr[7]);
    plink2::PglErr r = plink2::kPglRetSuccess;
    plink2::CleanupPgfi(&f->info, &r);
    if (!f->info.vrtypes) plink2::aligned_free(f->pgfi_alloc);
    free(f->info.nonref_flags);
    free(f);
    return nullptr;
  }
  if (f->info.gflags & 4) {
    set_err(err, errlen, "multiallelic variants with phase or dosage information are not supported");
    // fall through to cleanup
    plink2::PglErr r = plink2::kPglRetSuccess;
    plink2::CleanupPgfi(&f->info, &r);
    if (f->info.vrtypes) plink2::aligned_free(f->info.vrtypes);
    free(f->info.nonref_flags);
    free(f);
    return nullptr;
  }
  // PgrInit moves the file info's shared handle into the first reader and clears it, without
  // locking, so readers created at the same time on several threads could share (and both
  // close) one FILE*. Close it here: every reader then opens its own and the file info stays
  // read-only after opening.
  if (f->info.shared_ff) {
    fclose(f->info.shared_ff);
    f->info.shared_ff = nullptr;
  }
  f->path = strdup(path);
  return f;
}

uint32_t pgen_shim_variant_ct(const PgenShimFile* f) { return f->info.raw_variant_ct; }
uint32_t pgen_shim_sample_ct(const PgenShimFile* f) { return f->info.raw_sample_ct; }
int pgen_shim_dosage_present(const PgenShimFile* f) { return (f->info.gflags & plink2::kfPgenGlobalDosagePresent) != 0; }
int pgen_shim_hardcall_phase_present(const PgenShimFile* f) { return (f->info.gflags & plink2::kfPgenGlobalHardcallPhasePresent) != 0; }

void pgen_shim_close(PgenShimFile* f) {
  if (!f) return;
  plink2::PglErr r = plink2::kPglRetSuccess;
  if (f->info.vrtypes) plink2::aligned_free(f->info.vrtypes);
  plink2::CleanupPgfi(&f->info, &r);
  free(f->info.nonref_flags);
  free(f->path);
  free(f);
}

// A reader for one thread. Allocates only what PgrGet1/PgrGet1D need for all samples.
PgenShimReader* pgen_shim_reader_new(PgenShimFile* f, char* err, size_t errlen) {
  PgenShimReader* r = static_cast<PgenShimReader*>(calloc(1, sizeof(PgenShimReader)));
  if (!r) {
    set_err(err, errlen, "out of memory");
    return nullptr;
  }
  r->file = f;
  plink2::PreinitPgr(&r->state);
  plink2::PgrSetFreadBuf(nullptr, &r->state);
  const uint32_t n = f->info.raw_sample_ct;
  const uintptr_t main_bytes = f->pgr_alloc_cacheline_ct * plink2::kCacheline;
  const uintptr_t subset_bytes = plink2::DivUp(n, plink2::kBitsPerVec) * plink2::kBytesPerVec;
  const uintptr_t genovec_bytes = plink2::DivUp(n, plink2::kNypsPerVec) * plink2::kBytesPerVec;
  const uintptr_t dosage_main_bytes = plink2::DivUp(n, (2 * plink2::kInt32PerVec)) * plink2::kBytesPerVec;
  if (plink2::cachealigned_malloc(main_bytes + 2 * subset_bytes + genovec_bytes + dosage_main_bytes, &r->alloc)) {
    set_err(err, errlen, "out of memory");
    free(r);
    return nullptr;
  }
  plink2::PglErr reterr = plink2::PgrInit(f->path, f->max_vrec_width, &f->info, &r->state, r->alloc);
  if (reterr != plink2::kPglRetSuccess) {
    char msg[64];
    snprintf(msg, sizeof msg, "PgrInit() error %d", static_cast<int>(reterr));
    set_err(err, errlen, msg);
    if (!plink2::PgrGetFreadBuf(&r->state)) plink2::aligned_free(r->alloc);
    free(r);
    return nullptr;
  }
  unsigned char* it = &r->alloc[main_bytes];
  r->sample_include = reinterpret_cast<uintptr_t*>(it);
  it += subset_bytes;
  r->dosage_present = reinterpret_cast<uintptr_t*>(it);
  it += subset_bytes;
  r->genovec = reinterpret_cast<uintptr_t*>(it);
  it += genovec_bytes;
  r->dosage_main = reinterpret_cast<uint16_t*>(it);
  plink2::PgrClearSampleSubsetIndex(&r->state, &r->pssi);
  return r;
}

void pgen_shim_reader_free(PgenShimReader* r) {
  if (!r) return;
  plink2::PglErr reterr = plink2::kPglRetSuccess;
  plink2::CleanupPgr(&r->state, &reterr);
  if (plink2::PgrGetFreadBuf(&r->state)) plink2::aligned_free(plink2::PgrGetFreadBuf(&r->state));
  free(r);
}

// Dosages of allele `allele_idx` (1 = ALT) for all samples into `out` (sample_ct doubles):
// pgenlib's PgrGet1D + Dosage16ToDoubles. `table` holds the values for hard-call codes 0, 1, 2
// and missing, as 16 pairs (pgenlib's PAIR_TABLE16 layout; built by the Rust side).
int pgen_shim_read_dosages(PgenShimReader* r, uint32_t variant_idx, uint32_t allele_idx, const double* table, double* out,
                           char* err, size_t errlen) {
  const PgenShimFile* f = r->file;
  if (variant_idx >= f->info.raw_variant_ct) {
    set_err(err, errlen, "variant index out of range");
    return 1;
  }
  uint32_t dosage_ct = 0;
  plink2::PglErr reterr = plink2::PgrGet1D(r->sample_include, r->pssi, f->info.raw_sample_ct, variant_idx, allele_idx, &r->state,
                                           r->genovec, r->dosage_present, r->dosage_main, &dosage_ct);
  if (reterr != plink2::kPglRetSuccess) {
    char msg[64];
    snprintf(msg, sizeof msg, "PgrGet1D() error %d", static_cast<int>(reterr));
    set_err(err, errlen, msg);
    return 1;
  }
  plink2::Dosage16ToDoubles(table, r->genovec, r->dosage_present, r->dosage_main, f->info.raw_sample_ct, dosage_ct, out);
  return 0;
}

// Hard calls (ignoring dosages): PgrGet1 + GenoarrLookup16x8bx2.
int pgen_shim_read_hardcalls(PgenShimReader* r, uint32_t variant_idx, uint32_t allele_idx, const double* table, double* out,
                             char* err, size_t errlen) {
  const PgenShimFile* f = r->file;
  if (variant_idx >= f->info.raw_variant_ct) {
    set_err(err, errlen, "variant index out of range");
    return 1;
  }
  plink2::PglErr reterr =
      plink2::PgrGet1(r->sample_include, r->pssi, f->info.raw_sample_ct, variant_idx, allele_idx, &r->state, r->genovec);
  if (reterr != plink2::kPglRetSuccess) {
    char msg[64];
    snprintf(msg, sizeof msg, "PgrGet1() error %d", static_cast<int>(reterr));
    set_err(err, errlen, msg);
    return 1;
  }
  plink2::GenoarrLookup16x8bx2(r->genovec, table, f->info.raw_sample_ct, out);
  return 0;
}

}  // extern "C"
