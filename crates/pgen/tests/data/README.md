# Test data

Made with PLINK v2.0.0-a.6.29 from `example.16bits.bgen` and `example.sample`. These are example
files of the reference BGEN implementation (https://enkre.net/cgi-bin/code/bgen, v1.1.7), under
the Boost Software License; see `../../../bgen/tests/data/LICENSE_1_0.txt`.

```
plink2 --bgen example.16bits.bgen ref-first --sample example.sample --make-pgen --out dosage
plink2 --pfile dosage --make-pgen erase-dosage --out hardcall
plink2 --pfile dosage --export vcf vcf-dosage=DS-force --out dosage_truth
plink2 --pfile hardcall --export vcf --out hardcall_truth
```

`hardcall.pvar`/`.psam` are the same as `dosage.pvar`/`.psam`, so only those are kept.
500 samples, 199 biallelic variants; some genotypes are missing.
