# CARINA v1.2.0 — Claims, Invariants & Verification

## Scope & Contract

- **Single unified long-read & hybrid engine:** PacBio HiFi, R10.4.1 ONT, noisy ONT, mixed HiFi+ONT, and unlabeled short+long hybrids run through one strand-symmetric, disk-backed copy-number-flow engine with zero technology flags and zero mode switches. Paired-end Illumina short reads run through the 32-shard streaming adaptive multi-k de Bruijn engine (`carina_short_multik.hpp`), with automatic base-mass read-containment fallback whenever long-read contigs do not explain the short-read mass.
- **Zero tuning knobs:** Zero algorithmic CLI flags or Python tuning arguments are exposed. Internal dimensionless and infrastructure constants are inventoried mechanically in `C3_CONSTANT_AUDIT.md` (243 declarations, 8 constants retired in v1.2.0, plus closure of 4 P0 and 4 P1 scalar-pooling / threshold-cliff failure modes).
- **Strictly paired hardware benchmarks:** Every v1.1.0-vs-v1.2.0 comparison ran paired side-by-side on identical 30-vCPU x86_64 Google Spot hardware with hard memory caps (`cap_memory=True`), and HG002 chr1 Trio ran paired on 32-vCPU x86_64 hardware.

## On-Course Invariants & Exits

| Invariant | Condition | Verified Outcome (v1.2.0) |
|---|---|---|
| GCC & Clang `-Werror` + `-ftrivial-auto-var-init=pattern` | Engine + all 9 C++20 unit suites on Linux GCC (OpenMP) and macOS-mode Clang 18 (OpenMP-free) | 10 / 10 GCC PASS, 10 / 10 Clang PASS, 0 warnings |
| Uninitialized-stack live check | All 9 C++20 suites live-run with `-ftrivial-auto-var-init=pattern` + `carina_core` SHA-256 parity | 9 / 9 C++ PASS; bit-exact `carina_core` parity |
| PEP-639 packaging & sdist parity | `python3 -W error -m build --sdist --no-isolation` + `twine check --strict` + byte-exact `src/` parity | PASS (`carina_asm-1.2.0.tar.gz`, 0 byte mismatches) |
| Single-run unpacked-sdist pytest | All 5 test suites (`bam`, `trio`, `v10_contract`, `carina`, `one_number_for_all`) in one clean run | **98 / 98 PASS** |
| Multi-coverage & edge-case robustness (`verify_all8`) | All 4 P0 + 4 P1 fault-class reproducers (paired v1.1.0 vs v1.2.0) | **0 / 8 -> 8 / 8 HEALTHY** |
| Independent multi-plasmid monotone preservation | 100x 1.5-Mb chromosome + 2x (`two7`) and 3x (`three7`) 7x circular plasmids | **3 / 3 circles (`two7`), 4 / 4 circles (`three7`)** (v1.1.0: 1/3, 1/4) |
| 5-class mandatory null suite | Depth skew, read shuffle + all-RC + 50%-RC, thread determinism (1t/4t/8t incl. asymmetric ONT), Trio swap, 3 random-DNA noise scales + chr20 shuffled Hi-C | **5 / 5 PASS** (0 false contigs, 0 flips) |
| Per-read 50% RC on real controls | Independent 50% per-read RC on real HiFi, ONT, hybrid, and Trio datasets | **8 / 8 EXACT** (0 flips) |

## Primary Quantitative Claims (v1.1.0 vs v1.2.0)

1. **Universal peak RAM cut across all 19 paired benchmarks (0 exceptions):** -11% to -75% peak RAM reduction across all 16 non-human/MHC datasets and all 3 human chromosome runs (Illumina PE 3.74x-3.98x less RAM; *S. cerevisiae* ONT 2.05x less; *L. monocytogenes* ONT 1.88x less; *C. elegans* 46.3% less; *E. coli* ONT 43.9% less; HG00733 MHC 38.4% less; chr20 Hi-C 27.1% less; *A. thaliana* 21.8% less; chr20 Trio 20.6% less; chr1 Trio† 19.9% less; *V. cholerae* ONT 17.6% less at 8.66 GiB; *D. melanogaster* 17.2% less).
2. **Base-quality, contiguity, and phasing gains:** *C. elegans* +1.32 QV (59.55 to 60.87), *S. cerevisiae* ONT +0.83 QV (53.79 to 54.62), *D. melanogaster* N50 20.62 to 20.87 Mb & QV 55.83 to 55.95, *P. aeruginosa* Illumina PE contigs -44% (206 to 115) & N50 321.3 to 340.2 kb & QV +0.41, HG002 chr20 Real-Parent Trio QV +0.51 (66.87 to 67.38) & -19.5% wall, HG002 chr20 Real Hi-C rebalanced haplotype lengths from 72.9 / 60.5 Mb to 66.2 / 67.2 Mb (true 67.0 / 66.1 Mb; H1/H2 Hamming 0.577% / 1.443% vs 0.451% / 2.033%, total wrong markers 1,994 to 1,984).
3. **Full 3.1-Gb human HG002 Real-Parent Trio WGS (`e9a4ea0`†, 32 CPUs):** 57.94 / 66.11 Mb collinear-block `asm5` NGA50 (99.58% / 99.08% ref coverage, 11 total `asm5` structural flags genome-wide, 0 MQ20 paternal flags), 0.075% / 0.047% switch, 0.272% / 0.156% Hamming, 67.18 / 69.37 exhaustive read QV (`-f 0`), 61.44 / 61.61 T2T-HG002v1.1 QV (`-l100k`), in 3.22 h at 62.86 GiB peak RAM (1.89x lower than hifiasm 0.25.0's 118.99 GiB).
