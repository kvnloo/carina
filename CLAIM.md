# CARINA v1.3.0 Scientific Claim & Provenance

CARINA (`carina-asm==1.3.0`) is a zero-tuning-knob C++20/OpenMP genome assembler unifying PacBio HiFi, Oxford Nanopore (simplex/R10.4), Illumina paired-end short reads, hybrid long+short, parental Trio, and Hi-C diploid phasing under one executable (`carina assemble`).

## Headline Verified Gains Over `v1.2.0` (`533ed1b3`)
- **5.15x–5.19x faster high-depth 675x ONT & hybrid assembly (1.23x–1.67x faster across other ONT sets) at up to 2.23x lower RAM:**
  - *V. cholerae* 675x ONT: **1633.3 s -> 317.0 s** (5.15x faster), peak RAM **8.61 -> 4.34 GiB** (1.95x below Flye's 8.46 GiB).
  - *V. cholerae* 675x Hybrid: **1624.8 s -> 312.8 s** (5.19x faster), peak RAM **8.80 -> 4.60 GiB**, QV **27.01 -> 30.25** (`50%`-RC bit-exact).
  - *S. cerevisiae* ONT: **383.9 s -> 232.1 s** (1.65x faster), peak RAM **3.46 -> 1.55 GiB** (2.23x lower than `v1.2.0` and 4.5x lower than `v1.1.0`).
  - Human HG002 chr20 1-flowcell ONT (3.51 Gb, unpaired v1.3.0 capability; exceeded 3,600 s in earlier v1.2.0 profiling; unphased ONT-only with 26% / 24% wrong-parent markers): completes in **754.7 s** at **7.02 GiB** (`pri/h1 NG50 34.09 / 33.41 Mb`, `h2 N50 12.46 Mb`, **0 false joins (100 kb rule)**, `99.46%` diploid k-mer completeness, `25.25` T2T 31-mer QV).
- **1.11x–2.06x faster eukaryotic & human diploid HiFi assembly:**
  - *D. melanogaster* F1 HiFi: **1175.9 s -> 672.4 s** (1.75x faster), Primary N50 **20.87 -> 21.68 Mb**.
  - *C. elegans* HiFi: **422.7 s -> 316.6 s** (1.33x faster), peak RAM **3.80 -> 3.56 GiB**, Primary N50 **10.40 -> 11.29 Mb**, QV **60.89**.
  - *A. thaliana* Revio HiFi: **616.1 s -> 444.9 s** (1.38x faster), peak RAM **4.50 -> 4.43 GiB**, **95 -> 92** contigs, QV **58.31**.
  - Human HG002 chr20 Real-Parent Trio: **412.3 s -> 200.2 s** (2.06x faster), peak RAM **2.88 -> 2.85 GiB**, H1 switch `0.1333% -> 0.1229%`, H1 Hamming `0.0842% -> 0.0733%`, `4/4` `50%`-RC bit-exact.
  - Human HG002 chr20 Real Hi-C (matched 30-vCPU): **213.8 s -> 161.9 s** (1.32x faster), peak RAM **2.09 -> 2.06 GiB**, balanced `66.24 / 67.20 Mb` across 100%, 50%, and 25% depths, improving ALL 4 `W/H` phasing metrics (`W 0.1699% / 0.1952%`, `H 0.5613% / 1.4346%`), with `3/3` `4/4` bit-exact shuffled-mate nulls.
  - Human HG002 chr1 Real-Parent Trio (250 Mb, separate 32-CPU cloud containers; an earlier pre-v1.2.0 build ran in 848.8 s, 1.13x): **1092.5 s -> 754.1 s** (1.45x faster), **0 paternal `asm5` structural flags** (`0/0/0`), Read QV **63.23 -> 63.55**.
- **Pure Illumina PE RAM cut a further 29%–38% (`2.30 / 1.82 GiB`, 5.6x–6.0x lower than `v1.1.0`):** *V. cholerae* PE contigs reduced **682 -> 449** (-34%) and QV raised **30.46 -> 32.94**.
- **Guaranteed Finite `CopyFlowModel` Convergence:** Eliminated the 2-cycle stall on high-depth chromosomes beside 1x foreign ONT contamination (100x 1.5 Mb chromosome + 1x 6 Mb foreign ONT yields an exact 1,500,000 bp circular chromosome with 0 base errors plus 121 kb in 2 small foreign contigs, finishing in **18.26 s** at **1.56 GiB** on 30 threads and 303 s on 2 threads vs `v1.2.0` not finishing within 1,500 s on 2 threads).
- **Zero Regressions Across Hardening & Null Suites:** `8/8` structural fault classes healthy, `10/10` C++20 suites compiled with `-ftrivial-auto-var-init=pattern`, incl. `441/441` parallel `gz_reader`, `ASan+UBSan` clean, `11/11` GCC & Clang 18 `-Wall -Wextra -Werror`, `98/98` unpacked-sdist `pytest`, `5/5` mandatory null classes (0 false contigs), `8/8` real `50%`-RC bit-exact, `1t == 4t == 8t` bit-exact on ONT & HiFi.

## Honest Accepted Tradeoffs vs `v1.2.0`
- On *V. cholerae* 675x ONT (multiplexed 675x ONT containing cross-barcode foreign molecules), canonical 192x thinning + monotone replicon preservation yields 12 contigs (N50 3.03 Mb, whole-file `-f 0` QV 31.82 vs 8 contigs / QV 43.18) while cutting runtime 5.15x (`1,633 -> 317 s`) and RAM 2.0x (`8.61 -> 4.34 GiB`).
- On *D. melanogaster* F1 HiFi, RAM rises modestly (`6.41 -> 7.48 GiB`) and `-f 0` QV shifts `-0.61` (`55.95 -> 55.34`) while wall time drops 1.75x (`1,176 -> 672 s`) and Primary N50 rises `+0.81 Mb` (`20.87 -> 21.68 Mb`).
- On HG002 chr20 Real-Parent Trio, H1 N50 splits at one break (`23.26 -> 12.74 Mb`), while Primary N50 (`36.53 Mb`), H2 N50 (`35.15 Mb`), and all-contig N50 (`25.85 Mb`) hold exact, wall time drops 2.06x (`412 -> 200 s`), and H1 switch/Hamming improve (`0.133 -> 0.123%`, `0.084 -> 0.073%`).
- On *L. monocytogenes* ONT, 1 small secondary contig appears (`1 -> 2` contigs, QV `Inf -> 74.84`, N50 2.94 Mb unchanged) while wall time drops 1.67x (`347 -> 208 s`) and RAM drops 25% (`3.31 -> 2.49 GiB`).
- On *P. aeruginosa* Illumina PE, N50 shifts `340.2 -> 321.3 kb` (`115 -> 119` ctgs, QV `45.02 -> 44.91`, wall `90 -> 100 s`) while RAM drops 38% (`2.92 -> 1.82 GiB`).
