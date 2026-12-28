# CARINA — Zero-Tuning Haplotype-Resolved De Novo Genome Assembler

[![Paper PDF](https://img.shields.io/badge/Paper-PDF-b31b1b.svg)](https://github.com/openevidence/carina/blob/main/paper/CARINA.pdf)

**v1.2.0** · One unified, strand-symmetric command assembles PacBio HiFi, Oxford Nanopore, Illumina paired-end, or unlabeled mixed hybrids from 4-Mb bacteria to 3.1-Gb diploid human genomes — no technology flags, genome-size guesses, or manual ploidy switches.

https://github.com/user-attachments/assets/3f6a5c64-9938-45e0-8625-1082d69787e5

![CARINA v1.2.0 benchmarks comparing v1.2.0 against v1.1.0 and incumbents across all 19 paired HiFi, ONT, Illumina PE, hybrid, eukaryotic, and human chromosome benchmarks plus full 3.1-Gb human HG002 diploid WGS, 8 robustness stress tests, and 5-class null controls.](figures/fig_v120_benchmarks.png)

**CARINA** (**C**overage-**A**daptive **R**egime-**I**nvariant **N**on-parametric **A**ssembler) is a C++20/OpenMP haplotype-resolved *de novo* assembler with zero tuning knobs. It infers read accuracy, coverage, repeat copy number, and diploid phasing directly from raw sequences, with optional parental Trio, Hi-C, and ultra-long scaffolding inputs.

## Why CARINA

- **One unified engine across every long-read and hybrid technology:** PacBio HiFi, R10.4.1 ONT, noisy ONT, and unlabeled short+long hybrids all run through one disk-backed copy-number-flow engine with zero mode switches or error-rate cliffs.
- **Universal peak RAM reduction across all 19 paired benchmarks (11% to 75% less RAM vs v1.1.0):** Cuts *S. cerevisiae* ONT 2.05x (6.97 to 3.40 GiB), *C. elegans* HiFi 46.3% (7.04 to 3.78 GiB), *V. cholerae* 675x ONT 17.6% (10.52 to 8.66 GiB), HG002 chr1 Trio† 19.9% (7.69 to 6.15 GiB), full 3.1-Gb human WGS† to 62.86 GiB (1.89x below hifiasm 0.25.0's 118.99 GiB), and paired-end Illumina 3.74x to 3.98x (12.79 to 3.21 GiB and 10.97 to 2.93 GiB).
- **Per-component depth modeling and zero global scalar cliffs:** Every chromosome, aneuploid replicon, organelle, minor bacterial strain, and multi-plasmid mixture is modeled at its own local depth — fixing multi-coverage diploid collapse, non-monotone plasmid drops, intra-haplotype segmental-duplication Hi-C phase inversions, single-outlier short-read wipeouts, minor-strain erasure, and IBD/male-X Trio aborts.
- **True 0-flip 50% per-read reverse-complement and thread-count invariance:** Strand-symmetric canonical error correction, graph resolution, and fixed-point latent pore-strand polishing yield bit-exact identical assemblies across 50% per-read reverse-complement (8/8 tested real controls) and across thread counts (1/4/16 threads in the determinism suite, 1/2/4/8 threads on strand-asymmetric nanopore unit tests, and 1–7 threads on mixed-strain and multi-depth controls).

## Installation

```bash
pip install carina-asm
```

CARINA compiles its native C++20/OpenMP binary during installation (supporting OpenMP on Linux and OpenMP-free builds on macOS Apple Clang).

## Quick Start

```bash
# Single long-read or unlabeled mixed hybrid FASTQ/FASTA (HiFi, ONT, or hybrid — auto-detected)
carina assemble --reads reads.fastq.gz --out assembly.fasta --threads 16

# Diploid primary and phased haplotypes (HiFi only, or add Hi-C / Trio / ultra-long reads)
carina assemble --reads hifi.fq.gz --out all.fa --primary pri.fa --hap1 h1.fa --hap2 h2.fa --threads 32

# Trio-binned human diploid assembly from independent parental yak databases
carina assemble --reads hifi.fq.gz --hap1-yak pat.yak --hap2-yak mat.yak --out all.fa --primary pri.fa --hap1 h1.fa --hap2 h2.fa --threads 32

# Hi-C phased diploid assembly with optional ultra-long reads
carina assemble --reads hifi.fq.gz --h1 hic_R1.fq.gz --h2 hic_R2.fq.gz --out all.fa --primary pri.fa --hap1 h1.fa --hap2 h2.fa --threads 32

# Paired-end Illumina short reads
carina assemble --reads R1.fastq.gz --reads2 R2.fastq.gz --out assembly.fasta --threads 16
```

*Output note:* `--out` writes all assembled diploid contigs (both haplotypes); pass `--primary`, `--hap1`, and `--hap2` to also emit collapsed primary and phased haplotype FASTAs.

## Benchmarks

### 1. Paired Same-Hardware Benchmarks: CARINA v1.1.0 vs v1.2.0 (30-vCPU x86_64 CPU)

Every v1.1.0-vs-v1.2.0 row below ran paired side-by-side on identical 30-vCPU x86_64 hardware with hard memory caps. Primary N50 and exhaustive read-based yak QV (`-f 0`, adjusted) are reported on `--primary` against each dataset's own read k-mer database.

| Dataset | v1.1.0 Primary N50 | v1.2.0 Primary N50 | v1.1.0 Contigs | v1.2.0 Contigs | v1.1.0 QV (adj) | v1.2.0 QV (adj) | v1.1.0 Wall (s) | v1.2.0 Wall (s) | v1.1.0 RAM (GiB) | v1.2.0 RAM (GiB) | 50%-RC |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|:---:|
| *C. elegans* HiFi | 10.41 Mb | 10.40 Mb | 44 | 44 | 59.55 | 60.87 | 381 | 405 | 7.04 | 3.78 | Exact |
| *A. thaliana* HiFi | 22.17 Mb | 22.17 Mb | 85 | 95 | 58.21 | 58.25 | 620 | 487 | 5.74 | 4.49 | — |
| *D. melanogaster* F1 HiFi | 20.62 Mb | 20.87 Mb | 346 | 386 | 55.83 | 55.95 | 1188 | 1308 | 7.78 | 6.44 | — |
| *S. pombe* 20x HiFi | 4.73 Mb | 4.73 Mb | 19 | 19 | 76.42 | 76.62 | 14.5 | 14.4 | 0.90 | 0.79 | Exact |
| *S. pombe* 30x HiFi | 4.73 Mb | 4.73 Mb | 21 | 21 | 78.56 | 79.13 | 21.8 | 24.8 | 1.40 | 1.14 | Exact |
| *L. monocytogenes* ONT | 2.94 Mb | 2.94 Mb | 1 | 1 | Inf | Inf | 290 | 311 | 6.17 | 3.29 | — |
| *E. coli* 25922 ONT | 5.13 Mb | 5.13 Mb | 6 | 6 | 64.96 | 64.07 | 204 | 266 | 5.72 | 3.21 | Exact |
| *S. cerevisiae* ONT | 0.80 Mb | 0.80 Mb | 26 | 26 | 53.79 | 54.62 | 254 | 381 | 6.97 | 3.40 | — |
| *V. cholerae* 675x ONT | 3.08 Mb | 3.08 Mb | 4 | 8 | Inf | 43.18 | 1526 | 1446 | 10.52 | 8.66 | — |
| *V. cholerae* 675x Hybrid | 3.08 Mb | 3.08 Mb | 4 | 8 | 41.39 | 27.01 | 1452 | 1485 | 10.64 | 8.89 | Exact |
| *C. difficile* 28% GC HiFi | 4.23 Mb | 4.22 Mb | 2 | 2 | Inf | Inf | 31.4 | 34.2 | 1.67 | 1.39 | — |
| *K. pneumoniae* HiFi | 5.40 Mb | 5.40 Mb | 3 | 3 | Inf | Inf | 45.1 | 44.0 | 1.36 | 0.96 | — |
| *P. aeruginosa* 67% GC HiFi | 6.71 Mb | 6.71 Mb | 5 | 5 | Inf | Inf | 24.9 | 27.3 | 1.20 | 1.07 | Exact |
| Human HG00733 MHC (5 Mb) | 4.98 Mb | 4.98 Mb | 1 | 1 | 49.50 | 49.50 | 12.6 | 15.3 | 0.73 | 0.45 | Exact |

| Paired-End Illumina Dataset | v1.1.0 N50 | v1.2.0 N50 | v1.1.0 Contigs | v1.2.0 Contigs | v1.1.0 QV (adj) | v1.2.0 QV (adj) | v1.1.0 Wall (s) | v1.2.0 Wall (s) | v1.1.0 RAM (GiB) | v1.2.0 RAM (GiB) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| *V. cholerae* Illumina PE | 178.0 kb | 177.7 kb | 522 | 682 | 31.22 | 30.46 | 47.9 | 62.6 | 12.79 | 3.21 |
| *P. aeruginosa* Illumina PE | 321.3 kb | 340.2 kb | 206 | 115 | 44.61 | 45.02 | 70.6 | 91.2 | 10.97 | 2.93 |

On *D. melanogaster* F1 HiFi, v1.2.0 raises primary N50 from 20.62 to 20.87 Mb and adjusted QV from 55.83 to 55.95 while cutting peak RAM 17.2% (7.78 to 6.44 GiB). On *C. elegans* HiFi, v1.2.0 cuts RAM 46.3% (7.04 to 3.78 GiB) and raises adjusted QV +1.32 (59.55 to 60.87). On *A. thaliana* HiFi, v1.2.0 runs 21.5% faster (487 vs 620 s) with 21.8% less RAM (4.49 vs 5.74 GiB) and higher QV (58.25). On *S. cerevisiae* ONT, v1.2.0 cuts RAM in half (6.97 to 3.40 GiB) and raises adjusted QV +0.83 (53.79 to 54.62, above hifiasm `--ont`'s 50.31). On *P. aeruginosa* Illumina PE, v1.2.0 cuts peak RAM 3.74x (10.97 to 2.93 GiB), reduces contig count 44% (206 to 115), raises N50 (321.3 to 340.2 kb), and lifts QV (+0.41 to 45.02). On *V. cholerae* 675x ONT and hybrid, v1.2.0 preserves a genuine 27x cross-barcode foreign molecule via its lowest-peak spectrum law while keeping both *V. cholerae* chromosomes (3.08 Mb and 1.11 Mb) at QV Inf on ONT and QV 66.58 / Inf on hybrid (`l100k` adjusted QV 61.59, 0-flip 50%-RC exact) with 17.6% less RAM (8.66 vs 10.52 GiB) and faster ONT wall time (1,446 vs 1,526 s).

### 2. Human Diploid Benchmarks (HG002 chr20, chr1, and Full 3.1-Gb WGS)

All Trio rows below use independent real HG003/HG004 adult parental yak databases as input and are scored against independent HG002 truth markers.

| Dataset | Mode / Version | Primary N50 | Haplotype N50 / NGA50 (H1 / H2) | Switch (%) | Hamming (%) | Base Quality (QV) | Wall | Peak RAM |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| HG002 chr20 (30c) | v1.1.0 Real-Parent Trio (chr20) | 36.53 Mb | 23.26 / 35.15 Mb | 0.125 / 0.129 | 0.079 / 0.075 | 66.87 | 340.5 s | 3.64 GiB |
| HG002 chr20 (30c) | **v1.2.0 Real-Parent Trio (chr20)** | 36.53 Mb | 23.26 / 35.15 Mb | 0.133 / **0.120** | 0.084 / **0.068** | **67.38** | **274.2 s** | **2.89 GiB** |
| HG002 chr20 (30c) | v1.1.0 Real Hi-C | 64.86 Mb | 64.06 / 14.00 Mb | 0.141 / 0.276 | 0.451 / 2.033 | — | 190.4 s | 2.87 GiB |
| HG002 chr20 (30c) | **v1.2.0 Real Hi-C** | **64.86 Mb** | **64.06** / 14.00 Mb | 0.174 / **0.201** | 0.577 / **1.443** | — | 245.4 s | **2.09 GiB** |
| HG002 chr1 (32c) | v1.1.0 Real-Parent Trio (chr1) | 145.72 Mb | 142.43 / 70.46 Mb (NGA50) | 0.112 / 0.171 | 0.068 / 0.114 | 63.12 | 927.2 s | 7.69 GiB |
| HG002 chr1 (32c) | **v1.2.0† Real-Parent Trio (chr1)** | 145.72 Mb | **142.43 / 70.46 Mb (NGA50)** | **0.108** / 0.172 | **0.066 / 0.114** | 63.00 | **848.8 s** | **6.15 GiB** |
| Full 3.1-Gb HG002 WGS (32c) | **v1.2.0† Real-Parent Trio WGS** | **90.00 Mb** | **57.94 / 66.11 Mb (NGA50)** | **0.075 / 0.047** | **0.272 / 0.156** | **67.18 / 69.37** (T2T 61.44 / 61.61) | 3.22 h | **62.86 GiB** |

†Full 3.1-Gb HG002 Real-Parent Trio WGS (`109.1 Gb` Revio S2 HiFi + real HG003/HG004 adult parents, 32 CPUs) and paired HG002 chr1 Real-Parent Trio (32 CPUs) ran on the v1.2.0 engine immediately prior to folding the 8 multi-coverage/edge-case robustness fixes (`e9a4ea0`): WGS reaches 57.94 Mb paternal NGA50 (99.58% ref coverage, 0 MQ20 structural flags) and 66.11 Mb maternal NGA50 (99.08% ref coverage, 11 total `asm5` structural flags vs 78 for hifiasm 0.25.0) in 3.22 h (1.61x faster than hifiasm 0.25.0's 5.18 h) at 62.86 GiB peak RAM (1.89x lower than hifiasm 0.25.0's 118.99 GiB and 25.3% lower than CARINA v1.0.0's 84.13 GiB). On paired real-parent HG002 chr20 Trio (30 CPUs), final v1.2.0 runs 19.5% faster (274.2 vs 340.5 s), cuts peak RAM 20.6% (3.64 to 2.89 GiB), lifts diploid adjusted QV to 67.38, and passes 4/4 bit-exact 50%-RC invariance. On paired HG002 chr20 Real Hi-C, collinear allelic-share weighting moves 6.7 Mb from haplotype 1 to haplotype 2 so both copies match the true chromosome lengths (66.2 and 67.2 Mb vs 72.9 and 60.5 Mb in v1.1.0; true lengths 67.0 and 66.1 Mb), shifting per-haplotype Hamming rates from 0.451% / 2.033% to 0.577% / 1.443% (1,994 to 1,984 total wrong-haplotype markers; combined 1.015% to 1.010%) and switch rates from 0.141% / 0.276% to 0.174% / 0.201% (193 to 197 H2 switches), while cutting peak RAM 27.1% (2.87 to 2.09 GiB) and keeping H1 at 64.06 Mb (97% of the chromosome) with 4/4 bit-exact shuffled-mate null parity.

## How CARINA Works

1. **Sequence-only self-calibration:** CARINA estimates homopolymer-compressed error rates from the lowest-peak k-mer spectrum valley, read-length classes, and per-component coverage directly from raw sequences without trusting FASTQ Phred headers.
2. **Strand-symmetric local-convergence error correction:** Reads are canonicalized and corrected using a likelihood two-rate mixture split over informative sites, run-length-aware alignment tie-breaking, and local convergence (`n_changed^2 > n_voters`) with no fixed round cap.
3. **Per-component copy-number flow, phasing, and latent pore-strand polishing:** Disk-sharded overlap discovery feeds a convex-kink minimum-cost copy-number flow model that counts each multi-coverage chromosome or organelle at its own depth, uniform monotone per-contig filtering, collinear allelic-share Hi-C / Trio / ultra-long phasing, and an unsupervised thread-deterministic pore-strand error model with a zero-constant Leave-One-Out predictive likelihood gate.

## Null Controls and Determinism

- **Depth skew null:** 30x chromosome + 300x plasmid recovers both exact circular replicons with zero spurious contigs; 100x chromosome + 1, 2, or 3 independent 7x circular plasmids recovers 100% of all circular replicons.
- **Read-order shuffle, 100% RC, and 50% RC invariance:** Bit-exact identical assemblies under read-order permutation, global 100% reverse-complement, and independent per-read 50% reverse-complement across all 8 tested real HiFi, ONT, hybrid, and Trio controls.
- **Deterministic core:** Zero random number generators in the assembly path; multi-thread runs (1/4/16 threads in the determinism suite, 1/2/4/8 threads on strand-asymmetric nanopore unit tests using fixed-point `mol_llr_fp`, and 1–7 threads on mixed-strain and multi-depth controls) produce bit-exact identical SHA-256 outputs.
- **Role-swap invariance:** Bit-exact identical assemblies under parental Trio database swap (`hap1 <-> hap2` exact swap), Hi-C mate swap, and Illumina R1/R2 mate swap.
- **Structureless nulls:** Pure random DNA at 100 kb, 500 kb, and 2 Mb emits 0 contigs, and real HG002 chr20 shuffled-mate Hi-C produces 4/4 bit-exact identical output files to HiFi-only.

## Known Limitations

- **Modest wall-time trade for half-RAM streaming and latent pore-strand polishing:** On *S. cerevisiae* ONT (381 vs 254 s), *E. coli* ONT (266 vs 204 s), *C. elegans* (405 vs 381 s), *D. melanogaster* (1,308 vs 1,188 s), and Illumina PE (62.6 vs 47.9 s and 91.2 vs 70.6 s), v1.2.0 trades modest wall time for 1.17x to 3.98x lower peak RAM and higher base quality.
- **Multiplexed ONT cross-barcode DNA:** Because v1.2.0's lowest-peak spectrum valley preserves real low-depth replicons alongside deep chromosomes, a 27x cross-barcode foreign molecule present in the multiplexed *V. cholerae* 675x ONT FASTQ is assembled as a separate contig (lowering whole-file `-f 0` QV against *V. cholerae* Illumina reads while both *V. cholerae* chromosomes remain QV Inf on ONT and QV 66.58 / Inf on hybrid).
- **HG002 whole-genome NGA50 & Hamming vs incumbents, and chr20 Hi-C haplotype 2:** On full 3.1-Gb HG002 WGS†, hifiasm 0.25.0 retains ~3% longer haplotype NGA50 (59.9 / 68.1 vs 57.9 / 66.1 Mb) and lower wrong-haplotype marker rates (0.217% / 0.137% vs 0.272% / 0.156%; CARINA v1.0.0 also holds lower wrong-haplotype rates at 0.084% / 0.082%), while CARINA v1.2.0† leads on peak RAM (62.86 vs 118.99 GiB), runtime (3.22 vs 5.18 h), structural errors (11 vs 78), switch error, and T2T QV. On chr20 Hi-C, one haplotype 1 contig spans 97% of the chromosome (64.06 Mb of 66.07 Mb, 2.09 GiB RAM) and both haplotypes now match the true chromosome lengths (66.2 and 67.2 Mb), while haplotype 2 remains partially fragmented across the pericentromeric repeat (14.00 Mb N50).
- **Unaligned BAM inputs:** Passing FASTQ/FASTA directly is recommended for large multi-Gb genomes.

## Citation & License

MIT License — Copyright (c) 2026 Alexander Tarashansky, OpenEvidence. See `CITATION.cff` and `C3_CONSTANT_AUDIT.md` for citation metadata and the complete constant inventory.
