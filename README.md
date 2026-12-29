# CARINA

**Zero-tuning-knob genome assembly across PacBio HiFi, Oxford Nanopore, Illumina paired-end, hybrid, parental Trio, and Hi-C reads.**

CARINA (`carina-asm`) is a single C++20/OpenMP executable wrapped in a lightweight Python CLI. It derives its k-mer seed geometry, error-rate laws, coverage copy-number flow, pore-strand consensus model, and diploid phasing directly from each dataset with zero user-facing algorithmic tuning flags and zero dataset-specific branches.

![CARINA v1.3.0 Benchmarks](figures/fig_v130_benchmarks.png)

## Quick Start

```bash
pip install carina-asm

# Long-read (PacBio HiFi or ONT) haploid or diploid assembly
carina assemble --reads reads.fastq.gz --out assembly.fasta --threads 16

# Diploid primary + phased haplotypes with parental Trio (.yak) or Hi-C reads
carina assemble --reads reads.fastq.gz --out all.fa --primary pri.fa --hap1 hap1.fa --hap2 hap2.fa \
    --pat pat.yak --mat mat.yak --threads 32

carina assemble --reads reads.fastq.gz --out all.fa --primary pri.fa --hap1 hap1.fa --hap2 hap2.fa \
    --h1 hic_R1.fastq.gz --h2 hic_R2.fastq.gz --threads 32

# Pure Illumina paired-end or hybrid long + short assembly
carina assemble --reads R1.fastq.gz --reads2 R2.fastq.gz --out short.fa --threads 16
carina assemble --reads long.fastq.gz --short-reads R1.fastq.gz --short-reads2 R2.fastq.gz --out hybrid.fa --threads 16
```

> **Note on diploid outputs:** `--out` writes the full assembly (both phased haplotypes plus homozygous contigs). Pass `--primary`, `--hap1`, and `--hap2` to also write deduplicated primary and per-haplotype FASTAs.

## What Is New in v1.3.0

- **5.15x to 5.19x faster high-depth 675x ONT/hybrid assembly (1.23x to 1.67x faster across other ONT sets) at up to 2.23x lower RAM:** Canonical strand-symmetric 192x Poisson thinning, continuous raw-spectrum Poisson EC learning, zero-allocation OVL Pass-1 containment prechecking, 8-byte snake Myers alignment, and 1 to 2 GiB bounded `ReadChoice` tiles cut 675x *V. cholerae* ONT from 1,633 s to 317 s (4.34 GiB), *S. cerevisiae* ONT from 384 s / 3.46 GiB to 232 s / 1.55 GiB, while 3.51 Gb human HG002 chr20 1-flowcell ONT (unphased ONT-only; v1.2.0 stopped at 3,600 s on 30 vCPUs) completes in 755 s at 7.02 GiB with 0 false joins under the 100 kb rule (pri/h1 NG50 34.09 / 33.41 Mb, h2 N50 12.46 Mb, 99.46% diploid k-mer completeness).
- **1.11x to 2.06x faster eukaryotic and human diploid HiFi assembly:** Multi-core largest-first dirty-skip `CopyFlow`, exact `SiteLaw` upper bounds, AVX2/scalar SplitMix64 `ReadChoice`, and parallel gzip/FASTA/FASTQ/BAM loading (441/441 zlib-exact) speed up *D. melanogaster* F1 1.75x (1,176 s to 672 s, N50 20.87 to 21.68 Mb), *A. thaliana* 1.38x (616 s to 445 s), *C. elegans* 1.33x (423 s to 317 s, 3.56 GiB, N50 11.29 Mb), chr20 Trio 2.06x (412 s to 200 s), chr20 Hi-C 1.32x (213.8 s to 161.9 s, improving all four switch/Hamming metrics), and 250 Mb chr1 Trio 1.45x (1,093 s to 754 s, 0 paternal structural flags, QV 63.55).
- **Guaranteed finite `CopyFlowModel` convergence:** Exact profile-cost monotone Lyapunov stopping eliminates the infinite 2-cycle hang on high-depth chromosomes beside 1x foreign ONT contamination (1.5 Mb chr + 1x 6 Mb foreign ONT finishes in 18.26 s at 1.56 GiB with an exact 1,500,000 bp circular chromosome [0 base errors] plus 121 kb in 2 small foreign contigs, vs an indefinite hang in v1.2.0).
- **Leaner, sharper pure Illumina PE:** 1x-anchored 0-mismatch super-read merging and multi-scale DAG gap closing cut PE RAM another 29% to 38% (2.30 GiB on *V. cholerae*, 1.82 GiB on *P. aeruginosa* — 5.6x to 6.0x lower than v1.1.0), reducing *V. cholerae* contigs 34% (682 to 449) and lifting QV from 30.46 to 32.94 while preserving minor-strain separation (0.9949 recovery).

## Paired Benchmarks: CARINA v1.2.0 vs v1.3.0

Rows in the first two tables and chr20 Trio/Hi-C are matched same-hardware paired runs (`c3d-standard-30`, 30 vCPUs, 60 GiB hard memory cap) comparing live v1.2.0 against v1.3.0; chr1 Trio ran on separate 32-CPU cloud containers (an earlier pre-v1.2.0 build ran in 848.8 s, against which the speedup is 1.13x), and human chr20 ONT is an unpaired benchmark row. Base quality is exhaustive whole-file `yak qv -p -f 0` (adjusted QV), except chr1 and chr20 Trio (which skip contigs under 100 kb) and human chr20 ONT (which reports T2T 31-mer QV).

### Long-Read & Hybrid Benchmarks

| Dataset | v1.3.0 Primary N50 | v1.3.0 Contigs | v1.3.0 QV (adj) | v1.3.0 Wall (s) | v1.3.0 RAM (GiB) | v1.2.0 Wall (s) / RAM (GiB) |
|---|---:|---:|---:|---:|---:|---:|
| C. elegans HiFi | 11.286 Mb | 46 | 60.89 | 316.63 | 3.560 | 422.68 / 3.800 |
| A. thaliana HiFi | 22.174 Mb | 92 | 58.31 | 444.90 | 4.432 | 616.07 / 4.497 |
| D. melanogaster F1 HiFi | 21.676 Mb | 399 | 55.34 | 672.38 | 7.482 | 1175.91 / 6.411 |
| S. pombe 20x HiFi | 4.727 Mb | 19 | 76.42 | 13.61 | 1.036 | 15.63 / 0.814 |
| S. pombe 30x HiFi | 4.727 Mb | 21 | 79.04 | 21.35 | 1.130 | 24.54 / 1.148 |
| L. monocytogenes ONT | 2.945 Mb | 2 | 74.84 | 207.67 | 2.493 | 347.28 / 3.315 |
| E. coli 25922 ONT | 5.132 Mb | 6 | 64.11 | 222.64 | 2.465 | 273.02 / 3.289 |
| S. cerevisiae ONT | 0.801 Mb | 25 | 54.45 | 232.09 | 1.553 | 383.86 / 3.459 |
| V. cholerae 675x ONT | 3.028 Mb | 12 | 31.82 | 317.01 | 4.343 | 1633.33 / 8.607 |
| V. cholerae 675x Hybrid | 3.028 Mb | 12 | 30.25 | 312.77 | 4.601 | 1624.81 / 8.801 |
| C. difficile 28% GC HiFi | 4.220 Mb | 2 | Inf | 31.46 | 1.368 | 37.54 / 1.399 |
| K. pneumoniae HiFi | 5.402 Mb | 3 | Inf | 44.67 | 1.019 | 52.53 / 0.959 |
| P. aeruginosa 67% GC HiFi | 6.711 Mb | 5 | Inf | 27.61 | 1.040 | 31.31 / 1.033 |
| Human HG00733 MHC (5 Mb) | 4.980 Mb | 1 | 49.48 | 13.85 | 0.690 | 15.31 / 0.453 |

### Pure Illumina Paired-End Benchmarks

| Dataset | v1.3.0 N50 | v1.3.0 Contigs | v1.3.0 QV (adj) | v1.3.0 Wall (s) | v1.3.0 RAM (GiB) | v1.2.0 Wall (s) / RAM (GiB) |
|---|---:|---:|---:|---:|---:|---:|
| V. cholerae Illumina PE | 177.713 kb | 449 | 32.94 | 79.39 | 2.300 | 70.09 / 3.226 |
| P. aeruginosa Illumina PE | 321.262 kb | 119 | 44.91 | 100.01 | 1.816 | 89.96 / 2.916 |

### Human Diploid Benchmarks (HG002 Real-Parent Trio, Real Hi-C, & Human ONT)

| Benchmark | Primary N50 | Phasing (W / H) | Base Quality (QV) | Wall | Peak RAM |
|---|---:|---|---:|---:|---:|
| v1.3.0 Real-Parent Trio (chr20) | 36.532 Mb | W 0.123% / 0.124%, H 0.073% / 0.073% | 67.19 | 200.20 s | 2.853 GiB |
| v1.3.0 Real Hi-C (chr20, 100%) | 64.862 Mb | W 0.170% / 0.195%, H 0.561% / 1.435% | — | 161.87 s | 2.056 GiB |
| v1.3.0 Real-Parent Trio (chr1, 32 CPUs) | 145.813 Mb | W 0.111% / 0.173%, H 0.068% / 0.112% | 63.548 | 754.06 s | 6.385 GiB |
| v1.3.0 Human ONT (chr20, 3.51 Gb, unpaired*) | 27.828 Mb | Unphased ONT-only (pri/h1 NG50 34.09 / 33.41 Mb, h2 12.46 Mb, 0 false joins [100 kb rule], 99.46% complete) | 25.25 (T2T) | 754.67 s | 7.016 GiB |

*Unphased ONT-only row (26% / 24% wrong-parent markers without parental or Hi-C reads; v1.2.0 did not finish within 3,600 s in an earlier 30-vCPU run). On chr20 Real Hi-C (matched 30-vCPU run: 213.80 to 161.87 s, 2.087 to 2.056 GiB), one contig spans 97% of the chromosome (64.06 Mb of 66.07 Mb) across 100%, 50%, and 25% Hi-C depths with balanced haplotypes (66.24 / 67.20 Mb) and 3/3 bit-exact shuffled-mate nulls. On chr20 1-flowcell human ONT (3.51 Gb), v1.3.0 finishes in 754.67 s at 7.016 GiB (27.828 Mb primary N50, 34.09 / 33.41 Mb NG50, 0 false joins, 99.46% diploid k-mer completeness, 25.25 T2T-HG002v1.1 31-mer QV), whereas v1.2.0 exceeded 3,600 s in earlier profiling (unpaired capability row). On full 3.1 Gb human HG002 Real-Parent Trio WGS (32 CPUs, recorded on a pre-v1.2.0 build), CARINA achieves 90.00 Mb primary N50, 57.94 / 66.11 Mb collinear-block NGA50, 69.37 read QV, and 62.86 GiB peak RAM (1.89x lower than hifiasm 0.25.0's 118.99 GiB).

## Null Calibration, Determinism, & Hardening

- **5/5 Mandatory Null Classes (0 false calls):** Depth-skew null (0 false contigs), row/column shuffle + all-RC + 50%-RC invariance (0 flips across 8 real controls), deterministic seed-free execution (1t == 4t == 8t bit-exact on both strand-asymmetric ONT and diploid HiFi), Trio parental role-swap symmetry (0 diffs), and structureless pure-noise nulls at 100k / 500k / 2,000k bp + 3/3 chr20 shuffled-mate Hi-C nulls (0 false contigs, 4/4 bit-exact).
- **8/8 Structural Stress Suite & Contamination Stall Cure:** All 8 structural fault classes pass cleanly, monotone low-copy plasmid recovery preserves 3/3 and 4/4 circular replicons at 7% chromosome depth, and 100x 1.5 Mb chromosome + 1x 6 Mb foreign ONT yields an exact 1,500,000 bp circular chromosome (0 base errors) plus 121 kb in 2 small foreign contigs, finishing in 18.26 s at 1.56 GiB on 30 threads (303 s on 2 threads, vs v1.2.0 failing to finish within 1,500 s on 2 threads).
- **Known Limitations & Honest Tradeoffs vs v1.2.0:**
  - On multiplexed 675x *V. cholerae* ONT containing cross-barcode foreign molecules, monotone low-copy replicon preservation keeps cross-barcode molecules alongside the two *V. cholerae* chromosomes (8 to 12 contigs, whole-file `-f 0` QV 43.18 to 31.82) while cutting runtime 5.15x (1,633 s to 317 s) and RAM 2.0x (8.61 to 4.34 GiB).
  - On HG002 chr20 Real-Parent Trio, H1 N50 splits at one break (23.26 to 12.74 Mb), while Primary N50 (36.53 Mb), H2 N50 (35.15 Mb), and All N50 (25.85 Mb) hold unchanged while wall time drops 2.06x (412 s to 200 s) and H1 switch/Hamming improve.
  - On *D. melanogaster* F1 HiFi, peak RAM rises modestly (6.41 to 7.48 GiB; `-f 0` QV 55.95 to 55.34) while wall time drops 1.75x (1,176 s to 672 s) and Primary N50 rises from 20.87 to 21.68 Mb.
  - On *L. monocytogenes* ONT, one small secondary contig appears (1 to 2 contigs, QV Inf to 74.84, N50 2.94 Mb unchanged) while wall time drops 1.67x (347 s to 208 s) and RAM drops 25% (3.31 to 2.49 GiB).
  - See `C3_CONSTANT_AUDIT.md` for the complete mechanical audit of all 285 named C++ constants.

## License & Citation

MIT License (Copyright (c) 2026 Alexander Tarashansky, OpenEvidence). See `CITATION.cff` for citation metadata.
