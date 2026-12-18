# CARINA — Zero-Tuning Haplotype-Resolved De Novo Genome Assembler

[![Paper PDF](https://img.shields.io/badge/Paper-PDF-b31b1b.svg)](https://github.com/openevidence/carina/blob/main/paper/CARINA.pdf)

**v0.5.1** · One command assembles PacBio HiFi, Oxford Nanopore, Illumina paired-end, or an unlabeled mix of all three — no technology flags, genome size, or ploidy switch.

https://github.com/user-attachments/assets/3f6a5c64-9938-45e0-8625-1082d69787e5

**CARINA** (**C**overage-**A**daptive **R**egime-**I**nvariant **N**on-parametric **A**ssembler) is a C++20/OpenMP haplotype-resolved *de novo* assembler with zero tuning knobs. It learns read regimes, error profiles, and local ploidy from the reads themselves, and can phase haplotypes from parental reads.

## What's new in v0.5.0

- **External-memory sharded WGS engine (`--external-mem`):** streams HiFi long-read corpora via 64-shard 2-bit stores with optional parental `.yak` trio databases (`--hap1-yak`/`--hap2-yak`) and `--primary`/`--hap1`/`--hap2` outputs.
- **LCHIL SNP lifting, coalescent LLR, cavity Ising BP, and insertion-complete polishing (ext-mem):** on HG002 chr20:10–15 Mb, cuts Trio switch error 2.6× (0.85% → 0.33%) and HiFi-only switch error 2.3× (1.04% → 0.44%), raises raw yak QV +0.30 to +1.18, and restores 197–258 bp of sparse insertion edits.
- **Zero in-memory regressions:** the default in-memory engine (microbial/yeast HiFi, ONT, Illumina, hybrid, and `--maternal`/`--paternal` trio) is byte-for-byte identical to v0.4.0.
- **Community PR #1 + BAM hardening:** removes the 1,000-record BAM peek cap for order-independent mixed-length uBAMs, validates BAM record geometry during peek, and unifies `trio_mode` naming across engines.

Full release history: [CHANGELOG.md](CHANGELOG.md).

## Install

```bash
pip install carina-asm
```

Prebuilt wheels (Linux `manylinux_2_28` x86_64, macOS arm64/x86_64) bundle the compiled `carina_core` binary, so no compiler is needed. Source installs build it with `g++` or `clang++` (C++20) and `zlib`.

## Quick start

```bash
# Long reads: HiFi, ONT, or an unlabeled mixture
carina assemble --reads reads.fastq.gz --out assembly.fasta --gfa assembly.gfa --threads 16

# Paired-end Illumina
carina assemble -1 reads_R1.fastq.gz -2 reads_R2.fastq.gz --out assembly.fasta --threads 16

# Trio-phased diploid assembly (FASTQ, FASTA, or uBAM/BAM)
carina assemble --reads proband.ubam --maternal mother.fq.gz --paternal father.fq.gz \
    --out assembly.fasta --out-hap1 hap1_pat.fasta --out-hap2 hap2_mat.fasta --threads 16

# External-memory human-scale WGS assembly (with optional parental .yak databases)
carina assemble --reads hg002_hifi.fastq.gz --hap1-yak pat.yak --hap2-yak mat.yak \
    --out all.fasta --primary pri.fasta --hap1 hap1.fasta --hap2 hap2.fasta --external-mem --threads 32
```

```python
import carina

res = carina.assemble("reads.fastq.gz", "assembly.fasta", out_gfa="assembly.gfa", threads=16)
print(res.n_contigs, res.n50, res.n_circular, res.regimes_detected)
```

## How it works

1. **Read regimes.** A Gaussian mixture over read length and mean quality, chosen by BIC, separates unlabeled technologies without platform tags.
2. **Short reads.** A Poisson-tail null sets the k-mer floor; reads are corrected by local relative coverage, then a multi-k de Bruijn graph is simplified and gap-closed with read pairs.
3. **Long-read correction.** Two rounds of windowed POA with a per-regime Beta-Binomial error model, strand-concordance tests, and scale-free removal of corrupted outlier reads.
4. **Ploidy and phasing.** MDL flags chimeras, Bethe-Hessian eigenvalues give local ploidy (1–6), and Potts belief propagation phases reads on a bidirected string graph that is unzipped and polished.
5. **Trio phasing.** Parent-unique 31-mers label proband reads, and three damped message-passing rounds spread that phase across read overlaps.
6. **External-memory WGS.** Large HiFi corpora (selected explicitly with `--external-mem`, `--hap1-yak`/`--hap2-yak`, or a comma-separated multi-file `--reads` list; concatenate multi-file ONT runs for the default in-memory engine) stream through 64-shard 2-bit stores with LCHIL SNP lifting, coalescent LLR voting, cavity Ising BP, and insertion-complete polishing.

An optional CUDA eigensolver lives in `carina.gpu_bethe`.

## Benchmarks

In-memory single-sample results match frozen v0.3.0/v0.4.0 byte-for-byte when no parents are given; in-memory trio results match v0.4.0 byte-for-byte. Synthetic tests ran at 16 threads; real genomes ran at 32 threads for every tool (hifiasm v0.25.0-r726, Flye v2.9.7-b1802, SPAdes v4.3.0, MEGAHIT v1.2.9). Raw results live in `benchmarks/`.

### Synthetic stress suite (14 tests)

![CARINA Unified Adversarial Stress Suite](figures/fig1_unified_adversarial.png)

| Test | Challenge | Time (s) | Contigs | GF | NGA50 (bp) | Dup | Misasm | QV | Switch | Circular |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `T1_hifi` | Haploid circular + 8 kb/4 kb repeats (HiFi) | 9.7 | 2 | 1.000 | 426,000 | 1.00 | **0** | 60.0 | 0.0000 | 2/2 |
| `T1_ont` | Haploid circular + repeats (4% ONT) | 19.6 | 2 | 1.000 | 426,000 | 1.00 | **0** | 56.6 | 0.0000 | 2/2 |
| `T1_illumina` | Haploid circular + repeats (150 bp PE) | 2.6 | 9 | 0.971 | 70,226 | 1.00 | **0** | 60.0 | 0.0000 | 0/2 |
| `T2_lowcov_ont_dip` | Low-cov diploid (8×/hap, 4.5% ONT) | 4.1 | 2 | 0.979 | 244,437 | 1.00 | **0** | 31.6 | 0.0015 | — |
| `T3_highhet_short_dip` | High-het 3% diploid (150 bp PE) | 1.9 | 15 | 0.999 | 51,738 | 1.00 | **0** | 60.0 | 0.0001 | — |
| `T4_tetraploid_hifi` | Tetraploid ABCD/AAAB/AABB (HiFi) | 14.6 | 6 | 0.691 | 95,224 | 1.24 | **0** | 48.4 | 0.0017 | — |
| `T4_tetraploid_ont` | Tetraploid ABCD/AAAB/AABB (ONT) | 29.7 | 5 | 0.730 | 97,768 | 1.00 | **0** | 37.1 | 0.0003 | — |
| `T5_unlabeled_3way` | Unlabeled Illumina + HiFi + ONT mix | 18.2 | 4 | 0.990 | 246,584 | 1.00 | **0** | 45.6 | 0.0020 | — |
| `T6_uneven_plasmid` | Uneven 20×/300×/500× chr + plasmid + org | 12.4 | 3 | 1.000 | 350,000 | 1.00 | **0** | 60.0 | 0.0000 | 3/3 |
| `T7_segdup_trisomy` | 20 kb 99.6% segdup + trisomy (HiFi) | 10.9 | 3 | 0.992 | 288,434 | 1.00 | **0** | 48.9 | 0.0000 | — |
| `T8_chimera_unlinked` | 1% chimeras + 30 kb unlinked repeat (HiFi) | 6.5 | 5 | 0.978 | 100,799 | 1.06 | **0** | 49.0 | 0.0000 | — |
| `T9_strand_sv` | 14% 1-strand motif + 20 kb inv + 10 kb ins | 9.1 | 6 | 0.991 | 133,104 | 1.07 | **0** | 45.0 | 0.0000 | — |

- **Pure random noise:** 0 bytes (0 contigs) in 0.34 s.
- **Order invariance:** shuffled read order, random reverse-complementing, and 4 vs 16 threads give bit-exact identical output.
- **Tetraploid completeness:** mean hap-mer completeness 98.4% (min 96.0%) on HiFi and 98.2% (min 96.7%, dup 1.00) on ONT.
- **Short-read depth × error sweep:** the genome is recovered completely in all 50 cells of a 100×–20,000× by 0.1%–2.0% error grid (one exact contig in 49/50).

### Real public genomes (32 threads)

![CARINA Real & Blind Genomes](figures/fig2_real_and_blind.png)

| Dataset | Assembler | Time (s) | RAM (GiB) | Contigs | Total (Mb) | N50 | GF | NGA50 | Misasm | Ref QV | yak QV |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| *E. coli* HiFi (ERR10905741) | **CARINA** | 148.9 | 10.1 | 7 | 5.00 | 4.70 Mb | — | — | — | — | 57.4 |
|  | hifiasm | 63.9 | 16.7 | 3 | 4.95 | 4.70 Mb | — | — | — | — | ∞ |
|  | Flye | 174.3 | 1.7 | 3 | 4.92 | 4.70 Mb | — | — | — | — | 55.1 |
| *E. coli* ONT R10.4 (ERR8958471) | **CARINA** | 159.1 | 7.5 | 49 | 5.98 | 5.24 Mb | 0.999 | 1.11 Mb | 16 | 31.2 | — |
|  | Flye | 131.5 | 5.8 | 2 | 5.24 | 5.24 Mb | 1.000 | 2.73 Mb | 1 | 39.3 | — |
|  | hifiasm `--ont` | 61.9 | 16.7 | 4 | 5.39 | 5.29 Mb | 1.000 | 2.79 Mb | 2 | 38.5 | — |
| *S. cerevisiae* diploid HiFi (SRR13577847) | **CARINA** | 245.5 | 10.3 | 191 | 27.56 | 433.2 kb | — | — | — | — | 49.0 |
|  | hifiasm (dip) | 73.7 | 16.8 | 116 | 27.75 | 468.9 kb | — | — | — | — | 57.4 |
|  | Flye | 260.5 | 4.9 | 452 | 20.72 | 76.1 kb | — | — | — | — | 39.8 |
| *S. cerevisiae* PE (SRR4074258) | **CARINA** | 68.4 | 9.1 | 841 | 11.60 | 46.8 kb | 0.918 | 43.0 kb | 7 | 27.3 | 38.2 |
|  | SPAdes | 217.4 | 20.9 | 1,906 | 11.67 | 72.4 kb | 0.931 | 65.6 kb | 9 | 27.3 | 38.0 |
|  | MEGAHIT | 37.7 | 0.5 | 949 | 11.60 | 35.7 kb | 0.928 | 32.5 kb | 32 | 27.4 | 38.0 |
| *B. subtilis* ONT (SRR23725186) | **CARINA** | 147.9 | 6.0 | 11 | 4.24 | 3.24 Mb | 0.968 | 3.21 Mb | 1 | 26.4 | — |
|  | Flye | 113.5 | 1.8 | 2 | 4.14 | 4.14 Mb | 0.968 | 2.16 Mb | 1 | 29.1 | — |
|  | hifiasm `--ont` | 30.4 | 16.7 | 56 | 2.27 | 46.1 kb | 0.499 | 0.5 kb | 0 | 23.7 | — |
| *B. subtilis* PE (SRR27176209) | **CARINA** | 34.9 | 5.6 | 97 | 4.06 | 122.2 kb | 0.894 | 45.0 kb | 30 | 19.3 | 35.6 |
|  | MEGAHIT | 28.8 | 0.3 | 258 | 4.13 | 146.7 kb | 0.875 | 45.9 kb | 32 | 19.1 | 44.3 |

### Sealed blind holdouts

Three public isolates were downloaded from ENA only after the engine was frozen, then evaluated once with no code changes.

| Isolate | Assembler | Time (s) | RAM (GiB) | Contigs | Total (Mb) | N50 | GF | NGA50 | Misasm | Ref QV | yak QV |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| *S. aureus* Illumina PE (DRR250750) | **CARINA** | 29.3 | 6.5 | 90 | 2.85 | 209.7 kb | 0.801 | 8.5 kb | 46 | 17.2 | 61.2 |
|  | SPAdes | 180.0 | 21.1 | 61 | 2.84 | 225.6 kb | 0.800 | 8.5 kb | 43 | 17.2 | 66.5 |
|  | MEGAHIT | 36.5 | 0.3 | 2,453 | 3.59 | 62.0 kb | 0.802 | 8.4 kb | 36 | 15.7 | 35.8 |
| *S. aureus* ONT (DRR546397) | **CARINA** | 116.9 | 5.6 | 7 | 2.96 | 2.90 Mb | 0.766 | 19.8 kb | 38 | 19.6 | — |
|  | Flye | 233.2 | 1.8 | 2 | 2.97 | 2.90 Mb | 0.766 | 20.3 kb | 37 | 19.4 | — |
|  | hifiasm `--ont` | 32.2 | 16.6 | 2 | 2.96 | 2.90 Mb | 0.758 | 19.2 kb | 38 | 19.4 | — |
| *E. coli* HiFi (ERR13744133) | **CARINA** | 114.3 | 8.5 | 7 | 5.37 | 2.86 Mb | — | — | — | — | 62.8 |
|  | hifiasm | 38.8 | 16.7 | 3 | 5.32 | 5.04 Mb | — | — | — | — | ∞ |
|  | Flye | 124.6 | 1.0 | 3 | 5.30 | 5.04 Mb | — | — | — | — | ∞ |

### Trio phasing (GIAB Ashkenazim, v0.4.0)

HG002 proband with HG003 (father) and HG004 (mother), scored by `yak trioeval` against the same k = 31 parental databases. Region: chr20:10–15 Mb.

| Mode | Hap1 contigs (Mb) | Hap1 switch | Hap1 Hamming | Hap2 contigs (Mb) | Hap2 switch | Hap2 Hamming |
|---|---|---:|---:|---|---:|---:|
| CARINA, proband only | 1 (5.06 Mb) | 1.64% | 26.10% | 1 (5.05 Mb) | 2.24% | 28.77% |
| CARINA, mother only (experimental) | 2 (6.02 Mb) | 5.32% | 29.79% | 3 (0.42 Mb) | 10.53% | 7.50% |
| CARINA, father only (experimental) | 4 (5.33 Mb) | 1.84% | 27.72% | 7 (6.31 Mb) | 1.14% | 23.72% |
| **CARINA, full trio** | 1 (5.05 Mb) | 1.48% | 1.26% | 1 (5.06 Mb) | 1.19% | 1.62% |
| hifiasm trio | 2 (5.08 Mb) | 0.38% | 1.20% | 1 (5.06 Mb) | 0.47% | 0.90% |

- **Synthetic families:** at ≥ 0.10% heterozygosity, full trio with HiFi (≥ 6×/hap) or Illumina 2×150 (20×/hap) parents keeps wrong-parent mixing ≤ 1.5% (≥ 98% haplotype purity).
- **uBAM parity:** the HG002 CMRG chr20 uBAM gives bit-exact identical combined and haplotype FASTAs to the FASTQ input.

### External-memory WGS engine (HG002 chr20:10–15 Mb, HiFi)

The external-memory engine is validated for HiFi long reads (not ONT or short reads). On HG002 chr20:10–15 Mb (`benchmarks/v050_breakthrough.json`), v0.5.0 cuts Trio switch error 2.6× and HiFi-only switch error 2.3× while emitting more contigs and total sequence than hifiasm 0.25.0.

| Mode / Engine | Contigs | Total (Mb) | RAM (GiB) | Hap1 N50 | Hap1 switch | Hap1 Hamming | Hap2 N50 | Hap2 switch | Hap2 Hamming |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **CARINA v0.5.0 (Trio ext-mem)** | 229 | 14.45 | 1.50 | 141.9 kb | 0.38% | 0.32% | 123.3 kb | 0.28% | 0.73% |
| CARINA v0.4-ext (Trio ext-mem) | 161 | 14.08 | 1.48 | 323.4 kb | 0.84% | 1.14% | 298.3 kb | 0.89% | 1.17% |
| hifiasm 0.25.0 (Trio) | 3 | 10.14 | — | 4.75 Mb | 0.38% | 1.20% | 5.06 Mb | 0.47% | 0.90% |
| **CARINA v0.5.0 (HiFi-only ext)** | 193 | 13.48 | 1.43 | 193.6 kb | 0.65% | 1.05% | 97.0 kb | 0.27% | 0.22% |
| CARINA v0.4-ext (HiFi-only ext) | 180 | 13.15 | 1.42 | 132.2 kb | 1.40% | 2.11% | 99.4 kb | 0.79% | 0.88% |

- **Switch rate vs contiguity:** v0.5.0 matches or beats hifiasm 0.25.0 on switch rate (0.38% / 0.28% vs 0.38% / 0.47%), while hifiasm produces 3 contigs (10.14 Mb, 4.75 / 5.06 Mb N50) vs CARINA's 229 contigs (14.45 Mb, 141.9 / 123.3 kb N50).
- **Polishing and QV:** raw yak QV rises +0.30 to +1.18 across haplotypes (Trio all: 41.46 → 42.73) with 197–258 bp of sparse insertion consensus edits restored.

#### Full 3.1-Gb human WGS scaling (HG002 Trio, 32 threads)

Measured on the external-memory engine prior to the v0.5.0 LCHIL/Ising-BP update (v0.4 external-memory engine, not yet re-run on v0.5.0; full receipts in `benchmarks/hg002_wgs_3gb_scaling.json` and `benchmarks/hg002_wgs3gb/`).

![CARINA Full 3.1-Gb Human WGS Scaling](figures/fig4_hg002_wgs_3gb.png)

| Scale / Assembler (32t Trio) | Time | Peak RAM | Hap1 ctgs (size) | Hap1 N50 | Hap1 QV | Hap1 sw / ham | Hap2 ctgs (size) | Hap2 N50 | Hap2 QV | Hap2 sw / ham |
|---|---:|---:|---|---:|---:|---:|---|---:|---:|---:|
| Full chr20 (66.5 Mb), **CARINA ext** | 5.7 min | 9.6 GB | 159 (68.4 Mb) | 4.04 Mb | 45.7 | 0.59% / 0.37% | 185 (69.7 Mb) | 3.70 Mb | 46.1 | 0.56% / 0.32% |
| Full chr20 (66.5 Mb), hifiasm 0.25.0 | 4.9 min | 17.2 GB | 9 (66.5 Mb) | 62.34 Mb | 60.2 | 0.47% / 0.37% | 6 (66.1 Mb) | 25.21 Mb | 63.8 | 0.44% / 0.28% |
| Full chr1 (248 Mb), **CARINA ext** | 19.0 min | 10.7 GB | 1,232 (303.5 Mb) | 4.49 Mb | 47.8 | 0.49% / 0.71% | 815 (273.6 Mb) | 6.14 Mb | 47.4 | 0.71% / 1.03% |
| Full chr1 (248 Mb), hifiasm 0.25.0 | 24.3 min | 19.0 GB | 11 (251.8 Mb) | 140.86 Mb | 65.0 | 0.42% / 0.25% | 16 (244.0 Mb) | 76.83 Mb | 60.8 | 0.55% / 0.34% |
| **3.1 Gb WGS (109.1 Gb), CARINA ext** | **5.94 h** | **105.4 GB** | 19,159 (3.28 Gb) | 1.90 Mb | 49.5 | 0.30% / 0.42% | 15,986 (3.35 Gb) | 2.21 Mb | 49.6 | 0.25% / 0.32% |
| 3.1 Gb WGS (109.1 Gb), hifiasm 0.25.0 | 8.62 h | 118.0 GB | 297 (2.94 Gb) | 61.77 Mb | 63.5 | 0.28% / 0.19% | 263 (3.03 Gb) | 69.46 Mb | 64.1 | 0.18% / 0.12% |

<details><summary>More results: chr20 CMRG trio region and GPU eigensolver parity</summary>

![CARINA Runtime, Memory & GPU Parity](figures/fig3_systems_and_gpu.png)

**GIAB chr20 CMRG** (~1,000 parental markers per haplotype):

| Mode | Cross-hap cuts | Hap1 contigs (Mb) | Hap1 switch | Hap1 Hamming | Hap2 contigs (Mb) | Hap2 switch | Hap2 Hamming |
|---|---:|---|---:|---:|---|---:|---:|
| CARINA, proband only | 0 | 4 (2.10 Mb) | 1.88% | 19.73% | 2 (1.27 Mb) | 1.27% | 20.17% |
| CARINA, mother only (experimental) | 6,432 | 6 (3.10 Mb) | 0.58% | 17.16% | 4 (0.94 Mb) | 2.50% | 30.75% |
| CARINA, father only (experimental) | 5,780 | 2 (0.92 Mb) | 0.38% | 19.67% | 5 (3.21 Mb) | 1.36% | 19.21% |
| **CARINA, full trio** | 5,399 | 7 (1.69 Mb) | 0.63% | 7.53% | 5 (1.65 Mb) | 1.64% | 1.22% |
| hifiasm trio | — | 2 (1.11 Mb) | 0.34% | 17.20% | 2 (1.06 Mb) | 1.11% | 2.40% |

**Optional GPU Bethe-Hessian eigensolver** (batched problems):

| Problem | CPU (numpy) | H100 CUDA (torch) | Speedup | Max eigenvalue error | Local-ploidy parity |
|---|---:|---:|---:|---:|---:|
| 128 × (48×48) | 99.1 ms | 133.2 ms | 0.74× | 1.42e-14 | 100.0% |
| 512 × (64×64) | 600.0 ms | 36.8 ms | 16.31× | 1.95e-14 | 100.0% |
| 1,024 × (96×96) | 2645.0 ms | 145.8 ms | 18.14× | 2.75e-14 | 100.0% |

</details>

<details><summary>Fixed internal constants</summary>

CARINA exposes zero tuning knobs on its CLI or Python API. These fixed internal constants live in `src/carina/`:

| Constant | File | Value | Role |
|---|---|---|---|
| EM regime cap | `em_regime.hpp` | M ∈ [1, 4] | BIC Gaussian mixture bound on (log L, mean Q) |
| Short-read null threshold | `carina_short_multik.hpp` | c_null = 2 if λ_null < 0.05, else ⌈λ_null + 6√λ_null + 2⌉; N(≥c) < 100 or mass < 5% | Poisson-tail random-noise abstention |
| Short-read local EC ratios | `carina_short_multik.hpp` | `loc_weak = max(2, r_med/15)`, `loc_confirm = max(3, r_med/4)` | Local relative-coverage error correction |
| Tip / bubble / cross-link | `carina_short_multik.hpp` | Tip ≤ 2.5k (max(200, 2.5k) final); bubble ≤ 20% depth or span > μ + 2.5σ; cross-link 8× local ratio | De Bruijn graph simplification |
| Neighbor-degree outlier ratio | `carina_ec_poa.hpp` | `raw_med_occ >= 8 && nbs < 2`, or `nb_med_deg >= 12 && nbs < 0.25 * nb_med_deg` | Corrupted-read exclusion on the final EC round |
| Strand-concordance G-test | `carina_ec_poa.hpp`, `bethe_potts_phase.hpp` | G > 10.83 with min(r₊, r₋) < 0.06 or max > 5.0 · min + 0.05 | Filters strand-asymmetric variant calls |
| Post-EC minimum read length | `main.cpp` | `seq.size() >= 400` | Drops emptied reads before graph build |
| One-sided overhang MDL | `bethe_potts_phase.hpp` | `fl_one >= 4 && cl >= 4 && sp == 0` | Catches unspanned messy ONT overhangs |
| Second-haplotype span gate | `carina_phased_graph.hpp` | `dip_arm_bp * 50 >= hap1_len` (≥ 2% chain span) | Prevents single-bubble chromosome duplication |
| Bethe-Hessian bulk margin | `bethe_potts_phase.hpp` | λ < −0.05 (−0.25 default in `gpu_bethe.py`) | Local ploidy count K_loc ∈ [1, 6] |
| Myers transitive fuzz | `carina_phased_graph.hpp` | `clamp(max(150, max_ext/10), 150, 1200)` RLE bp | String-graph transitive reduction |
| Homopolymer width | `common.hpp`, `carina_ec_poa.hpp` | `uint16_t` (exact up to 65,000 bp) | Long homopolymer run-length preservation |
| Trio hap-mer k and repeat ceiling | `trio_hapmer.hpp` | k = 31, c_max = clamp(3 · mode, 12, 65000) | Parent-unique marker extraction |
| Parental depth and identity checks | `trio_hapmer.hpp` | Weighted median (c ≥ 2) ≥ 12 (~6×/hap); ≥ 0.5% proband reads with ≥ 15 hits when ≥ 1,000 hap-mers | Exit code 2 on shallow or unrelated parents |
| Hap-mer LLR and propagation | `trio_hapmer.hpp`, `carina_phased_graph.hpp` | ε_h = 0.02 (3.89 nats/SNP); 3 Jacobi rounds (0.65 damping, `phase_prob >= 0.75`); cut at abs(LLR) ≥ 4.6 on both reads; junction/bridge abs(ΔLLR) ≥ 2.0; bubble/partition abs(LLR) ≥ 4.6 | Neighbor-consistent parental phasing |
| Duo Mendelian exclusion | `trio_hapmer.hpp` | ≥ 15 non-supplied-parent 31-mers vs 0 in a shared overlap (±45 bp margin), ≥ 2 opposing votes; partition density ≥ 0.5× sister | Single-parent cutting and assignment |
| Diploid contig partitioning | `trio_hapmer.hpp` | FracMinHash 1/64 (k = 31), sister containment ≥ 0.15 | Haplotype separation of contigs |
| External-memory trigger | `main.cpp` | Explicit `--external-mem`, `--hap1-yak`/`--hap2-yak`, or multi-file `--reads` (no automatic size switch) | Routes HiFi WGS corpora to 64-shard 2-bit stores while keeping single-file ONT/microbial runs in memory |
| LCHIL & coalescent LLR | `common.hpp`, `carina_ext_ec_ovl.hpp` | dL_raw = 0 SNP lifting; PairVote reject LLR < −3.0 × n_obs; 4× med_c yak repeat ceiling | Homopolymer-invariant phasing without over-filtering repeats |
| Cavity Ising BP & polishing | `carina_ext_graph.hpp` | Sparse damped BP over unitigs (J = 0 on 0-SNP edges); softmax E-step + op=1 insertion restoration | Switch-free haplotype phasing and insertion-complete consensus |

</details>

## Limitations

- **External-memory scope:** `--external-mem` (also selected by `--hap1-yak`/`--hap2-yak` or comma-separated multi-file `--reads`) is validated for HiFi long reads only; pass `--external-mem` explicitly for large single-file HiFi sets and concatenate multi-file ONT runs for the default in-memory engine (not ONT, short reads, or BAM/uBAM inputs; BAM with `--external-mem` or multi-file `--reads` exits with code 2). On chr20:10–15 Mb it trails hifiasm on contiguity and duplication (229 contigs, 14.45 Mb, 141.9 / 123.3 kb N50 vs hifiasm's 3 contigs, 10.14 Mb, 4.75 / 5.06 Mb N50), and on full 3.1 Gb HG002 WGS (measured on the v0.4 external-memory engine: 5.94 h and 105.4 GB RAM vs hifiasm's 8.62 h and 118.0 GB, switch 0.25%–0.30%) CARINA trails hifiasm on contig N50 (1.90–2.21 Mb vs 61.8–69.5 Mb) and QV (49.5–49.6 vs 63.5–64.1); the full 3.1 Gb WGS run has not yet been repeated on v0.5.0.
- **In-memory RAM:** 5 Mb bacterial HiFi on the default in-memory engine needs ~10 GiB RAM.
- **Real ONT:** complete chromosomes on the in-memory engine, but more contigs and lower QV than specialists (*E. coli* R10.4: 49 contigs, QV 31.2 vs Flye's 2 contigs, QV 39.3).
- **Real HiFi:** trails hifiasm on diploid yeast (N50 433.2 kb vs 468.9 kb; yak QV 49.0 vs 57.4).
- **Phasing:** in-memory trio needs a long-read proband and ~6×/hap parents, and trails hifiasm on switch rate; experimental single-parent duo mode can lose or duplicate sequence.

Every measured edge case is listed in [CHANGELOG.md](CHANGELOG.md#known-limitations-in-detail).

## Citation

```bibtex
@software{tarashansky2026carina,
  author  = {Tarashansky, Alexander},
  title   = {CARINA: Zero-Tuning Haplotype-Resolved De Novo Genome Assembler},
  version = {0.5.0},
  year    = {2026},
  url     = {https://github.com/openevidence/carina}
}
```

See also [`CITATION.cff`](CITATION.cff).

## License

MIT License — Copyright (c) 2026 Alexander Tarashansky, OpenEvidence. See [`LICENSE`](LICENSE).
