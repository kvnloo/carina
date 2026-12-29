# CARINA

**Genome assembly with zero tuning knobs across PacBio HiFi, Oxford Nanopore, Illumina paired-end, hybrid, parental Trio, and Hi-C reads.**

CARINA (`carina-asm`) is a single C++20 and OpenMP assembler with a lightweight Python command-line interface. You give it your reads, and it infers seed spacing, error rates, coverage copy numbers, pore-strand consensus, and diploid phasing straight from the data. There are no technology flags, no manual thresholds, and no dataset-specific branches.

![CARINA benchmark overview across 19 bacterial, eukaryotic, and human datasets](figures/fig_v130_benchmarks.png)

## Install

```bash
pip install carina-asm
```

Prebuilt wheels install on Linux (`x86_64`) and macOS (`arm64`), and the source archive compiles cleanly with any C++20 compiler and `zlib`.

## Quick Start

```bash
# Long-read (PacBio HiFi or Oxford Nanopore) haploid or diploid assembly
carina assemble --reads reads.fastq.gz --out assembly.fasta --threads 16

# Phased diploid assembly with parental k-mer tables (Trio)
carina assemble --reads reads.fastq.gz --out all.fa --primary pri.fa --hap1 hap1.fa --hap2 hap2.fa \
    --pat pat.yak --mat mat.yak --threads 32

# Phased diploid assembly with Hi-C read pairs
carina assemble --reads reads.fastq.gz --out all.fa --primary pri.fa --hap1 hap1.fa --hap2 hap2.fa \
    --h1 hic_R1.fastq.gz --h2 hic_R2.fastq.gz --threads 32

# Pure Illumina paired-end or hybrid long-plus-short assembly
carina assemble --reads R1.fastq.gz --reads2 R2.fastq.gz --out short.fa --threads 16
carina assemble --reads long.fastq.gz --short-reads R1.fastq.gz --short-reads2 R2.fastq.gz --out hybrid.fa --threads 16
```

`--out` writes the complete assembly, including both phased haplotypes and homozygous contigs. Pass `--primary`, `--hap1`, and `--hap2` when you also want deduplicated primary and per-haplotype FASTA files.

## Why Use CARINA

- **One engine for every sequencing technology.** PacBio HiFi, Oxford Nanopore, Illumina paired-end, and unlabeled long-plus-short hybrids run through one unified pipeline with the same command.
- **High accuracy and low memory.** On full human diploid Trio sequencing, CARINA reaches 90 Mb primary N50 and QV 69.4 in 63 GiB of memory (nearly half the memory of `hifiasm`). On bacterial and eukaryotic benchmarks, it completes yeast Nanopore in 1.6 GiB, pure Illumina paired-end in about 2 GiB, and chromosome-scale *D. melanogaster*, *A. thaliana*, *C. elegans*, and human chromosomes in a few gigabytes.
- **Deterministic and strand-invariant.** Running on 1, 4, or 8 threads produces the exact same contigs. Reversing the strand of half the reads, shuffling read order, or swapping parental labels leaves the assembly unchanged, and pure-noise or shuffled Hi-C inputs produce zero false contigs or joins.
- **Built for real, messy samples.** CARINA preserves low-copy circular plasmids and minor bacterial strains without dropping them as noise, finishes cleanly on Nanopore datasets mixed with low-depth foreign DNA, and reads gzipped FASTA, FASTQ, and BAM inputs in parallel.

## Headline Benchmarks

The figure above shows all 19 paired datasets across speed, memory, contiguity, base quality, and diploid phasing. Representative assemblies:

| Dataset | Sequencing | Primary N50 | Base Quality (QV) | Peak RAM |
|---|---|---:|---:|---:|
| Human HG002 (chr1, Trio) | PacBio HiFi + parents | 145.8 Mb | 63.5 | 6.4 GiB |
| Human HG002 (chr20, Hi-C) | PacBio HiFi + Hi-C | 64.9 Mb | — | 2.1 GiB |
| Human HG002 (chr20, ONT) | Oxford Nanopore | 27.8 Mb | 25.3 | 7.0 GiB |
| *D. melanogaster* F1 | PacBio HiFi | 21.7 Mb | 55.3 | 7.5 GiB |
| *A. thaliana* | PacBio HiFi | 22.2 Mb | 58.3 | 4.4 GiB |
| *C. elegans* | PacBio HiFi | 11.3 Mb | 60.9 | 3.6 GiB |
| *E. coli* 25922 | Oxford Nanopore | 5.1 Mb | 64.1 | 2.5 GiB |
| *V. cholerae* (675×) | Oxford Nanopore | 3.0 Mb | 31.8 | 4.3 GiB |
| *P. aeruginosa* | Illumina paired-end | 321 kb | 44.9 | 1.8 GiB |

## How It Works

CARINA packs input reads into a disk-backed two-bit store and estimates sequencing error and coverage directly from the homopolymer-compressed k-mer spectrum. It corrects reads with a local haplotype-aware error model, builds an overlap graph without arbitrary fixed cutoffs, and solves integer copy numbers across repeats using a minimum-cost network flow that is guaranteed to terminate. It then walks phased diploid paths using parental markers or Hi-C contacts when supplied, and polishes every contig with a strand-aware consensus model that handles both PacBio and Nanopore homopolymer biases.

## Limitations

- On multiplexed Nanopore runs that contain cross-barcode foreign reads, preserving genuine low-copy replicons can retain small foreign contigs alongside the main chromosomes.
- On very deep (>224×) mixed-depth samples, uniform read thinning can lower the depth of rare (<15×) plasmids or minor co-sequenced species.

## Documentation, History, & License

- **Version history and full per-release tables:** [CHANGELOG.md](CHANGELOG.md)
- **Complete inventory of fixed C++ constants:** [Fixed C++ constant inventory](C3_CONSTANT_AUDIT.md)
- **Citation:** See [CITATION.cff](CITATION.cff)
- **License:** MIT License (Copyright (c) 2026 Alexander Tarashansky, OpenEvidence)
