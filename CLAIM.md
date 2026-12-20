# CARINA v0.7.0 — Claims, Invariants & Verification

## Scope & Contract

- **Diff scope:** 6 source files changed relative to v0.6.1 (`9bf5ca4`): the 5 external-memory files (`carina_ext_ec_ovl.hpp`, `carina_ext_graph.hpp`, `carina_ext_index.hpp`, `carina_ext_store.hpp`, `main.cpp`) plus `src/carina/cpp/include/carina/carina_short_multik.hpp` (insert-size-derived PE gap ceiling and exact directed-cycle refusal).
- **In-memory engine parity:** The 9 non-short-read in-memory C++ headers (`bethe_potts_phase.hpp`, `carina_ec_poa.hpp`, `carina_phased_graph.hpp`, `short_sa_lcp.hpp`, `string_graph.hpp`, `trio_hapmer.hpp`, `rle_overlap.hpp`, `em_regime.hpp`, `common.hpp`) are SHA-256 byte-identical to v0.6.1; `carina_short_multik.hpp` adds the insert-size-derived PE gap ceiling and exact directed-cycle refusal.
- **Zero tuning knobs:** Zero new CLI flags, C++ flags, or Python keyword arguments were added to `carina.assemble`, `CarinaAssembler`, `cli.py`, or `main.cpp`. CARINA v0.7.0 is described as "zero tuning knobs" rather than "strictly parameter-free" because fixed dimensionless and read-length-relative internal constants remain in `src/carina/` (documented in `README.md` and swept below).

## On-Course Invariants & Exits

| Invariant | Condition | Verified Outcome (v0.7.0) |
|---|---|---|
| Compiler cleanliness | `-Wall -Wextra -Werror` with OpenMP and without OpenMP (`-Wno-unknown-pragmas`, matching macOS builds) | 0 errors, 0 warnings |
| Memory safety (Trio & non-Trio) | ASan + UBSan with `halt_on_error=1` | Clean (exit 0) on non-Trio smoke input and 5-Mb HG002 chr20:10–15 Mb Trio (16,061 reads, 2 end-to-end contigs) |
| Thread & order determinism | 8 threads on original reads vs 4 threads on shuffled reads | Bit-exact identical SHA-256 on both non-Trio and 5-Mb HG002 chr20:10–15 Mb Trio (`59fc41445f595e91...`) |
| Unit tests | `pytest` full suite | 54 / 54 passing |
| Bit-exact DP rewrite | Zero-memset banded NW, lazy X-drop, and fast RLE pair alignment vs v0.6.1 with poisoned scratch buffers | 62,000 alignments (20k NW, 40k X-drop, 2k full), identical digests, 0 sanitizer errors |
| Cross-haplotype deduplication | Same-prefix, `|Δlen| ≤ 50 bp` contig pairs ≥ 1 Mb shared across `hap1` and `hap2` on 3.1-Gb WGS | 0 pairs (0 bp) |
| Graph-cleaning mass budget | `(sb_bp + iso_bp + trim_bp) / (hap1_bp + hap2_bp) ≤ 0.50%` | 0.335% (chr20), 0.196% (chr1), 0.363% (3.1-Gb WGS) |
| Structural exits (WGS) | Alignment-broken splits vs parental T2T HG002v1.1 | `split_50k = 0 / 0`, `split_10k = 2 / 4`, `reloc_10k = 1 / 2` |

## Primary Quantitative Claims (from `benchmarks/v070_benchmarks.json`)

1. **Full 3.1-Gb HG002 Trio WGS (109.07 Gb, 6,833,170 reads, 32-thread x86_64 CPU):**
   - Contig N50 increases from 5.90 / 6.37 Mb (v0.6.1) to 16.05 / 16.52 Mb (2.72× / 2.59×); NG50 increases from 6.54 / 6.60 Mb to 16.76 / 16.61 Mb; alignment-broken NGA50 against parental T2T HG002v1.1 increases from 6.51 / 6.56 Mb to 16.60 / 16.52 Mb (2.55× / 2.52×; hifiasm 0.25.0: 51.72 / 54.86 Mb). Max contig rises from 32.94 / 37.27 Mb to 58.52 / 79.65 Mb.
   - Unique parental reference coverage rises from 98.47% / 98.25% to 98.66% / 98.46% (hifiasm 0.25.0: 99.37% / 99.09%).
   - Overall `yak qv` adjusted QV rises +7.43 / +6.64 from 50.91 / 50.75 to 58.34 / 57.39 (60.63 / 61.59 on contigs ≥ 1 Mb, spanning 2.62 / 2.74 Gb across 267 / 277 contigs; hifiasm 0.25.0: 63.47 / 64.13).
   - Switch error improves to 0.1948% / 0.1411% (v0.6.1: 0.2150% / 0.1727%; hifiasm: 0.2781% / 0.1766%); Hamming error improves to 0.1135% / 0.0821% (v0.6.1: 0.1315% / 0.1035%; hifiasm: 0.1858% / 0.1194%).
   - Wall-clock runtime drops from 5.63 h to 4.74 h (1.82× faster than hifiasm's 8.62 h); peak RSS drops from 106.3 GB to 103.7 GB (14.3 GB below hifiasm's 118.0 GB).
2. **Full HG002 chr20 Trio (66.5 Mb, 32 threads):** NGA50 rises from 10.13 / 7.92 Mb to 22.83 / 26.52 Mb (2.25× / 3.35×; Hap2 exceeds hifiasm's 25.21 Mb N50), 0 / 0 splits ≥ 10 kb, coverage 99.36% / 99.80%, QV_adj 55.56 / 56.65, wall 243.7 s, RSS 9.16 GB. Full chr20 HiFi-only N50 rises from 239.3 / 179.1 kb to 310.3 / 235.0 kb (QV_adj 52.68 / 53.59, 240.2 s).
3. **Sealed blind HG002 chr1 Trio (248 Mb, 32 threads):** Held out untouched during development. N50 rises from 5.16 / 6.66 Mb to 14.98 / 10.25 Mb (NG50 / NGA50: 40.50 / 11.75 Mb; max 42.98 / 40.56 Mb), coverage 99.55% / 99.09%, QV_adj 67.47 / 57.60 (Hap1 exceeds hifiasm's 65.02), switch 0.28% / 0.47%, Hamming 0.16% / 0.26%, wall 882.6 s, RSS 29.10 GB.
4. **5-Mb HG002 chr20:10–15 Mb (16 threads):** Trio resolves into 2 end-to-end contigs (1 per haplotype, 5.05 / 5.05 Mb, Hap1 0.00% switch / 0.00% Hamming / QV_adj 58.40) in 49.2 s. HiFi-only N50 rises from 217.3 / 118.0 kb to 292.1 / 153.6 kb in 49.7 s.

## Constant-Sensitivity Sweep (Full HG002 chr20 Trio)

The 8 key new internal constants in `src/carina/cpp/` were perturbed across `0.5×`–`2×` (or bracketed around the default) and evaluated end-to-end on full 66.5-Mb HG002 chr20 Trio (8 threads per run; reference v0.7.0: NGA50 22.83 / 26.52 Mb, `split_10k` 0/0, coverage 99.36 / 99.80%, QV_adj 55.56 / 56.65, switch 0.432 / 0.378%, drop 0.335%). Every perturbation retained 0/0 structural splits ≥ 10 kb.

| Constant (file) | Default | Tested values | NGA50 H1 / H2 (Mb) | QV_adj H1 / H2 | Switch % H1 / H2 | `split_10k` | Classification |
|---|---|---|---|---|---|---:|---|
| EC GLRT cutoff (`carina_ext_ec_ovl.hpp`) | 2.0 | 1.0 / 4.0 | 22.83/26.52 · 22.83/26.52 | 55.56/56.65 · 55.58/56.73 | 0.432/0.378 · 0.432/0.376 | 0/0 | Flat |
| EC divergence floor (`carina_ext_ec_ovl.hpp`) | 0.015 | 0.0075 / 0.030 | 22.83/26.52 · 22.83/26.52 | 55.56/56.35 · 55.17/57.07 | 0.433/0.378 · 0.433/0.380 | 0/0 | Flat |
| Polisher divergence floor (`carina_ext_graph.hpp`) | 0.015 | 0.0075 / 0.030 | 22.83/26.52 · 22.83/26.52 | 55.56/56.65 · 55.56/56.65 | 0.432/0.378 · 0.432/0.378 | 0/0 | Flat |
| Step 5c2 bridge depth ratio (`carina_ext_graph.hpp`) | 0.90 | 0.60 / 1.20 | 22.83/26.52 · 22.83/26.52 | 55.56/56.65 · 55.56/56.65 | 0.432/0.378 · 0.432/0.378 | 0/0 | Flat |
| Step 7 hom. junction depth (`carina_ext_graph.hpp`) | 1.20 | 0.90 / 1.50 | 22.83/26.52 · 22.83/26.52 | 55.56/56.65 · 55.56/56.65 | 0.432/0.378 · 0.432/0.378 | 0/0 | Flat |
| HP mask boundary (`carina_ext_store.hpp`) | 11 bp | 6 / 22 bp | 22.83/26.52 · 22.83/23.38 | 55.58/57.76 · 55.25/56.48 | 0.432/0.368 · 0.434/0.384 | 0/0 | Derived boundary (matches polisher) |
| Multi-site Trio count (`carina_ext_graph.hpp`) | 2.0× site | 1.0× / 4.0× | 15.13/15.81 · 22.83/26.52 | 55.21/56.52 · 55.56/56.65 | 0.434/0.375 · 0.432/0.378 | 0/0 | Derived (≥ 2 distinct sites) |
| Dominated-chord ratio (`carina_ext_graph.hpp`) | 0.75 | 0.50 / 0.90 | 22.83/26.52 · 15.08/16.98 | 55.55/56.68 · 55.15/56.24 | 0.432/0.376 · 0.433/0.373 | 0/0 | Moderate sensitivity (> 0.75) |

The dense overlap pass removes a fixed error-rate cutoff by reusing `calibrate_rle_seed`'s survival bound `k2 = odd clamp(floor(0.375 / eps), K, 31)`, and the phase-flow pass uses an exact monotone worklist fixed point (no iteration cap).

## Known Discrepancies & Honest Limitations

1. **5-Mb HiFi-only combined-FASTA diploid coverage:** In the frozen 5-Mb HiFi-only check, `all.fa` covers 9,625,526 bp of the combined diploid reference (vs a 9,650,000 bp check floor, −0.25%), down from 9.77 Mb in v0.6.1. Against the single-haplotype paternal reference (`chr20_pat.fa`), v0.7.0 covers 5,055,191 bp (+13 bp more than v0.6.1's 5,055,178 bp); total `all.fa` size dropped from 12.68 Mb to 11.94 Mb (144 → 105 contigs) as redundant overlapping `2n` copies were deduplicated, so `minimap2 --secondary=no` maps the single surviving copy to only one parental haplotype in the diploid reference. No genomic sequence is lost.
2. **Dense pass trigger at very large corpora:** The second overlap pass runs when `n_starved >= 2 && k2 > K && w2 < W`. On a hypothetical corpus large enough that the first-pass calibrator already selects `K = 31` (> ~10¹² RLE bases), `k2 > K` disables the pass even though `w2 < W`. All tested scales (chr20 `K = 25`, chr1 `K = 27`, 3.1-Gb WGS `K = 29`) satisfy `k2 > K`.
3. **Log counter scope & Step 7 bubble-chain collapse:** `sb_bp` now sums superbridge, Z-bar, k-arm thinning, and same-polarity non-identical parallel-arm drops, whereas `sb_red` counts only superbridge and Z-bar reductions. In Step 7 `walk_chain`, when a diploid bubble chain emits two sequences classifying to the same parental haplotype, the redundant copy is suppressed so it is not emitted into both `hap1` and `hap2`; on `chr20` and `chr1` this changed reference coverage by 0.000 pp, and on 3.1-Gb WGS it eliminated 175.2 Mb of cross-haplotype duplicates (reducing `hap1` total from 3.235 Gb to 3.062 Gb and changing `hap1` unique reference coverage by −0.023 pp while `hap2` stayed 98.459%). That pre-existing one-arm bubble selection and same-parent duplicate suppression are not added to `sb_bp` (and `dip_bub` is incremented before the suppression check).
4. **Remaining gap to hifiasm 0.25.0:** WGS NGA50 remains 16.60 / 16.52 Mb vs 51.72 / 54.86 Mb, and overall QV_adj remains 58.34 / 57.39 vs 63.47 / 64.13 (driven primarily by 9,030 / 7,165 small < 50 kb repeat/centromeric contigs, down from 12,879 in v0.6.1 on Hap1). Proband-only HiFi-only contiguity (chr20: 310.3 / 235.0 kb) remains phased-unitig scale rather than pseudo-haplotype scale.
5. **Minor remaining code cleanup:** `FastAln::int_hp2` is unused after the alignment rewrite, and `lab_all` in `main.cpp` is unused after retaining the homopolymer-masked label for `raw_store`. Both produce zero compiler warnings under `-Wall -Wextra -Werror`.
