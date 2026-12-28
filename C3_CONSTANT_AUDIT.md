# CARINA v1.2.0 — Mechanical C3 Constant Audit

- **Engine commit scanned:** `14929a416d2d4d72256879261f54e035022c9daa` (`45` C++20 files under `src/carina/cpp/`, **`243`** mechanically scanned named numeric constants).
- **Base release:** `v1.1.0` (`4d9927424cd3f7ca793a6b43694c945f331a2650`).
- **Wording invariant:** CARINA exposes zero CLI or Python tuning knobs (`zero tuning knobs`), while honestly inventorying every internal dimensionless, mathematical, and infrastructure constant below.

## Constants & Cliffs Retired in v1.2.0

1. **5 dead-end overlap constants retired in `src/carina/cpp/include/carina/v10/ovl_graph.hpp`** (`short_min_ovl`, `short_max_ovl`, `short_end_win`, `dead_w`, `max_dead_key_occ`): replaced by data-driven coverage/read-length derivations with 0 output drift.
2. **3 nominal-size constants retired in `src/carina/cpp/include/carina/v10/hpc_seed.hpp`**: replaced by exact counted 24-byte `HpcIndex` Pass-3 allocations.
3. **Closed non-monotone multi-plasmid cliff (`P0-2`, `src/carina/cpp/include/carina/v10/string_graph.hpp:3081`):** replaced v1.1.0's `if (order.end() - few > few - order.begin())` partition drop with one uniform, strictly monotone per-contig depth bar `artefact_bar = max(kConsensus, flow_depth * flow_alike)`.
4. **Retired short-read bubble-LLR cliffs (`P1-1`, `src/carina/cpp/include/carina/carina_short_multik.hpp`):** removed hardcoded `f >= 0.20` cutoff, `tot > 80.0` sample cap, and fixed `50% vs 5%` alternative rates; replaced by exact Poisson-binomial sequencing-error test using the dataset's own inferred error rate `err_rate` and site count.
5. **Retired hardcoded Trio imbalance crash gate (`P1-4`, `src/carina/cpp/src/main.cpp`):** removed `n_h1 * 200 < Nr` fatal abort in favor of a statistical test of whether the parent carries k-mers matching the child reads (emitting a warning and assembling cleanly for IBD/homozygous/male-X inputs).
6. **Retired global single-depth pooling (`P0-1`, `copy_flow.hpp` / `string_graph.hpp` / `primary_walks.hpp`), raw correlated 31-mer Hi-C repulsion (`P0-3`, `origin.hpp`), single-read routing wipeout (`P0-4`, `main.cpp`), occurrence-weighted spectrum valley jump (`P1-3`, `kmer_spectrum.hpp`), and unscaled Bethe-Hessian rank (`P1-2`, `src/carina/gpu_bethe.py`):** every cure uses zero new heuristic thresholds (exact Poisson likelihood-ratio tests, Fenwick collinear allelic intervals, base-mass read-containment comparison, and scale-invariant normalized Bethe-Hessian spectrum).

## New Infrastructure Constants in v1.2.0 (`14929a41`)

- `src/carina/cpp/src/main.cpp`: glibc `mallopt(M_MMAP_THRESHOLD, 4 * 1024 * 1024)` (`INFRA/TILE`: returns >= 4 MiB temporary arenas immediately to the OS without triggering 32-thread 128 KiB TLB shootdowns; 100% bit-exact output verified across 3 paired datasets).
- `src/carina/cpp/src/main.cpp:87` `kWord = 31` (`INFRA/TILE`: canonical 31-mer word length for short-vs-long read containment comparison).
- `src/carina/cpp/include/carina/carina_short_multik.hpp:2453` `kNone = 0xFFFFFFFFU` (`INFRA/TILE`: uint32 sentinel index).
- `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:1184` `kMostPlaces = uint64_t{1} << 23` (`INFRA/TILE`: memory guard cap on Hi-C shared-word positions).
- `src/carina/cpp/include/carina/v10/read_choice.hpp:76-78` `shard_bits = 6`, `width = 64 - shard_bits` (`INFRA/TILE`: 64-shard streaming page layout).
- `src/carina/cpp/include/carina/v10/read_support.hpp:31` `kSlotsPerBlock = 256u` (`INFRA/TILE`: block allocator granularity).
- `src/carina/cpp/include/carina/v10/shown_versions.hpp`: `kScale = 1e6` fixed-point scaling for thread-deterministic `mol_llr_fp` OpenMP reduction (`INFRA/TILE`, 1t == 4t == 8t == 16t bit-exact).

## Complete Mechanical Named Constant Inventory (243 declarations)

| File:Line | Symbol | Expression | Class |
|---|---|---|---|
| `src/carina/cpp/include/carina/allelic_contigs.hpp:19` | `k` | `31` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/allelic_contigs.hpp:20` | `mask` | `(1ULL << (2 * k)) - 1ULL` | `INFRA/TILE` |
| `src/carina/cpp/include/carina/carina_ext_store.hpp:113` | `kBestQuality` | `3u` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/carina_ext_store.hpp:326` | `page` | `::sysconf(_SC_PAGESIZE)` | `INFRA/TILE` |
| `src/carina/cpp/include/carina/carina_ext_store.hpp:478` | `kLongRead` | `605, kShortRead = 50` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/carina_ext_store.hpp:490` | `kBatchBases` | `64 << 20` | `INFRA/TILE` |
| `src/carina/cpp/include/carina/carina_ext_store.hpp:564` | `FAST_BITS` | `16` | `INFRA/TILE` |
| `src/carina/cpp/include/carina/carina_ext_store.hpp:565` | `FAST_BKTS` | `1ULL << FAST_BITS` | `INFRA/TILE` |
| `src/carina/cpp/include/carina/carina_ext_store.hpp:566` | `FAST_MASK` | `FAST_BKTS - 1ULL` | `INFRA/TILE` |
| `src/carina/cpp/include/carina/carina_ext_store.hpp:588` | `kMaxYakLoadThreads` | `16` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/carina_ext_store.hpp:700` | `HIST_MAX` | `4096` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/carina_ext_store.hpp:791` | `HIST_MAX` | `4096` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/carina_ext_store.hpp:958` | `kShards` | `256` | `INFRA/TILE` |
| `src/carina/cpp/include/carina/carina_ext_store.hpp:994` | `kMost` | `4096` | `INFRA/TILE` |
| `src/carina/cpp/include/carina/carina_short_multik.hpp:64` | `BASE_N` | `4` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/carina_short_multik.hpp:372` | `N_SHARDS` | `256` | `INFRA/TILE` |
| `src/carina/cpp/include/carina/carina_short_multik.hpp:373` | `EMPTY_SLOT` | `0xFFFFFFFFU` | `INFRA/TILE` |
| `src/carina/cpp/include/carina/carina_short_multik.hpp:474` | `K0` | `21` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/carina_short_multik.hpp:475` | `N_SHARDS` | `256` | `INFRA/TILE` |
| `src/carina/cpp/include/carina/carina_short_multik.hpp:479` | `SHARDS_PER_PASS` | `32` | `INFRA/TILE` |
| `src/carina/cpp/include/carina/carina_short_multik.hpp:480` | `MAX_HIST` | `4096` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/carina_short_multik.hpp:680` | `N_SHARDS` | `256` | `INFRA/TILE` |
| `src/carina/cpp/include/carina/carina_short_multik.hpp:703` | `SHARDS_PER_PASS` | `32` | `INFRA/TILE` |
| `src/carina/cpp/include/carina/carina_short_multik.hpp:1105` | `N_SHARDS` | `SolidKmerTable<NW>::N_SHARDS` | `INFRA/TILE` |
| `src/carina/cpp/include/carina/carina_short_multik.hpp:1410` | `N_SHARDS` | `SolidKmerTable<NW>::N_SHARDS` | `INFRA/TILE` |
| `src/carina/cpp/include/carina/carina_short_multik.hpp:1447` | `SHARDS_PER_PASS` | `32` | `INFRA/TILE` |
| `src/carina/cpp/include/carina/carina_short_multik.hpp:2094` | `N_SHARDS` | `256` | `INFRA/TILE` |
| `src/carina/cpp/include/carina/carina_short_multik.hpp:2453` | `kNone` | `0xFFFFFFFFU` | `INFRA/TILE` |
| `src/carina/cpp/include/carina/carina_short_multik.hpp:3315` | `VCAP` | `16384` | `INFRA/TILE` |
| `src/carina/cpp/include/carina/carina_short_multik.hpp:3481` | `K_END` | `21` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/common.hpp:125` | `width` | `std::numeric_limits<uint64_t>::digits` | `INFRA/TILE` |
| `src/carina/cpp/include/carina/common.hpp:126` | `header` | `sizeof(uint64_t) + sizeof(uint32_t)` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/common.hpp:421` | `MAX_RAW_EXP` | `64` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/common.hpp:513` | `block` | `16` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/packed_runs.hpp:163` | `slack` | `64` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/parent_markers.hpp:19` | `bits` | `std::numeric_limits<Word>::digits` | `INFRA/TILE` |
| `src/carina/cpp/include/carina/v10/alignment.hpp:120` | `MIS` | `-8` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/alignment.hpp:121` | `GO` | `-10` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/alignment.hpp:122` | `GE` | `-2` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/alignment.hpp:187` | `step` | `2 - PolGotohScratch::GE` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/alignment.hpp:188` | `open` | `PolGotohScratch::GE - PolGotohScratch::GO` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/alignment.hpp:222` | `NEG` | `-100000000` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/contact_information.hpp:158` | `inf` | `std::numeric_limits<uint64_t>::max()` | `INFRA/TILE` |
| `src/carina/cpp/include/carina/v10/copy_flow.hpp:87` | `kScaleStep` | `8` | `DERIVED` |
| `src/carina/cpp/include/carina/v10/copy_flow.hpp:220` | `kNat` | `67108864.0` | `DERIVED` |
| `src/carina/cpp/include/carina/v10/copy_flow.hpp:221` | `kFar` | `Wide(1) << 120` | `INFRA/TILE` |
| `src/carina/cpp/include/carina/v10/copy_flow.hpp:702` | `kAny` | `1 << 30` | `DERIVED` |
| `src/carina/cpp/include/carina/v10/copy_flow.hpp:735` | `kTieMask` | `65535` | `INFRA/TILE` |
| `src/carina/cpp/include/carina/v10/copy_flow.hpp:780` | `kNoLimit` | `1 << 24` | `INFRA/TILE` |
| `src/carina/cpp/include/carina/v10/copy_flow.hpp:1074` | `kShortest` | `1e-6` | `DERIVED` |
| `src/carina/cpp/include/carina/v10/copy_flow.hpp:1075` | `kApart` | `1, kInStep = 2` | `DERIVED` |
| `src/carina/cpp/include/carina/v10/copy_flow.hpp:1190` | `kSame` | `1.0 / 64.0` | `DERIVED` |
| `src/carina/cpp/include/carina/v10/edit_band.hpp:13` | `width` | `64` | `INFRA/TILE` |
| `src/carina/cpp/include/carina/v10/edit_band.hpp:44` | `block` | `sizeof(Word)` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/edit_band.hpp:143` | `block` | `6` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/edit_band.hpp:144` | `mask` | `(1 << block) - 1` | `INFRA/TILE` |
| `src/carina/cpp/include/carina/v10/gfa_io.hpp:25` | `IO_BUF_BYTES` | `1u << 20` | `INFRA/TILE` |
| `src/carina/cpp/include/carina/v10/gfa_io.hpp:26` | `FASTA_LINE_WIDTH` | `80u` | `INFRA/TILE` |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:31` | `kTipMargin` | `40` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:32` | `kMinReads` | `6` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:45` | `kWeightScale` | `1ULL << 24` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:94` | `kBkt` | `256` | `INFRA/TILE` |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:285` | `kBlock` | `32` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:334` | `kXdrop` | `54` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:343` | `kSure` | `64` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:550` | `kMaxBand` | `128` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:605` | `kMaxDpChunk` | `1200` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:606` | `kBand` | `36` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:675` | `kMaxChainGap` | `12000` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:764` | `kLookback` | `32` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:968` | `kNoBase` | `255u` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:984` | `kLength` | `4u` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:1226` | `kStride` | `256` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:1241` | `kNoBase` | `InfoSiteScratch::kNoBase` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:1762` | `kTileSize` | `2000` | `INFRA/TILE` |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:1785` | `kBatchReads` | `16384u` | `INFRA/TILE` |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:1818` | `kLearnRuns` | `1ULL << 20` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/hap_ec.hpp:1991` | `kShortest` | `350` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:47` | `kMinK` | `15` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:48` | `kSurvLogBudget` | `0.75` | `INFRA/TILE` |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:49` | `kEpsFloor` | `1e-6` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:61` | `kRefCorpusBases` | `10000000ULL` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:62` | `kMinW` | `17` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:63` | `kMaxW` | `71` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:64` | `kWSlope` | `13.0` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:65` | `kErrWBudget` | `0.45` | `INFRA/TILE` |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:86` | `kBlockSlots` | `32` | `INFRA/TILE` |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:87` | `kSlotMask` | `kBlockSlots - 1` | `INFRA/TILE` |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:104` | `kSatMax` | `65535u` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:117` | `kMinBlocks` | `4096` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:319` | `kExactCutoff` | `50000000ULL` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:342` | `N_SHARDS` | `64` | `INFRA/TILE` |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:343` | `N_SUB_BITS` | `12` | `INFRA/TILE` |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:344` | `N_SUB` | `1ULL << N_SUB_BITS` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:556` | `batch_size` | `64` | `INFRA/TILE` |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:601` | `kStackCap` | `132` | `INFRA/TILE` |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:718` | `kHistLen` | `65536` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:807` | `kFlushBuf` | `2048` | `INFRA/TILE` |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:858` | `kMinLowCopyOcc` | `4ULL` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:859` | `kLowCopyFracDen` | `16ULL` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:882` | `kRadix` | `256` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/hpc_seed.hpp:1057` | `kPiece` | `1 << 20` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp:67` | `kCgroupUnlimitedSentinel` | `1ULL << 60` | `INFRA/TILE` |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp:212` | `kSpecK` | `21` | `DERIVED` |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp:213` | `kMinLongReadBp` | `605u` | `DERIVED` |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp:214` | `kMinLongReadRle` | `250u` | `DERIVED` |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp:215` | `kSpecMask` | `(1ULL << 42) - 1ULL` | `INFRA/TILE` |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp:216` | `kSubsampleMask` | `255ULL` | `INFRA/TILE` |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp:217` | `kFlushRawCount` | `1ULL << 22` | `DERIVED` |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp:218` | `kMinModeCov` | `4` | `DERIVED` |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp:219` | `kMinSampUniq` | `16ULL` | `DERIVED` |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp:220` | `kTinyStoreRle` | `65536ULL` | `DERIVED` |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp:221` | `kTinyRetryRle` | `1000000ULL` | `DERIVED` |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp:222` | `kMinEpsHpc` | `1e-5` | `DERIVED` |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp:223` | `kMaxEpsHpc` | `0.25` | `DERIVED` |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp:224` | `kDefaultEpsHpc` | `0.004` | `DERIVED` |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp:225` | `kNoPeakEpsHpc` | `0.05` | `DERIVED` |
| `src/carina/cpp/include/carina/v10/kmer_spectrum.hpp:226` | `kMaxSpecThreads` | `32` | `DERIVED` |
| `src/carina/cpp/include/carina/v10/length_law.hpp:15` | `kRepeats` | `5` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/length_law.hpp:16` | `kSteps` | `8` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/length_places.hpp:28` | `kRepeats` | `LengthLaws::kRepeats` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/length_places.hpp:29` | `kSteps` | `LengthLaws::kSteps` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/ovl_graph.hpp:283` | `kMatchLlr` | `0.788` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/ovl_graph.hpp:284` | `kDiffLlr` | `1.609` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/ovl_graph.hpp:285` | `kResidAlpha` | `0.05` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/ovl_graph.hpp:286` | `kProtTol` | `60` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/ovl_graph.hpp:321` | `kRejected` | `1, kAlong = 2` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/ovl_graph.hpp:345` | `kOvlShards` | `16` | `INFRA/TILE` |
| `src/carina/cpp/include/carina/v10/ovl_graph.hpp:383` | `kFlushVote` | `4096, kFlushCont = 2048, kFlushDov = 2048, kFlushList = 8192` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/ovl_graph.hpp:1077` | `kDiagMaxContRescuePasses` | `64` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/ovl_graph.hpp:1146` | `kSpanTriFuzz` | `16` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/phase_solver.hpp:116` | `kOneMinusEps` | `1.0 - 1e-6` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/phase_solver.hpp:254` | `kFieldScale` | `16.0` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/phase_solver.hpp:255` | `kCouplingScale` | `16.0` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/polish.hpp:54` | `kLocK` | `19` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/polish.hpp:62` | `kStep` | `7` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/polish.hpp:245` | `kWUnit` | `16u` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/polish.hpp:246` | `kMaxInsRle` | `128u` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/polish.hpp:247` | `kEnough` | `kConsensus * kWUnit` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/polish.hpp:248` | `kConfirmed` | `2u` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/read_breaks.hpp:109` | `kOctaves` | `32` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/read_choice.hpp:22` | `word_length` | `31` | `INFRA/TILE` |
| `src/carina/cpp/include/carina/v10/read_choice.hpp:44` | `k` | `word_length` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/read_choice.hpp:76` | `shard_bits` | `6` | `INFRA/TILE` |
| `src/carina/cpp/include/carina/v10/read_choice.hpp:77` | `shards` | `size_t{1} << shard_bits` | `INFRA/TILE` |
| `src/carina/cpp/include/carina/v10/read_choice.hpp:78` | `width` | `64 - shard_bits` | `INFRA/TILE` |
| `src/carina/cpp/include/carina/v10/read_choice.hpp:79` | `shard_mask` | `(uint64_t{1} << width) - 1` | `INFRA/TILE` |
| `src/carina/cpp/include/carina/v10/read_choice.hpp:84` | `per_line` | `64 / sizeof(uint64_t)` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/read_choice.hpp:89` | `bytes_per_entry` | `sizeof(uint64_t) + 2 * sizeof(Group) / per_line` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/read_choice.hpp:95` | `alone` | `uint64_t{1} << 63` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/read_choice.hpp:192` | `starts` | `size_t{1} << 7` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/read_consensus.hpp:124` | `kWitness` | `31` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/read_consensus.hpp:129` | `kMask` | `(1ULL << (2 * kWitness)) - 1ULL` | `INFRA/TILE` |
| `src/carina/cpp/include/carina/v10/read_consensus.hpp:146` | `kK` | `kWitness` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/read_consensus.hpp:149` | `kPiece` | `1 << 20` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/read_errors.hpp:26` | `kBeside` | `3` | `DERIVED` |
| `src/carina/cpp/include/carina/v10/read_errors.hpp:27` | `kBases` | `1u << (2 * (2 * kBeside + 1)), kGaps = 1u << (2 * 2 * kBeside)` | `DERIVED` |
| `src/carina/cpp/include/carina/v10/read_errors.hpp:28` | `kLost` | `4` | `DERIVED` |
| `src/carina/cpp/include/carina/v10/read_errors.hpp:34` | `kUnit` | `1048576.0` | `DERIVED` |
| `src/carina/cpp/include/carina/v10/read_errors.hpp:221` | `kWide` | `32` | `DERIVED` |
| `src/carina/cpp/include/carina/v10/read_placements.hpp:26` | `kOtherBase` | `5.0f` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/read_placements.hpp:65` | `kFurther` | `0.25f` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/read_support.hpp:30` | `kWordsPerBlock` | `8` | `INFRA/TILE` |
| `src/carina/cpp/include/carina/v10/read_support.hpp:31` | `kSlotsPerBlock` | `256u` | `INFRA/TILE` |
| `src/carina/cpp/include/carina/v10/read_support.hpp:43` | `kMinBlocks` | `16384` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/read_support.hpp:130` | `kK` | `31` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/read_support.hpp:131` | `kMask` | `(1ULL << 62) - 1ULL` | `INFRA/TILE` |
| `src/carina/cpp/include/carina/v10/read_support.hpp:132` | `kMaxBytes` | `(size_t)8ULL << 30` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/read_support.hpp:149` | `batch` | `64` | `INFRA/TILE` |
| `src/carina/cpp/include/carina/v10/read_support.hpp:170` | `width` | `detail::BlockedCbf2::kWordsPerBlock` | `INFRA/TILE` |
| `src/carina/cpp/include/carina/v10/run_length.hpp:22` | `kPairs` | `2` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/run_length.hpp:23` | `kRows` | `256` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/run_length.hpp:24` | `kShift` | `63` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/run_length.hpp:25` | `kCols` | `2 * kShift + 1` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/run_length.hpp:26` | `kRead` | `16u` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/run_length.hpp:50` | `kUnit` | `1048576.0` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/run_length.hpp:113` | `kBlock` | `1ULL << 16` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/same_place.hpp:78` | `kUnits` | `4096.0` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/shown_versions.hpp:104` | `kLongest` | `22` | `DERIVED` |
| `src/carina/cpp/include/carina/v10/shown_versions.hpp:196` | `kKinds` | `2` | `DERIVED` |
| `src/carina/cpp/include/carina/v10/shown_versions.hpp:441` | `kLlrScale` | `1048576.0` | `DERIVED` |
| `src/carina/cpp/include/carina/v10/shown_versions.hpp:577` | `kStray` | `1e-3` | `DERIVED` |
| `src/carina/cpp/include/carina/v10/shown_versions.hpp:578` | `kMostVersions` | `8` | `INFRA/TILE` |
| `src/carina/cpp/include/carina/v10/shown_versions.hpp:761` | `kWhole` | `16` | `DERIVED` |
| `src/carina/cpp/include/carina/v10/shown_versions.hpp:915` | `kBeside` | `3` | `DERIVED` |
| `src/carina/cpp/include/carina/v10/site_law.hpp:60` | `kMostNats` | `99` | `INFRA/TILE` |
| `src/carina/cpp/include/carina/v10/site_law.hpp:66` | `kRuns` | `32` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/site_law.hpp:67` | `kKinds` | `2 * (size_t)kRuns` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/site_law.hpp:277` | `kFewReads` | `64` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/site_law.hpp:295` | `kOrders` | `5.0` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/string_graph.hpp:264` | `kHapmerStride` | `4.0` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/string_graph.hpp:1146` | `kModalityShrink` | `64.0` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/types.hpp:113` | `kResidualEps` | `0.0005` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/types.hpp:143` | `BIN_MAGIC` | `0x43563130u` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/types.hpp:144` | `BIN_VERSION` | `6u` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:43` | `GZ_BUF_BYTES` | `1u << 20` | `INFRA/TILE` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:44` | `LINE_BUF_BYTES` | `65536u` | `INFRA/TILE` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:49` | `UL_MIN_K` | `19` | `INFRA/TILE` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:50` | `UL_MAX_K` | `25` | `INFRA/TILE` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:51` | `UL_MINIMIZER_W` | `23` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:52` | `UL_SPACE_MULT` | `4ULL` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:53` | `UL_MAX_OCC` | `2u` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:54` | `UL_NUM_SHARDS` | `64u` | `INFRA/TILE` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:55` | `UL_BKT_BITS` | `10` | `INFRA/TILE` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:56` | `UL_BKTS_PER_SHARD` | `1u << UL_BKT_BITS` | `INFRA/TILE` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:57` | `UL_SHARD_SHIFT` | `58` | `INFRA/TILE` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:58` | `UL_BKT_SHIFT` | `48` | `INFRA/TILE` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:59` | `UL_CHAIN_LOOKBACK` | `64` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:60` | `UL_MAX_GAP_HPC` | `12000` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:61` | `UL_MIN_DRIFT_HPC` | `256` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:62` | `UL_DRIFT_DENOM` | `4` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:63` | `UL_GAP_PENALTY` | `1.0 / 16.0` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:64` | `UL_MIN_CHAIN_HITS` | `4` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:65` | `UL_MIN_SPAN_HPC` | `300` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:66` | `UL_MIN_UNIQ_HITS` | `2` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:67` | `UL_DOM_MULT` | `3` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:68` | `UL_MAX_BRIDGE_HOPS` | `8` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:69` | `UL_LINK_TOL_MIN_HPC` | `2048` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:70` | `UL_LINK_TOL_DENOM` | `2` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:71` | `UL_BATCH_READS` | `256u` | `INFRA/TILE` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:72` | `UL_BATCH_BASES` | `32u << 20` | `INFRA/TILE` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:75` | `HIC_K` | `31` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:76` | `HIC_K_MASK` | `(1ULL << (2 * HIC_K)) - 1ULL` | `INFRA/TILE` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:77` | `HIC_K_SHIFT` | `(HIC_K - 1) * 2` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:78` | `HIC_BKT_BITS` | `16` | `INFRA/TILE` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:79` | `HIC_NUM_BKTS` | `1u << HIC_BKT_BITS` | `INFRA/TILE` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:80` | `HIC_BKT_MASK` | `HIC_NUM_BKTS - 1ULL` | `INFRA/TILE` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:81` | `HIC_NUM_SHARDS` | `64u` | `INFRA/TILE` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:82` | `HIC_SHARD_BKT_SHIFT` | `10` | `INFRA/TILE` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:83` | `HIC_SHARDS_PER_PASS` | `8u` | `INFRA/TILE` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:84` | `HIC_MULTIPASS_BP` | `500000000ULL` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:85` | `HIC_UNITIG_CHUNK_BP` | `1u << 20` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:86` | `HIC_BATCH_PAIRS` | `16384u` | `INFRA/TILE` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:87` | `HIC_DOM_MIN` | `2` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:88` | `HIC_DOM_MULT` | `3` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:958` | `OWNER_BITS` | `64u - (2u * HIC_K - HIC_BKT_BITS)` | `INFRA/TILE` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:959` | `OWNER_MASK` | `(uint32_t{1} << OWNER_BITS) - 1u` | `INFRA/TILE` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:1184` | `kMostPlaces` | `uint64_t{1} << 23` | `INFRA/TILE` |
| `src/carina/cpp/include/carina/v10/ul_hic_hooks.hpp:1283` | `INVALID_PAIR` | `std::numeric_limits<uint64_t>::max()` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/unphased_joins.hpp:18` | `kAnchor` | `2000` | `HARMLESS_FLAT` |
| `src/carina/cpp/include/carina/v10/unphased_joins.hpp:64` | `K` | `40` | `HARMLESS_FLAT` |
| `src/carina/cpp/src/main.cpp:87` | `kWord` | `31` | `INFRA/TILE` |
| `src/carina/cpp/src/main.cpp:249` | `GEOM_SPAN_BP` | `carina_ext::kLongRead` | `HARMLESS_FLAT` |
