#pragma once

#include "carina/common.hpp"
#include "carina/carina_ext_store.hpp"

#include <algorithm>
#include <atomic>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <deque>
#include <filesystem>
#include <iostream>
#include <mutex>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#else
#ifndef CARINA_OMP_STUBS_DEFINED
#define CARINA_OMP_STUBS_DEFINED
static inline int omp_get_thread_num() { return 0; }
static inline int omp_get_max_threads() { return 1; }
static inline void omp_set_num_threads(int) {}
#endif
#endif

namespace carina_ext {

// =============================================================================
// Information-Theoretic Base-3 RLE Seed Calibration (Zero Platform Flags!)
// - Adjacent RLE bases are always distinct -> entropy = log2(3) = 1.585 bits/bp
// - Distinct canonical RLE K-mers = 2 * 3^(K-1)
// - Bounds random collision probability <= 1e-4 (K <= 31, odd to avoid palindromes)
//   while respecting empirical read error survival (e^-0.75)
// =============================================================================
struct RleSeedParams {
    int K = 25;
    int W = 31;
};

static inline RleSeedParams calibrate_rle_seed(uint64_t total_rle_bases, double emp_eps_rle) {
    // Effective genome RLE length scale (~total / 30, clamped >= 1e6)
    double g_est = std::max(1e6, (double)total_rle_bases / 30.0);
    // Require 2 * 3^(K-1) >= g_est / 1e-4  =>  K >= 1 + ceil(log3(5000 * g_est))
    double need_space = 5000.0 * g_est;
    int k_coll = 1 + (int)std::ceil(std::log(need_space) / std::log(3.0));
    // Survival bound: (1 - 2*eps)^K >= exp(-0.75)  =>  K <= 0.375 / eps
    double eps_eff = std::clamp(emp_eps_rle, 0.001, 0.08);
    int k_surv = (int)std::floor(0.375 / eps_eff);
    int K = std::clamp(std::min(k_coll, k_surv), 15, 31);
    if ((K & 1) == 0) K = (K > 15) ? (K - 1) : 15; // odd K prevents palindromes without exceeding survival bound

    // Smooth continuous logarithmic scaling of minimizer window W with corpus size
    // (density = 2 / (W + 1), naturally denser at higher empirical read error rates)
    double log_scale = std::max(0.0, std::log10((double)std::max<uint64_t>(total_rle_bases, 10000000ULL) / 1e7));
    int W = std::clamp((int)std::llround(17.0 + 14.0 * log_scale), 17, 73);
    W = std::min(W, std::clamp((int)std::llround(0.45 / eps_eff), 15, 73));
    W |= 1;
    return {K, W};
}

// =============================================================================
// O(L) Monotonic-Deque Canonical RLE (K, W) Minimizer Extractor (K <= 31 -> 62-bit exact key!)
// =============================================================================
struct RleMin {
    uint64_t key;   // exact canonical 2K-bit RLE k-mer (zero hash collisions!)
    uint32_t pos;   // 0-based RLE start position
    uint8_t ori;    // 0 if fwd <= rc, 1 if rc < fwd
};

static inline void extract_rle_minimizers(
    const std::string& rle_bases,
    int K,
    int W,
    std::vector<RleMin>& out
) {
    out.clear();
    const int n = (int)rle_bases.size();
    if (n < K) return;
    const int n_km = n - K + 1;
    const uint64_t kmask = (K == 32) ? ~0ULL : ((1ULL << (2 * K)) - 1ULL);
    const int shift = (K - 1) * 2;
    const int eff_W = std::min(W, n_km);

    out.reserve((size_t)(2 * n_km / std::max(2, eff_W + 1) + 16));

    struct KItem {
        uint64_t h;
        uint64_t key;
        uint32_t pos;
        uint8_t ori;
    };

    // Ring-buffer monotonic deque (zero dynamic allocation per window!)
    std::vector<KItem> dq((size_t)eff_W + 2);
    size_t head = 0, tail = 0;
    const size_t dq_cap = dq.size();
    auto dq_empty = [&]() { return head == tail; };
    auto dq_back = [&]() -> const KItem& { return dq[(tail + dq_cap - 1) % dq_cap]; };
    auto dq_front = [&]() -> const KItem& { return dq[head]; };
    auto dq_push = [&](const KItem& it) {
        dq[tail] = it;
        tail = (tail + 1) % dq_cap;
    };
    auto dq_pop_back = [&]() { tail = (tail + dq_cap - 1) % dq_cap; };
    auto dq_pop_front = [&]() { head = (head + 1) % dq_cap; };

    uint64_t kf = 0, kr = 0;
    uint32_t last_emitted = UINT32_MAX;

    for (int i = 0; i < n; ++i) {
        uint64_t b = (uint64_t)carina::base2code(rle_bases[i]) & 3ULL;
        kf = ((kf << 2) | b) & kmask;
        kr = (kr >> 2) | ((3ULL - b) << shift);
        if (i >= K - 1) {
            uint32_t p = (uint32_t)(i - K + 1);
            uint8_t ori = (kf <= kr) ? 0u : 1u;
            uint64_t ck = ori ? kr : kf;
            uint64_t h = carina::splitmix64(ck ^ 0x9E3779B97F4A7C15ULL);

            // Pop expired front
            while (!dq_empty() && dq_front().pos + (uint32_t)eff_W <= p) {
                dq_pop_front();
            }
            // Maintain strictly increasing hash (tie-break: smaller pos -> deterministic!)
            while (!dq_empty() && dq_back().h > h) {
                dq_pop_back();
            }
            dq_push({h, ck, p, ori});

            if ((int)p >= eff_W - 1) {
                const auto& mn = dq_front();
                if (mn.pos != last_emitted) {
                    out.push_back({mn.key, mn.pos, mn.ori});
                    last_emitted = mn.pos;
                }
            }
        }
    }
}

// =============================================================================
// 64-Shard External-Memory Disk-Spilled Compact CSR Minimizer Index
// - 64-bit posting and offset indexing (no 32-bit posting-count overflow)
// - Packs (rid: 31 bits, ori: 1 bit, pos: 32 bits) into 8 bytes per posting
// =============================================================================
class ShardedRleIndex {
public:
    static constexpr int N_SHARDS = 64;

    struct KeyEntry {
        uint64_t key;
        uint64_t beg; // 64-bit start offset into postings
        uint32_t len; // number of retained postings for this key
        uint32_t raw_occ; // original genomic multiplicity (for repeat awareness)
    };

    struct RawRec {
        uint64_t key;
        uint64_t val; // ((uint64_t)rid << 33) | ((uint64_t)ori << 32) | (uint32_t)pos
    };

    int K = 31;
    int W = 51;
    uint64_t med_occ = 20;
    uint64_t max_repeat_occ = 256;
    uint64_t soft_keep = 96;
    uint64_t total_raw_seeds = 0;
    uint64_t total_kept_postings = 0;
    uint64_t total_kept_keys = 0;

    std::array<std::vector<KeyEntry>, N_SHARDS> shard_keys;
    std::vector<uint64_t> postings; // flat compact 8-byte/posting CSR array

    static inline int shard_of(uint64_t key) {
        return (int)((carina::splitmix64(key) >> 58) & 63ULL);
    }

    static inline uint64_t pack_val(uint32_t rid, uint8_t ori, uint32_t pos) {
        return ((uint64_t)rid << 33) | ((uint64_t)(ori & 1u) << 32) | (uint64_t)pos;
    }

    static inline uint32_t unpack_rid(uint64_t val) { return (uint32_t)(val >> 33); }
    static inline uint8_t  unpack_ori(uint64_t val) { return (uint8_t)((val >> 32) & 1ULL); }
    static inline uint32_t unpack_pos(uint64_t val) { return (uint32_t)(val & 0xFFFFFFFFULL); }

    void clear() {
        for (auto& sk : shard_keys) { sk.clear(); sk.shrink_to_fit(); }
        postings.clear();
        postings.shrink_to_fit();
    }

    // Build index over a PackedReadStore using 64 temporary disk shards in `tmp_dir`
    bool build_from_reads(
        const PackedReadStore& store,
        int k_seed,
        int w_seed,
        const std::string& tmp_dir,
        int n_threads,
        const std::vector<uint8_t>* skip_mask = nullptr,
        uint64_t override_med_occ = 0,
        uint64_t override_max_rep = 0
    ) {
        (void)n_threads;
        clear();
        K = k_seed;
        W = w_seed;
        total_raw_seeds = 0;
        total_kept_postings = 0;
        total_kept_keys = 0;

        std::error_code dir_ec;
        std::filesystem::create_directories(tmp_dir, dir_ec);
        std::array<std::string, N_SHARDS> shard_paths;
        std::array<FILE*, N_SHARDS> shard_fps{};
        std::array<std::mutex, N_SHARDS> shard_mtx;
        std::array<uint64_t, N_SHARDS> shard_counts{};

        auto cleanup_shards = [&]() {
            for (int s = 0; s < N_SHARDS; ++s) {
                if (shard_fps[s]) { std::fclose(shard_fps[s]); shard_fps[s] = nullptr; }
                if (!shard_paths[s].empty()) {
                    std::error_code ec; std::filesystem::remove(shard_paths[s], ec);
                }
            }
            std::error_code ec;
            std::filesystem::remove(tmp_dir, ec);
        };

        for (int s = 0; s < N_SHARDS; ++s) {
            char fn[64];
            std::snprintf(fn, sizeof(fn), "rle_shard_%02d.bin", s);
            shard_paths[s] = tmp_dir + "/" + fn;
            shard_fps[s] = std::fopen(shard_paths[s].c_str(), "wb");
            if (!shard_fps[s]) {
                cleanup_shards();
                return false;
            }
        }

        const uint32_t N = (uint32_t)store.size();
        std::atomic<bool> io_err{false};
        // Phase 1: Parallel extraction into 64 disk shards
        #pragma omp parallel num_threads(n_threads)
        {
            carina::RLESeq rle;
            std::vector<RleMin> mins;
            std::array<std::vector<RawRec>, N_SHARDS> local_bufs;
            for (int s = 0; s < N_SHARDS; ++s) local_bufs[s].reserve(4096);

            auto flush_shard = [&](int s) {
                if (local_bufs[s].empty() || io_err.load(std::memory_order_relaxed)) {
                    local_bufs[s].clear();
                    return;
                }
                std::lock_guard<std::mutex> lk(shard_mtx[s]);
                size_t n = local_bufs[s].size();
                if (std::fwrite(local_bufs[s].data(), sizeof(RawRec), n, shard_fps[s]) != n) {
                    io_err.store(true, std::memory_order_relaxed);
                } else {
                    shard_counts[s] += n;
                }
                local_bufs[s].clear();
            };

            #pragma omp for schedule(dynamic, 64)
            for (uint32_t rid = 0; rid < N; ++rid) {
                if (io_err.load(std::memory_order_relaxed)) continue;
                if (skip_mask && (*skip_mask)[rid]) continue;
                if (store.meta[rid].rle_len < (uint32_t)K) continue;
                store.decode_rle(rid, rle);
                extract_rle_minimizers(rle.bases, K, W, mins);
                for (const auto& m : mins) {
                    int s = shard_of(m.key);
                    local_bufs[s].push_back({m.key, pack_val(rid, m.ori, m.pos)});
                    if (local_bufs[s].size() >= 4096) flush_shard(s);
                }
            }
            for (int s = 0; s < N_SHARDS; ++s) flush_shard(s);
        }

        for (int s = 0; s < N_SHARDS; ++s) {
            if (std::fflush(shard_fps[s]) != 0 || std::fclose(shard_fps[s]) != 0) io_err.store(true);
            shard_fps[s] = nullptr;
            total_raw_seeds += shard_counts[s];
        }
        if (io_err.load()) {
            cleanup_shards();
            return false;
        }

        // Phase 2a: Estimate empirical posting-weighted median coverage med_occ from shards 0..3 (6.25% hash sample)
        {
            std::vector<uint32_t> occ_samp;
            uint64_t non_single_post = 0;
            std::vector<RawRec> buf;
            for (int s = 0; s < 4; ++s) {
                if (shard_counts[s] == 0) continue;
                buf.resize((size_t)shard_counts[s]);
                FILE* fp = std::fopen(shard_paths[s].c_str(), "rb");
                if (!fp || std::fread(buf.data(), sizeof(RawRec), buf.size(), fp) != buf.size()) {
                    if (fp) std::fclose(fp);
                    cleanup_shards();
                    return false;
                }
                std::fclose(fp);
                std::sort(buf.begin(), buf.end(), [](const RawRec& a, const RawRec& b) {
                    return a.key < b.key;
                });
                for (size_t i = 0; i < buf.size(); ) {
                    size_t j = i + 1;
                    while (j < buf.size() && buf[j].key == buf[i].key) ++j;
                    uint64_t occ = j - i;
                    if (occ >= 2) {
                        occ_samp.push_back((uint32_t)std::min<uint64_t>(occ, 1000000ULL));
                        non_single_post += occ;
                    }
                    i = j;
                }
            }
            med_occ = 20;
            if (!occ_samp.empty() && non_single_post > 0) {
                std::sort(occ_samp.begin(), occ_samp.end());
                uint64_t acc = 0, half = non_single_post / 2;
                for (uint32_t o : occ_samp) {
                    acc += o;
                    if (acc >= half) { med_occ = std::max<uint64_t>(6, (uint64_t)o); break; }
                }
            }
            // Copy-number-aware bounds: keep up to 4x med_occ postings per key (preserves 2x-4x segdups!)
            // and only mask ultra-high-copy repeats (> 12x med_occ, e.g. Alu/LINE/centromeric satellites)
            if (override_med_occ > 0) med_occ = override_med_occ;
            soft_keep = std::clamp<uint64_t>(med_occ * 4, 64, 256);
            max_repeat_occ = (override_max_rep > 0) ? override_max_rep : std::max<uint64_t>(256, med_occ * 12);
        }

        // Phase 2b: Ingest all 64 shards into compact CSR (one shard at a time; delete shard file immediately!)
        // Pre-reserve approximate surviving postings (~70% of total_raw_seeds) to avoid reallocations
        postings.reserve((size_t)(total_raw_seeds * 7 / 10 + 1024));
        std::vector<RawRec> buf;
        std::vector<uint64_t> pos_vals, neg_vals;

        for (int s = 0; s < N_SHARDS; ++s) {
            uint64_t cnt = shard_counts[s];
            if (cnt == 0) {
                std::error_code ec; std::filesystem::remove(shard_paths[s], ec);
                continue;
            }
            buf.resize((size_t)cnt);
            FILE* fp = std::fopen(shard_paths[s].c_str(), "rb");
            if (!fp || std::fread(buf.data(), sizeof(RawRec), (size_t)cnt, fp) != (size_t)cnt) {
                if (fp) std::fclose(fp);
                cleanup_shards();
                return false;
            }
            std::fclose(fp);
            { std::error_code ec; std::filesystem::remove(shard_paths[s], ec); }

            // Parallel 256-bucket hash partition and deterministic (key, val) sort inside shard s
            constexpr int NB = 256;
            std::array<size_t, NB> bc{};
            for (const auto& r : buf) bc[(carina::splitmix64(r.key ^ 0xD6E8FEB86659FD93ULL) >> 56) & 255ULL]++;
            std::array<size_t, NB + 1> bo{};
            for (int b = 0; b < NB; ++b) bo[b + 1] = bo[b] + bc[b];
            std::vector<RawRec> sorted_buf(buf.size());
            std::array<size_t, NB> bcur = {};
            for (int b = 0; b < NB; ++b) bcur[b] = bo[b];
            for (const auto& r : buf) {
                size_t b = (size_t)((carina::splitmix64(r.key ^ 0xD6E8FEB86659FD93ULL) >> 56) & 255ULL);
                sorted_buf[bcur[b]++] = r;
            }
            std::vector<RawRec>().swap(buf);
            #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 1)
            for (int b = 0; b < NB; ++b) {
                std::sort(sorted_buf.begin() + (ptrdiff_t)bo[b],
                          sorted_buf.begin() + (ptrdiff_t)bo[b + 1],
                          [](const RawRec& a, const RawRec& c) {
                              if (a.key != c.key) return a.key < c.key;
                              return a.val < c.val;
                          });
            }
            auto& sk = shard_keys[s];
            sk.reserve(sorted_buf.size() / std::max<uint64_t>(2, med_occ / 2) + 256);

            for (size_t i = 0; i < sorted_buf.size(); ) {
                size_t j = i + 1;
                while (j < sorted_buf.size() && sorted_buf[j].key == sorted_buf[i].key) ++j;
                uint64_t occ = j - i;
                if (occ >= 2 && occ <= max_repeat_occ) {
                    uint64_t beg = (uint64_t)postings.size();
                    if (occ <= soft_keep) {
                        for (size_t k = i; k < j; ++k) postings.push_back(sorted_buf[k].val);
                    } else {
                        // Deterministic longest-first strand-balanced thinning (strictly total order, zero UB!)
                        pos_vals.clear(); neg_vals.clear();
                        for (size_t k = i; k < j; ++k) {
                            uint64_t v = sorted_buf[k].val;
                            uint32_t rid = unpack_rid(v);
                            bool pneg = (unpack_ori(v) != 0) ^ store.is_flipped(rid);
                            if (pneg) neg_vals.push_back(v); else pos_vals.push_back(v);
                        }
                        auto cmp_long = [&](uint64_t a, uint64_t b) {
                            uint32_t la = store.meta[unpack_rid(a)].len;
                            uint32_t lb = store.meta[unpack_rid(b)].len;
                            if (la != lb) return la > lb;
                            return a < b;
                        };
                        size_t half = (size_t)(soft_keep / 2);
                        size_t tp = std::min(pos_vals.size(), half);
                        size_t tn = std::min(neg_vals.size(), (size_t)soft_keep - tp);
                        if (tp + tn < (size_t)soft_keep && pos_vals.size() > tp)
                            tp = std::min(pos_vals.size(), (size_t)soft_keep - tn);
                        if (pos_vals.size() > tp) {
                            std::nth_element(pos_vals.begin(), pos_vals.begin() + tp, pos_vals.end(), cmp_long);
                            pos_vals.resize(tp);
                        }
                        if (neg_vals.size() > tn) {
                            std::nth_element(neg_vals.begin(), neg_vals.begin() + tn, neg_vals.end(), cmp_long);
                            neg_vals.resize(tn);
                        }
                        size_t prev_sz = postings.size();
                        for (uint64_t v : pos_vals) postings.push_back(v);
                        for (uint64_t v : neg_vals) postings.push_back(v);
                        std::sort(postings.begin() + (ptrdiff_t)prev_sz, postings.end());
                    }
                    uint32_t kept = (uint32_t)(postings.size() - beg);
                    sk.push_back({sorted_buf[i].key, beg, kept, (uint32_t)std::min<uint64_t>(occ, 0xFFFFFFFFULL)});
                }
                i = j;
            }
            // Sort shard_keys[s] by key for fast O(log N) binary search!
            std::sort(sk.begin(), sk.end(), [](const KeyEntry& a, const KeyEntry& b) {
                return a.key < b.key;
            });
            total_kept_keys += sk.size();
        }
        std::vector<RawRec>().swap(buf);
        cleanup_shards();
        postings.shrink_to_fit();
        total_kept_postings = (uint64_t)postings.size();
        return true;
    }

    // Build index directly over a vector of contig strings (for Stage D streaming polishing, base-3 K-mers!)
    bool build_from_contigs(
        const std::vector<std::string>& c_rle_bases,
        int k_seed,
        int w_seed,
        int n_threads,
        uint32_t max_occ_contig = 64
    ) {
        (void)n_threads;
        clear();
        K = k_seed;
        W = w_seed;
        total_raw_seeds = 0;
        total_kept_postings = 0;
        total_kept_keys = 0;

        const uint32_t C = (uint32_t)c_rle_bases.size();
        std::array<std::vector<RawRec>, N_SHARDS> sh_recs;
        std::array<std::mutex, N_SHARDS> sh_mtx;

        #pragma omp parallel num_threads(n_threads)
        {
            std::vector<RleMin> mins;
            std::array<std::vector<RawRec>, N_SHARDS> loc;
            #pragma omp for schedule(dynamic, 1)
            for (uint32_t cid = 0; cid < C; ++cid) {
                if ((int)c_rle_bases[cid].size() < K) continue;
                extract_rle_minimizers(c_rle_bases[cid], K, W, mins);
                for (const auto& m : mins) {
                    int s = shard_of(m.key);
                    loc[s].push_back({m.key, pack_val(cid, m.ori, m.pos)});
                }
            }
            for (int s = 0; s < N_SHARDS; ++s) {
                if (loc[s].empty()) continue;
                std::lock_guard<std::mutex> lk(sh_mtx[s]);
                sh_recs[s].insert(sh_recs[s].end(), loc[s].begin(), loc[s].end());
            }
        }

        for (int s = 0; s < N_SHARDS; ++s) total_raw_seeds += sh_recs[s].size();

        #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 1)
        for (int s = 0; s < N_SHARDS; ++s) {
            std::sort(sh_recs[s].begin(), sh_recs[s].end(), [](const RawRec& a, const RawRec& b) {
                if (a.key != b.key) return a.key < b.key;
                return a.val < b.val;
            });
        }

        postings.reserve((size_t)total_raw_seeds);
        for (int s = 0; s < N_SHARDS; ++s) {
            const auto& rv = sh_recs[s];
            auto& sk = shard_keys[s];
            for (size_t i = 0; i < rv.size(); ) {
                size_t j = i + 1;
                while (j < rv.size() && rv[j].key == rv[i].key) ++j;
                uint64_t occ = j - i;
                if (occ <= max_occ_contig) {
                    uint64_t beg = (uint64_t)postings.size();
                    for (size_t k = i; k < j; ++k) postings.push_back(rv[k].val);
                    sk.push_back({rv[i].key, beg, (uint32_t)occ, (uint32_t)occ});
                }
                i = j;
            }
            total_kept_keys += sk.size();
            sh_recs[s].clear(); sh_recs[s].shrink_to_fit();
        }
        postings.shrink_to_fit();
        total_kept_postings = (uint64_t)postings.size();
        return true;
    }

    inline const KeyEntry* find_span(uint64_t key) const {
        const auto& sk = shard_keys[shard_of(key)];
        size_t lo = 0, hi = sk.size();
        while (lo < hi) {
            size_t mid = lo + ((hi - lo) >> 1);
            if (sk[mid].key < key) lo = mid + 1;
            else hi = mid;
        }
        if (lo < sk.size() && sk[lo].key == key) return &sk[lo];
        return nullptr;
    }
};

} // namespace carina_ext
