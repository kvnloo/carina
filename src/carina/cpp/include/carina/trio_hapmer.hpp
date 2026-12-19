#pragma once
#include "carina/common.hpp"
#include "carina/rle_overlap.hpp"
#include "carina/bethe_potts_phase.hpp"
#include "carina/string_graph.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <unordered_map>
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

namespace carina {

enum class TrioMode : uint8_t {
    NONE = 0,
    DUO_MATERNAL = 1,
    DUO_PATERNAL = 2,
    FULL_TRIO = 3
};

struct KmerThreshold {
    int c_min = 2;
    int c_max = 250;
    int raw_mode = 0;
    int c_mode = 20;
    uint64_t total_distinct = 0;
    uint64_t solid_distinct = 0;
};

// Exact 2-bit canonical k=31 k-mer encoding (fits in 62 bits -> zero collisions)
static inline int encode_base_strict(char c) {
    switch (c) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': return 3;
        default: return -1;
    }
}

static constexpr int TRIO_K = 31;
static constexpr uint64_t TRIO_KMASK = (1ULL << (2 * TRIO_K)) - 1ULL;

class FlatKmerCountMap {
public:
    explicit FlatKmerCountMap(size_t init_cap = 1 << 16) {
        size_t cap = 1024;
        while (cap < init_cap) cap <<= 1;
        keys_.assign(cap, EMPTY);
        vals_.assign(cap, 0);
        mask_ = cap - 1;
    }

    inline void add(uint64_t canon_kmer) {
        if ((size_ + 1) * 10 >= keys_.size() * 7) rehash(keys_.size() * 2);
        uint64_t k = canon_kmer + 1ULL;
        size_t idx = (size_t)(splitmix64(k) & mask_);
        while (true) {
            uint64_t cur = keys_[idx];
            if (cur == EMPTY) {
                keys_[idx] = k;
                vals_[idx] = 1;
                ++size_;
                return;
            }
            if (cur == k) {
                if (vals_[idx] < 65000) ++vals_[idx];
                return;
            }
            idx = (idx + 1) & mask_;
        }
    }

    inline uint16_t get(uint64_t canon_kmer) const {
        if (size_ == 0) return 0;
        uint64_t k = canon_kmer + 1ULL;
        size_t idx = (size_t)(splitmix64(k) & mask_);
        while (true) {
            uint64_t cur = keys_[idx];
            if (cur == EMPTY) return 0;
            if (cur == k) return vals_[idx];
            idx = (idx + 1) & mask_;
        }
    }

    size_t capacity() const { return keys_.size(); }
    size_t size() const { return size_; }
    uint64_t key_at(size_t i) const { return keys_[i]; }
    uint16_t val_at(size_t i) const { return vals_[i]; }
    static constexpr uint64_t EMPTY = 0ULL;

private:
    std::vector<uint64_t> keys_;
    std::vector<uint16_t> vals_;
    size_t mask_ = 0;
    size_t size_ = 0;

    void rehash(size_t new_cap) {
        std::vector<uint64_t> nk(new_cap, EMPTY);
        std::vector<uint16_t> nv(new_cap, 0);
        size_t nmask = new_cap - 1;
        for (size_t i = 0; i < keys_.size(); ++i) {
            uint64_t k = keys_[i];
            if (k == EMPTY) continue;
            size_t idx = (size_t)(splitmix64(k) & nmask);
            while (nk[idx] != EMPTY) idx = (idx + 1) & nmask;
            nk[idx] = k;
            nv[idx] = vals_[i];
        }
        keys_.swap(nk);
        vals_.swap(nv);
        mask_ = nmask;
    }
};

class FlatHapmerSet {
public:
    void init(size_t expected) {
        size_t cap = 1024;
        while (cap < expected * 2 + 16) cap <<= 1;
        keys_.assign(cap, 0ULL);
        labels_.assign(cap, 0);
        mask_ = cap - 1;
        size_ = 0;
    }

    inline void insert(uint64_t canon_kmer, uint8_t label) {
        if (keys_.empty()) init(1024);
        if ((size_ + 1) * 10 >= keys_.size() * 7) rehash(keys_.size() * 2);
        uint64_t k = canon_kmer + 1ULL;
        size_t idx = (size_t)(splitmix64(k) & mask_);
        while (true) {
            uint64_t cur = keys_[idx];
            if (cur == 0ULL) {
                keys_[idx] = k;
                labels_[idx] = label;
                ++size_;
                return;
            }
            if (cur == k) {
                labels_[idx] = label;
                return;
            }
            idx = (idx + 1) & mask_;
        }
    }

    inline uint8_t query(uint64_t canon_kmer) const {
        if (size_ == 0) return 0;
        uint64_t k = canon_kmer + 1ULL;
        size_t idx = (size_t)(splitmix64(k) & mask_);
        while (true) {
            uint64_t cur = keys_[idx];
            if (cur == 0ULL) return 0;
            if (cur == k) return labels_[idx];
            idx = (idx + 1) & mask_;
        }
    }

    size_t size() const { return size_; }

private:
    std::vector<uint64_t> keys_;
    std::vector<uint8_t> labels_;
    size_t mask_ = 0;
    size_t size_ = 0;

    void rehash(size_t new_cap) {
        std::vector<uint64_t> nk(new_cap, 0ULL);
        std::vector<uint8_t> nl(new_cap, 0);
        size_t nmask = new_cap - 1;
        for (size_t i = 0; i < keys_.size(); ++i) {
            uint64_t k = keys_[i];
            if (k == 0ULL) continue;
            size_t idx = (size_t)(splitmix64(k) & nmask);
            while (nk[idx] != 0ULL) idx = (idx + 1) & nmask;
            nk[idx] = k;
            nl[idx] = labels_[i];
        }
        keys_.swap(nk);
        labels_.swap(nl);
        mask_ = nmask;
    }
};

// 64-shard deterministic parallel canonical k=31 spectrum counter
struct ShardedKmerCounts {
    static constexpr int N_SHARDS = 64;
    static constexpr size_t HIST_BINS = 4096;
    std::array<FlatKmerCountMap, N_SHARDS> shards;
    std::array<uint64_t, HIST_BINS> hist{};
    KmerThreshold thr;

    static inline int shard_of(uint64_t canon_kmer) {
        return (int)(splitmix64(canon_kmer) >> 58) & (N_SHARDS - 1);
    }

    inline uint16_t get(uint64_t canon_kmer) const {
        return shards[shard_of(canon_kmer)].get(canon_kmer);
    }

    // Data-driven k-mer spectrum valley (error cutoff c_min) and diploid/haploid mode discovery
    void calibrate_thresholds() {
        hist.fill(0);
        uint64_t tot = 0;
        for (int s = 0; s < N_SHARDS; ++s) {
            const auto& m = shards[s];
            for (size_t i = 0; i < m.capacity(); ++i) {
                if (m.key_at(i) == FlatKmerCountMap::EMPTY) continue;
                uint16_t v = m.val_at(i);
                ++tot;
                hist[std::min<size_t>(v, HIST_BINS - 1)]++;
            }
        }
        thr.total_distinct = tot;
        if (tot == 0) {
            thr.c_min = 2; thr.c_max = 100; thr.c_mode = 10; thr.solid_distinct = 0;
            return;
        }

        auto sm = [&](int c) -> double {
            if (c <= 1) return (double)hist[1];
            int lo = std::max(1, c - 1);
            int hi = std::min<int>((int)HIST_BINS - 2, c + 1);
            return ((double)hist[lo] + 2.0 * (double)hist[c] + (double)hist[hi]) * 0.25;
        };

        // 1. Descend from c=1 to the first local minimum before a sustained rise (sequencing-error valley)
        int valley = 2;
        bool found_valley = false;
        for (int c = 2; c < (int)HIST_BINS - 3; ++c) {
            if (sm(c) <= sm(c - 1) && sm(c + 1) > sm(c) && sm(c + 2) > sm(c)) {
                valley = c;
                found_valley = true;
                break;
            }
        }

        // 2. Find primary coverage mode strictly above the valley
        int search_start = found_valley ? (valley + 1) : 3;
        int best_mode = search_start;
        double best_h = -1.0;
        for (int c = search_start; c < (int)HIST_BINS - 2; ++c) {
            double v = sm(c);
            if (v > best_h) {
                best_h = v;
                best_mode = c;
            }
        }

        // 3. Refine valley as argmin strictly left of the heterozygous/haploid peak (<= best_mode/2)
        if (best_mode >= 4 && best_h > 0.0) {
            int argmin_c = 2;
            uint64_t argmin_v = hist[2];
            int upper = std::max(2, best_mode / 2);
            for (int c = 2; c <= upper; ++c) {
                if (hist[c] < argmin_v) {
                    argmin_v = hist[c];
                    argmin_c = c;
                }
                if (c >= 3 && hist[c] > argmin_v * 2 && hist[c + 1] > hist[c]) break;
            }
            valley = std::max(2, argmin_c);
        } else {
            valley = 2;
            best_mode = std::max(4, best_mode);
        }

        // Error-immune occurrence-weighted median across c >= 2 (equals ~2x haploid depth on diploid parents;
        // e.g. ~6 at 3x/hap, ~14 at 7x/hap, ~32 at 20x/hap Illumina 2x150 — unaffected by c=2 error k-mers!)
        uint64_t mass_ge2 = 0;
        for (int c = 2; c < (int)HIST_BINS; ++c) mass_ge2 += (uint64_t)c * hist[c];
        int occ_med = 0;
        if (mass_ge2 > 0) {
            uint64_t acc = 0;
            for (int c = 2; c < (int)HIST_BINS; ++c) {
                acc += (uint64_t)c * hist[c];
                if (acc * 2 >= mass_ge2) { occ_med = c; break; }
            }
        }
        thr.raw_mode = occ_med;
        thr.c_min = valley;
        thr.c_mode = best_mode;
        // High-copy repeat ceiling: 3x primary coverage mode (excludes repetitive multi-copy k-mers)
        thr.c_max = std::clamp(3 * best_mode, 12, 65000);

        uint64_t solid = 0;
        for (int c = thr.c_min; c <= std::min<int>(thr.c_max, (int)HIST_BINS - 1); ++c) {
            solid += hist[c];
        }
        thr.solid_distinct = solid;
    }
};

static inline void count_canonical_kmers(
    const std::vector<std::string>& seqs,
    ShardedKmerCounts& out,
    int n_threads
) {
    const size_t n_seq = seqs.size();
    const int nt = std::max(1, n_threads);
    constexpr size_t BATCH = 4096;

    for (size_t base = 0; base < n_seq; base += BATCH) {
        size_t end = std::min(n_seq, base + BATCH);
        std::vector<std::array<std::vector<uint64_t>, ShardedKmerCounts::N_SHARDS>> tl_bufs(nt);

        #pragma omp parallel num_threads(nt)
        {
            int tid = omp_get_thread_num();
            auto& my_bufs = tl_bufs[tid];
            #pragma omp for schedule(dynamic, 16)
            for (size_t i = base; i < end; ++i) {
                const std::string& s = seqs[i];
                const size_t L = s.size();
                if (L < (size_t)TRIO_K) continue;
                uint64_t fwd = 0, rev = 0;
                int run = 0;
                for (size_t p = 0; p < L; ++p) {
                    int b = encode_base_strict(s[p]);
                    if (b < 0) { fwd = 0; rev = 0; run = 0; continue; }
                    fwd = ((fwd << 2) | (uint64_t)b) & TRIO_KMASK;
                    rev = (rev >> 2) | ((uint64_t)(3 - b) << (2 * (TRIO_K - 1)));
                    if (++run >= TRIO_K) {
                        uint64_t ck = (fwd < rev) ? fwd : rev;
                        my_bufs[ShardedKmerCounts::shard_of(ck)].push_back(ck);
                    }
                }
            }
        }

        #pragma omp parallel for num_threads(nt) schedule(dynamic, 1)
        for (int sh = 0; sh < ShardedKmerCounts::N_SHARDS; ++sh) {
            auto& tbl = out.shards[sh];
            for (int t = 0; t < nt; ++t) {
                for (uint64_t ck : tl_bufs[t][sh]) tbl.add(ck);
                tl_bufs[t][sh].clear();
                tl_bufs[t][sh].shrink_to_fit();
            }
        }
    }
    out.calibrate_thresholds();
}

struct HapmerScore {
    int n_pat = 0;
    int n_mat = 0;
    double llr = 0.0;     // >0 => PATERNAL (hap1), <0 => MATERNAL (hap2); 0.0 when uninformative
    int assigned_hap = 0; // 1 = PAT, 2 = MAT, 0 = unassigned
};

struct TrioHapmerIndex {
    TrioMode mode = TrioMode::NONE;
    std::array<FlatHapmerSet, ShardedKmerCounts::N_SHARDS> shards;
    uint64_t n_pat_hapmers = 0;
    uint64_t n_mat_hapmers = 0;
    KmerThreshold pat_thr, mat_thr, child_thr;

    inline uint8_t query(uint64_t canon_kmer) const {
        return shards[ShardedKmerCounts::shard_of(canon_kmer)].query(canon_kmer);
    }

    // Collect raw-bp start positions of hap-mers with target_label (1 or 2) along sequence s
    void collect_label_positions(const std::string& s, uint8_t target_label, std::vector<int32_t>& pos_out) const {
        pos_out.clear();
        if (mode == TrioMode::NONE || s.size() < (size_t)TRIO_K) return;
        uint64_t fwd = 0, rev = 0;
        int run = 0;
        for (size_t p = 0; p < s.size(); ++p) {
            int b = encode_base_strict(s[p]);
            if (b < 0) { fwd = 0; rev = 0; run = 0; continue; }
            fwd = ((fwd << 2) | (uint64_t)b) & TRIO_KMASK;
            rev = (rev >> 2) | ((uint64_t)(3 - b) << (2 * (TRIO_K - 1)));
            if (++run >= TRIO_K) {
                uint64_t ck = (fwd < rev) ? fwd : rev;
                if (query(ck) == target_label) {
                    pos_out.push_back((int32_t)(p + 1 - TRIO_K));
                }
            }
        }
    }

    // Score any sequence deterministically.
    // - Full Trio: exact symmetric binomial LLR over independent k=31 marker spans (n_pat vs n_mat).
    // - Duo: ONLY presence of solid non-supplied-parent markers yields evidence; marker absence
    //   (n == 0) yields llr = 0.0 (uninformative), never falsely penalizing shared-het or ROH regions!
    HapmerScore score_seq(const std::string& s) const {
        HapmerScore sc;
        if (mode == TrioMode::NONE || s.size() < (size_t)TRIO_K) return sc;
        uint64_t fwd = 0, rev = 0;
        int run = 0;
        for (size_t p = 0; p < s.size(); ++p) {
            int b = encode_base_strict(s[p]);
            if (b < 0) { fwd = 0; rev = 0; run = 0; continue; }
            fwd = ((fwd << 2) | (uint64_t)b) & TRIO_KMASK;
            rev = (rev >> 2) | ((uint64_t)(3 - b) << (2 * (TRIO_K - 1)));
            if (++run >= TRIO_K) {
                uint64_t ck = (fwd < rev) ? fwd : rev;
                uint8_t lab = query(ck);
                if (lab == 1) ++sc.n_pat;
                else if (lab == 2) ++sc.n_mat;
            }
        }
        // Each isolated SNP spans up to TRIO_K=31 overlapping k-mers -> independent marker count ~ raw / TRIO_K
        constexpr double K_EFF = (double)TRIO_K;
        constexpr double EPS_H = 0.02;
        const double log_odds = std::log((1.0 - EPS_H) / EPS_H); // ~3.89 nats per independent informative variant

        if (mode == TrioMode::FULL_TRIO) {
            double np = (double)sc.n_pat / K_EFF;
            double nm = (double)sc.n_mat / K_EFF;
            sc.llr = (np - nm) * log_odds;
            if (sc.llr >= 4.6) sc.assigned_hap = 1;
            else if (sc.llr <= -4.6) sc.assigned_hap = 2;
        } else if (mode == TrioMode::DUO_MATERNAL) {
            // Only PAT (absent-in-mother solid child k-mers) carries positive evidence!
            // Zero markers is uninformative (llr = 0.0), never treated as negative evidence.
            double np = (double)sc.n_pat / K_EFF;
            sc.llr = np * log_odds;
            if (sc.llr >= 4.6) sc.assigned_hap = 1;
        } else if (mode == TrioMode::DUO_PATERNAL) {
            // Only MAT (absent-in-father solid child k-mers) carries positive evidence (negative llr = MAT)
            double nm = (double)sc.n_mat / K_EFF;
            sc.llr = -nm * log_odds;
            if (sc.llr <= -4.6) sc.assigned_hap = 2;
        }
        return sc;
    }
};

static inline TrioHapmerIndex build_trio_hapmer_index(
    const std::vector<RawRead>& proband_reads,
    const std::string& maternal_path,
    const std::string& paternal_path,
    int n_threads
) {
    TrioHapmerIndex idx;
    bool has_mat = !maternal_path.empty();
    bool has_pat = !paternal_path.empty();
    if (!has_mat && !has_pat) {
        idx.mode = TrioMode::NONE;
        return idx;
    }

    auto load_parent_seqs = [](const std::string& path) -> std::vector<std::string> {
        std::vector<std::pair<std::string, std::string>> raw;
        if (!read_fastq_file(path, raw)) {
            std::cerr << "[ERROR] Cannot read or parse parental read file: " << path << "\n";
            std::exit(2);
        }
        if (raw.empty()) {
            std::cerr << "[ERROR] Parental read file contains zero reads: " << path << "\n";
            std::exit(2);
        }
        std::vector<std::string> seqs;
        seqs.reserve(raw.size());
        for (auto& kv : raw) seqs.push_back(std::move(kv.first));
        return seqs;
    };
    auto check_parent_depth = [](const KmerThreshold& thr, const char* role, const std::string& path) {
        // Under Poisson parental coverage, mode < 6 yields high allelic dropout (e^-5 = 0.67%+),
        // making parental k-mer absence indistinguishable from dropout. Refuse cleanly with exit 2.
        if (thr.raw_mode < 12 || thr.solid_distinct < 100) {
            std::cerr << "[ERROR] Insufficient " << role << " k-mer coverage (mode=" << thr.raw_mode
                      << ", solid_kmers=" << thr.solid_distinct << ") in " << path
                      << "; at least ~6x per-haplotype (~12x diploid) k-mer depth per parent is required to distinguish absence from dropout.\n";
            std::exit(2);
        }
    };

    if (has_mat && has_pat) {
        idx.mode = TrioMode::FULL_TRIO;
        ShardedKmerCounts mat_cnt, pat_cnt;
        {
            auto mat_seqs = load_parent_seqs(maternal_path);
            count_canonical_kmers(mat_seqs, mat_cnt, n_threads);
        }
        {
            auto pat_seqs = load_parent_seqs(paternal_path);
            count_canonical_kmers(pat_seqs, pat_cnt, n_threads);
        }
        check_parent_depth(mat_cnt.thr, "maternal", maternal_path);
        check_parent_depth(pat_cnt.thr, "paternal", paternal_path);
        idx.mat_thr = mat_cnt.thr;
        idx.pat_thr = pat_cnt.thr;

        std::array<uint64_t, ShardedKmerCounts::N_SHARDS> sh_pat{}, sh_mat{};
        #pragma omp parallel for num_threads(std::max(1, n_threads)) schedule(dynamic, 1)
        for (int sh = 0; sh < ShardedKmerCounts::N_SHARDS; ++sh) {
            const auto& pm = pat_cnt.shards[sh];
            const auto& mm = mat_cnt.shards[sh];
            auto& dst = idx.shards[sh];
            dst.init((pm.size() + mm.size()) / 8 + 64);

            for (size_t i = 0; i < pm.capacity(); ++i) {
                uint64_t k = pm.key_at(i);
                if (k == FlatKmerCountMap::EMPTY) continue;
                uint16_t cp = pm.val_at(i);
                if (cp < pat_cnt.thr.c_min || cp > pat_cnt.thr.c_max) continue;
                uint64_t ck = k - 1ULL;
                if (mm.get(ck) == 0) {
                    dst.insert(ck, 1);
                    ++sh_pat[sh];
                }
            }
            for (size_t i = 0; i < mm.capacity(); ++i) {
                uint64_t k = mm.key_at(i);
                if (k == FlatKmerCountMap::EMPTY) continue;
                uint16_t cm = mm.val_at(i);
                if (cm < mat_cnt.thr.c_min || cm > mat_cnt.thr.c_max) continue;
                uint64_t ck = k - 1ULL;
                if (pm.get(ck) == 0) {
                    dst.insert(ck, 2);
                    ++sh_mat[sh];
                }
            }
        }
        for (int sh = 0; sh < ShardedKmerCounts::N_SHARDS; ++sh) {
            idx.n_pat_hapmers += sh_pat[sh];
            idx.n_mat_hapmers += sh_mat[sh];
        }
    } else {
        idx.mode = has_mat ? TrioMode::DUO_MATERNAL : TrioMode::DUO_PATERNAL;
        ShardedKmerCounts child_cnt, parent_cnt;
        {
            std::vector<std::string> child_seqs;
            child_seqs.reserve(proband_reads.size());
            for (const auto& r : proband_reads) child_seqs.push_back(r.seq);
            count_canonical_kmers(child_seqs, child_cnt, n_threads);
        }
        {
            auto par_seqs = load_parent_seqs(has_mat ? maternal_path : paternal_path);
            count_canonical_kmers(par_seqs, parent_cnt, n_threads);
        }
        check_parent_depth(parent_cnt.thr, has_mat ? "maternal" : "paternal", has_mat ? maternal_path : paternal_path);
        idx.child_thr = child_cnt.thr;
        if (has_mat) idx.mat_thr = parent_cnt.thr;
        else idx.pat_thr = parent_cnt.thr;

        uint8_t other_label = has_mat ? 1 : 2;
        std::array<uint64_t, ShardedKmerCounts::N_SHARDS> sh_cnt{};
        #pragma omp parallel for num_threads(std::max(1, n_threads)) schedule(dynamic, 1)
        for (int sh = 0; sh < ShardedKmerCounts::N_SHARDS; ++sh) {
            const auto& cm = child_cnt.shards[sh];
            const auto& pm = parent_cnt.shards[sh];
            auto& dst = idx.shards[sh];
            dst.init(cm.size() / 8 + 64);

            for (size_t i = 0; i < cm.capacity(); ++i) {
                uint64_t k = cm.key_at(i);
                if (k == FlatKmerCountMap::EMPTY) continue;
                uint16_t cc = cm.val_at(i);
                if (cc < child_cnt.thr.c_min || cc > child_cnt.thr.c_max) continue;
                uint64_t ck = k - 1ULL;
                if (pm.get(ck) == 0) {
                    dst.insert(ck, other_label);
                    ++sh_cnt[sh];
                }
            }
        }
        uint64_t tot_m = 0;
        for (int sh = 0; sh < ShardedKmerCounts::N_SHARDS; ++sh) tot_m += sh_cnt[sh];
        if (has_mat) idx.n_pat_hapmers = tot_m;
        else idx.n_mat_hapmers = tot_m;
    }
    return idx;
}

// Phase-consistent Trio/Duo hap-mer edge cutting and neighbor-graph LLR propagation:
//   - Full Trio: direct binomial hap-mer LLR + 3 damped Jacobi message-passing rounds over
//     Bethe-Potts same-haplotype overlaps (phase_prob >= 0.75) so single-SNP reads (3.89 nats)
//     and reads spanning short homozygous gaps inherit consistent parental phase from agreeing neighbors,
//     while isolated error hits are suppressed by opposing neighbors.
//   - Duo (1 parent): Mendelian exclusion across shared overlaps — when read u carries >= 15
//     non-supplied-parent 31-mers strictly inside its overlap with read v while v carries 0 of them
//     across that exact locus, (u, v) is a cross-parental overlap (cut immediately) and v receives
//     supplied-parent LLR evidence before the same 3-round neighbor-graph propagation.
static inline std::vector<double> apply_trio_hapmer_phasing(
    const std::vector<Template>& templates,
    std::vector<Overlap>& overlaps,
    PhaseSummary& phase,
    const TrioHapmerIndex& idx,
    int n_threads,
    int& n_trio_cuts_out
) {
    (void)n_threads;
    n_trio_cuts_out = 0;
    const int Nt = (int)templates.size();
    std::vector<double> L0(Nt, 0.0);
    if (idx.mode == TrioMode::NONE || Nt == 0) return L0;

    const bool is_duo = (idx.mode == TrioMode::DUO_MATERNAL || idx.mode == TrioMode::DUO_PATERNAL);
    const uint8_t duo_label = (idx.mode == TrioMode::DUO_MATERNAL) ? 1 : 2;
    const double duo_opp_sign = (idx.mode == TrioMode::DUO_MATERNAL) ? -1.0 : 1.0;

    std::vector<std::vector<int32_t>> duo_pos;
    if (is_duo) duo_pos.resize(Nt);

    int n_pat_hit_reads = 0, n_mat_hit_reads = 0;
    #pragma omp parallel for num_threads(std::max(1, n_threads)) reduction(+:n_pat_hit_reads,n_mat_hit_reads) schedule(dynamic, 32)
    for (int i = 0; i < Nt; ++i) {
        HapmerScore sc = idx.score_seq(templates[i].seq);
        L0[i] = sc.llr;
        if (sc.n_pat >= 15) ++n_pat_hit_reads;
        if (sc.n_mat >= 15) ++n_mat_hit_reads;
        if (is_duo) idx.collect_label_positions(templates[i].seq, duo_label, duo_pos[i]);
    }
    // Unrelated / wrong-parent sanity check: if parental spectrum yielded >= 1,000 parent-unique hap-mers
    // yet < 0.5% of proband reads carry even half a SNP span (>= 15 k-mers) from that parent, refuse cleanly!
    if (idx.mode == TrioMode::FULL_TRIO && Nt >= 20) {
        bool pat_missing = (idx.n_pat_hapmers >= 1000 && (int64_t)n_pat_hit_reads * 200 < (int64_t)Nt);
        bool mat_missing = (idx.n_mat_hapmers >= 1000 && (int64_t)n_mat_hit_reads * 200 < (int64_t)Nt);
        if (pat_missing || mat_missing) {
            std::cerr << "[ERROR] Supplied " << (pat_missing ? "paternal" : "maternal")
                      << " reads share virtually no hap-mers with the proband (hit_reads="
                      << (pat_missing ? n_pat_hit_reads : n_mat_hit_reads) << "/" << Nt
                      << "); verify parental sample identity.\n";
            std::exit(2);
        }
    }

    int cuts = 0;

    // In Duo mode, apply exact Mendelian exclusion on overlapping read pairs before neighbor propagation
    if (is_duo) {
        std::vector<int> opp_votes(Nt, 0);
        auto count_in_range = [](const std::vector<int32_t>& v, int32_t lo, int32_t hi) -> int {
            if (v.empty() || lo >= hi) return 0;
            auto it1 = std::lower_bound(v.begin(), v.end(), lo);
            auto it2 = std::upper_bound(it1, v.end(), hi);
            return (int)(it2 - it1);
        };
        std::vector<std::vector<int32_t>> raw_offs(Nt);
        #pragma omp parallel for num_threads(std::max(1, n_threads)) schedule(dynamic, 64)
        for (int i = 0; i < Nt; ++i) {
            const auto& runs = templates[i].rle.runs;
            auto& off = raw_offs[i];
            off.resize(runs.size() + 1, 0);
            int32_t acc = 0;
            for (size_t k = 0; k < runs.size(); ++k) { off[k] = acc; acc += (int32_t)runs[k]; }
            off[runs.size()] = acc;
        }
        auto rle_to_raw = [&](int tid, int rle_pos) -> int32_t {
            const auto& offs = raw_offs[tid];
            if (offs.empty()) return 0;
            int idx_p = std::clamp(rle_pos, 0, (int)offs.size() - 1);
            return offs[idx_p];
        };

        std::vector<uint8_t> cut_flag(overlaps.size(), 0);
        std::vector<int> vote_target(overlaps.size(), -1);

        #pragma omp parallel for num_threads(std::max(1, n_threads)) schedule(dynamic, 256)
        for (size_t oi = 0; oi < overlaps.size(); ++oi) {
            const auto& ov = overlaps[oi];
            if (!ov.keep_edge) continue;
            int u = ov.u, v = ov.v;
            int32_t u_b = rle_to_raw(u, ov.u_beg) + 45;
            int32_t u_e = rle_to_raw(u, ov.u_end) - 45;
            int32_t v_len_rle = (int32_t)templates[v].rle.bases.size();
            int32_t vr_beg = ov.rc ? (v_len_rle - ov.v_end) : ov.v_beg;
            int32_t vr_end = ov.rc ? (v_len_rle - ov.v_beg) : ov.v_end;
            int32_t v_b = rle_to_raw(v, vr_beg) + 45;
            int32_t v_e = rle_to_raw(v, vr_end) - 45;

            int cu = count_in_range(duo_pos[u], u_b, u_e);
            int cv = count_in_range(duo_pos[v], v_b, v_e);
            if (cu >= 15 && cv == 0) {
                cut_flag[oi] = 1;
                vote_target[oi] = v;
            } else if (cv >= 15 && cu == 0) {
                cut_flag[oi] = 1;
                vote_target[oi] = u;
            }
        }
        // Deterministic sequential reduction for thread-count bit-exactness
        for (size_t oi = 0; oi < overlaps.size(); ++oi) {
            if (cut_flag[oi]) {
                overlaps[oi].keep_edge = false;
                ++cuts;
                int tgt = vote_target[oi];
                if (tgt >= 0) opp_votes[tgt]++;
            }
        }
        for (int i = 0; i < Nt; ++i) {
            if (std::abs(L0[i]) < 1e-6 && opp_votes[i] >= 2) {
                L0[i] = duo_opp_sign * 3.89 * std::min(4.0, 0.5 * (double)opp_votes[i]);
            }
        }
    }

    // Build deterministic adjacency of high-confidence same-haplotype overlaps for neighbor-graph propagation
    std::vector<std::vector<int>> same_adj(Nt);
    for (const auto& ov : overlaps) {
        if (!ov.keep_edge || ov.phase_prob < 0.75) continue;
        // Never propagate across an already-clear direct parental conflict!
        if (L0[ov.u] * L0[ov.v] < 0.0 && std::min(std::abs(L0[ov.u]), std::abs(L0[ov.v])) >= 3.0) continue;
        same_adj[ov.u].push_back(ov.v);
        same_adj[ov.v].push_back(ov.u);
    }
    for (int i = 0; i < Nt; ++i) {
        if (same_adj[i].size() > 1) {
            std::sort(same_adj[i].begin(), same_adj[i].end());
            same_adj[i].erase(std::unique(same_adj[i].begin(), same_adj[i].end()), same_adj[i].end());
        }
    }

    // 3 damped Jacobi message-passing rounds (strictly deterministic & thread-count invariant!)
    std::vector<double> L_cur = L0;
    std::vector<double> L_next(Nt, 0.0);
    for (int it = 0; it < 3; ++it) {
        #pragma omp parallel for num_threads(std::max(1, n_threads)) schedule(dynamic, 64)
        for (int i = 0; i < Nt; ++i) {
            const auto& nbs = same_adj[i];
            if (nbs.empty()) {
                L_next[i] = L0[i];
                continue;
            }
            double sum = 0.0;
            int n_inf = 0;
            for (int v : nbs) {
                double lv = L_cur[v];
                if (std::abs(lv) >= 1.5) {
                    sum += std::clamp(lv, -12.0, 12.0);
                    ++n_inf;
                }
            }
            double nb_mean = (n_inf > 0) ? (sum / (double)n_inf) : 0.0;
            L_next[i] = L0[i] + 0.65 * nb_mean;
        }
        L_cur.swap(L_next);
    }

    // Symmetric cross-parental edge cutting using propagated LLR (1-SNP reads + neighbors clear >= 3.5 cleanly!)
    #pragma omp parallel for num_threads(std::max(1, n_threads)) reduction(+:cuts) schedule(dynamic, 256)
    for (size_t oi = 0; oi < overlaps.size(); ++oi) {
        auto& ov = overlaps[oi];
        if (!ov.keep_edge) continue;
        double lu = L_cur[ov.u];
        double lv = L_cur[ov.v];
        if (lu * lv < 0.0 && std::min(std::abs(lu), std::abs(lv)) >= 4.6) {
            ov.keep_edge = false;
            ++cuts;
        }
    }
    n_trio_cuts_out = cuts;
    phase.n_cross_hap_cut += cuts;
    return L_cur;
}

struct DiploidPartition {
    std::vector<ContigOut> hap1; // Paternal (or H1 in proband-only)
    std::vector<ContigOut> hap2; // Maternal (or H2 in proband-only)
    int n_pat_assigned = 0;
    int n_mat_assigned = 0;
    int n_hom_shared = 0;
};

// Partition polished contigs into two deterministic diploid haplotypes (hap1 = pat/H1, hap2 = mat/H2)
static inline DiploidPartition partition_diploid_haplotypes(
    const std::vector<ContigOut>& contigs,
    const TrioHapmerIndex& idx
) {
    DiploidPartition out;
    if (contigs.empty()) return out;

    // Deterministic 1/64 FracMinHash canonical 31-mer sketches for homology & identical-duplicate detection
    const int Nc = (int)contigs.size();
    std::vector<std::vector<uint64_t>> c_seeds(Nc);
    constexpr int SK = 31;
    constexpr uint64_t SMASK = (1ULL << (2 * SK)) - 1ULL;
    for (int i = 0; i < Nc; ++i) {
        const auto& s = contigs[i].seq;
        if (s.size() < (size_t)SK) continue;
        uint64_t fwd = 0, rev = 0;
        int run = 0;
        auto& v = c_seeds[i];
        v.reserve(s.size() / 64 + 16);
        for (size_t p = 0; p < s.size(); ++p) {
            int b = encode_base_strict(s[p]);
            if (b < 0) { fwd = 0; rev = 0; run = 0; continue; }
            fwd = ((fwd << 2) | (uint64_t)b) & SMASK;
            rev = (rev >> 2) | ((uint64_t)(3 - b) << (2 * (SK - 1)));
            if (++run >= SK) {
                uint64_t ck = (fwd < rev) ? fwd : rev;
                if ((splitmix64(ck) & 63ULL) == 0ULL) v.push_back(ck);
            }
        }
        std::sort(v.begin(), v.end());
        v.erase(std::unique(v.begin(), v.end()), v.end());
    }

    auto sketch_contain = [&](int i, int j) -> double {
        const auto& a = c_seeds[i];
        const auto& b = c_seeds[j];
        if (a.empty() || b.empty()) return 0.0;
        size_t ia = 0, ib = 0, sh = 0;
        while (ia < a.size() && ib < b.size()) {
            if (a[ia] == b[ib]) { ++sh; ++ia; ++ib; }
            else if (a[ia] < b[ib]) ++ia;
            else ++ib;
        }
        return (double)sh / (double)std::min(a.size(), b.size());
    };

    // Precompute homologous sister graph (sketch_contain >= 0.15); NEVER delete genuine assembled contigs!
    std::vector<std::vector<int>> sisters(Nc);
    for (int i = 0; i < Nc; ++i) {
        for (int j = i + 1; j < Nc; ++j) {
            if (sketch_contain(i, j) >= 0.15) {
                sisters[i].push_back(j);
                sisters[j].push_back(i);
            }
        }
    }

    std::vector<HapmerScore> scores(Nc);
    if (idx.mode != TrioMode::NONE) {
        for (int i = 0; i < Nc; ++i) scores[i] = idx.score_seq(contigs[i].seq);
    }

    // Order contigs deterministically by (|llr| desc, length desc, index asc)
    std::vector<int> order(Nc);
    for (int i = 0; i < Nc; ++i) order[i] = i;
    std::sort(order.begin(), order.end(), [&](int a, int b) {
        double la = std::abs(scores[a].llr), lb = std::abs(scores[b].llr);
        if (std::abs(la - lb) > 1e-6) return la > lb;
        if (contigs[a].seq.size() != contigs[b].seq.size()) return contigs[a].seq.size() > contigs[b].seq.size();
        return a < b;
    });

    std::vector<int> color(Nc, 0); // 1=hap1(pat), 2=hap2(mat), 3=hom(both)
    for (int i : order) {
        if (sisters[i].empty()) {
            // Unpaired / collapsed homozygous contig with no homologous sister -> emit cleanly to BOTH haplotypes!
            color[i] = 3;
            continue;
        }
        // Check already-colored homologous sisters
        int sis_h1 = 0, sis_h2 = 0;
        double max_sis_dens = 0.0;
        for (int j : sisters[i]) {
            if (color[j] == 1) ++sis_h1;
            else if (color[j] == 2) ++sis_h2;
            if (color[j] != 0 && !contigs[j].seq.empty()) {
                max_sis_dens = std::max(max_sis_dens, std::abs(scores[j].llr) / (double)contigs[j].seq.size());
            }
        }
        double li = scores[i].llr;
        double dens_i = contigs[i].seq.empty() ? 0.0 : (std::abs(li) / (double)contigs[i].seq.size());
        bool duo_strong_own = (idx.mode == TrioMode::DUO_MATERNAL || idx.mode == TrioMode::DUO_PATERNAL) &&
                              std::abs(li) >= 4.6 && (max_sis_dens == 0.0 || dens_i >= 0.5 * max_sis_dens);
        if ((idx.mode == TrioMode::FULL_TRIO && std::abs(li) >= 4.6) || duo_strong_own) {
            color[i] = (li > 0.0) ? 1 : 2;
        } else if (sis_h1 > 0 && sis_h2 == 0) {
            color[i] = 2;
        } else if (sis_h2 > 0 && sis_h1 == 0) {
            color[i] = 1;
        } else if (idx.mode != TrioMode::NONE && std::abs(li) >= 1.5) {
            color[i] = (li > 0.0) ? 1 : 2;
        } else {
            color[i] = (sis_h1 > sis_h2) ? 2 : 1;
        }
    }

    const bool has_parents = (idx.mode != TrioMode::NONE);
    for (int i = 0; i < Nc; ++i) {
        ContigOut cc = contigs[i];
        if (color[i] == 3) {
            ContigOut c1 = cc, c2 = cc;
            c1.name = cc.name + "_hap1_hom";
            c2.name = cc.name + "_hap2_hom";
            out.hap1.push_back(std::move(c1));
            out.hap2.push_back(std::move(c2));
            ++out.n_hom_shared;
        } else if (color[i] == 1) {
            cc.name = contigs[i].name + (has_parents ? "_hap1_pat" : "_hap1");
            out.hap1.push_back(std::move(cc));
            ++out.n_pat_assigned;
        } else {
            cc.name = contigs[i].name + (has_parents ? "_hap2_mat" : "_hap2");
            out.hap2.push_back(std::move(cc));
            ++out.n_mat_assigned;
        }
    }
    return out;
}

} // namespace carina
