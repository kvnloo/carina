#pragma once

#include "carina/common.hpp"
#include "carina/string_graph.hpp"
#include "carina/carina_ext_store.hpp"
#include "carina/carina_ext_index.hpp"
#include "carina/carina_ext_ec_ovl.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <queue>
#include <sstream>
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

namespace carina_ext {

// =============================================================================
// 1. Exact Base-Space Overlap Stitching & Unitig Spelling from PackedReadStore
// =============================================================================
struct BaseSplice {
    int a_cut = 0;   // keep a[0..a_cut)
    int b_cut = 0;   // append b[b_cut..lb)
    int ovl_bp = 0;  // (la - a_cut) + b_cut
};

static inline BaseSplice find_exact_base_splice(const std::string& a, const std::string& b, int approx_rle_ovl) {
    const int la = (int)a.size(), lb = (int)b.size();
    if (la == 0 || lb == 0 || approx_rle_ovl <= 0) return {la, 0, 0};

    // Exact raw-bp span of approx_rle_ovl RLE tokens from end of a and start of b
    auto rle_prefix_bp = [](const std::string& s, int n_tok) -> int {
        int bp = 0, tok = 0, n = (int)s.size();
        char prev = 0;
        while (bp < n) {
            char c = s[bp];
            if (c != prev) {
                if (tok >= n_tok) break;
                prev = c; ++tok;
            }
            ++bp;
        }
        return bp;
    };
    auto rle_suffix_bp = [](const std::string& s, int n_tok) -> int {
        int n = (int)s.size(), bp = 0, tok = 0;
        char prev = 0;
        while (bp < n) {
            char c = s[n - 1 - bp];
            if (c != prev) {
                if (tok >= n_tok) break;
                prev = c; ++tok;
            }
            ++bp;
        }
        return bp;
    };

    const int ra = rle_suffix_bp(a, approx_rle_ovl);
    const int rb = rle_prefix_bp(b, approx_rle_ovl);
    const int max_win = std::min(la, lb);
    const int approx_bp = std::clamp((ra + rb) / 2, std::min(50, max_win), max_win);
    const int search_tol = std::max(600, approx_bp / 4);

    // Search outward from the overlap midpoint for an exact, locally unique K-mer anchor
    // so both noisy read ends (3' tip of a, 5' tip of b) are discarded and indels near the
    // tips never shift the splice coordinate.
    auto search_k = [&](int K, BaseSplice& out) -> bool {
        if (max_win < K || approx_bp < K) return false;
        const int margin = std::min(600, std::max(0, (approx_bp - K) / 2));
        const int outer_lo = K;
        const int outer_hi = std::min(la, approx_bp);
        const int inner_lo = std::clamp(K + margin, outer_lo, outer_hi);
        const int inner_hi = std::clamp(approx_bp - std::min(500, std::max(0, (approx_bp - K) / 3)), inner_lo, outer_hi);
        const int mid = (inner_lo + inner_hi) / 2;
        const int step = std::max(60, approx_bp / 32);

        bool have_rep = false;
        int rep_best_d = 1000000000;
        BaseSplice rep_sp{la, approx_bp, approx_bp};

        auto probe_at = [&](int a_from_end) -> bool {
            if (a_from_end < K || a_from_end > la) return false;
            const int a_pos = la - a_from_end;
            const int exp_b = approx_bp - a_from_end;
            const int lo = std::max(0, exp_b - search_tol);
            const int hi = std::min(lb - K, exp_b + search_tol);
            if (lo > hi) return false;
            const char* probe = a.data() + a_pos;
            const char* p = b.data() + lo;
            const char* end = b.data() + hi + 1;
            int hits = 0, best_b = -1, best_d = 1000000000;
            while (p < end) {
                const char* hit = (const char*)std::memchr(p, probe[0], (size_t)(end - p));
                if (!hit) break;
                if (std::memcmp(hit, probe, (size_t)K) == 0) {
                    ++hits;
                    const int pos_b = (int)(hit - b.data());
                    const int d = std::abs(pos_b - exp_b);
                    if (d < best_d) { best_d = d; best_b = pos_b; }
                    if (hits >= 3 && best_d == 0) break;
                }
                p = hit + 1;
            }
            if (best_b < 0) return false;
            const int ovl = best_b + a_from_end;
            if (ovl < K) return false;
            if (hits == 1) {
                out = {a_pos, best_b, ovl};
                return true;
            }
            if (best_d < rep_best_d) {
                rep_best_d = best_d;
                rep_sp = {a_pos, best_b, ovl};
                have_rep = true;
            }
            return false;
        };

        auto scan_range_outward = [&](int r_lo, int r_hi) -> bool {
            const int max_span = std::max(mid - r_lo, r_hi - mid);
            for (int off = 0; off <= max_span; off += step) {
                const int p1 = mid + off;
                if (p1 >= r_lo && p1 <= r_hi && probe_at(p1)) return true;
                if (off > 0) {
                    const int p2 = mid - off;
                    if (p2 >= r_lo && p2 <= r_hi && probe_at(p2)) return true;
                }
            }
            return false;
        };

        if (scan_range_outward(inner_lo, inner_hi)) return true;
        if (inner_lo > outer_lo || inner_hi < outer_hi) {
            if (scan_range_outward(outer_lo, outer_hi)) return true;
        }
        if (have_rep) {
            out = rep_sp;
            return true;
        }
        return false;
    };

    BaseSplice sp{la, approx_bp, approx_bp};
    for (int K : {49, 31, 19}) {
        if (search_k(K, sp)) return sp;
    }
    return {la, std::clamp(approx_bp, 0, max_win), std::clamp(approx_bp, 0, max_win)};
}

static inline int find_exact_base_overlap(const std::string& a, const std::string& b, int approx_rle_ovl) {
    const int max_win = std::min((int)a.size(), (int)b.size());
    return std::clamp(find_exact_base_splice(a, b, approx_rle_ovl).ovl_bp, 0, max_win);
}

static inline void stitch_base_pair(std::string& dst, const std::string& add, int approx_rle_ovl) {
    if (add.empty()) return;
    if (dst.empty()) { dst = add; return; }
    BaseSplice sp = find_exact_base_splice(dst, add, approx_rle_ovl);
    dst.resize((size_t)sp.a_cut);
    if (sp.b_cut < (int)add.size()) {
        dst.append(add.data() + sp.b_cut, add.size() - (size_t)sp.b_cut);
    }
}

static inline void trim_circular_base_seq(std::string& s, int approx_rle_ovl) {
    if (s.size() < 400) return;
    BaseSplice sp = find_exact_base_splice(s, s, approx_rle_ovl);
    if (sp.ovl_bp > 0 && sp.a_cut > sp.b_cut && (size_t)sp.ovl_bp + 200 < s.size()) {
        s.resize((size_t)sp.a_cut);
        if (sp.b_cut > 0) s.erase(0, (size_t)sp.b_cut);
    }
}

// =============================================================================
// 2. Scalable Parallel Bidirected Myers String Graph + Diploid Dual Assembly
// =============================================================================
struct ExtAssemblyOut {
    std::vector<carina::ContigOut> all_contigs;
    std::vector<carina::ContigOut> primary_contigs;
    std::vector<carina::ContigOut> hap1_contigs;
    std::vector<carina::ContigOut> hap2_contigs;

    // Real bidirected unitig GFA records (S + L links)
    struct GfaSeg { std::string name; std::string seq; float depth = 1.0f; };
    struct GfaLink { std::string from; char f_ori; std::string to; char t_ori; int ovl_bp = 0; };
    std::vector<GfaSeg> gfa_segs;
    std::vector<GfaLink> gfa_links;

    uint64_t n_non_contained = 0;
    uint64_t n_dovetail_edges = 0;
    uint64_t n_irred_edges = 0;
    uint64_t n_raw_unitigs = 0;
    uint64_t n_tips_pruned = 0;
    uint64_t n_err_bubbles_popped = 0;
    uint64_t n_superbridges_reduced = 0;
    uint64_t n_superbridge_killed_bp = 0;
    uint64_t n_iso_dropped = 0;
    uint64_t n_iso_dropped_bp = 0;
    uint64_t n_dip_bubbles_unzipped = 0;
    uint64_t n_circular = 0;
};

static inline ExtAssemblyOut ext_assemble_string_graph(
    const PackedReadStore& store,
    const ExtOvlResult& ovl_res,
    const TrioYakFilter& trio,
    int n_threads
) {
    ExtAssemblyOut out;
    auto t0 = std::chrono::steady_clock::now();
    const uint32_t N = (uint32_t)store.size();
    if (N == 0) return out;

    // Step 1: Compact non-contained active reads to dense local IDs 0 .. M-1
    std::vector<int32_t> global2local(N, -1);
    std::vector<uint32_t> local2global;
    local2global.reserve(N / 4 + 64);
    for (uint32_t u = 0; u < N; ++u) {
        if (!ovl_res.is_contained[u] && !ovl_res.is_chimeric[u] && store.meta[u].rle_len >= 250) {
            global2local[u] = (int32_t)local2global.size();
            local2global.push_back(u);
        }
    }
    const int32_t M = (int32_t)local2global.size();
    out.n_non_contained = (uint64_t)M;
    if (M == 0) return out;

    // Strided (step=4) post-EC Trio hap-mer counts on non-contained reads (avoids pre-EC read-label noise)
    std::vector<int32_t> nc_trio1, nc_trio2;
    if (trio.active) {
        nc_trio1.assign((size_t)M, 0);
        nc_trio2.assign((size_t)M, 0);
        #pragma omp parallel num_threads(n_threads)
        {
            std::string rseq;
            #pragma omp for schedule(dynamic, 64)
            for (int32_t i = 0; i < M; ++i) {
                store.decode_seq(local2global[i], rseq);
                auto dc = trio.count_seq_dual(rseq, 11, 4);
                nc_trio1[i] = dc.r1;
                nc_trio2[i] = dc.r2;
            }
        }
    }

    // Median active read length
    int med_read_bp = 12000;
    {
        std::vector<uint32_t> lens(M);
        for (int32_t i = 0; i < M; ++i) lens[i] = store.meta[local2global[i]].len;
        std::nth_element(lens.begin(), lens.begin() + M / 2, lens.end());
        med_read_bp = std::max(1000, (int)lens[M / 2]);
    }

    // Step 2: Build compact bidirected dovetail graph on V = 2*M oriented vertices
    struct Edge {
        int32_t to;
        int32_t ext;
        int32_t shift;
        int32_t ovl;
        float score;
        uint8_t trans;
    };
    const int32_t V = 2 * M;
    std::vector<std::vector<Edge>> adj(V);

    auto add_bidir = [&](int32_t a, int32_t b, int32_t ext_f, int32_t sh_f, int32_t ovl, float sc) {
        if (a == b || a == (b ^ 1) || ext_f <= 0 || sh_f <= 0) return;
        adj[a].push_back({b, ext_f, sh_f, ovl, sc, 0});
        adj[b ^ 1].push_back({a ^ 1, sh_f, ext_f, ovl, sc, 0});
        out.n_dovetail_edges++;
    };

    for (const auto& co : ovl_res.dovetails) {
        int32_t lu = global2local[co.u];
        int32_t lv = global2local[co.v];
        if (lu < 0 || lv < 0) continue;
        int32_t Lu = (int32_t)store.meta[co.u].rle_len;
        int32_t Lv = (int32_t)store.meta[co.v].rle_len;
        int32_t ovl_len = ((co.u_end - co.u_beg) + (co.v_end - co.v_beg)) / 2;
        if (co.u_suffix()) {
            int32_t a = 2 * lu;
            int32_t b = 2 * lv + (co.rc() ? 1 : 0);
            int32_t sh_f = co.u_beg - co.v_beg;
            int32_t ex_f = (Lv - co.v_end) - (Lu - co.u_end);
            add_bidir(a, b, ex_f, sh_f, ovl_len, co.score);
        } else {
            int32_t a = 2 * lv + (co.rc() ? 1 : 0);
            int32_t b = 2 * lu;
            int32_t sh_f = co.v_beg - co.u_beg;
            int32_t ex_f = (Lu - co.u_end) - (Lv - co.v_end);
            add_bidir(a, b, ex_f, sh_f, ovl_len, co.score);
        }
    }

    // Parallel deduplicate & sort each adjacency list by (ext ascending, to ascending)
    #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 1024)
    for (int32_t x = 0; x < V; ++x) {
        auto& ex = adj[x];
        if (ex.size() <= 1) continue;
        std::sort(ex.begin(), ex.end(), [](const Edge& a, const Edge& b) {
            if (a.to != b.to) return a.to < b.to;
            if (a.ovl != b.ovl) return a.ovl > b.ovl;
            return a.ext < b.ext;
        });
        size_t w = 0;
        for (size_t i = 0; i < ex.size(); ++i) {
            if (w == 0 || ex[w - 1].to != ex[i].to) ex[w++] = ex[i];
        }
        ex.resize(w);
        std::sort(ex.begin(), ex.end(), [](const Edge& a, const Edge& b) {
            if (a.ext != b.ext) return a.ext < b.ext;
            return a.to < b.to;
        });
    }

    // Step 3: Parallel Exact Myers Transitive Reduction (zero unordered_set, O(1) L1-cached per-node map!)
    #pragma omp parallel num_threads(n_threads)
    {
        // Tiny flat sorted-neighbor lookup (degree <= 64 -> < 4 KB per thread!)
        struct NbInfo { int32_t to; int32_t ext; int32_t ovl; uint8_t state; };
        std::vector<NbInfo> nb;
        nb.reserve(128);

        auto find_nb = [&](int32_t target) -> NbInfo* {
            size_t lo = 0, hi = nb.size();
            while (lo < hi) {
                size_t mid = lo + ((hi - lo) >> 1);
                if (nb[mid].to < target) lo = mid + 1;
                else hi = mid;
            }
            if (lo < nb.size() && nb[lo].to == target) return &nb[lo];
            return nullptr;
        };

        #pragma omp for schedule(dynamic, 512)
        for (int32_t v = 0; v < V; ++v) {
            auto& ev = adj[v];
            if (ev.size() < 2) continue;
            int32_t max_ext = ev.back().ext;
            int32_t base_fuzz = std::clamp(std::max(150, max_ext / 10), 150, 1200);
            int32_t longest = max_ext + base_fuzz;

            nb.clear();
            for (const auto& e : ev) nb.push_back({e.to, e.ext, e.ovl, 1});
            std::sort(nb.begin(), nb.end(), [](const NbInfo& a, const NbInfo& b) { return a.to < b.to; });

            // Pass 1: standard Myers reduction
            for (const auto& ew : ev) {
                auto* nw = find_nb(ew.to);
                if (!nw || nw->state != 1) continue;
                int32_t ext_vw = ew.ext;
                for (const auto& ex : adj[ew.to]) {
                    int32_t tot_ext = ext_vw + ex.ext;
                    if (tot_ext > longest) break;
                    auto* nx = find_nb(ex.to);
                    if (nx && nx->state == 1) {
                        int32_t fuzz_vx = std::max(150, (int32_t)(0.10 * std::max(nx->ext, nx->ovl)));
                        if (std::abs(tot_ext - nx->ext) <= fuzz_vx) nx->state = 2;
                    }
                }
            }
            // Pass 2: Myers short-edge fuzz pass
            for (const auto& ew : ev) {
                int32_t ext_vw = ew.ext;
                const auto& aw = adj[ew.to];
                for (size_t k = 0; k < aw.size(); ++k) {
                    const auto& ex = aw[k];
                    if (k > 0 && ex.ext >= base_fuzz) break;
                    auto* nx = find_nb(ex.to);
                    if (nx && nx->state == 1) {
                        int32_t fuzz_vx = std::max(150, (int32_t)(0.10 * std::max(nx->ext, nx->ovl)));
                        if (std::abs((ext_vw + ex.ext) - nx->ext) <= fuzz_vx) nx->state = 2;
                    }
                }
            }
            for (auto& e : ev) {
                auto* nx = find_nb(e.to);
                if (nx && nx->state == 2) e.trans = 1;
            }
        }
    }

    // Twin-symmetric irreducible graph extraction (zero unordered_set!)
    std::vector<std::vector<Edge>> irred(V);
    #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 1024)
    for (int32_t x = 0; x < V; ++x) {
        for (const auto& e : adj[x]) {
            if (e.trans) continue;
            // Check twin edge (e.to^1 -> x^1)
            bool twin_trans = false;
            for (const auto& te : adj[e.to ^ 1]) {
                if (te.to == (x ^ 1)) { twin_trans = (te.trans != 0); break; }
            }
            if (!twin_trans) irred[x].push_back(e);
        }
    }
    adj.clear(); adj.shrink_to_fit();

    // Gentle bidirected dominated-chord pruning (twin-symmetric, up to 2 passes)
    for (int iter = 0; iter < 2; ++iter) {
        std::vector<int32_t> best_out(V, 0), out_deg(V, 0);
        for (int32_t x = 0; x < V; ++x) {
            out_deg[x] = (int32_t)irred[x].size();
            for (const auto& e : irred[x]) if (e.ovl > best_out[x]) best_out[x] = e.ovl;
        }
        uint64_t n_pruned = 0;
        std::vector<std::vector<Edge>> next_irred(V);
        #pragma omp parallel for num_threads(n_threads) reduction(+:n_pruned) schedule(dynamic, 1024)
        for (int32_t x = 0; x < V; ++x) {
            for (const auto& e : irred[x]) {
                int32_t y = e.to;
                bool dom = (out_deg[x] >= 2 && out_deg[y ^ 1] >= 2 &&
                            (double)e.ovl < 0.65 * (double)std::min(best_out[x], best_out[y ^ 1]));
                if (!dom) next_irred[x].push_back(e);
                else ++n_pruned;
            }
        }
        irred.swap(next_irred);
        if (n_pruned == 0) break;
    }

    for (int32_t x = 0; x < V; ++x) out.n_irred_edges += irred[x].size();
    out.n_irred_edges /= 2;

    // Step 4: Compact Maximal Non-Branching Bidirected Unitigs
    struct Unitig {
        int32_t id = 0;
        std::vector<int32_t> onodes; // oriented local vertices (2*local_id + strand)
        std::vector<int32_t> ovls;   // RLE overlap between onodes[i] and onodes[i+1]
        bool is_circular = false;
        int32_t wrap_ovl = 0;
        float mean_depth = 1.0f;
        float mean_tot_depth = 1.0f;
        float mean_compat = 1.0f;
        float mean_mocc = 0.0f;
        float phased_frac = 0.0f;
        int32_t est_bp = 0;
        int64_t sum_read_bp = 0;                // sum of constituent read lengths (tiling factor = sum_read_bp / est_bp)
        int32_t est_rle = 0;
        uint32_t ver = 1;
        int32_t read_trio1 = 0, read_trio2 = 0; // read-level Trio votes (available immediately!)
        int32_t pre_trio1 = 0, pre_trio2 = 0;   // post-EC non-contained read Trio hap-mer sums
        int32_t trio_c1 = 0, trio_c2 = 0;       // exact sequence-level Trio hap-mer counts
        float bp_belief = 0.0f;                 // global signed-edge Ising BP marginal log-odds
        std::string seq;
        bool alive = true;
        bool duplicated = false;
    };

    struct UEdge { int32_t to; int32_t ovl_rle; };
    std::vector<Unitig> unitigs;
    std::vector<uint8_t> visited(V, 0);

    auto out_deg = [&](int32_t x) -> int { return (int)irred[x].size(); };
    auto in_deg  = [&](int32_t x) -> int { return (int)irred[x ^ 1].size(); };

    auto emit_unitig = [&](std::vector<int32_t>&& nodes, std::vector<int32_t>&& ovls, bool circ, int32_t wovl) {
        if (nodes.empty()) return;
        Unitig U;
        U.id = (int32_t)unitigs.size();
        U.onodes = std::move(nodes);
        U.ovls = std::move(ovls);
        U.is_circular = circ;
        U.wrap_ovl = wovl;
        const bool has_compat = (ovl_res.compat_depth.size() == N);
        const bool has_mocc = (ovl_res.med_kmer_occ.size() == N);
        double dsum = 0.0, tsum = 0.0, csum = 0.0, msum = 0.0;
        int ph = 0, rt1 = 0, rt2 = 0;
        int64_t pt1 = 0, pt2 = 0;
        int64_t est = (int64_t)store.meta[local2global[U.onodes[0] >> 1]].len;
        int64_t srbp = 0;
        int64_t est_r = (int64_t)store.meta[local2global[U.onodes[0] >> 1]].rle_len;
        for (size_t i = 0; i < U.onodes.size(); ++i) {
            int32_t lid = U.onodes[i] >> 1;
            uint32_t gid = local2global[lid];
            srbp += (int64_t)store.meta[gid].len;
            dsum += ovl_res.hap_depth[gid];
            tsum += ovl_res.tot_depth[gid];
            csum += has_compat ? ovl_res.compat_depth[gid] : ovl_res.hap_depth[gid];
            if (has_mocc) msum += ovl_res.med_kmer_occ[gid];
            if (ovl_res.k_loc[gid] >= 2) ++ph;
            if (store.meta[gid].trio_hap == 1) ++rt1;
            else if (store.meta[gid].trio_hap == 2) ++rt2;
            if (trio.active) {
                pt1 += nc_trio1[lid];
                pt2 += nc_trio2[lid];
            }
            if (i > 0) {
                int add_bp = (int)store.meta[gid].len - (int)(U.ovls[i - 1] * 1.33);
                est += std::max(1, add_bp);
                est_r += std::max(1, (int)store.meta[gid].rle_len - U.ovls[i - 1]);
            }
        }
        const double inv_n = 1.0 / (double)U.onodes.size();
        U.mean_depth = (float)(dsum * inv_n);
        U.mean_tot_depth = (float)(tsum * inv_n);
        U.mean_compat = (float)(csum * inv_n);
        U.mean_mocc = (float)(msum * inv_n);
        U.phased_frac = (float)ph * (float)inv_n;
        U.est_bp = (int32_t)std::min<int64_t>(est, 2000000000LL);
        U.sum_read_bp = srbp;
        U.est_rle = (int32_t)std::min<int64_t>(est_r, 2000000000LL);
        U.read_trio1 = rt1;
        U.read_trio2 = rt2;
        U.pre_trio1 = (int32_t)std::min<int64_t>(pt1, 1000000000LL);
        U.pre_trio2 = (int32_t)std::min<int64_t>(pt2, 1000000000LL);
        unitigs.push_back(std::move(U));
    };

    // Pass A: Start from branching / dead-end vertices
    for (int32_t v = 0; v < V; ++v) {
        if (visited[v]) continue;
        if (in_deg(v) == 1 && out_deg(v) == 1) continue;
        if (in_deg(v) != 1) {
            visited[v] = visited[v ^ 1] = 1;
            if (out_deg(v) != 1) {
                emit_unitig({v}, {}, false, 0);
            } else {
                std::vector<int32_t> path = {v};
                std::vector<int32_t> ovls;
                int32_t cur = v;
                while (out_deg(cur) == 1) {
                    int32_t nxt = irred[cur][0].to;
                    int32_t ovl = irred[cur][0].ovl;
                    if (in_deg(nxt) != 1 || visited[nxt]) break;
                    visited[nxt] = visited[nxt ^ 1] = 1;
                    path.push_back(nxt);
                    ovls.push_back(ovl);
                    cur = nxt;
                }
                emit_unitig(std::move(path), std::move(ovls), false, 0);
            }
        }
    }
    // Pass B: Remaining pure cycles / unvisited chains
    for (int32_t v = 0; v < V; ++v) {
        if (visited[v]) continue;
        std::vector<int32_t> path = {v};
        std::vector<int32_t> ovls;
        visited[v] = visited[v ^ 1] = 1;
        int32_t cur = v;
        bool circ = false;
        int32_t wovl = 0;
        while (out_deg(cur) == 1) {
            int32_t nxt = irred[cur][0].to;
            int32_t ovl = irred[cur][0].ovl;
            if (nxt == v && in_deg(v) == 1) { circ = true; wovl = ovl; break; }
            if (in_deg(nxt) != 1 || visited[nxt]) break;
            visited[nxt] = visited[nxt ^ 1] = 1;
            path.push_back(nxt);
            ovls.push_back(ovl);
            cur = nxt;
        }
        emit_unitig(std::move(path), std::move(ovls), circ, wovl);
    }

    int32_t Nu = (int32_t)unitigs.size();
    out.n_raw_unitigs = (uint64_t)Nu;

    // Estimate 1n haploid depth across phased unitigs
    double est_1n_depth = 15.0;
    {
        std::vector<double> ph_d;
        for (int32_t uid = 0; uid < Nu; ++uid) {
            if (unitigs[uid].est_bp >= 20000 && unitigs[uid].phased_frac >= 0.30f) {
                ph_d.push_back((double)unitigs[uid].mean_depth);
            }
        }
        if (ph_d.size() >= 4) {
            std::sort(ph_d.begin(), ph_d.end());
            est_1n_depth = std::max(3.0, ph_d[ph_d.size() / 2]);
        } else {
            std::vector<double> all_d;
            for (int32_t uid = 0; uid < Nu; ++uid) if (unitigs[uid].est_bp >= 5000) all_d.push_back((double)unitigs[uid].mean_depth);
            if (!all_d.empty()) {
                std::sort(all_d.begin(), all_d.end());
                est_1n_depth = std::max(3.0, all_d[all_d.size() / 2]);
            }
        }
    }

    // Uncapped compatible 1n haploid depth & local-coverage-normalized copy-number predicates
    double est_1n_compat = est_1n_depth;
    {
        std::vector<double> ph_c;
        for (int32_t uid = 0; uid < Nu; ++uid) {
            if (unitigs[uid].est_bp >= 20000 && unitigs[uid].phased_frac >= 0.30f) {
                ph_c.push_back((double)unitigs[uid].mean_compat);
            }
        }
        if (ph_c.size() >= 4) {
            std::sort(ph_c.begin(), ph_c.end());
            est_1n_compat = std::max(3.0, ph_c[ph_c.size() / 2]);
        } else {
            std::vector<double> all_c;
            for (int32_t uid = 0; uid < Nu; ++uid) if (unitigs[uid].est_bp >= 5000) all_c.push_back((double)unitigs[uid].mean_compat);
            if (!all_c.empty()) {
                std::sort(all_c.begin(), all_c.end());
                est_1n_compat = std::max(3.0, all_c[all_c.size() / 2]);
            }
        }
    }
    const double idx_mocc = ovl_res.idx_med_occ;
    auto local_1n = [&](int32_t uid) -> double {
        if (idx_mocc >= 6.0 && unitigs[uid].mean_mocc >= 2.0f) {
            double rel = std::clamp((double)unitigs[uid].mean_mocc / idx_mocc, 0.5, 1.5);
            return std::max(3.0, est_1n_compat * rel);
        }
        return est_1n_compat;
    };
    auto is_high_repeat = [&](int32_t uid) -> bool {
        if (idx_mocc >= 6.0 && (double)unitigs[uid].mean_mocc > 1.65 * idx_mocc) return true;
        if ((double)unitigs[uid].mean_compat > 3.2 * est_1n_compat) return true;
        return false;
    };
    // Count Trio-labeled reads strictly in the interior of a unitig (excluding the first/last read
    // when >= 3 reads) so a single boundary read touching a flanking SNP does not mask a true 2n bridge,
    // while a phased 1n arm fused onto a 2n prefix is cleanly detected and never duplicated across haplotypes.
    auto interior_trio_reads = [&](int32_t uid) -> std::pair<int, int> {
        const auto& U = unitigs[uid];
        int i1 = U.read_trio1, i2 = U.read_trio2;
        if (U.onodes.size() >= 3) {
            uint8_t tf = store.meta[local2global[U.onodes.front() >> 1]].trio_hap;
            uint8_t tb = store.meta[local2global[U.onodes.back() >> 1]].trio_hap;
            if (tf == 1) --i1; else if (tf == 2) --i2;
            if (tb == 1) --i1; else if (tb == 2) --i2;
        }
        return {std::max(0, i1), std::max(0, i2)};
    };
    // Expected strided (step=4) k-mer hits produced by a single isolated variant site.
    const double trio_site_kmers = std::max(4.0, (double)trio.k / 4.0);
    // Coverage-deduplicated unitig hap-mer counts (divides redundant per-read sums by read tiling depth)
    // so a single isolated parent-dropout site covered by many overlapping 2n reads is not inflated
    // into a multi-site phased-1n call.
    auto dedup_trio_counts = [&](int32_t uid) -> std::pair<double, double> {
        const auto& U = unitigs[uid];
        double tiling = std::max(1.0, (double)U.sum_read_bp / (double)std::max(1, U.est_bp));
        return {(double)U.pre_trio1 / tiling, (double)U.pre_trio2 / tiling};
    };
    auto has_phased_interior = [&](int32_t uid) -> bool {
        if (!trio.active) return false;
        auto [i1, i2] = interior_trio_reads(uid);
        int imaj = std::max(i1, i2), imin = std::min(i1, i2);
        if (!(imaj >= 2 && imaj >= 3 * imin + 1)) return false;
        // At 2n-like compatible depth, require >= 2 estimated distinct variant sites (de-duplicated)
        // or a single read exceeding one isolated variant site so one noisy/dropout site inside a
        // collapsed homozygous block does not mask it as a phased 1n segment.
        if ((double)unitigs[uid].mean_compat >= 1.32 * local_1n(uid)) {
            auto [u1, u2] = dedup_trio_counts(uid);
            double umaj = std::max(u1, u2), umin = std::min(u1, u2);
            bool multi_site = (umaj >= 2.0 * trio_site_kmers && umaj >= 4.0 * umin + 1.0);
            if (!multi_site) {
                const auto& U = unitigs[uid];
                const size_t n = U.onodes.size();
                const size_t lo = (n >= 3) ? 1 : 0, hi = (n >= 3) ? (n - 1) : n;
                const uint8_t want_h = (i1 > i2) ? 1u : 2u;
                for (size_t k = lo; k < hi; ++k) {
                    int32_t lid = U.onodes[k] >> 1;
                    if (store.meta[local2global[lid]].trio_hap != want_h) continue;
                    int rmaj = (want_h == 1u) ? nc_trio1[lid] : nc_trio2[lid];
                    int rmin = (want_h == 1u) ? nc_trio2[lid] : nc_trio1[lid];
                    if ((double)rmaj >= 2.0 * trio_site_kmers && rmaj >= 4 * rmin + 1) { multi_site = true; break; }
                }
            }
            if (!multi_site) return false;
        }
        return true;
    };
    auto is_likely_2n = [&](int32_t uid) -> bool {
        if (is_high_repeat(uid)) return false;
        double l1n = local_1n(uid);
        if ((double)unitigs[uid].mean_compat < 1.32 * l1n) return false;
        if (trio.active) {
            if (has_phased_interior(uid)) return false;
        }
        return true;
    };
    auto is_trio_mixed = [&](int32_t uid) -> bool {
        if (!trio.active) return false;
        auto [u1, u2] = dedup_trio_counts(uid);
        return (u1 + u2 >= 4.0 * trio_site_kmers && std::min(u1, u2) >= 1.5 * trio_site_kmers);
    };

    // Build unitig-level bidirected adjacency graph u_adj (2*Nu oriented unitigs)
    std::vector<int32_t> end_to_ou(V, -1);
    for (int32_t uid = 0; uid < Nu; ++uid) {
        end_to_ou[unitigs[uid].onodes.front()] = 2 * uid;
        end_to_ou[unitigs[uid].onodes.back() ^ 1] = 2 * uid + 1;
    }

    std::vector<std::vector<UEdge>> u_adj(2 * Nu);
    for (int32_t uid = 0; uid < Nu; ++uid) {
        if (unitigs[uid].is_circular) continue;
        int32_t tail_fwd = unitigs[uid].onodes.back();
        int32_t tail_rev = unitigs[uid].onodes.front() ^ 1;
        for (const auto& e : irred[tail_fwd]) {
            int32_t dst_ou = end_to_ou[e.to];
            if (dst_ou >= 0) u_adj[2 * uid].push_back({dst_ou, e.ovl});
        }
        for (const auto& e : irred[tail_rev]) {
            int32_t dst_ou = end_to_ou[e.to];
            if (dst_ou >= 0) u_adj[2 * uid + 1].push_back({dst_ou, e.ovl});
        }
    }

    auto dedup_u_adj = [&]() {
        for (auto& vec : u_adj) {
            std::sort(vec.begin(), vec.end(), [](const UEdge& a, const UEdge& b) {
                if (a.to != b.to) return a.to < b.to;
                return a.ovl_rle > b.ovl_rle;
            });
            vec.erase(std::unique(vec.begin(), vec.end(), [](const UEdge& a, const UEdge& b) {
                return a.to == b.to;
            }), vec.end());
        }
    };
    dedup_u_adj();

    auto remove_u_edge = [&](int32_t a, int32_t b) {
        auto rm = [](std::vector<UEdge>& vec, int32_t target) {
            vec.erase(std::remove_if(vec.begin(), vec.end(),
                      [&](const UEdge& e) { return e.to == target; }), vec.end());
        };
        rm(u_adj[a], b);
        rm(u_adj[b ^ 1], a ^ 1);
        unitigs[a >> 1].ver++;
        unitigs[b >> 1].ver++;
    };

    auto kill_unitig = [&](int32_t uid) {
        if (!unitigs[uid].alive) return;
        unitigs[uid].alive = false;
        int32_t o0 = 2 * uid, o1 = 2 * uid + 1;
        auto outs0 = u_adj[o0];
        auto outs1 = u_adj[o1];
        for (const auto& e : outs0) remove_u_edge(o0, e.to);
        for (const auto& e : outs1) remove_u_edge(o1, e.to);
    };

    auto compact_unitig_chains = [&]() {
        bool merged_any = true;
        while (merged_any) {
            merged_any = false;
            for (int32_t uid = 0; uid < Nu; ++uid) {
                if (!unitigs[uid].alive || unitigs[uid].is_circular) continue;
                for (int dir = 0; dir < 2; ++dir) {
                    int32_t ou = 2 * uid + dir;
                    if (u_adj[ou].size() != 1) continue;
                    int32_t nxt = u_adj[ou][0].to;
                    int32_t ovl = u_adj[ou][0].ovl_rle;
                    int32_t nuid = nxt >> 1;
                    if (nuid == uid) {
                        if (u_adj[ou ^ 1].size() == 1 && u_adj[ou ^ 1][0].to == (ou ^ 1)) {
                            unitigs[uid].is_circular = true;
                            unitigs[uid].wrap_ovl = ovl;
                            remove_u_edge(ou, nxt);
                            merged_any = true;
                        }
                        continue;
                    }
                    if (!unitigs[nuid].alive || unitigs[nuid].is_circular) continue;
                    if (u_adj[nxt ^ 1].size() != 1 || u_adj[nxt ^ 1][0].to != (ou ^ 1)) continue;

                    if (dir == 1) {
                        std::reverse(unitigs[uid].onodes.begin(), unitigs[uid].onodes.end());
                        for (int32_t& nd : unitigs[uid].onodes) nd ^= 1;
                        std::reverse(unitigs[uid].ovls.begin(), unitigs[uid].ovls.end());
                        std::vector<UEdge> e_fwd = u_adj[2 * uid];
                        std::vector<UEdge> e_rev = u_adj[2 * uid + 1];
                        for (const auto& e : e_fwd) remove_u_edge(2 * uid, e.to);
                        for (const auto& e : e_rev) remove_u_edge(2 * uid + 1, e.to);
                        for (const auto& e : e_fwd) {
                            u_adj[2 * uid + 1].push_back(e);
                            u_adj[e.to ^ 1].push_back({2 * uid, e.ovl_rle});
                        }
                        for (const auto& e : e_rev) {
                            u_adj[2 * uid].push_back(e);
                            u_adj[e.to ^ 1].push_back({2 * uid + 1, e.ovl_rle});
                        }
                        ou = 2 * uid;
                    }

                    remove_u_edge(ou, nxt);
                    unitigs[uid].ovls.push_back(ovl);
                    const auto& n_nodes = unitigs[nuid].onodes;
                    const auto& n_ovls  = unitigs[nuid].ovls;
                    if ((nxt & 1) == 0) {
                        for (int32_t nd : n_nodes) unitigs[uid].onodes.push_back(nd);
                        for (int32_t ov : n_ovls)  unitigs[uid].ovls.push_back(ov);
                    } else {
                        for (int k = (int)n_nodes.size() - 1; k >= 0; --k) unitigs[uid].onodes.push_back(n_nodes[k] ^ 1);
                        for (int k = (int)n_ovls.size() - 1; k >= 0; --k)  unitigs[uid].ovls.push_back(n_ovls[k]);
                    }
                    double w1 = (double)unitigs[uid].est_bp, w2 = (double)unitigs[nuid].est_bp;
                    double wsum = std::max(1.0, w1 + w2);
                    unitigs[uid].mean_depth = (float)((unitigs[uid].mean_depth * w1 + unitigs[nuid].mean_depth * w2) / wsum);
                    unitigs[uid].mean_tot_depth = (float)((unitigs[uid].mean_tot_depth * w1 + unitigs[nuid].mean_tot_depth * w2) / wsum);
                    unitigs[uid].mean_compat = (float)((unitigs[uid].mean_compat * w1 + unitigs[nuid].mean_compat * w2) / wsum);
                    unitigs[uid].mean_mocc = (float)((unitigs[uid].mean_mocc * w1 + unitigs[nuid].mean_mocc * w2) / wsum);
                    unitigs[uid].phased_frac = (float)((unitigs[uid].phased_frac * w1 + unitigs[nuid].phased_frac * w2) / wsum);
                    unitigs[uid].est_bp = (int32_t)std::min<int64_t>((int64_t)unitigs[uid].est_bp + std::max(1, unitigs[nuid].est_bp - (int)(ovl * 1.33)), 2000000000LL);
                    unitigs[uid].sum_read_bp += unitigs[nuid].sum_read_bp;
                    unitigs[uid].est_rle = (int32_t)std::min<int64_t>((int64_t)unitigs[uid].est_rle + std::max(1, unitigs[nuid].est_rle - ovl), 2000000000LL);
                    unitigs[uid].ver++;
                    unitigs[uid].read_trio1 += unitigs[nuid].read_trio1;
                    unitigs[uid].read_trio2 += unitigs[nuid].read_trio2;
                    unitigs[uid].pre_trio1 = (int32_t)std::min<int64_t>((int64_t)unitigs[uid].pre_trio1 + unitigs[nuid].pre_trio1, 1000000000LL);
                    unitigs[uid].pre_trio2 = (int32_t)std::min<int64_t>((int64_t)unitigs[uid].pre_trio2 + unitigs[nuid].pre_trio2, 1000000000LL);
                    // Clear duplicated flag when merging with an unduplicated segment; halved mean_compat already marks the copy 1n.
                    unitigs[uid].duplicated = (unitigs[uid].duplicated && unitigs[nuid].duplicated);

                    auto nxt_outs = u_adj[nxt];
                    for (const auto& e : nxt_outs) {
                        remove_u_edge(nxt, e.to);
                        int32_t dst = (e.to == (nxt ^ 1)) ? (ou ^ 1) : e.to;
                        u_adj[ou].push_back({dst, e.ovl_rle});
                        u_adj[dst ^ 1].push_back({ou ^ 1, e.ovl_rle});
                    }
                    unitigs[nuid].alive = false;
                    merged_any = true;
                    break;
                }
            }
        }
        dedup_u_adj();
    };

    auto run_unitig_ising_bp = [&](bool use_seq_trio) {
        if (!trio.active) return;
        std::vector<int32_t> read2uid(N, -1);
        for (int32_t uid = 0; uid < Nu; ++uid) {
            if (!unitigs[uid].alive) continue;
            for (int32_t nd : unitigs[uid].onodes) {
                uint32_t gid = local2global[nd >> 1];
                if (gid < N && read2uid[gid] < 0) read2uid[gid] = uid;
            }
        }
        std::vector<uint8_t> skip_bp(Nu, 0);
        if (!use_seq_trio) {
            for (int32_t uid = 0; uid < Nu; ++uid) {
                if (unitigs[uid].alive && is_likely_2n(uid)) skip_bp[uid] = 1;
            }
        }
        std::vector<double> h(Nu, 0.0);
        for (int32_t uid = 0; uid < Nu; ++uid) {
            if (!unitigs[uid].alive || skip_bp[uid]) continue;
            int c1 = use_seq_trio ? unitigs[uid].trio_c1 : unitigs[uid].pre_trio1;
            int c2 = use_seq_trio ? unitigs[uid].trio_c2 : unitigs[uid].pre_trio2;
            h[uid] = std::clamp((double)(c1 - c2) * 0.5, -20.0, 20.0);
        }
        // Aggregate signed read-pair coalescent LLRs onto unitig pairs (0-SNP edges carry J = 0!)
        struct UE { int32_t a, b; float j; };
        std::vector<UE> raw_e;
        raw_e.reserve(ovl_res.repulsive_pairs.size() / 4 + 1024);
        for (const auto& co : ovl_res.dovetails) {
            if (std::abs(co.j_llr) < 1e-3f) continue;
            int32_t ua = (co.u < N) ? read2uid[co.u] : -1;
            int32_t ub = (co.v < N) ? read2uid[co.v] : -1;
            if (ua >= 0 && ub >= 0 && ua != ub && !skip_bp[ua] && !skip_bp[ub]) {
                if (ua > ub) std::swap(ua, ub);
                raw_e.push_back({ua, ub, co.j_llr});
            }
        }
        for (const auto& re : ovl_res.repulsive_pairs) {
            if (re.u < 0 || re.v < 0) continue;
            int32_t ua = ((uint32_t)re.u < N) ? read2uid[(uint32_t)re.u] : -1;
            int32_t ub = ((uint32_t)re.v < N) ? read2uid[(uint32_t)re.v] : -1;
            if (ua >= 0 && ub >= 0 && ua != ub && !skip_bp[ua] && !skip_bp[ub]) {
                if (ua > ub) std::swap(ua, ub);
                raw_e.push_back({ua, ub, re.J});
            }
        }
        std::sort(raw_e.begin(), raw_e.end(), [](const UE& x, const UE& y) {
            if (x.a != y.a) return x.a < y.a;
            return x.b < y.b;
        });
        std::vector<carina::IsingEdge> iedges;
        iedges.reserve(raw_e.size() / 2 + 64);
        for (size_t i = 0; i < raw_e.size(); ) {
            size_t j = i + 1;
            double js = (double)raw_e[i].j;
            while (j < raw_e.size() && raw_e[j].a == raw_e[i].a && raw_e[j].b == raw_e[i].b) {
                js += (double)raw_e[j].j;
                ++j;
            }
            if (std::abs(js) >= 1.0) {
                iedges.push_back({raw_e[i].a, raw_e[i].b, (float)std::clamp(js * 0.25, -10.0, 10.0)});
            }
            i = j;
        }
        auto bel = carina::solve_ising_bp(Nu, h, iedges, 40, 0.5, 1e-4);
        for (int32_t uid = 0; uid < Nu; ++uid) unitigs[uid].bp_belief = (float)bel[uid];
    };

    auto trio_polarity = [&](int32_t uid) -> int {
        if (!trio.active) return 0;
        if (is_likely_2n(uid)) return 0; // collapsed 2n homozygous bridge belongs to both haplotypes
        int c1 = unitigs[uid].pre_trio1, c2 = unitigs[uid].pre_trio2;
        if (c1 >= 3 && c1 >= 4 * c2 + 1) return +1;
        if (c2 >= 3 && c2 >= 4 * c1 + 1) return -1;
        if (unitigs[uid].bp_belief >= 4.0f) return +1;
        if (unitigs[uid].bp_belief <= -4.0f) return -1;
        return 0;
    };
    auto is_strict_1n_phased = [&](int32_t uid, int pol) -> bool {
        if (pol == 0 || is_high_repeat(uid) || is_likely_2n(uid)) return false;
        double l1n = local_1n(uid);
        auto [i1, i2] = interior_trio_reads(uid);
        int imaj = (pol > 0) ? i1 : i2;
        int imin = (pol > 0) ? i2 : i1;
        bool strong_int = (imaj >= 3 && imaj >= 4 * imin + 1) || (has_phased_interior(uid) && imaj > imin);
        if ((double)unitigs[uid].mean_compat >= (strong_int ? 1.65 : 1.25) * l1n) return false;
        int cmaj = (pol > 0) ? unitigs[uid].pre_trio1 : unitigs[uid].pre_trio2;
        int cmin = (pol > 0) ? unitigs[uid].pre_trio2 : unitigs[uid].pre_trio1;
        if (cmaj >= 4 && cmaj >= 4 * cmin + 1) return true;
        double bb = (double)pol * (double)unitigs[uid].bp_belief;
        return (bb >= 8.0 && cmin == 0);
    };

    // Compact any split non-branching chains created during initial unitig extraction (B2-1)
    compact_unitig_chains();
    run_unitig_ising_bp(false);
    bool bp_dirty = false;
    uint64_t n_sg_xcut = 0;

    // Helpers for exact-RLE local simplification and canonical arm comparison.
    // Raw post-EC hap-mer polarity (stride 4; 1 unique 31-mer site yields ~7-8 hits) without
    // the 2n depth-masking used by trio_polarity, for protecting phased 1.3-2x arms and edges.
    auto raw_trio_pol = [&](int32_t u) -> int {
        if (!trio.active) return 0;
        int c1 = unitigs[u].pre_trio1, c2 = unitigs[u].pre_trio2;
        if (c1 >= 4 && c1 >= 4 * c2 + 3) return +1;
        if (c2 >= 4 && c2 >= 4 * c1 + 3) return -1;
        return 0;
    };

    auto decode_nd = [&](int32_t nd) -> std::string {
        std::string s;
        uint32_t gid = local2global[nd >> 1];
        if (nd & 1) store.decode_seq_rc(gid, s);
        else store.decode_seq(gid, s);
        return s;
    };

    auto spell_ou_tmp = [&](int32_t ou) -> std::string {
        const auto& U = unitigs[ou >> 1];
        if (U.onodes.empty()) return {};
        std::string s;
        s.reserve((size_t)std::max(0, U.est_bp) + 256);
        if ((ou & 1) == 0) {
            for (size_t k = 0; k < U.onodes.size(); ++k) {
                std::string rs = decode_nd(U.onodes[k]);
                if (k == 0) s = std::move(rs);
                else stitch_base_pair(s, rs, U.ovls[k - 1]);
            }
        } else {
            for (int k = (int)U.onodes.size() - 1; k >= 0; --k) {
                std::string rs = decode_nd(U.onodes[k] ^ 1);
                if (k == (int)U.onodes.size() - 1) s = std::move(rs);
                else stitch_base_pair(s, rs, U.ovls[k]);
            }
        }
        return s;
    };

    auto spell_path_rle = [&](int32_t src_ou, int32_t arm_ou, int32_t ov_sa, int32_t dst_ou, int32_t ov_ad) -> std::string {
        const auto& Us = unitigs[src_ou >> 1];
        const auto& Ud = unitigs[dst_ou >> 1];
        int32_t src_nd = ((src_ou & 1) == 0) ? Us.onodes.back() : (Us.onodes.front() ^ 1);
        int32_t dst_nd = ((dst_ou & 1) == 0) ? Ud.onodes.front() : (Ud.onodes.back() ^ 1);
        std::string s = decode_nd(src_nd);
        stitch_base_pair(s, spell_ou_tmp(arm_ou), ov_sa);
        stitch_base_pair(s, decode_nd(dst_nd), ov_ad);
        return carina::rle_encode(s).bases;
    };

    // Strict canonical weak-order: returns true if unitig ua should be dropped in favor of ub.
    auto arm_weaker = [&](int32_t ua, int32_t ub) -> bool {
        if (ua == ub) return false;
        const auto& A = unitigs[ua];
        const auto& B = unitigs[ub];
        if (A.onodes.size() != B.onodes.size()) return A.onodes.size() < B.onodes.size();
        if (A.est_bp != B.est_bp) return A.est_bp < B.est_bp;
        const int64_t ca = std::llround((double)A.mean_compat * 1e4);
        const int64_t cb = std::llround((double)B.mean_compat * 1e4);
        if (ca != cb) return ca < cb;
        return carina::canonicalize_contig(spell_ou_tmp(2 * ua), false) >
               carina::canonicalize_contig(spell_ou_tmp(2 * ub), false);
    };

    std::vector<uint64_t> seen_sig_5b0((size_t)(2 * Nu), 0);
    std::vector<uint64_t> seen_sig_5b1((size_t)(2 * Nu), 0);
    std::vector<uint64_t> seen_sig_5b2((size_t)(2 * Nu), 0);
    auto nb_sig = [&](int32_t ou) -> uint64_t {
        uint64_t p0 = (uint64_t)(trio_polarity(ou >> 1) + 2);
        uint64_t h = carina::splitmix64((uint64_t)unitigs[ou >> 1].ver ^ ((uint64_t)ou << 32) ^ (p0 << 56));
        for (const auto& e : u_adj[ou]) {
            uint64_t pe = (uint64_t)(trio_polarity(e.to >> 1) + 2);
            uint64_t eh = carina::splitmix64((uint64_t)e.to * 0x9e3779b97f4a7c15ULL ^
                                             (uint64_t)unitigs[e.to >> 1].ver ^
                                             ((uint64_t)e.ovl_rle << 20) ^ (pe << 52));
            for (const auto& e2 : u_adj[e.to]) {
                uint64_t p2 = (uint64_t)(trio_polarity(e2.to >> 1) + 2);
                eh ^= carina::splitmix64((uint64_t)e2.to ^ ((uint64_t)unitigs[e2.to >> 1].ver << 16) ^ (p2 << 48));
            }
            for (const auto& e2 : u_adj[e.to ^ 1]) {
                uint64_t p2 = (uint64_t)(trio_polarity(e2.to >> 1) + 2);
                eh ^= carina::splitmix64(((uint64_t)e2.to << 1) ^ 0xbf58476d1ce4e5b9ULL ^
                                         ((uint64_t)unitigs[e2.to >> 1].ver << 16) ^ (p2 << 48));
            }
            h ^= eh;
        }
        return h ? h : 1ULL;
    };

    // Step 5: Iterative String-Graph Simplification:
    //   5.0 Trio cross-parental edge pruning between 1n unitigs (avoids severing bridges above the 2n depth threshold)
    //   5a. Dead-end tip clipping (overlap-adjusted net extension)
    //   5b0/5b1. Exact-RLE parallel-arm deduplication and non-disconnecting local containment elimination
    //   5b. Bounded-size superbubble, k-arm diploid thinning, & error/same-haplotype bubble popping
    //   5.1/5b2/5b3. Dominated-chord pruning, Y-parallel edge pruning, and exact K_{2,2} resolution
    //   5c. Trio-evidenced 2-in -> H -> 2-out homozygous bridge unzipping
    //   5d. Terminal diploid fork duplication
    for (int round = 0; round < 200; ++round) {
        if (seen_sig_5b0.size() < (size_t)(2 * Nu)) {
            seen_sig_5b0.resize((size_t)(2 * Nu), 0);
            seen_sig_5b1.resize((size_t)(2 * Nu), 0);
            seen_sig_5b2.resize((size_t)(2 * Nu), 0);
        }
        int changes = 0;
        if (trio.active && bp_dirty) {
            run_unitig_ising_bp(false);
            bp_dirty = false;
        }

        // 5.0 (Trio mode): Prune impossible direct cross-parental edges (PAT <-> MAT)
        //     strictly between 1n unitigs with strong opposite Trio or Ising-BP polarity.
        //     When an endpoint absorbed a long 0/0 2n homozygous suffix (e.g. a Y-fork after an
        //     opposite-haplotype dead-end break) and cutting would strand the opposite-phase
        //     neighbor, duplicate the shared 0/0 2n suffix onto that neighbor instead of dropping it.
        if (trio.active) {
            const bool has_compat = (ovl_res.compat_depth.size() == N);
            const bool has_mocc = (ovl_res.med_kmer_occ.size() == N);
            auto trailing_2n_suffix_len = [&](int32_t x_ou) -> int {
                const auto& U = unitigs[x_ou >> 1];
                if (U.duplicated || U.onodes.size() < 4) return 0;
                const bool rev = (x_ou & 1) != 0;
                const size_t n = U.onodes.size();
                int zr = 0;
                double csum = 0.0, msum = 0.0;
                int64_t s_bp = 0;
                for (size_t k = 0; k < n; ++k) {
                    int32_t nd = rev ? U.onodes[k] : U.onodes[n - 1 - k];
                    int32_t lid = nd >> 1;
                    uint32_t gid = local2global[lid];
                    if (store.meta[gid].trio_hap != 0 || nc_trio1[lid] != 0 || nc_trio2[lid] != 0) break;
                    csum += has_compat ? ovl_res.compat_depth[gid] : ovl_res.hap_depth[gid];
                    if (has_mocc) msum += ovl_res.med_kmer_occ[gid];
                    if (k == 0) s_bp = (int64_t)store.meta[gid].len;
                    else {
                        int32_t ov = rev ? U.ovls[k - 1] : U.ovls[n - 1 - k];
                        s_bp += std::max(1, (int)store.meta[gid].len - (int)(ov * 1.33));
                    }
                    ++zr;
                }
                if (zr < 2 || (int)n - zr < 2 || s_bp < med_read_bp) return 0;
                double mc = csum / (double)zr;
                double mm = msum / (double)zr;
                if (idx_mocc >= 6.0 && mm > 1.65 * idx_mocc) return 0;
                if (mc > 3.2 * est_1n_compat) return 0;
                double sl1n = (idx_mocc >= 6.0 && mm >= 2.0)
                    ? std::max(3.0, est_1n_compat * std::clamp(mm / idx_mocc, 0.5, 1.5))
                    : est_1n_compat;
                return (mc >= 1.32 * sl1n) ? zr : 0;
            };
            auto copy_suffix_to = [&](int32_t src_ou, int zr, int32_t dst_ou, int32_t ovl_rle) {
                const auto& U = unitigs[src_ou >> 1];
                const bool rev = (src_ou & 1) != 0;
                const size_t n = U.onodes.size();
                Unitig S;
                S.id = (int32_t)unitigs.size();
                S.onodes.reserve((size_t)zr);
                if (zr > 1) S.ovls.reserve((size_t)(zr - 1));
                for (int k = 0; k < zr; ++k) {
                    int32_t nd = rev ? (U.onodes[(size_t)(zr - 1 - k)] ^ 1) : U.onodes[n - (size_t)zr + (size_t)k];
                    S.onodes.push_back(nd);
                }
                for (int k = 0; k + 1 < zr; ++k) {
                    int32_t ov = rev ? U.ovls[(size_t)(zr - 2 - k)] : U.ovls[n - (size_t)zr + (size_t)k];
                    S.ovls.push_back(ov);
                }
                double dsum = 0.0, tsum = 0.0, csum = 0.0, msum = 0.0;
                int64_t est = (int64_t)store.meta[local2global[S.onodes[0] >> 1]].len;
                int64_t est_r = (int64_t)store.meta[local2global[S.onodes[0] >> 1]].rle_len;
                int64_t srbp = 0;
                for (size_t i = 0; i < S.onodes.size(); ++i) {
                    uint32_t gid = local2global[S.onodes[i] >> 1];
                    srbp += (int64_t)store.meta[gid].len;
                    dsum += ovl_res.hap_depth[gid];
                    tsum += ovl_res.tot_depth[gid];
                    csum += has_compat ? ovl_res.compat_depth[gid] : ovl_res.hap_depth[gid];
                    if (has_mocc) msum += ovl_res.med_kmer_occ[gid];
                    if (i > 0) {
                        est += std::max(1, (int)store.meta[gid].len - (int)(S.ovls[i - 1] * 1.33));
                        est_r += std::max(1, (int)store.meta[gid].rle_len - S.ovls[i - 1]);
                    }
                }
                const double inv_n = 1.0 / (double)S.onodes.size();
                S.mean_depth = (float)(0.5 * dsum * inv_n);
                S.mean_tot_depth = (float)(tsum * inv_n);
                S.mean_compat = (float)(0.5 * csum * inv_n);
                S.mean_mocc = (float)(msum * inv_n);
                S.est_bp = (int32_t)std::min<int64_t>(est, 2000000000LL);
                S.sum_read_bp = srbp;
                S.est_rle = (int32_t)std::min<int64_t>(est_r, 2000000000LL);
                S.ver = 1;
                S.duplicated = true;
                int32_t suid = S.id;
                unitigs.push_back(std::move(S));
                u_adj.resize(unitigs.size() * 2);
                Nu = (int32_t)unitigs.size();
                if (seen_sig_5b0.size() < (size_t)(2 * Nu)) seen_sig_5b0.resize((size_t)(2 * Nu), 0);
                if (seen_sig_5b1.size() < (size_t)(2 * Nu)) seen_sig_5b1.resize((size_t)(2 * Nu), 0);
                if (seen_sig_5b2.size() < (size_t)(2 * Nu)) seen_sig_5b2.resize((size_t)(2 * Nu), 0);
                u_adj[2 * suid].push_back({dst_ou, ovl_rle});
                u_adj[dst_ou ^ 1].push_back({2 * suid + 1, ovl_rle});
                unitigs[dst_ou >> 1].ver++;
            };

            struct XCut { int32_t ou, vo, ovl; };
            std::vector<XCut> xcuts;
            for (int32_t ou = 0; ou < 2 * Nu; ++ou) {
                int32_t u = ou >> 1;
                if (!unitigs[u].alive) continue;
                int pu = trio_polarity(u);
                if (!is_strict_1n_phased(u, pu)) continue;
                for (const auto& e : u_adj[ou]) {
                    int32_t vo = e.to;
                    if (ou > (vo ^ 1)) continue;
                    int32_t v = vo >> 1;
                    if (!unitigs[v].alive) continue;
                    int pv = trio_polarity(v);
                    if (pv != 0 && pu * pv < 0 && is_strict_1n_phased(v, pv)) {
                        xcuts.push_back({ou, vo, e.ovl_rle});
                    }
                }
            }
            struct TailCopy { int32_t src_ou, zr, dst_ou, ovl; };
            std::vector<TailCopy> tail_copies;
            std::vector<uint8_t> init_deg1((size_t)(2 * Nu), 0);
            for (int32_t x = 0; x < 2 * Nu; ++x) if (u_adj[x].size() == 1) init_deg1[(size_t)x] = 1;
            std::vector<uint8_t> copied_src((size_t)(2 * Nu), 0), copied_dst((size_t)(2 * Nu), 0);
            for (const auto& xc : xcuts) {
                int zr_l = (init_deg1[(size_t)(xc.vo ^ 1)] && !copied_src[(size_t)xc.ou] && !copied_dst[(size_t)(xc.vo ^ 1)])
                           ? trailing_2n_suffix_len(xc.ou) : 0;
                int zr_r = (init_deg1[(size_t)xc.ou] && !copied_src[(size_t)(xc.vo ^ 1)] && !copied_dst[(size_t)xc.ou])
                           ? trailing_2n_suffix_len(xc.vo ^ 1) : 0;
                if (zr_l > 0 && zr_l >= zr_r) {
                    tail_copies.push_back({xc.ou, zr_l, xc.vo, xc.ovl});
                    copied_src[(size_t)xc.ou] = 1; copied_dst[(size_t)(xc.vo ^ 1)] = 1;
                } else if (zr_r > 0) {
                    tail_copies.push_back({xc.vo ^ 1, zr_r, xc.ou ^ 1, xc.ovl});
                    copied_src[(size_t)(xc.vo ^ 1)] = 1; copied_dst[(size_t)xc.ou] = 1;
                }
            }
            for (const auto& xc : xcuts) {
                remove_u_edge(xc.ou, xc.vo);
            }
            for (const auto& tc : tail_copies) {
                copy_suffix_to(tc.src_ou, tc.zr, tc.dst_ou, tc.ovl);
            }
            int xcut = (int)xcuts.size();
            if (xcut > 0) {
                changes += xcut;
                n_sg_xcut += (uint64_t)xcut;
                compact_unitig_chains();
                bp_dirty = true;
            }

            // 5.0b: Unified monotone Trio phase-flow pruning:
            //   Propagate direct strict-1n parental source masks (1=PAT, 2=MAT, 4=UNK/dead-end/repeat)
            //   across unphased/weakly-phased/2n unitigs (least fixed point, order-independent).
            //   In a bidirected graph, downstream sink mask dst_mask(x) == src_mask(x ^ 1).
            //   Prune: (i) impossible cross-phase diagonal edges x -> y (pure opposite src_mask[x],
            //   dst_mask(y)) whenever both x and y retain a same-phase continuation;
            //   (ii) short (1,1) cross-phase Z-bar nodes b bridging opposite-phase L and R that each
            //   retain a same-phase continuation (logging dropped bp to n_superbridge_killed_bp);
            //   (iii) redundant cross-phase trapezoid diagonals b -> v_p exiting a 2-in {PAT,MAT}
            //   bridge H -> {a (p), b (0/0)} where a -> v_p already carries p and b -> v_{-p} carries -p.
            std::vector<uint8_t> base_mask(Nu, 4);
            for (int32_t u = 0; u < Nu; ++u) {
                if (!unitigs[u].alive || unitigs[u].is_circular || is_high_repeat(u)) { base_mask[u] = 4; continue; }
                int p = trio_polarity(u);
                if (p != 0 && is_strict_1n_phased(u, p)) base_mask[u] = (p > 0) ? 1 : 2;
                else base_mask[u] = 0;
            }
            std::vector<uint8_t> src_mask((size_t)(2 * Nu), 0), in_q((size_t)(2 * Nu), 0);
            std::vector<int32_t> fq;
            fq.reserve((size_t)(2 * Nu));
            for (int32_t x = 0; x < 2 * Nu; ++x) {
                uint8_t bm = base_mask[x >> 1];
                if (bm != 0) src_mask[(size_t)x] = bm;
                else if (u_adj[x ^ 1].empty()) src_mask[(size_t)x] = 4;
                if (src_mask[(size_t)x] != 0) { fq.push_back(x); in_q[(size_t)x] = 1; }
            }
            for (size_t qh = 0; qh < fq.size(); ++qh) {
                int32_t x = fq[qh];
                in_q[(size_t)x] = 0;
                uint8_t mx = src_mask[(size_t)x];
                for (const auto& e : u_adj[x]) {
                    int32_t y = e.to;
                    if (base_mask[y >> 1] != 0 || u_adj[y ^ 1].empty()) continue;
                    uint8_t nm = (uint8_t)(src_mask[(size_t)y] | mx);
                    if (nm != src_mask[(size_t)y]) {
                        src_mask[(size_t)y] = nm;
                        if (!in_q[(size_t)y]) { fq.push_back(y); in_q[(size_t)y] = 1; }
                    }
                }
            }
            for (int32_t x = 0; x < 2 * Nu; ++x) if (src_mask[x] == 0) src_mask[x] = 4;

            auto is_pure = [](uint8_t m) -> bool { return m == 1 || m == 2; };
            auto has_alt_out = [&](int32_t x, int32_t skip_y, uint8_t want) -> bool {
                for (const auto& e : u_adj[x]) {
                    if (e.to == skip_y) continue;
                    if (src_mask[e.to ^ 1] == want) return true;
                }
                return false;
            };

            struct DiagEdge { int32_t ovl, x, y; uint8_t sx, dy; };
            std::vector<DiagEdge> diags;
            for (int32_t x = 0; x < 2 * Nu; ++x) {
                if (base_mask[x >> 1] == 4) continue;
                uint8_t sx = src_mask[x];
                if (!is_pure(sx)) continue;
                for (const auto& e : u_adj[x]) {
                    int32_t y = e.to;
                    if (x > (y ^ 1) || (x >> 1) == (y >> 1) || base_mask[y >> 1] == 4) continue;
                    uint8_t dy = src_mask[y ^ 1];
                    if (is_pure(dy) && dy != sx && has_alt_out(x, y, sx) && has_alt_out(y ^ 1, x ^ 1, dy)) {
                        diags.push_back({e.ovl_rle, x, y, sx, dy});
                    }
                }
            }
            // (iii) Diploid-exclusion trapezoid diagonals exiting a {PAT,MAT}-fed 2-out bridge H
            for (int32_t H = 0; H < 2 * Nu; ++H) {
                int32_t hu = H >> 1;
                if (base_mask[hu] != 0 || unitigs[hu].duplicated) continue;
                if (u_adj[H ^ 1].size() != 2 || u_adj[H].size() != 2) continue;
                uint8_t si0 = src_mask[u_adj[H ^ 1][0].to ^ 1];
                uint8_t si1 = src_mask[u_adj[H ^ 1][1].to ^ 1];
                if (!is_pure(si0) || !is_pure(si1) || si0 == si1) continue;
                int32_t o0 = u_adj[H][0].to, o1 = u_adj[H][1].to;
                for (int sw = 0; sw < 2; ++sw) {
                    int32_t a = sw ? o1 : o0;
                    int32_t b = sw ? o0 : o1;
                    uint8_t pa = base_mask[a >> 1];
                    if (!is_pure(pa) || base_mask[b >> 1] != 0) continue;
                    if (u_adj[a ^ 1].size() != 1 || u_adj[b ^ 1].size() != 1) continue;
                    uint8_t pb = (uint8_t)(3u ^ pa);
                    bool b_has_pb = false;
                    for (const auto& eb : u_adj[b]) if (base_mask[eb.to >> 1] == pb) { b_has_pb = true; break; }
                    if (!b_has_pb) continue;
                    for (const auto& eb : u_adj[b]) {
                        int32_t vp = eb.to;
                        if (base_mask[vp >> 1] != pa) continue;
                        bool a_hits_vp = false;
                        for (const auto& ea : u_adj[a]) if (ea.to == vp) { a_hits_vp = true; break; }
                        if (a_hits_vp) diags.push_back({eb.ovl_rle, b, vp, pb, pa});
                    }
                }
            }
            std::sort(diags.begin(), diags.end(), [](const DiagEdge& a, const DiagEdge& b) {
                if (a.ovl != b.ovl) return a.ovl < b.ovl;
                int32_t al = std::min(a.x, a.y ^ 1), ah = std::max(a.x, a.y ^ 1);
                int32_t bl = std::min(b.x, b.y ^ 1), bh = std::max(b.x, b.y ^ 1);
                if (al != bl) return al < bl;
                return ah < bh;
            });
            int xbr = 0;
            for (const auto& d : diags) {
                bool exists = false;
                for (const auto& e : u_adj[d.x]) if (e.to == d.y) { exists = true; break; }
                if (!exists) continue;
                if (has_alt_out(d.x, d.y, d.sx) && has_alt_out(d.y ^ 1, d.x ^ 1, d.dy)) {
                    remove_u_edge(d.x, d.y);
                    xbr++;
                }
            }
            // (ii) Short (1,1) unphased/weakly-phased cross-phase Z-bar nodes L -> b -> R
            if (xbr == 0) {
                for (int32_t b = 0; b < Nu; ++b) {
                    if (base_mask[b] != 0) continue;
                    if (unitigs[b].est_bp >= (int32_t)(2.5 * med_read_bp)) continue;
                    if (u_adj[2 * b].size() != 1 || u_adj[2 * b + 1].size() != 1) continue;
                    uint8_t sb = src_mask[2 * b];
                    uint8_t db = src_mask[2 * b + 1];
                    if (!is_pure(sb) || !is_pure(db) || sb == db) continue;
                    int32_t L = u_adj[2 * b + 1][0].to ^ 1;
                    int32_t R = u_adj[2 * b][0].to;
                    if ((L >> 1) == b || (R >> 1) == b || (L >> 1) == (R >> 1)) continue;
                    if (has_alt_out(L, 2 * b, sb) && has_alt_out(R ^ 1, 2 * b + 1, db)) {
                        out.n_superbridge_killed_bp += (uint64_t)std::max(0, unitigs[b].est_bp);
                        out.n_superbridges_reduced++;
                        kill_unitig(b);
                        xbr++;
                    }
                }
            }
            if (xbr > 0) {
                changes += xbr;
                n_sg_xcut += (uint64_t)xbr;
                compact_unitig_chains();
                bp_dirty = true;
            }
        }

        // 5a. Dead-end tip clipping (<= 4 unitigs and < 2.5 * med_read_bp)
        for (int32_t ou = 0; ou < 2 * Nu; ++ou) {
            if (!unitigs[ou >> 1].alive || unitigs[ou >> 1].is_circular) continue;
            if (u_adj[ou].size() < 2) continue;
            struct TipBr { std::vector<int32_t> uids; int32_t bp = 0; bool dead = false; };
            std::vector<TipBr> brs(u_adj[ou].size());
            bool any_live = false;
            int32_t max_bp = 0;
            for (size_t i = 0; i < u_adj[ou].size(); ++i) {
                int32_t cur = u_adj[ou][i].to;
                int32_t prev_ovl = 0;
                for (int step = 0; step < 4; ++step) {
                    int32_t cu = cur >> 1;
                    if (!unitigs[cu].alive) { brs[i].dead = true; break; }
                    brs[i].uids.push_back(cu);
                    if (step == 0) brs[i].bp += unitigs[cu].est_bp;
                    else brs[i].bp += std::max(1, unitigs[cu].est_bp - (int32_t)(prev_ovl * 1.33));
                    if (step > 0 && u_adj[cur ^ 1].size() > 1) break;
                    if (u_adj[cur].empty()) { brs[i].dead = true; break; }
                    if (u_adj[cur].size() > 1) break;
                    prev_ovl = u_adj[cur][0].ovl_rle;
                    cur = u_adj[cur][0].to;
                }
                if (!brs[i].dead) any_live = true;
                max_bp = std::max(max_bp, brs[i].bp);
            }
            for (const auto& tb : brs) {
                if (tb.dead && tb.bp < (int32_t)(2.5 * med_read_bp) &&
                    (any_live || max_bp > tb.bp + med_read_bp / 2)) {
                    for (int32_t u_kill : tb.uids) {
                        if (unitigs[u_kill].alive) {
                            kill_unitig(u_kill);
                            out.n_tips_pruned++;
                            changes++;
                        }
                    }
                }
            }
        }
        if (changes > 0) { compact_unitig_chains(); bp_dirty = true; }

        // 5b0. Parallel 1-unitig arm deduplication (both closed and open-flank ou -> {a, b, ...} -> w):
        //      Collapse arms whose stitched RLE path is byte-identical (0 SNPs, 0 non-HP indels)
        //      or share the same parental polarity.
        {
            int par_pop = 0;
            const int32_t max_arm_bp = (int32_t)(6 * med_read_bp);
            for (int32_t ou = 0; ou < 2 * Nu; ++ou) {
                if (!unitigs[ou >> 1].alive || unitigs[ou >> 1].is_circular) continue;
                if (u_adj[ou].size() < 2 || u_adj[ou].size() > 32) continue;
                uint64_t sig = nb_sig(ou);
                if (seen_sig_5b0[(size_t)ou] == sig) continue;
                seen_sig_5b0[(size_t)ou] = sig;
                struct Arm { int32_t arm, w, ov_sa, ov_ad; };
                std::vector<Arm> arms;
                for (const auto& e : u_adj[ou]) {
                    int32_t a = e.to;
                    int32_t ua = a >> 1;
                    if (!unitigs[ua].alive || unitigs[ua].is_circular) continue;
                    if (ua == (ou >> 1) || unitigs[ua].est_bp > max_arm_bp) continue;
                    if (u_adj[a].size() == 1 && u_adj[a ^ 1].size() == 1) {
                        int32_t w = u_adj[a][0].to;
                        if ((w >> 1) != (ou >> 1) && (w >> 1) != ua && ou < (w ^ 1)) {
                            arms.push_back({a, w, e.ovl_rle, u_adj[a][0].ovl_rle});
                        }
                    }
                }
                if (arms.size() < 2) continue;
                std::sort(arms.begin(), arms.end(), [](const Arm& x, const Arm& y) {
                    if (x.w != y.w) return x.w < y.w;
                    return x.arm < y.arm;
                });
                for (size_t i = 0; i < arms.size(); ) {
                    size_t j = i + 1;
                    while (j < arms.size() && arms[j].w == arms[i].w) ++j;
                    if (j - i >= 2) {
                        std::vector<std::string> rle_cache(j - i);
                        std::vector<uint8_t> rle_done(j - i, 0);
                        auto get_arm_rle = [&](size_t idx) -> const std::string& {
                            if (!rle_done[idx - i]) {
                                rle_cache[idx - i] = spell_path_rle(ou, arms[idx].arm, arms[idx].ov_sa, arms[idx].w, arms[idx].ov_ad);
                                rle_done[idx - i] = 1;
                            }
                            return rle_cache[idx - i];
                        };
                        for (size_t p = i; p < j; ++p) {
                            int32_t ua = arms[p].arm >> 1;
                            if (!unitigs[ua].alive) continue;
                            for (size_t q = p + 1; q < j; ++q) {
                                int32_t ub = arms[q].arm >> 1;
                                if (!unitigs[ua].alive || !unitigs[ub].alive || ua == ub) continue;
                                int pa = trio_polarity(ua), pb = trio_polarity(ub);
                                int rpa = raw_trio_pol(ua), rpb = raw_trio_pol(ub);
                                if (trio.active && (pa * pb < 0 || rpa * rpb < 0)) continue;
                                int32_t da_r = unitigs[ua].est_rle - arms[p].ov_sa - arms[p].ov_ad;
                                int32_t db_r = unitigs[ub].est_rle - arms[q].ov_sa - arms[q].ov_ad;
                                bool close_rle = (std::abs(da_r - db_r) <= 256);
                                bool same_trio = (trio.active && pa != 0 && pa == pb && close_rle &&
                                                  !is_high_repeat(ua) && !is_high_repeat(ub));
                                bool rle_eq = false;
                                if (!same_trio && close_rle) {
                                    const std::string& ra = get_arm_rle(p);
                                    const std::string& rb = get_arm_rle(q);
                                    rle_eq = (!ra.empty() && ra == rb);
                                }
                                if (same_trio || rle_eq) {
                                    int32_t ku = arm_weaker(ua, ub) ? ua : ub;
                                    if (same_trio && !rle_eq) {
                                        out.n_superbridge_killed_bp += (uint64_t)std::max(0, unitigs[ku].est_bp);
                                    }
                                    kill_unitig(ku);
                                    ++par_pop;
                                    out.n_err_bubbles_popped++;
                                }
                            }
                        }
                    }
                    i = j;
                }
            }
            if (par_pop > 0) {
                changes += par_pop;
                compact_unitig_chains();
                bp_dirty = true;
            }
        }

        // 5b1. Local exact-RLE non-disconnecting unitig containment elimination:
        //      If a short unitig `a` (<= 3 * med_read_bp) shares a branching endpoint with a
        //      longer unitig `b`, `rle(a)` is an exact substring of `rle(b)`'s matching prefix
        //      (0 substitutions, 0 non-HP indels), removing `a` leaves every neighbor with
        //      degree >= 1, and in Trio mode an unphased `a` is not asymmetrically dropped
        //      into a phased `b` while linking to the opposite haplotype, remove `a`.
        {
            int cont_pop = 0;
            const int32_t max_c_bp = (int32_t)(3 * med_read_bp);
            std::vector<int32_t> to_kill;
            std::vector<uint8_t> marked((size_t)Nu, 0);
            for (int32_t ou = 0; ou < 2 * Nu; ++ou) {
                if (!unitigs[ou >> 1].alive || u_adj[ou].size() < 2 || u_adj[ou].size() > 32) continue;
                uint64_t sig = nb_sig(ou);
                if (seen_sig_5b1[(size_t)ou] == sig) continue;
                seen_sig_5b1[(size_t)ou] = sig;
                const auto& outs = u_adj[ou];
                for (size_t i = 0; i < outs.size(); ++i) {
                    int32_t a = outs[i].to;
                    int32_t ua = a >> 1;
                    if (marked[(size_t)ua] || !unitigs[ua].alive || unitigs[ua].is_circular) continue;
                    if (ua == (ou >> 1) || unitigs[ua].est_bp > max_c_bp) continue;
                    bool safe_deg = true;
                    for (const auto& ea : u_adj[a]) {
                        if (u_adj[ea.to ^ 1].size() < 2) { safe_deg = false; break; }
                    }
                    if (!safe_deg) continue;
                    for (const auto& ea : u_adj[a ^ 1]) {
                        if (u_adj[ea.to ^ 1].size() < 2) { safe_deg = false; break; }
                    }
                    if (!safe_deg) continue;
                    std::string ra;
                    int pa = trio_polarity(ua);
                    if (pa == 0) pa = raw_trio_pol(ua);
                    for (size_t j = 0; j < outs.size(); ++j) {
                        if (i == j) continue;
                        int32_t b = outs[j].to;
                        int32_t ub = b >> 1;
                        if (marked[(size_t)ub] || ua == ub || !unitigs[ub].alive || unitigs[ub].is_circular) continue;
                        if (unitigs[ub].est_bp + 50 < unitigs[ua].est_bp) continue;
                        if (trio.active) {
                            int pb = trio_polarity(ub);
                            if (pb == 0) pb = raw_trio_pol(ub);
                            if (pa * pb < 0) continue;
                            if (pa == 0 && pb != 0) {
                                bool opp_nb = false;
                                for (int d = 0; d < 2 && !opp_nb; ++d) {
                                    for (const auto& ea : u_adj[2 * ua + d]) {
                                        int pn = trio_polarity(ea.to >> 1);
                                        if (pn == 0) pn = raw_trio_pol(ea.to >> 1);
                                        if (pn == -pb) { opp_nb = true; break; }
                                    }
                                }
                                if (opp_nb) continue;
                            }
                        }
                        if (ra.empty()) ra = carina::rle_encode(spell_ou_tmp(a)).bases;
                        if (ra.empty()) break;
                        int32_t need_bp = unitigs[ua].est_bp + (int32_t)(std::max(outs[i].ovl_rle, outs[j].ovl_rle) * 1.4) + 2000;
                        const auto& Ub = unitigs[ub];
                        std::string sb;
                        sb.reserve((size_t)std::min(Ub.est_bp, need_bp + med_read_bp) + 256);
                        if ((b & 1) == 0) {
                            for (size_t k = 0; k < Ub.onodes.size(); ++k) {
                                std::string rs = decode_nd(Ub.onodes[k]);
                                if (k == 0) sb = std::move(rs);
                                else stitch_base_pair(sb, rs, Ub.ovls[k - 1]);
                                if ((int32_t)sb.size() >= need_bp) break;
                            }
                        } else {
                            for (int k = (int)Ub.onodes.size() - 1; k >= 0; --k) {
                                std::string rs = decode_nd(Ub.onodes[k] ^ 1);
                                if (k == (int)Ub.onodes.size() - 1) sb = std::move(rs);
                                else stitch_base_pair(sb, rs, Ub.ovls[k]);
                                if ((int32_t)sb.size() >= need_bp) break;
                            }
                        }
                        std::string rb = carina::rle_encode(sb).bases;
                        if (rb.size() > ra.size() || (rb.size() == ra.size() && arm_weaker(ua, ub))) {
                            if (rb.find(ra) != std::string::npos) {
                                marked[(size_t)ua] = 1;
                                to_kill.push_back(ua);
                                break;
                            }
                        }
                    }
                }
            }
            std::sort(to_kill.begin(), to_kill.end(), [&](int32_t x, int32_t y) {
                if (unitigs[x].est_bp != unitigs[y].est_bp) return unitigs[x].est_bp < unitigs[y].est_bp;
                return x < y;
            });
            for (int32_t ua : to_kill) {
                if (!unitigs[ua].alive) continue;
                bool safe_deg = true;
                for (int dir = 0; dir < 2 && safe_deg; ++dir) {
                    for (const auto& ea : u_adj[2 * ua + dir]) {
                        if (u_adj[ea.to ^ 1].size() < 2) { safe_deg = false; break; }
                    }
                }
                if (safe_deg) {
                    kill_unitig(ua);
                    ++cont_pop;
                    out.n_err_bubbles_popped++;
                }
            }
            if (cont_pop > 0) {
                changes += cont_pop;
                compact_unitig_chains();
                bp_dirty = true;
            }
        }

        // 5b. Bounded-size superbubble & error/same-haplotype bubble popping (<= 32 interior nodes)
        int bub_pop = 0;
        for (int32_t ou = 0; ou < 2 * Nu; ++ou) {
            if (!unitigs[ou >> 1].alive || unitigs[ou >> 1].is_circular) continue;
            if (u_adj[ou].size() < 2) continue;

            std::unordered_map<int32_t, int> seen_in;
            std::vector<int32_t> ready;
            std::vector<int32_t> visited_sb;
            auto is_in_sb = [&](int32_t x) {
                return std::find(visited_sb.begin(), visited_sb.end(), x) != visited_sb.end();
            };

            int32_t sink = -1;
            bool ok = true;
            for (const auto& e : u_adj[ou]) {
                int32_t w = e.to;
                if ((w >> 1) == (ou >> 1)) { ok = false; break; }
                seen_in[w]++;
                if (seen_in[w] == (int)u_adj[w ^ 1].size()) ready.push_back(w);
            }
            while (ok && !ready.empty()) {
                if (ready.size() == 1 && seen_in.size() == visited_sb.size() + 1) {
                    int32_t cand = ready.back();
                    bool back_loop = false;
                    for (const auto& e : u_adj[cand]) if (e.to == ou || is_in_sb(e.to)) { back_loop = true; break; }
                    if (!back_loop && !visited_sb.empty()) { sink = cand; break; }
                }
                int32_t v = ready.back();
                ready.pop_back();
                if ((v >> 1) == (ou >> 1) || is_in_sb(v) || is_in_sb(v ^ 1)) { ok = false; break; }
                visited_sb.push_back(v);
                if (visited_sb.size() > 32) { ok = false; break; }
                if (u_adj[v].empty()) { ok = false; break; }
                for (const auto& e : u_adj[v]) {
                    int32_t w = e.to;
                    if (w == ou || is_in_sb(w)) { ok = false; break; }
                    seen_in[w]++;
                    if (seen_in[w] == (int)u_adj[w ^ 1].size()) ready.push_back(w);
                }
            }

            if (!ok || sink < 0 || visited_sb.empty()) continue;
            int32_t max_int_bp = 0;
            for (int32_t v : visited_sb) {
                if (!unitigs[v >> 1].alive || (v >> 1) == (sink >> 1)) { ok = false; break; }
                max_int_bp = std::max(max_int_bp, unitigs[v >> 1].est_bp);
            }
            if (!ok) continue;

            // Case 1: Clean 2-arm symmetric bubble ou -> {a, b} -> sink
            if (visited_sb.size() == 2 && u_adj[ou].size() == 2) {
                int32_t a = u_adj[ou][0].to, b = u_adj[ou][1].to;
                int32_t ua = a >> 1, ub = b >> 1;
                if (u_adj[a].size() == 1 && u_adj[b].size() == 1 &&
                    u_adj[a][0].to == sink && u_adj[b][0].to == sink) {
                    int pa = trio_polarity(ua), pb = trio_polarity(ub);
                    int pou = trio_polarity(ou >> 1), psink = trio_polarity(sink >> 1);
                    bool opp_trio = (trio.active && pa * pb < 0);
                    bool same_trio = (trio.active && pa != 0 && pb != 0 && pa == pb);
                    bool same_flank = (trio.active && pou != 0 && pou == psink && pa != -pou && pb != -pou &&
                                       std::max(unitigs[ua].est_bp, unitigs[ub].est_bp) < (int32_t)(4.0 * med_read_bp));
                    size_t na = unitigs[ua].onodes.size(), nb = unitigs[ub].onodes.size();
                    float da = unitigs[ua].mean_depth, db = unitigs[ub].mean_depth;
                    bool tiny_err = (!opp_trio && std::min(na, nb) <= 2 && std::max(unitigs[ua].est_bp, unitigs[ub].est_bp) < (int32_t)(2.2 * med_read_bp) &&
                                     (std::max(na, nb) >= std::min(na, nb) * 2 || std::min(da, db) < 0.35f * std::max(da, db)));
                    if (same_trio || same_flank || tiny_err) {
                        bool kill_a = false;
                        if (same_flank && pa == pou && pb != pou) kill_a = false;
                        else if (same_flank && pb == pou && pa != pou) kill_a = true;
                        else kill_a = arm_weaker(ua, ub);
                        kill_unitig(kill_a ? ua : ub);
                        bub_pop++;
                        out.n_err_bubbles_popped++;
                    }
                    continue;
                }
            }

            // Case 1b: Closed k-arm (k >= 3) simple parallel bubble ou -> {a_1, ..., a_k} -> sink.
            // Thin lowest-support redundant arms of matching net RLE span down to a diploid pair (k = 2),
            // or k = 1 when both flanks carry the same haplotype or all arms share one parental polarity.
            if (visited_sb.size() >= 3 && u_adj[ou].size() == visited_sb.size() && u_adj[sink ^ 1].size() == visited_sb.size()) {
                struct PArm { int32_t uid; int pol; };
                std::vector<PArm> parms;
                parms.reserve(u_adj[ou].size());
                bool all_simple = (!is_high_repeat(ou >> 1) && !is_high_repeat(sink >> 1));
                int32_t min_net = 1000000000, max_net = -1000000000;
                for (const auto& e : u_adj[ou]) {
                    int32_t a = e.to;
                    int32_t ua = a >> 1;
                    if (ua == (ou >> 1) || ua == (sink >> 1) || !unitigs[ua].alive || unitigs[ua].is_circular ||
                        is_high_repeat(ua) || unitigs[ua].est_bp >= (int32_t)(6.0 * med_read_bp) ||
                        u_adj[a].size() != 1 || u_adj[a ^ 1].size() != 1 || u_adj[a][0].to != sink) {
                        all_simple = false;
                        break;
                    }
                    int32_t nr = unitigs[ua].est_rle - e.ovl_rle - u_adj[a][0].ovl_rle;
                    min_net = std::min(min_net, nr);
                    max_net = std::max(max_net, nr);
                    parms.push_back({ua, trio_polarity(ua)});
                }
                const int32_t max_spread = std::max<int32_t>(512, med_read_bp / 10);
                if (all_simple && parms.size() >= 3 && (max_net - min_net) <= max_spread) {
                    std::sort(parms.begin(), parms.end(), [&](const PArm& x, const PArm& y) {
                        return arm_weaker(y.uid, x.uid);
                    });
                    int pou = trio_polarity(ou >> 1), psink = trio_polarity(sink >> 1);
                    int best_p = -1, best_m = -1, best_0 = -1, second_0 = -1;
                    for (size_t i = 0; i < parms.size(); ++i) {
                        if (parms[i].pol > 0) { if (best_p < 0) best_p = (int)i; }
                        else if (parms[i].pol < 0) { if (best_m < 0) best_m = (int)i; }
                        else { if (best_0 < 0) best_0 = (int)i; else if (second_0 < 0) second_0 = (int)i; }
                    }
                    std::vector<uint8_t> keep(parms.size(), 0);
                    bool same_flank = (trio.active && pou != 0 && pou == psink && ((pou > 0) ? (best_m < 0) : (best_p < 0)));
                    if (same_flank) {
                        int pick = (pou > 0 && best_p >= 0) ? best_p : ((pou < 0 && best_m >= 0) ? best_m : 0);
                        keep[(size_t)pick] = 1;
                    } else if (best_p >= 0 && best_m >= 0) {
                        keep[(size_t)best_p] = 1;
                        keep[(size_t)best_m] = 1;
                    } else if (best_p >= 0) {
                        keep[(size_t)best_p] = 1;
                        if (best_0 >= 0) keep[(size_t)best_0] = 1;
                    } else if (best_m >= 0) {
                        keep[(size_t)best_m] = 1;
                        if (best_0 >= 0) keep[(size_t)best_0] = 1;
                    } else {
                        keep[(size_t)best_0] = 1;
                        keep[(size_t)second_0] = 1;
                    }
                    for (size_t i = 0; i < parms.size(); ++i) {
                        if (!keep[i] && unitigs[parms[i].uid].alive) {
                            out.n_superbridge_killed_bp += (uint64_t)std::max(0, unitigs[parms[i].uid].est_bp);
                            kill_unitig(parms[i].uid);
                            bub_pop++;
                            out.n_err_bubbles_popped++;
                        }
                    }
                    continue;
                }
            }

            // Case 2: Triangle detour ou -> {a, sink} with a -> sink
            if (visited_sb.size() == 1 && u_adj[ou].size() == 2) {
                int32_t uarm = visited_sb[0] >> 1;
                if (unitigs[uarm].est_bp < (int32_t)(2.5 * med_read_bp) && unitigs[uarm].onodes.size() <= 3) {
                    kill_unitig(uarm);
                    bub_pop++;
                    out.n_err_bubbles_popped++;
                    continue;
                }
            }

            // Case 3: Multi-node short superbubble (<= 32 nodes)
            bool pop_multi = false;
            if (trio.active) {
                bool has_p = false, has_m = false;
                for (int32_t v : visited_sb) {
                    int p = trio_polarity(v >> 1);
                    if (p > 0) has_p = true;
                    if (p < 0) has_m = true;
                }
                if (!(has_p && has_m) && max_int_bp < (int32_t)(3.0 * med_read_bp)) pop_multi = true;
            } else if (max_int_bp < (int32_t)(2.2 * med_read_bp)) {
                pop_multi = true;
            }

            if (pop_multi) {
                std::unordered_map<int32_t, int64_t> best_sc;
                std::unordered_map<int32_t, int32_t> prev_nd;
                best_sc[ou] = 0;
                std::vector<int32_t> order_sb = {ou};
                for (int32_t v : visited_sb) order_sb.push_back(v);
                for (int32_t u_sb : order_sb) {
                    auto it = best_sc.find(u_sb);
                    if (it == best_sc.end()) continue;
                    for (const auto& e : u_adj[u_sb]) {
                        int32_t w = e.to;
                        if (w != sink && !is_in_sb(w)) continue;
                        int64_t add = (w == sink) ? 0 : (int64_t)unitigs[w >> 1].onodes.size() * 1000LL + (int64_t)unitigs[w >> 1].est_bp / 100LL;
                        int64_t cand = it->second + add;
                        if (!best_sc.count(w) || cand > best_sc[w]) {
                            best_sc[w] = cand;
                            prev_nd[w] = u_sb;
                        }
                    }
                }
                if (prev_nd.count(sink)) {
                    std::vector<uint8_t> keep_sb(visited_sb.size(), 0);
                    int32_t cur = prev_nd[sink];
                    while (cur != ou) {
                        for (size_t i = 0; i < visited_sb.size(); ++i) if (visited_sb[i] == cur) keep_sb[i] = 1;
                        if (!prev_nd.count(cur)) break;
                        cur = prev_nd[cur];
                    }
                    bool best_uses_int = (prev_nd[sink] != ou);
                    if (best_uses_int) remove_u_edge(ou, sink);
                    for (size_t i = 0; i < visited_sb.size(); ++i) {
                        if (!keep_sb[i] && unitigs[visited_sb[i] >> 1].alive) {
                            kill_unitig(visited_sb[i] >> 1);
                            bub_pop++;
                            out.n_err_bubbles_popped++;
                        }
                    }
                }
            }
        }
        if (bub_pop > 0) {
            changes += bub_pop;
            compact_unitig_chains();
            bp_dirty = true;
        }

        // 5.1 Unitig-level bidirected dominated-chord pruning (strictly twin-symmetric,
        //     never lowers any surviving vertex's out-degree below 1; skips verified same-polarity edges).
        if (changes == 0) {
            std::vector<int32_t> best_out((size_t)(2 * Nu), 0), odeg((size_t)(2 * Nu), 0);
            for (int32_t ou = 0; ou < 2 * Nu; ++ou) {
                if (!unitigs[ou >> 1].alive) continue;
                odeg[(size_t)ou] = (int32_t)u_adj[ou].size();
                for (const auto& e : u_adj[ou]) {
                    if (e.ovl_rle > best_out[(size_t)ou]) best_out[(size_t)ou] = e.ovl_rle;
                }
            }
            struct DomE { int32_t ovl, m_best, a, b; };
            std::vector<DomE> dcands;
            for (int32_t ou = 0; ou < 2 * Nu; ++ou) {
                if (odeg[(size_t)ou] < 2) continue;
                for (const auto& e : u_adj[ou]) {
                    int32_t vo = e.to;
                    if (ou > (vo ^ 1) || odeg[(size_t)(vo ^ 1)] < 2) continue;
                    if (trio.active) {
                        int pu = trio_polarity(ou >> 1), pv = trio_polarity(vo >> 1);
                        if (pu == 0) pu = raw_trio_pol(ou >> 1);
                        if (pv == 0) pv = raw_trio_pol(vo >> 1);
                        if (pu != 0 && pu == pv) continue;
                    }
                    int32_t m_best = std::min(best_out[(size_t)ou], best_out[(size_t)(vo ^ 1)]);
                    if (m_best > 0 && (double)e.ovl_rle < 0.75 * (double)m_best) {
                        dcands.push_back({e.ovl_rle, m_best, ou, vo});
                    }
                }
            }
            if (!dcands.empty()) {
                std::sort(dcands.begin(), dcands.end(), [](const DomE& x, const DomE& y) {
                    const int64_t lhs = (int64_t)x.ovl * (int64_t)y.m_best;
                    const int64_t rhs = (int64_t)y.ovl * (int64_t)x.m_best;
                    if (lhs != rhs) return lhs < rhs;
                    if (x.ovl != y.ovl) return x.ovl < y.ovl;
                    if (x.a != y.a) return x.a < y.a;
                    return x.b < y.b;
                });
                int dcut = 0;
                for (const auto& dc : dcands) {
                    if (u_adj[dc.a].size() >= 2 && u_adj[dc.b ^ 1].size() >= 2) {
                        bool exists = false;
                        for (const auto& e : u_adj[dc.a]) if (e.to == dc.b) { exists = true; break; }
                        if (exists) { remove_u_edge(dc.a, dc.b); ++dcut; }
                    }
                }
                if (dcut > 0) {
                    changes += dcut;
                    compact_unitig_chains();
                    bp_dirty = true;
                }
            }
        }

        // 5b2. Y-parallel redundant edge pruning:
        //      If ou -> a -> w (shared a: in_deg >= 2, out_deg == 1) and ou -> b -> w
        //      (dedicated b: in_deg == 1, out_deg == 1) share matching net RLE span and either
        //      have strictly identical stitched RLE sequence or `b` matches a strictly-1n phased
        //      `ou` while `a` is shared with an opposite-polarity predecessor, drop edge ou -> a.
        if (changes == 0) {
            auto arm_pol = [&](int32_t u) -> int {
                int p = trio_polarity(u);
                if (p != 0 || is_high_repeat(u) || (double)unitigs[u].mean_compat >= 1.65 * local_1n(u)) return p;
                return raw_trio_pol(u);
            };
            const int32_t max_y_bp = (int32_t)(4 * med_read_bp);
            struct YEdge { int32_t ovl, a_ou, b_ou; };
            std::vector<YEdge> ydrops;
            for (int32_t ou = 0; ou < 2 * Nu; ++ou) {
                if (!unitigs[ou >> 1].alive || unitigs[ou >> 1].is_circular) continue;
                if (u_adj[ou].size() < 2 || u_adj[ou].size() > 32) continue;
                uint64_t sig = nb_sig(ou);
                if (seen_sig_5b2[(size_t)ou] == sig) continue;
                seen_sig_5b2[(size_t)ou] = sig;
                const auto& outs = u_adj[ou];
                int pou = trio_polarity(ou >> 1);
                bool ou_strict_1n = (trio.active && pou != 0 && is_strict_1n_phased(ou >> 1, pou));
                for (size_t i = 0; i < outs.size(); ++i) {
                    int32_t a = outs[i].to;
                    int32_t ua = a >> 1;
                    if (!unitigs[ua].alive || unitigs[ua].is_circular || ua == (ou >> 1)) continue;
                    if (unitigs[ua].est_bp > max_y_bp) continue;
                    if (u_adj[a].size() != 1 || u_adj[a ^ 1].size() < 2) continue;
                    int32_t w = u_adj[a][0].to;
                    int32_t ov_aw = u_adj[a][0].ovl_rle;
                    if ((w >> 1) == (ou >> 1) || (w >> 1) == ua) continue;
                    int pa = arm_pol(ua);
                    bool a_has_opp_pred = false;
                    if (ou_strict_1n && pa != pou) {
                        for (const auto& ep : u_adj[a ^ 1]) {
                            int32_t pred = ep.to ^ 1;
                            if (pred != ou && trio_polarity(pred >> 1) == -pou) { a_has_opp_pred = true; break; }
                        }
                    }
                    std::string ra;
                    for (size_t j = 0; j < outs.size(); ++j) {
                        if (i == j) continue;
                        int32_t b = outs[j].to;
                        int32_t ub = b >> 1;
                        if (!unitigs[ub].alive || unitigs[ub].is_circular || ub == ua || ub == (ou >> 1)) continue;
                        if (unitigs[ub].est_bp > max_y_bp) continue;
                        if (u_adj[b ^ 1].size() != 1 || u_adj[b].size() != 1 || u_adj[b][0].to != w) continue;
                        int32_t ov_bw = u_adj[b][0].ovl_rle;
                        int pb = arm_pol(ub);
                        if (trio.active) {
                            if (pou != 0 && pa == pou && pb != pou) continue;
                            if (pou != 0 && pb * pou < 0) continue;
                        }
                        int32_t da_r = unitigs[ua].est_rle - outs[i].ovl_rle - ov_aw;
                        int32_t db_r = unitigs[ub].est_rle - outs[j].ovl_rle - ov_bw;
                        if (std::abs(da_r - db_r) > 256) continue;
                        bool phase_alt = (a_has_opp_pred && pb == pou && !is_high_repeat(ua) && !is_high_repeat(ub));
                        if (!phase_alt) {
                            if (ra.empty()) ra = spell_path_rle(ou, a, outs[i].ovl_rle, w, ov_aw);
                            if (ra.empty()) break;
                            std::string rb = spell_path_rle(ou, b, outs[j].ovl_rle, w, ov_bw);
                            if (ra != rb) continue;
                        }
                        ydrops.push_back({outs[i].ovl_rle, ou, a});
                        break;
                    }
                }
            }
            if (!ydrops.empty()) {
                std::sort(ydrops.begin(), ydrops.end(), [](const YEdge& x, const YEdge& y) {
                    if (x.ovl != y.ovl) return x.ovl < y.ovl;
                    if (x.a_ou != y.a_ou) return x.a_ou < y.a_ou;
                    return x.b_ou < y.b_ou;
                });
                int ycut = 0;
                for (const auto& yd : ydrops) {
                    if (u_adj[yd.a_ou].size() >= 2 && u_adj[yd.b_ou ^ 1].size() >= 2) {
                        bool exists = false;
                        for (const auto& e : u_adj[yd.a_ou]) if (e.to == yd.b_ou) { exists = true; break; }
                        if (exists) { remove_u_edge(yd.a_ou, yd.b_ou); ++ycut; }
                    }
                }
                if (ycut > 0) {
                    changes += ycut;
                    compact_unitig_chains();
                    bp_dirty = true;
                }
            }
        }

        // 5b3. Exact diploid K_{2,2} phase-boundary X-crossing resolution ({a1, a2} -> {b1, b2}):
        //      In Trio mode, resolve strictly when at least one side is opposite-phase (PAT, MAT),
        //      neither side is same-phase, and parental polarity uniquely matches cis or trans.
        if (changes == 0 && trio.active) {
            struct K22 { int32_t a1, a2, b1, b2; };
            std::vector<K22> kops;
            std::vector<uint8_t> touched((size_t)Nu, 0);
            for (int32_t a1 = 0; a1 < 2 * Nu; ++a1) {
                int32_t ua1 = a1 >> 1;
                if (!unitigs[ua1].alive || unitigs[ua1].is_circular || touched[(size_t)ua1]) continue;
                if (u_adj[a1].size() != 2) continue;
                int32_t b1 = u_adj[a1][0].to, b2 = u_adj[a1][1].to;
                if (u_adj[b1 ^ 1].size() != 2 || u_adj[b2 ^ 1].size() != 2) continue;
                int32_t p1 = (u_adj[b1 ^ 1][0].to == (a1 ^ 1)) ? (u_adj[b1 ^ 1][1].to ^ 1) : (u_adj[b1 ^ 1][0].to ^ 1);
                int32_t p2 = (u_adj[b2 ^ 1][0].to == (a1 ^ 1)) ? (u_adj[b2 ^ 1][1].to ^ 1) : (u_adj[b2 ^ 1][0].to ^ 1);
                if (p1 != p2 || p1 == a1 || a1 > p1 || u_adj[p1].size() != 2) continue;
                int32_t a2 = p1;
                int32_t us[4] = {ua1, a2 >> 1, b1 >> 1, b2 >> 1};
                bool ok_d = true;
                for (int i = 0; i < 4 && ok_d; ++i) {
                    if (!unitigs[us[i]].alive || unitigs[us[i]].is_circular || touched[(size_t)us[i]] || is_high_repeat(us[i])) ok_d = false;
                    for (int j = i + 1; j < 4; ++j) if (us[i] == us[j]) ok_d = false;
                }
                if (!ok_d) continue;
                int pa1 = trio_polarity(us[0]), pa2 = trio_polarity(us[1]);
                int pb1 = trio_polarity(us[2]), pb2 = trio_polarity(us[3]);
                if (pa1 * pa2 > 0 || pb1 * pb2 > 0 || (pa1 * pa2 == 0 && pb1 * pb2 == 0)) continue;
                bool cis_ok = (pa1 * pb1 >= 0 && pa2 * pb2 >= 0);
                bool trn_ok = (pa1 * pb2 >= 0 && pa2 * pb1 >= 0);
                int cis_sc = pa1 * pb1 + pa2 * pb2;
                int trn_sc = pa1 * pb2 + pa2 * pb1;
                if (cis_ok && cis_sc >= 1 && (!trn_ok || cis_sc > trn_sc)) {
                    kops.push_back({a1, a2, b1, b2});
                    for (int32_t u : us) touched[(size_t)u] = 1;
                } else if (trn_ok && trn_sc >= 1 && (!cis_ok || trn_sc > cis_sc)) {
                    kops.push_back({a1, a2, b2, b1});
                    for (int32_t u : us) touched[(size_t)u] = 1;
                }
            }
            if (!kops.empty()) {
                for (const auto& op : kops) {
                    remove_u_edge(op.a1, op.b2);
                    remove_u_edge(op.a2, op.b1);
                }
                changes += (int)kops.size();
                compact_unitig_chains();
                bp_dirty = true;
            }
        }

        // 5c. General 2-in -> H -> 2-out Homozygous Bridge Duplication & Phased Unzipping!
        int hb_ops = 0;
        if (changes == 0) {
            if (trio.active && bp_dirty) { run_unitig_ising_bp(false); bp_dirty = false; }
            struct HomBridge {
                int32_t h_uid;
                int32_t i0, i1, o0, o1;
                int32_t ovl_i1, ovl_o1;
            };
            std::vector<HomBridge> bridges;
            std::vector<uint8_t> touched(Nu, 0);

            for (int32_t h_uid = 0; h_uid < Nu; ++h_uid) {
                if (!unitigs[h_uid].alive || unitigs[h_uid].is_circular || unitigs[h_uid].duplicated) continue;
                if (touched[h_uid]) continue;
                int32_t H = 2 * h_uid;
                if (u_adj[H].size() != 2 || u_adj[H ^ 1].size() != 2) continue;

                int32_t i0 = u_adj[H ^ 1][0].to ^ 1;
                int32_t i1 = u_adj[H ^ 1][1].to ^ 1;
                int32_t ovl_i1 = u_adj[H ^ 1][1].ovl_rle;
                int32_t o0 = u_adj[H][0].to;
                int32_t o1 = u_adj[H][1].to;
                int32_t ovl_o0 = u_adj[H][0].ovl_rle;
                int32_t ovl_o1 = u_adj[H][1].ovl_rle;

                int32_t ui0 = i0 >> 1, ui1 = i1 >> 1, uo0 = o0 >> 1, uo1 = o1 >> 1;
                if (ui0 == h_uid || ui1 == h_uid || uo0 == h_uid || uo1 == h_uid) continue;
                if (ui0 == ui1 || uo0 == uo1) continue;
                if (touched[ui0] || touched[ui1] || touched[uo0] || touched[uo1]) continue;

                // Candidate diploid bridge H (2-in -> H -> 2-out, Trio mode only).
                // Requires 2n depth via is_likely_2n unless BOTH sides are already strongly polarized
                // (PAT, MAT) before any weak-marker tie-break (in which case 0.75 * min(est_1n, flank_mean)
                // accommodates local/subtelomeric depth dips), or at least one side is strongly (PAT, MAT)
                // with bridge depth >= 1.05 * min(est_1n, flank_mean).
                if (!trio.active) continue;
                if ((double)unitigs[h_uid].mean_compat > 3.2 * est_1n_compat) continue;

                int pi0 = trio_polarity(ui0), pi1 = trio_polarity(ui1);
                int po0 = trio_polarity(uo0), po1 = trio_polarity(uo1);
                const bool in_opp_strong = (pi0 * pi1 < 0);
                const bool out_opp_strong = (po0 * po1 < 0);
                const bool both_opp_strong = (in_opp_strong && out_opp_strong);
                // Resolve opposite-side weak disjoint hap-mer polarity when one side is already strongly (PAT, MAT);
                // weak calls never unlock the relaxed both_opp_strong depth/repeat/interior guards.
                bool used_weak_pol = false;
                auto disjoint_weak_pol = [&](int32_t ua, int32_t ub, int& pa, int& pb) {
                    if (pa != 0 || pb != 0) return;
                    if (is_high_repeat(ua) || is_high_repeat(ub)) return;
                    int a1 = unitigs[ua].pre_trio1, a2 = unitigs[ua].pre_trio2;
                    int b1 = unitigs[ub].pre_trio1, b2 = unitigs[ub].pre_trio2;
                    if (a1 >= 1 && a2 == 0 && b2 >= 1 && b1 == 0) { pa = +1; pb = -1; used_weak_pol = true; }
                    else if (a2 >= 1 && a1 == 0 && b1 >= 1 && b2 == 0) { pa = -1; pb = +1; used_weak_pol = true; }
                };
                if (in_opp_strong) disjoint_weak_pol(uo0, uo1, po0, po1);
                if (out_opp_strong) disjoint_weak_pol(ui0, ui1, pi0, pi1);

                if (!both_opp_strong && is_high_repeat(h_uid)) continue;
                if (both_opp_strong && idx_mocc >= 6.0 && (double)unitigs[h_uid].mean_mocc > 2.2 * idx_mocc) continue;
                double flank_mean = 0.25 * ((double)unitigs[ui0].mean_compat + unitigs[ui1].mean_compat +
                                            unitigs[uo0].mean_compat + unitigs[uo1].mean_compat);
                double ref_1n = std::min(est_1n_compat, std::max(3.0, flank_mean));
                bool h_ok_depth = is_likely_2n(h_uid) ||
                                  (both_opp_strong && (double)unitigs[h_uid].mean_compat >= 0.75 * ref_1n) ||
                                  (!used_weak_pol && (in_opp_strong || out_opp_strong) && (double)unitigs[h_uid].mean_compat >= 1.05 * ref_1n);
                bool h_ok_int = !has_phased_interior(h_uid);
                if (!h_ok_depth || !h_ok_int) continue;

                bool ok_bridge = false;
                bool swap_out = false;
                // Strictly forbid any PAT(+1) <-> MAT(-1) switch across homozygous bridge H
                bool cis_valid   = (pi0 * po0 >= 0 && pi1 * po1 >= 0);
                bool trans_valid = (pi0 * po1 >= 0 && pi1 * po0 >= 0);
                int cis_score    = pi0 * po0 + pi1 * po1;
                int trans_score  = pi0 * po1 + pi1 * po0;
                if (cis_valid && cis_score >= 1 && (!trans_valid || cis_score > trans_score)) {
                    ok_bridge = true; swap_out = false;
                } else if (trans_valid && trans_score >= 1 && (!cis_valid || trans_score > cis_score)) {
                    ok_bridge = true; swap_out = true;
                } else if (!is_high_repeat(h_uid) && (double)unitigs[h_uid].mean_compat >= 1.05 * ref_1n && !has_phased_interior(h_uid)) {
                    // Unzipping of a short closed 2-arm 0/0-Trio bubble (e.g. Het x Het or STR; zero parental switch errors, local allele assignment follows canonical unitig order)
                    // directly adjacent to a (PAT, MAT) pair: both arms are preserved (one per haplotype) and
                    // immediately reconverge at a single shared non-repeat node W, so no long-range phase
                    // is guessed across the bubble and W becomes directly flanked by (PAT, MAT).
                    auto is_closed_unphased_bub = [&](int32_t a, int32_t b, int32_t from_end) -> bool {
                        int32_t ua = a >> 1, ub = b >> 1;
                        if (is_high_repeat(ua) || is_high_repeat(ub)) return false;
                        if (has_phased_interior(ua) || has_phased_interior(ub)) return false;
                        if (is_trio_mixed(ua) || is_trio_mixed(ub)) return false;
                        if (u_adj[a ^ 1].size() != 1 || u_adj[a ^ 1][0].to != (from_end ^ 1)) return false;
                        if (u_adj[b ^ 1].size() != 1 || u_adj[b ^ 1][0].to != (from_end ^ 1)) return false;
                        if (u_adj[a].size() != 1 || u_adj[b].size() != 1) return false;
                        int32_t w = u_adj[a][0].to;
                        if (w != u_adj[b][0].to || (w >> 1) == h_uid || (w >> 1) == ua || (w >> 1) == ub) return false;
                        return !is_high_repeat(w >> 1) && u_adj[w ^ 1].size() == 2;
                    };
                    auto prefer_swap = [&](int32_t p_anchor0, int32_t ua, int32_t ub) -> bool {
                        int64_t da = (int64_t)unitigs[ua].pre_trio1 - (int64_t)unitigs[ua].pre_trio2;
                        int64_t db = (int64_t)unitigs[ub].pre_trio1 - (int64_t)unitigs[ub].pre_trio2;
                        if (da == db) return false;
                        return (p_anchor0 > 0) ? (db > da) : (da > db);
                    };
                    if (pi0 * pi1 < 0 && po0 == 0 && po1 == 0 && is_closed_unphased_bub(o0, o1, H)) {
                        ok_bridge = true; swap_out = prefer_swap(pi0, uo0, uo1);
                    } else if (po0 * po1 < 0 && pi0 == 0 && pi1 == 0 && is_closed_unphased_bub(i0 ^ 1, i1 ^ 1, H ^ 1)) {
                        ok_bridge = true; swap_out = prefer_swap(po0, ui0, ui1);
                    }
                }

                if (ok_bridge) {
                    int32_t t_o0 = swap_out ? o1 : o0;
                    int32_t t_o1 = swap_out ? o0 : o1;
                    int32_t t_ovl_o1 = swap_out ? ovl_o0 : ovl_o1;
                    bridges.push_back({h_uid, i0, i1, t_o0, t_o1, ovl_i1, t_ovl_o1});
                    touched[h_uid] = touched[ui0] = touched[ui1] = touched[uo0] = touched[uo1] = 1;
                }
            }

            for (const auto& br : bridges) {
                int32_t copy_uid = (int32_t)unitigs.size();
                Unitig cu = unitigs[br.h_uid];
                cu.id = copy_uid; cu.duplicated = true; cu.mean_depth *= 0.5f; cu.mean_compat *= 0.5f;
                cu.read_trio1 = cu.read_trio2 = cu.pre_trio1 = cu.pre_trio2 = 0;
                unitigs[br.h_uid].duplicated = true; unitigs[br.h_uid].mean_depth *= 0.5f; unitigs[br.h_uid].mean_compat *= 0.5f;
                unitigs[br.h_uid].read_trio1 = unitigs[br.h_uid].read_trio2 = unitigs[br.h_uid].pre_trio1 = unitigs[br.h_uid].pre_trio2 = 0;
                unitigs.push_back(std::move(cu));
                u_adj.resize(unitigs.size() * 2);
                Nu = (int32_t)unitigs.size();

                int32_t H  = 2 * br.h_uid;
                int32_t H2 = 2 * copy_uid;
                remove_u_edge(br.i1, H);
                remove_u_edge(H, br.o1);
                u_adj[br.i1].push_back({H2, br.ovl_i1});
                u_adj[H2 ^ 1].push_back({br.i1 ^ 1, br.ovl_i1});
                u_adj[H2].push_back({br.o1, br.ovl_o1});
                u_adj[br.o1 ^ 1].push_back({H2 ^ 1, br.ovl_o1});
                hb_ops++;
                out.n_dip_bubbles_unzipped++;
            }
            if (hb_ops > 0) {
                changes += hb_ops;
                compact_unitig_chains();
                bp_dirty = true;
            }
        }

        // 5c2. Closed 2-exit unphased homozygous superbridge reduction (Trio mode):
        //      When a candidate 2n bridge H (2 opposite-phase inputs) opens into a short, strictly
        //      closed acyclic DAG S (<= 16 nodes, unphased/single-site-noise) terminating at exactly 2
        //      opposite-phase exits {o0, o1}, collapse S to its highest-support path P -> z -> {o0, o1}
        //      so compaction + Step 5c unzip the resulting single 2n bridge cleanly without guessing phase.
        if (changes == 0 && trio.active) {
            int sb_ops = 0;
            std::vector<uint8_t> touched(Nu, 0);
            auto is_multi_site_phased = [&](int32_t uid) -> bool {
                auto [u1, u2] = dedup_trio_counts(uid);
                double umaj = std::max(u1, u2), umin = std::min(u1, u2);
                return (umaj >= 2.0 * trio_site_kmers && umaj >= 4.0 * umin + 1.0);
            };
            for (int32_t h_uid = 0; h_uid < Nu; ++h_uid) {
                if (!unitigs[h_uid].alive || unitigs[h_uid].is_circular || unitigs[h_uid].duplicated || touched[h_uid]) continue;
                if (is_high_repeat(h_uid) || is_trio_mixed(h_uid) || is_multi_site_phased(h_uid)) continue;
                for (int dir = 0; dir < 2; ++dir) {
                    int32_t H = 2 * h_uid + dir;
                    if (u_adj[H ^ 1].size() != 2 || u_adj[H].size() < 2) continue;
                    int32_t i0 = u_adj[H ^ 1][0].to ^ 1, i1 = u_adj[H ^ 1][1].to ^ 1;
                    int32_t ui0 = i0 >> 1, ui1 = i1 >> 1;
                    if (ui0 == h_uid || ui1 == h_uid || ui0 == ui1 || touched[ui0] || touched[ui1]) continue;
                    int pi0 = trio_polarity(ui0), pi1 = trio_polarity(ui1);
                    if (pi0 * pi1 >= 0) continue;
                    double in_ref_1n = std::min(est_1n_compat, std::max(3.0, 0.5 * ((double)unitigs[ui0].mean_compat + unitigs[ui1].mean_compat)));
                    if (!is_likely_2n(h_uid) && (double)unitigs[h_uid].mean_compat < 0.90 * in_ref_1n) continue;

                    auto is_int_cand = [&](int32_t w) -> bool {
                        int32_t wu = w >> 1;
                        if (wu == h_uid || wu == ui0 || wu == ui1 || !unitigs[wu].alive || unitigs[wu].is_circular) return false;
                        if (touched[wu]) return false;
                        if (unitigs[wu].est_bp >= (int32_t)(2.5 * med_read_bp)) return false;
                        if (is_high_repeat(wu) || is_trio_mixed(wu) || is_multi_site_phased(wu)) return false;
                        return !u_adj[w].empty();
                    };

                    std::unordered_map<int32_t, int> seen_in;
                    std::unordered_map<int32_t, int> idx_in_S;
                    std::vector<int32_t> ready, S, exits;
                    auto add_exit = [&](int32_t w) {
                        if (std::find(exits.begin(), exits.end(), w) == exits.end()) exits.push_back(w);
                    };

                    bool ok = true;
                    for (const auto& e : u_adj[H]) {
                        int32_t w = e.to;
                        if ((w >> 1) == h_uid || w == (i0 ^ 1) || w == (i1 ^ 1)) { ok = false; break; }
                        int sc = ++seen_in[w];
                        if (is_int_cand(w)) {
                            if (sc == (int)u_adj[w ^ 1].size()) ready.push_back(w);
                        } else {
                            add_exit(w);
                        }
                    }
                    while (ok && !ready.empty()) {
                        int32_t v = ready.back();
                        ready.pop_back();
                        if (idx_in_S.count(v) || idx_in_S.count(v ^ 1)) { ok = false; break; }
                        idx_in_S[v] = (int)S.size();
                        S.push_back(v);
                        if (S.size() > 16) { ok = false; break; }
                        for (const auto& e : u_adj[v]) {
                            int32_t w = e.to;
                            if (w == H || w == (H ^ 1) || idx_in_S.count(w) || idx_in_S.count(w ^ 1)) { ok = false; break; }
                            int sc = ++seen_in[w];
                            if (is_int_cand(w)) {
                                if (sc == (int)u_adj[w ^ 1].size()) ready.push_back(w);
                            } else {
                                add_exit(w);
                            }
                        }
                    }
                    if (!ok || S.size() < 2 || exits.size() != 2 || seen_in.size() != S.size() + exits.size()) continue;
                    std::sort(exits.begin(), exits.end());
                    int32_t o0 = exits[0], o1 = exits[1];
                    int32_t uo0 = o0 >> 1, uo1 = o1 >> 1;
                    if (uo0 == uo1 || uo0 == h_uid || uo1 == h_uid || uo0 == ui0 || uo0 == ui1 || uo1 == ui0 || uo1 == ui1) continue;
                    if (touched[uo0] || touched[uo1]) continue;
                    if (seen_in[o0] != (int)u_adj[o0 ^ 1].size() || seen_in[o1] != (int)u_adj[o1 ^ 1].size()) continue;
                    if (trio_polarity(uo0) * trio_polarity(uo1) >= 0) continue;

                    // Topological-order longest-support path from H to a terminal z in S reaching both o0 and o1
                    const size_t ns = S.size();
                    std::vector<int64_t> best_sc(ns, -1);
                    std::vector<int32_t> prev_nd(ns, -2); // -1 = from H
                    auto node_w = [&](int32_t v) -> int64_t {
                        return (int64_t)unitigs[v >> 1].onodes.size() * 1000000LL
                             + (int64_t)unitigs[v >> 1].est_bp * 10LL
                             + (int64_t)std::llround(unitigs[v >> 1].mean_compat);
                    };
                    for (const auto& e : u_adj[H]) {
                        auto it = idx_in_S.find(e.to);
                        if (it != idx_in_S.end()) {
                            int64_t cand = node_w(e.to);
                            if (cand > best_sc[it->second]) { best_sc[it->second] = cand; prev_nd[it->second] = -1; }
                        }
                    }
                    for (size_t si = 0; si < ns; ++si) {
                        if (best_sc[si] < 0) continue;
                        for (const auto& e : u_adj[S[si]]) {
                            auto it = idx_in_S.find(e.to);
                            if (it != idx_in_S.end()) {
                                int64_t cand = best_sc[si] + node_w(e.to);
                                if (cand > best_sc[it->second]) { best_sc[it->second] = cand; prev_nd[it->second] = (int32_t)si; }
                            }
                        }
                    }
                    int best_z = -1;
                    for (size_t si = 0; si < ns; ++si) {
                        if (best_sc[si] < 0) continue;
                        bool r0 = false, r1 = false;
                        for (const auto& e : u_adj[S[si]]) {
                            if (e.to == o0) r0 = true;
                            else if (e.to == o1) r1 = true;
                        }
                        if (r0 && r1 && (best_z < 0 || best_sc[si] > best_sc[best_z])) best_z = (int)si;
                    }
                    if (best_z < 0) continue;

                    std::vector<int32_t> path_idx;
                    for (int cur = best_z; cur >= 0; cur = prev_nd[cur]) path_idx.push_back(cur);
                    std::reverse(path_idx.begin(), path_idx.end());
                    std::vector<uint8_t> keep_s(ns, 0);
                    for (int pi : path_idx) keep_s[pi] = 1;

                    // Preserve H's collapsed 2n copy-number ratio across the consensus path replacing S
                    double h_rat = (double)unitigs[h_uid].mean_compat / std::max(1.0, local_1n(h_uid));
                    for (int pi : path_idx) {
                        int32_t vu = S[pi] >> 1;
                        unitigs[vu].mean_compat = std::max(unitigs[vu].mean_compat, (float)(h_rat * local_1n(vu)));
                    }
                    // Strip any bypass edges from H or non-terminal path nodes directly to exits or later path nodes
                    std::vector<int32_t> chain;
                    chain.push_back(H);
                    for (int pi : path_idx) chain.push_back(S[pi]);
                    for (size_t ci = 0; ci + 1 < chain.size(); ++ci) {
                        int32_t u = chain[ci], nxt = chain[ci + 1];
                        auto outs = u_adj[u];
                        for (const auto& e : outs) {
                            if (e.to != nxt) remove_u_edge(u, e.to);
                        }
                    }
                    for (size_t si = 0; si < ns; ++si) {
                        touched[S[si] >> 1] = 1;
                        if (!keep_s[si] && unitigs[S[si] >> 1].alive) {
                            out.n_superbridge_killed_bp += (uint64_t)std::max(0, unitigs[S[si] >> 1].est_bp);
                            kill_unitig(S[si] >> 1);
                        }
                    }
                    touched[h_uid] = touched[ui0] = touched[ui1] = touched[uo0] = touched[uo1] = 1;
                    out.n_superbridges_reduced++;
                    sb_ops++;
                    break;
                }
            }
            if (sb_ops > 0) {
                changes += sb_ops;
                compact_unitig_chains();
                bp_dirty = true;
            }
        }

        // 5d. Terminal Diploid Fork Duplication: dead-end homozygous flank H -> {o0, o1}
        if (changes == 0) {
            struct TermFork { int32_t h_ou; int32_t o1; int32_t ovl1; };
            std::vector<TermFork> tfs;
            std::vector<uint8_t> touched(Nu, 0);
            for (int32_t h_uid = 0; h_uid < Nu; ++h_uid) {
                if (!unitigs[h_uid].alive || unitigs[h_uid].is_circular || unitigs[h_uid].duplicated || touched[h_uid]) continue;
                if (is_high_repeat(h_uid) || has_phased_interior(h_uid)) continue;
                if (trio.active) {
                    if ((double)unitigs[h_uid].mean_compat < 1.05 * est_1n_compat) continue;
                } else if (!is_likely_2n(h_uid)) {
                    continue;
                }
                for (int dir = 0; dir < 2; ++dir) {
                    int32_t H = 2 * h_uid + dir;
                    if (u_adj[H ^ 1].empty() && u_adj[H].size() == 2) {
                        int32_t o0 = u_adj[H][0].to, o1 = u_adj[H][1].to;
                        int32_t uo0 = o0 >> 1, uo1 = o1 >> 1;
                        if (uo0 == h_uid || uo1 == h_uid || uo0 == uo1 || touched[uo0] || touched[uo1]) continue;
                        bool is_dip_fork = false;
                        if (trio.active) {
                            int p0 = trio_polarity(uo0), p1 = trio_polarity(uo1);
                            if (p0 * p1 < 0) is_dip_fork = true;
                        } else if (unitigs[uo0].est_bp >= med_read_bp * 2 && unitigs[uo1].est_bp >= med_read_bp * 2) {
                            is_dip_fork = true;
                        }
                        if (is_dip_fork) {
                            tfs.push_back({H, o1, u_adj[H][1].ovl_rle});
                            touched[h_uid] = touched[uo0] = touched[uo1] = 1;
                            break;
                        }
                    }
                }
            }
            for (const auto& tf : tfs) {
                int32_t h_uid = tf.h_ou >> 1;
                int dir = tf.h_ou & 1;
                int32_t copy_uid = (int32_t)unitigs.size();
                Unitig cu = unitigs[h_uid];
                cu.id = copy_uid; cu.duplicated = true; cu.mean_depth *= 0.5f; cu.mean_compat *= 0.5f;
                cu.read_trio1 = cu.read_trio2 = cu.pre_trio1 = cu.pre_trio2 = 0;
                unitigs[h_uid].duplicated = true; unitigs[h_uid].mean_depth *= 0.5f; unitigs[h_uid].mean_compat *= 0.5f;
                unitigs[h_uid].read_trio1 = unitigs[h_uid].read_trio2 = unitigs[h_uid].pre_trio1 = unitigs[h_uid].pre_trio2 = 0;
                unitigs.push_back(std::move(cu));
                u_adj.resize(unitigs.size() * 2);
                Nu = (int32_t)unitigs.size();
                int32_t H2 = 2 * copy_uid + dir;
                remove_u_edge(tf.h_ou, tf.o1);
                u_adj[H2].push_back({tf.o1, tf.ovl1});
                u_adj[tf.o1 ^ 1].push_back({H2 ^ 1, tf.ovl1});
                changes++;
                out.n_dip_bubbles_unzipped++;
            }
            if (changes > 0) { compact_unitig_chains(); bp_dirty = true; }
        }

        if (changes == 0) break;
    }

    // Step 6: Parallel Streaming Sequence Spelling for ALL Alive Unitigs
    std::vector<int32_t> alive_uids;
    alive_uids.reserve(Nu);
    for (int32_t uid = 0; uid < Nu; ++uid) {
        if (unitigs[uid].alive && !unitigs[uid].onodes.empty()) alive_uids.push_back(uid);
    }

    #pragma omp parallel num_threads(n_threads)
    {
        std::string rseq;
        #pragma omp for schedule(dynamic, 16)
        for (size_t i = 0; i < alive_uids.size(); ++i) {
            int32_t uid = alive_uids[i];
            auto& U = unitigs[uid];
            U.seq.clear();
            U.seq.reserve((size_t)U.est_bp + 1024);
            for (size_t k = 0; k < U.onodes.size(); ++k) {
                int32_t nd = U.onodes[k];
                uint32_t gid = local2global[nd >> 1];
                if (nd & 1) store.decode_seq_rc(gid, rseq);
                else store.decode_seq(gid, rseq);
                if (k == 0) U.seq = rseq;
                else stitch_base_pair(U.seq, rseq, U.ovls[k - 1]);
            }
            if (U.is_circular && U.wrap_ovl > 0) trim_circular_base_seq(U.seq, U.wrap_ovl);
            if (trio.active && !U.seq.empty()) {
                auto [c1, c2] = trio.count_seq(U.seq, 4);
                U.trio_c1 = c1;
                U.trio_c2 = c2;
            }
        }
    }

    // Emit real bidirected unitig GFA records (S + L links)
    {
        std::vector<int32_t> uid2gfa(Nu, -1);
        int32_t gidx = 0;
        for (int32_t uid : alive_uids) {
            if (unitigs[uid].seq.size() < 250) continue;
            uid2gfa[uid] = ++gidx;
            out.gfa_segs.push_back({"utg" + std::to_string(gidx), unitigs[uid].seq, unitigs[uid].mean_compat});
        }
        for (int32_t uid : alive_uids) {
            if (uid2gfa[uid] < 0) continue;
            for (int dir = 0; dir < 2; ++dir) {
                int32_t ou = 2 * uid + dir;
                for (const auto& e : u_adj[ou]) {
                    int32_t duid = e.to >> 1;
                    if (uid2gfa[duid] < 0) continue;
                    if (ou <= (e.to ^ 1)) {
                        int ovl_bp = std::max(1, (int)(e.ovl_rle * 1.33));
                        out.gfa_links.push_back({
                            "utg" + std::to_string(uid2gfa[uid]), (dir == 0 ? '+' : '-'),
                            "utg" + std::to_string(uid2gfa[duid]), ((e.to & 1) == 0 ? '+' : '-'),
                            ovl_bp
                        });
                    }
                }
            }
        }
    }

    // Step 7: Final Phased Diploid Bubble-Chain Unzipping & Primary/Hap1/Hap2 Partitioning
    auto get_ou_seq = [&](int32_t ou) -> std::string {
        const auto& s = unitigs[ou >> 1].seq;
        return ((ou & 1) == 0) ? s : carina::revcomp(s);
    };
    auto seq_pol = [&](int32_t x) -> int {
        int c1 = unitigs[x].trio_c1, c2 = unitigs[x].trio_c2;
        if (c1 >= 3 && c1 >= 4 * c2 + 1) return +1;
        if (c2 >= 3 && c2 >= 4 * c1 + 1) return -1;
        return 0;
    };
    auto is_hom_junction = [&](int32_t uid) -> bool {
        const auto& U = unitigs[uid];
        if (U.is_circular || U.duplicated || is_high_repeat(uid)) return false;
        if ((double)U.mean_compat < 1.20 * local_1n(uid) || (double)U.mean_compat > 3.2 * est_1n_compat) return false;
        int tot_c = U.trio_c1 + U.trio_c2;
        return tot_c <= std::max(12, (int)(U.seq.size() / 2500));
    };

    struct DipBub {
        int32_t ou, oa, ob, ow;
        int32_t ovl_ua, ovl_ub, ovl_aw, ovl_bw;
        bool is_dip;
    };
    std::unordered_map<int32_t, DipBub> bub_from;
    std::vector<uint8_t> is_bub_sink(2 * Nu, 0);
    std::vector<uint8_t> is_bub_arm(Nu, 0);

    for (int32_t uid : alive_uids) {
        if (unitigs[uid].is_circular) continue;
        for (int dir = 0; dir < 2; ++dir) {
            int32_t ou = 2 * uid + dir;
            if (u_adj[ou].size() != 2) continue;
            int32_t e0 = u_adj[ou][0].to, ov0 = u_adj[ou][0].ovl_rle;
            int32_t e1 = u_adj[ou][1].to, ov1 = u_adj[ou][1].ovl_rle;
            int32_t u0 = e0 >> 1, u1 = e1 >> 1;
            if (u0 == u1 || u0 == uid || u1 == uid) continue;
            if (!unitigs[u0].alive || !unitigs[u1].alive) continue;

            if (u_adj[e0].size() == 1 && u_adj[e1].size() == 1 &&
                u_adj[e0 ^ 1].size() == 1 && u_adj[e1 ^ 1].size() == 1 &&
                u_adj[e0][0].to == u_adj[e1][0].to &&
                u_adj[e0 ^ 1][0].to == (ou ^ 1) && u_adj[e1 ^ 1][0].to == (ou ^ 1))
            {
                int32_t ow = u_adj[e0][0].to;
                int32_t ut = ow >> 1;
                if (ut != uid && ut != u0 && ut != u1 && u_adj[ow ^ 1].size() == 2) {
                    float da = unitigs[u0].mean_depth, db = unitigs[u1].mean_depth;
                    bool is_dip = (std::min(da, db) >= 2.5f && std::min(da, db) >= 0.25f * std::max(da, db));
                    int32_t oa = e0, ob = e1, oua = ov0, oub = ov1;
                    int32_t oaw = u_adj[e0][0].ovl_rle, obw = u_adj[e1][0].ovl_rle;
                    if (trio.active) {
                        int pu = seq_pol(uid), pw = seq_pol(ut), p0 = seq_pol(u0), p1 = seq_pol(u1);
                        bool one_sided_1n = ((pu != 0 && !is_likely_2n(uid)) || (pw != 0 && !is_likely_2n(ut)));
                        int pref_p = (pu != 0 && pw != 0 && pu == pw) ? pu : ((pu != 0 && !is_likely_2n(uid)) ? pu : ((pw != 0 && !is_likely_2n(ut)) ? pw : 0));
                        if ((pu != 0 && pu == pw && p0 != -pu && p1 != -pu) || (one_sided_1n && p0 * p1 >= 0) || (p0 != 0 && p0 == p1)) {
                            is_dip = false;
                            if (pref_p != 0 && p1 == pref_p && p0 != pref_p) { std::swap(oa, ob); std::swap(oua, oub); std::swap(oaw, obw); }
                            else if (pref_p != 0 && p0 == pref_p && p1 != pref_p) { /* keep oa */ }
                            else if (arm_weaker(u0, u1)) { std::swap(oa, ob); std::swap(oua, oub); std::swap(oaw, obw); }
                        } else {
                            int d0 = unitigs[u0].trio_c1 - unitigs[u0].trio_c2;
                            int d1 = unitigs[u1].trio_c1 - unitigs[u1].trio_c2;
                            if (d1 > d0) { std::swap(oa, ob); std::swap(oua, oub); std::swap(oaw, obw); }
                        }
                    } else if (unitigs[u1].seq.size() > unitigs[u0].seq.size() ||
                              (unitigs[u1].seq.size() == unitigs[u0].seq.size() && unitigs[u1].mean_depth > unitigs[u0].mean_depth)) {
                        std::swap(oa, ob); std::swap(oua, oub); std::swap(oaw, obw);
                    }
                    bub_from[ou] = {ou, oa, ob, ow, oua, oub, oaw, obw, is_dip};
                    is_bub_sink[ow] = 1;
                    is_bub_arm[oa >> 1] = 1;
                    is_bub_arm[ob >> 1] = 1;
                }
            }
        }
    }

    std::vector<uint8_t> used_u(Nu, 0);
    auto make_ctg = [](std::string&& s, bool circ, float depth, int dosage, int n_t) {
        carina::ContigOut c;
        c.seq = carina::canonicalize_contig(s, circ);
        c.is_circular = circ;
        c.mean_depth = depth;
        c.dosage = dosage;
        c.n_templates = n_t;
        return c;
    };

    auto walk_chain = [&](int32_t start_ou) {
        std::string h1 = get_ou_seq(start_ou);
        std::string h2 = h1;
        bool chain_dip = false, chain_circ = false;
        int32_t wovl1 = 0, wovl2 = 0;
        used_u[start_ou >> 1] = 1;
        float d1 = unitigs[start_ou >> 1].mean_depth, d2 = d1;
        int n_nodes = (int)unitigs[start_ou >> 1].onodes.size();
        int cnt = 1;
        int32_t cur = start_ou;

        while (true) {
            auto it = bub_from.find(cur);
            if (it != bub_from.end()) {
                const auto& B = it->second;
                bool closes = (B.ow == start_ou);
                if (used_u[B.oa >> 1] || used_u[B.ob >> 1] || (!closes && used_u[B.ow >> 1])) break;
                used_u[B.oa >> 1] = 1;
                used_u[B.ob >> 1] = 1;
                if (!closes) used_u[B.ow >> 1] = 1;

                if (B.is_dip) {
                    chain_dip = true;
                    stitch_base_pair(h1, get_ou_seq(B.oa), B.ovl_ua);
                    stitch_base_pair(h2, get_ou_seq(B.ob), B.ovl_ub);
                    d1 += unitigs[B.oa >> 1].mean_depth;
                    d2 += unitigs[B.ob >> 1].mean_depth;
                    n_nodes += (int)unitigs[B.oa >> 1].onodes.size();
                    out.n_dip_bubbles_unzipped++;
                    if (closes) { chain_circ = true; wovl1 = B.ovl_aw; wovl2 = B.ovl_bw; break; }
                    std::string ws = get_ou_seq(B.ow);
                    stitch_base_pair(h1, ws, B.ovl_aw);
                    stitch_base_pair(h2, ws, B.ovl_bw);
                } else {
                    std::string as = get_ou_seq(B.oa);
                    stitch_base_pair(h1, as, B.ovl_ua);
                    stitch_base_pair(h2, as, B.ovl_ua);
                    if (closes) { chain_circ = true; wovl1 = B.ovl_aw; wovl2 = B.ovl_aw; break; }
                    std::string ws = get_ou_seq(B.ow);
                    stitch_base_pair(h1, ws, B.ovl_aw);
                    stitch_base_pair(h2, ws, B.ovl_aw);
                }
                ++cnt;
                cur = B.ow;
            } else if (u_adj[cur].size() == 1) {
                int32_t nxt = u_adj[cur][0].to;
                int32_t ovl = u_adj[cur][0].ovl_rle;
                if (nxt == start_ou && u_adj[start_ou ^ 1].size() == 1) {
                    chain_circ = true; wovl1 = wovl2 = ovl; break;
                }
                if (used_u[nxt >> 1] || is_bub_arm[nxt >> 1] || u_adj[nxt ^ 1].size() != 1) break;
                used_u[nxt >> 1] = 1;
                std::string ns = get_ou_seq(nxt);
                stitch_base_pair(h1, ns, ovl);
                stitch_base_pair(h2, ns, ovl);
                cur = nxt;
            } else {
                break;
            }
        }
        // In Trio mode, attach unambiguous opposite-phase (PAT, MAT) terminal flank pairs at
        // non-repeat homozygous endpoints of a linear diploid bubble chain (h1=PAT, h2=MAT).
        if (trio.active && chain_dip && !chain_circ) {
            auto flank_free = [&](int32_t fu) -> bool {
                if (fu < 0 || !unitigs[fu].alive || unitigs[fu].is_circular) return false;
                if (used_u[fu] || is_bub_arm[fu]) return false;
                if (bub_from.count(2 * fu) || bub_from.count(2 * fu + 1)) return false;
                if (is_bub_sink[2 * fu] || is_bub_sink[2 * fu + 1]) return false;
                return true;
            };
            auto pick_dip_pair = [&](int32_t j_ou, int32_t& fp, int32_t& ovp, int32_t& fm, int32_t& ovm) -> bool {
                int32_t ju = j_ou >> 1;
                if (!is_hom_junction(ju) || u_adj[j_ou].size() != 2) return false;
                int32_t e0 = u_adj[j_ou][0].to, o0 = u_adj[j_ou][0].ovl_rle;
                int32_t e1 = u_adj[j_ou][1].to, o1 = u_adj[j_ou][1].ovl_rle;
                int32_t u0 = e0 >> 1, u1 = e1 >> 1;
                if (u0 == u1 || u0 == ju || u1 == ju) return false;
                if (!flank_free(u0) || !flank_free(u1)) return false;
                if (u_adj[e0 ^ 1].size() != 1 || u_adj[e1 ^ 1].size() != 1) return false;
                int p0 = seq_pol(u0), p1 = seq_pol(u1);
                if (p0 * p1 >= 0) return false;
                if (p0 > 0) { fp = e0; ovp = o0; fm = e1; ovm = o1; }
                else        { fp = e1; ovp = o1; fm = e0; ovm = o0; }
                return true;
            };
            int32_t fp = -1, fm = -1, ovp = 0, ovm = 0;
            if (pick_dip_pair(start_ou ^ 1, fp, ovp, fm, ovm)) {
                used_u[fp >> 1] = 1;
                used_u[fm >> 1] = 1;
                std::string s1 = get_ou_seq(fp ^ 1);
                stitch_base_pair(s1, h1, ovp);
                h1 = std::move(s1);
                std::string s2 = get_ou_seq(fm ^ 1);
                stitch_base_pair(s2, h2, ovm);
                h2 = std::move(s2);
                d1 += unitigs[fp >> 1].mean_depth;
                d2 += unitigs[fm >> 1].mean_depth;
                n_nodes += (int)unitigs[fp >> 1].onodes.size();
                ++cnt;
                out.n_dip_bubbles_unzipped++;
            }
            if (pick_dip_pair(cur, fp, ovp, fm, ovm)) {
                used_u[fp >> 1] = 1;
                used_u[fm >> 1] = 1;
                stitch_base_pair(h1, get_ou_seq(fp), ovp);
                stitch_base_pair(h2, get_ou_seq(fm), ovm);
                d1 += unitigs[fp >> 1].mean_depth;
                d2 += unitigs[fm >> 1].mean_depth;
                n_nodes += (int)unitigs[fp >> 1].onodes.size();
                ++cnt;
                out.n_dip_bubbles_unzipped++;
            }
        }
        if (chain_circ) {
            trim_circular_base_seq(h1, wovl1);
            if (chain_dip) trim_circular_base_seq(h2, wovl2);
        }
        if (h1.size() >= 250) {
            uint8_t cl1_cached = 0;
            bool have_cl1 = false;
            if (chain_dip && h2.size() >= 250 && trio.active) {
                uint8_t cl1 = trio.classify_seq(h1);
                uint8_t cl2 = trio.classify_seq(h2);
                if (cl1 != 0 && cl1 == cl2) {
                    if (h2.size() > h1.size() || (h2.size() == h1.size() && d2 > d1)) {
                        std::swap(h1, h2); std::swap(d1, d2);
                    }
                    chain_dip = false;
                    cl1_cached = cl1; have_cl1 = true;
                } else if (cl1 == 2 && cl2 == 1) {
                    std::swap(h1, h2); std::swap(d1, d2);
                }
            }
            if (chain_dip && h2.size() >= 250) {
                auto c1 = make_ctg(std::string(h1), chain_circ, d1 / cnt, 1, n_nodes);
                auto c2 = make_ctg(std::string(h2), chain_circ, d2 / cnt, 1, n_nodes);
                out.primary_contigs.push_back(c1);
                out.hap1_contigs.push_back(c1);
                out.hap2_contigs.push_back(c2);
                out.all_contigs.push_back(c1);
                out.all_contigs.push_back(c2);
            } else {
                uint8_t clab = have_cl1 ? cl1_cached : (trio.active ? trio.classify_seq(h1) : 0);
                auto c1 = make_ctg(std::string(h1), chain_circ, d1 / cnt, (clab != 0) ? 1 : 2, n_nodes);
                out.all_contigs.push_back(c1);
                if (clab == 1) { out.hap1_contigs.push_back(c1); out.primary_contigs.push_back(c1); }
                else if (clab == 2) { out.hap2_contigs.push_back(c1); }
                else { out.hap1_contigs.push_back(c1); out.hap2_contigs.push_back(c1); out.primary_contigs.push_back(c1); }
            }
        }
    };

    for (int32_t uid : alive_uids) {
        if (used_u[uid] || is_bub_arm[uid]) continue;
        for (int dir = 0; dir < 2; ++dir) {
            int32_t ou = 2 * uid + dir;
            if (bub_from.count(ou) && !is_bub_sink[ou]) { walk_chain(ou); break; }
        }
    }
    for (int32_t uid : alive_uids) {
        if (used_u[uid] || is_bub_arm[uid]) continue;
        for (int dir = 0; dir < 2; ++dir) {
            int32_t ou = 2 * uid + dir;
            if (bub_from.count(ou)) { walk_chain(ou); break; }
        }
    }

    // Pass 3: Standalone unitigs (fully phased chromosome arms & homozygous blocks!)
    std::vector<int32_t> rem_uids;
    for (int32_t uid : alive_uids) {
        if (used_u[uid]) continue;
        const auto& U = unitigs[uid];
        if (U.seq.size() < 250) continue;
        if (U.onodes.size() == 1 && U.mean_tot_depth < 2.5f) continue;
        // Filter isolated (0,0) single-read low-depth noise fragments when haploid depth is well-supported
        if (U.onodes.size() == 1 && !U.is_circular && u_adj[2 * uid].empty() && u_adj[2 * uid + 1].empty() &&
            est_1n_depth >= 8.0 && U.mean_depth < 0.70f * (float)est_1n_depth) {
            out.n_iso_dropped++;
            out.n_iso_dropped_bp += (uint64_t)U.seq.size();
            continue;
        }
        rem_uids.push_back(uid);
    }

    if (trio.active) {
        run_unitig_ising_bp(true);
        for (int32_t uid : rem_uids) {
            auto& U = unitigs[uid];
            int c1 = U.trio_c1, c2 = U.trio_c2;
            bool depth_hom = ((c1 + c2 < 10) && is_likely_2n(uid));
            bool is_hom = depth_hom || (c1 == c2 && std::abs(U.bp_belief) < 3.0f);
            bool is_h1 = !is_hom && (c1 > c2 || (c1 == c2 && U.bp_belief >= 3.0f));
            bool is_h2 = !is_hom && (c2 > c1 || (c1 == c2 && U.bp_belief <= -3.0f));
            auto co = make_ctg(std::string(U.seq), U.is_circular, U.mean_depth, is_hom ? 2 : 1, (int)U.onodes.size());
            out.all_contigs.push_back(co);
            if (is_h1) { out.hap1_contigs.push_back(co); out.primary_contigs.push_back(co); }
            else if (is_h2) { out.hap2_contigs.push_back(co); }
            else { out.hap1_contigs.push_back(co); out.hap2_contigs.push_back(co); out.primary_contigs.push_back(co); }
        }
    } else {
        const size_t R = rem_uids.size();
        std::sort(rem_uids.begin(), rem_uids.end(), [&](int32_t a, int32_t b) {
            if (unitigs[a].seq.size() != unitigs[b].seq.size()) return unitigs[a].seq.size() > unitigs[b].seq.size();
            return unitigs[a].seq < unitigs[b].seq;
        });

        std::vector<std::string> rle_rem(R);
        #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 4)
        for (size_t i = 0; i < R; ++i) {
            rle_rem[i] = carina::rle_encode(unitigs[rem_uids[i]].seq).bases;
        }
        ShardedRleIndex cidx;
        if (R >= 2) cidx.build_from_contigs(rle_rem, 23, 81, n_threads, 8);

        std::vector<uint8_t> assign(R, 0); // 0=hom(both), 1=hap1+pri, 2=hap2
        std::vector<uint8_t> decided(R, 0);
        std::vector<RleMin> mins;
        std::vector<uint32_t> hit_ids;

        for (size_t i = 0; i < R; ++i) {
            if (decided[i]) continue;
            const auto& U = unitigs[rem_uids[i]];
            bool likely_hom = (U.phased_frac < 0.12f && is_likely_2n(rem_uids[i]));
            if (likely_hom || R < 2) {
                assign[i] = 0; decided[i] = 1;
                continue;
            }
            extract_rle_minimizers(rle_rem[i], 23, 81, mins);
            hit_ids.clear();
            for (const auto& m : mins) {
                const auto* ke = cidx.find_span(m.key);
                if (!ke) continue;
                for (uint32_t j = 0; j < ke->len; ++j) {
                    uint32_t cid = ShardedRleIndex::unpack_rid(cidx.postings[ke->beg + j]);
                    if (cid > i && !decided[cid]) hit_ids.push_back(cid);
                }
            }
            std::sort(hit_ids.begin(), hit_ids.end());
            bool found_partner = false;
            for (size_t hi = 0; hi < hit_ids.size(); ) {
                size_t hj = hi + 1;
                while (hj < hit_ids.size() && hit_ids[hj] == hit_ids[hi]) ++hj;
                uint32_t partner = hit_ids[hi];
                size_t nh = hj - hi;
                size_t est_partner_mins = std::max<size_t>(10, rle_rem[partner].size() / 42);
                if (nh >= 4 && nh * 4 >= est_partner_mins) {
                    assign[partner] = 2;
                    decided[partner] = 1;
                    found_partner = true;
                }
                hi = hj;
            }
            assign[i] = (found_partner || U.phased_frac >= 0.25f) ? 1 : 0;
            decided[i] = 1;
        }

        for (size_t i = 0; i < R; ++i) {
            const auto& U = unitigs[rem_uids[i]];
            auto co = make_ctg(std::string(U.seq), U.is_circular, U.mean_depth, assign[i] == 0 ? 2 : 1, (int)U.onodes.size());
            out.all_contigs.push_back(co);
            if (assign[i] == 1) { out.hap1_contigs.push_back(co); out.primary_contigs.push_back(co); }
            else if (assign[i] == 2) { out.hap2_contigs.push_back(co); }
            else { out.hap1_contigs.push_back(co); out.hap2_contigs.push_back(co); out.primary_contigs.push_back(co); }
        }
    }

    auto finalize_list = [](std::vector<carina::ContigOut>& vec, const std::string& pfx) {
        std::sort(vec.begin(), vec.end(), [](const carina::ContigOut& a, const carina::ContigOut& b) {
            if (a.seq.size() != b.seq.size()) return a.seq.size() > b.seq.size();
            return a.seq < b.seq;
        });
        for (size_t i = 0; i < vec.size(); ++i) {
            std::ostringstream oss;
            oss << pfx << (i + 1) << (vec[i].is_circular ? "_circ" : "_lin") << "_c" << vec[i].dosage;
            vec[i].name = oss.str();
        }
    };
    finalize_list(out.all_contigs, "ctg_");
    finalize_list(out.primary_contigs, "pri_");
    finalize_list(out.hap1_contigs, "h1_");
    finalize_list(out.hap2_contigs, "h2_");
    for (const auto& c : out.all_contigs) if (c.is_circular) out.n_circular++;

    double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cerr << "[CARINA-EXT-SG] Assembled in " << dt << "s | non_cont=" << out.n_non_contained
              << " irred=" << out.n_irred_edges << " raw_utgs=" << out.n_raw_unitigs
              << " tips=" << out.n_tips_pruned << " err_bub=" << out.n_err_bubbles_popped
              << " dip_bub=" << out.n_dip_bubbles_unzipped << " sb_red=" << out.n_superbridges_reduced
              << " sb_bp=" << out.n_superbridge_killed_bp << " iso_drop=" << out.n_iso_dropped
              << " iso_bp=" << out.n_iso_dropped_bp << " xcut=" << n_sg_xcut << " est1n=" << std::fixed << std::setprecision(1) << est_1n_compat
              << " | all=" << out.all_contigs.size()
              << " pri=" << out.primary_contigs.size()
              << " h1=" << out.hap1_contigs.size()
              << " h2=" << out.hap2_contigs.size()
              << " circ=" << out.n_circular << "\n";
    return out;
}

// =============================================================================
// 3. Chunked Strand-Concordant Contig Polishing (Run-Length Histogram Median)
// =============================================================================
// Run-length-aware 3-state Gotoh affine-gap banded alignment for polishing gaps.
// Incorporates |run_a - run_b| inside base matches so low-complexity tandem repeats
// (e.g. (AT)_n with embedded TTT motifs) stay phase-locked rather than drifting in RLE space,
// and affine gaps keep multi-token insertions contiguous for sparse InsObs consensus.
struct PolGotohScratch {
    std::vector<int32_t> m_dp, d_dp, i_dp;
    std::vector<uint8_t> bt; // bits [1:0]=M prev, [3:2]=D prev, [5:4]=I prev (0=M,1=D,2=I)
    std::vector<uint32_t> rev_ops;
};

static inline bool pol_banded_gotoh_rl(
    const char* Ab, const uint16_t* Ar, int la,
    const char* Bb, const uint16_t* Br, int lb,
    int extra_band,
    std::vector<uint32_t>& cigar,
    int& n_match, int& n_sub, int& n_indel,
    PolGotohScratch& gs
) {
    if (la == 0 && lb == 0) return true;
    if (la == 0) { ext_append_cigar(cigar, 1, (uint32_t)lb); n_indel += lb; return true; }
    if (lb == 0) { ext_append_cigar(cigar, 2, (uint32_t)la); n_indel += la; return true; }
    if (la == lb && std::memcmp(Ab, Bb, (size_t)la) == 0) {
        bool fast_ok = (la <= 160) || (std::memcmp(Ar, Br, (size_t)la * sizeof(uint16_t)) == 0);
        if (!fast_ok) {
            int rd = 0;
            for (int k = 0; k < la; ++k) if (Ar[k] != Br[k] && ++rd > 1) break;
            fast_ok = (rd <= 1);
        }
        if (fast_ok) {
            ext_append_cigar(cigar, 0, (uint32_t)la);
            n_match += la;
            return true;
        }
    }
    if (la == lb && la <= 120) {
        int mm = 0;
        for (int k = 0; k < la; ++k) if (Ab[k] != Bb[k] && ++mm > 3) break;
        if (mm <= 3) {
            ext_append_cigar(cigar, 0, (uint32_t)la);
            n_match += (la - mm);
            n_sub += mm;
            return true;
        }
    }
    const int bw = std::max(extra_band, std::abs(la - lb) + ((std::max(la, lb) <= 24) ? 4 : 16));
    if (la > 3500 || lb > 3500 || bw > 240) return false;

    const int W = 2 * bw + 1;
    constexpr int32_t NEG = -100000000;
    constexpr int32_t MIS = -8;
    constexpr int32_t GO = -10; // first gap base cost
    constexpr int32_t GE = -2;  // each additional gap base cost
    const size_t sz = (size_t)(la + 1) * (size_t)W;
    if (gs.m_dp.size() < sz) {
        gs.m_dp.resize(sz);
        gs.d_dp.resize(sz);
        gs.i_dp.resize(sz);
        gs.bt.resize(sz);
    }

    auto idx = [&](int i, int j) -> int {
        int d = j - i + bw;
        return (d >= 0 && d < W) ? (i * W + d) : -1;
    };

    // Initialize only the i==0 and j==0 band borders (every interior cell in [jlo, jhi] is written once)
    gs.m_dp[bw] = 0;
    gs.d_dp[bw] = NEG;
    gs.i_dp[bw] = NEG;
    gs.bt[bw] = 0;
    const int j0_max = std::min(lb, bw);
    for (int j = 1; j <= j0_max; ++j) {
        const int id = j + bw;
        gs.m_dp[id] = NEG;
        gs.d_dp[id] = NEG;
        gs.i_dp[id] = GO + GE * (j - 1);
        gs.bt[id] = (uint8_t)(((j == 1) ? 0u : 2u) << 4);
    }
    const int i0_max = std::min(la, bw);
    for (int i = 1; i <= i0_max; ++i) {
        const int id = i * W + (bw - i);
        gs.m_dp[id] = NEG;
        gs.d_dp[id] = GO + GE * (i - 1);
        gs.i_dp[id] = NEG;
        gs.bt[id] = (uint8_t)(((i == 1) ? 0u : 1u) << 2);
    }

    for (int i = 1; i <= la; ++i) {
        const int jlo = std::max(1, i - bw);
        const int jhi = std::min(lb, i + bw);
        const char ca = Ab[i - 1];
        const int ra = (int)Ar[i - 1];
        const int row_off = i * W + bw - i;
        const int prev_row = (i - 1) * W + bw - (i - 1);
        for (int j = jlo; j <= jhi; ++j) {
            const int id = row_off + j;
            const int32_t sc = (ca == Bb[j - 1])
                ? (4 - std::min(2, std::abs(ra - (int)Br[j - 1])))
                : MIS;

            const int idm = prev_row + (j - 1);
            int32_t bm = gs.m_dp[idm];
            uint8_t pm = 0;
            if (gs.d_dp[idm] > bm) { bm = gs.d_dp[idm]; pm = 1; }
            if (gs.i_dp[idm] > bm) { bm = gs.i_dp[idm]; pm = 2; }
            gs.m_dp[id] = (bm > NEG / 2) ? (bm + sc) : NEG;

            int32_t bd = NEG;
            uint8_t pd = 0;
            if (j - (i - 1) <= bw) {
                const int idd = prev_row + j;
                int32_t vm = (gs.m_dp[idd] > NEG / 2) ? (gs.m_dp[idd] + GO) : NEG;
                int32_t vd = (gs.d_dp[idd] > NEG / 2) ? (gs.d_dp[idd] + GE) : NEG;
                int32_t vi = (gs.i_dp[idd] > NEG / 2) ? (gs.i_dp[idd] + GO) : NEG;
                bd = vm; pd = 0;
                if (vd > bd) { bd = vd; pd = 1; }
                if (vi > bd) { bd = vi; pd = 2; }
            }
            gs.d_dp[id] = bd;

            int32_t bi = NEG;
            uint8_t pi = 0;
            if ((j - 1) - i >= -bw) {
                const int idi = row_off + (j - 1);
                int32_t vm = (gs.m_dp[idi] > NEG / 2) ? (gs.m_dp[idi] + GO) : NEG;
                int32_t vi = (gs.i_dp[idi] > NEG / 2) ? (gs.i_dp[idi] + GE) : NEG;
                int32_t vd = (gs.d_dp[idi] > NEG / 2) ? (gs.d_dp[idi] + GO) : NEG;
                bi = vm; pi = 0;
                if (vi > bi) { bi = vi; pi = 2; }
                if (vd > bi) { bi = vd; pi = 1; }
            }
            gs.i_dp[id] = bi;
            gs.bt[id] = (uint8_t)(pm | (pd << 2) | (pi << 4));
        }
    }

    const int fin = idx(la, lb);
    if (fin < 0) return false;
    int32_t best = gs.m_dp[fin];
    uint8_t st = 0;
    if (gs.d_dp[fin] > best) { best = gs.d_dp[fin]; st = 1; }
    if (gs.i_dp[fin] > best) { best = gs.i_dp[fin]; st = 2; }
    if (best < NEG / 2) return false;

    gs.rev_ops.clear();
    int i = la, j = lb;
    while (i > 0 || j > 0) {
        const uint8_t b = gs.bt[idx(i, j)];
        if (st == 0) {
            if (Ab[i - 1] == Bb[j - 1]) ++n_match; else ++n_sub;
            gs.rev_ops.push_back(0);
            st = b & 3u;
            --i; --j;
        } else if (st == 1) {
            ++n_indel;
            gs.rev_ops.push_back(2);
            st = (b >> 2) & 3u;
            --i;
        } else {
            ++n_indel;
            gs.rev_ops.push_back(1);
            st = (b >> 4) & 3u;
            --j;
        }
    }
    for (int k = (int)gs.rev_ops.size() - 1; k >= 0; --k) ext_append_cigar(cigar, gs.rev_ops[k], 1);
    return true;
}

static inline bool pol_align_rle_pair(
    const carina::RLESeq& RU,
    const carina::RLESeq& RV,
    std::vector<std::pair<int32_t, int32_t>>& raw_anc,
    int K_seed,
    int min_ovl_rle,
    double max_err_tol,
    FastAln& out,
    AlnScratch& sc,
    PolGotohScratch& gs
) {
    if (raw_anc.size() < 2) return false;
    std::sort(raw_anc.begin(), raw_anc.end());
    raw_anc.erase(std::unique(raw_anc.begin(), raw_anc.end()), raw_anc.end());
    const int m = (int)raw_anc.size();
    if (m < 2) return false;

    sc.dp.assign((size_t)m, K_seed);
    sc.prev.assign((size_t)m, -1);
    int best_i = 0;
    for (int i = 0; i < m; ++i) {
        const int ui = raw_anc[i].first, vi = raw_anc[i].second;
        const int look = std::max(0, i - 32);
        for (int j = i - 1; j >= look; --j) {
            const int du = ui - raw_anc[j].first;
            const int dv = vi - raw_anc[j].second;
            if (du <= 0 || dv <= 0 || du > 3500 || dv > 3500) continue;
            const int dd = std::abs(du - dv);
            if (dd > std::max(32, (int)(0.16 * std::max(du, dv)) + 16)) continue;
            const int gain = std::min({K_seed, du, dv}) - dd / 4;
            const int cand = sc.dp[j] + std::max(1, gain);
            if (cand > sc.dp[i]) { sc.dp[i] = cand; sc.prev[i] = j; }
        }
        if (sc.dp[i] > sc.dp[best_i]) best_i = i;
    }

    sc.chain.clear();
    for (int cur = best_i; cur >= 0; cur = sc.prev[cur]) sc.chain.push_back(raw_anc[cur]);
    std::reverse(sc.chain.begin(), sc.chain.end());
    if (sc.chain.size() < 2) return false;

    const int Lu = (int)RU.bases.size(), Lv = (int)RV.bases.size();
    const int span_u = sc.chain.back().first - sc.chain.front().first + K_seed;
    const int span_v = sc.chain.back().second - sc.chain.front().second + K_seed;
    if (std::min(span_u, span_v) < min_ovl_rle / 2) return false;

    out.u_len = Lu;
    out.v_len = Lv;
    out.cigar.clear();
    int n_match = 0, n_sub = 0, n_indel = 0;

    int le_u = 0, le_v = 0;
    ext_xdrop_end(RU.bases.data(), sc.chain.front().first,
                  RV.bases.data(), sc.chain.front().second,
                  true, le_u, le_v, sc.lcig, n_match, n_sub, n_indel, sc.nw_dp, sc.nw_bt);
    out.u_beg = sc.chain.front().first - le_u;
    out.v_beg = sc.chain.front().second - le_v;
    for (uint32_t cop : sc.lcig) ext_append_cigar(out.cigar, cop & 3u, cop >> 2);

    int cur_u = sc.chain.front().first, cur_v = sc.chain.front().second;
    for (size_t ai = 0; ai < sc.chain.size(); ++ai) {
        const int au = sc.chain[ai].first, av = sc.chain[ai].second;
        if (au < cur_u || av < cur_v) {
            if (cur_u - au == cur_v - av) {
                const int adv = K_seed - (cur_u - au);
                if (adv > 0 && cur_u + adv <= Lu && cur_v + adv <= Lv) {
                    if (std::memcmp(RU.bases.data() + cur_u, RV.bases.data() + cur_v, (size_t)adv) == 0) {
                        n_match += adv;
                    } else {
                        for (int k = 0; k < adv; ++k)
                            if (RU.bases[cur_u + k] == RV.bases[cur_v + k]) ++n_match; else ++n_sub;
                    }
                    ext_append_cigar(out.cigar, 0, (uint32_t)adv);
                    cur_u += adv; cur_v += adv;
                }
            }
            continue;
        }
        const int du = au - cur_u, dv = av - cur_v;
        if (du > 0 || dv > 0) {
            const int gmax = std::max(du, dv);
            const int base_pad = (gmax <= 24) ? 4 : 16;
            const int eb = std::clamp(std::abs(du - dv) + base_pad + (int)(2.5 * max_err_tol * gmax), base_pad, 200);
            if (!pol_banded_gotoh_rl(RU.bases.data() + cur_u, RU.runs.data() + cur_u, du,
                                     RV.bases.data() + cur_v, RV.runs.data() + cur_v, dv,
                                     eb, out.cigar, n_match, n_sub, n_indel, gs)) {
                return false;
            }
            cur_u = au; cur_v = av;
        }
        const int adv = std::min({K_seed, Lu - cur_u, Lv - cur_v});
        if (adv > 0) {
            if (std::memcmp(RU.bases.data() + cur_u, RV.bases.data() + cur_v, (size_t)adv) == 0) {
                n_match += adv;
            } else {
                for (int k = 0; k < adv; ++k)
                    if (RU.bases[cur_u + k] == RV.bases[cur_v + k]) ++n_match; else ++n_sub;
            }
            ext_append_cigar(out.cigar, 0, (uint32_t)adv);
            cur_u += adv; cur_v += adv;
        }
    }

    int re_u = 0, re_v = 0;
    ext_xdrop_end(RU.bases.data() + cur_u, Lu - cur_u,
                  RV.bases.data() + cur_v, Lv - cur_v,
                  false, re_u, re_v, sc.rcig, n_match, n_sub, n_indel, sc.nw_dp, sc.nw_bt);
    for (uint32_t cop : sc.rcig) ext_append_cigar(out.cigar, cop & 3u, cop >> 2);
    out.u_end = cur_u + re_u;
    out.v_end = cur_v + re_v;

    const int aln_len = n_match + n_sub + n_indel;
    if (aln_len < min_ovl_rle) return false;
    const double ident = (double)n_match / (double)aln_len;
    if (ident < std::max(0.78, 1.0 - 4.0 * max_err_tol - 0.04)) return false;

    out.n_match = n_match;
    out.n_sub = n_sub;
    out.n_indel = n_indel;
    out.ident = ident;
    return true;
}

static inline uint64_t ext_polish_contigs_stream(
    std::vector<carina::ContigOut>& contigs,
    const PackedReadStore& raw_store,
    int n_threads,
    double emp_eps_rle = 0.005,
    const std::vector<uint8_t>* contig_hap = nullptr
) {
    if (contigs.empty() || raw_store.empty()) return 0;
    auto t_all0 = std::chrono::steady_clock::now();
    const int C = (int)contigs.size();
    const uint32_t N = (uint32_t)raw_store.size();

    std::vector<carina::RLESeq> c_rle(C);
    std::vector<std::string> c_rle_bases(C);
    std::vector<uint8_t> dirty(C, 1);
    std::vector<uint8_t> need_rle_refresh(C, 0);
    // Per-contig canonical raw-base edit intervals (4096-bp bins) guiding Round 2+ re-alignment
    constexpr uint32_t DBIN_SHIFT = 12u; // 4096 RLE/raw bases per spatial bin
    constexpr int DBIN_PAD = 4;          // +-16 kb pad so reads whose placement LL shifted are re-aligned
    constexpr uint32_t COV_SHIFT = 4u;   // 16 RLE bases per raw-coverage bin (16x less RAM & atomic traffic)
    std::vector<std::vector<uint8_t>> raw_dirty_bins((size_t)C);
    std::vector<uint8_t> rle_dirty_bins;
    std::vector<uint64_t> rle_dbin_off((size_t)C + 1, 0);

    uint64_t grand_changed = 0, grand_ins = 0, grand_del = 0, grand_sub = 0, grand_hp = 0, grand_trim = 0;
    constexpr int MAX_ROUNDS = 3;
    constexpr uint64_t CHUNK_MAX_RLE = 450000000ULL;
    constexpr uint32_t W_UNIT = 16u;
    constexpr uint32_t MAX_INS_RLE = 128u;

    // Compact 64-byte (single cache line) column vote table: rhp/rhn[r-1] for r=1..10, [10] for r>=11.
    struct ColVote {
        uint16_t bp[4], bn[4];
        uint16_t del_p, del_n;
        uint16_t rhp[11], rhn[11];
    };
    static_assert(sizeof(ColVote) == 64, "ColVote must stay 64 bytes for bounded WGS RAM");

    struct InsObs {
        uint64_t pos_key;
        uint32_t tok_off;
        uint16_t len;
        uint8_t pneg;
        uint8_t wq;
    };
    struct LongRunObs {
        uint64_t pos_key;
        uint16_t rl;
        uint8_t pneg;
        uint8_t wq;
    };

    auto weighted_med_u16 = [](std::vector<std::pair<uint16_t, uint32_t>>& obs) -> int {
        if (obs.empty()) return 1;
        std::sort(obs.begin(), obs.end(), [](const auto& a, const auto& b) {
            if (a.first != b.first) return a.first < b.first;
            return a.second < b.second;
        });
        uint64_t tot = 0;
        for (const auto& o : obs) tot += o.second;
        uint64_t acc = 0, half = (tot + 1) / 2;
        for (const auto& o : obs) { acc += o.second; if (acc >= half) return (int)o.first; }
        return (int)obs.back().first;
    };

    // Strand-symmetric concordance guard: blocks single-strand systematic artifacts
    // without rejecting low-depth minority-strand binomial variance (e.g., 10+ / 2-).
    auto strand_ok = [](uint32_t ap, uint32_t an, uint32_t np, uint32_t nn) -> bool {
        if (ap + an < 4u * W_UNIT) return false;
        if (np >= 3u * W_UNIT && ap * 4u < np) return false;
        if (nn >= 3u * W_UNIT && an * 4u < nn) return false;
        if (np >= 2u * W_UNIT && nn >= 2u * W_UNIT && (ap < W_UNIT || an < W_UNIT)) return false;
        return true;
    };

    // Interior affine-gap + local-burst-capped log-likelihood so one localized
    // unpolished complex/STR burst cannot drown out spaced heterozygous SNPs.
    auto score_aln_ll = [](const carina::RLESeq& CU, const carina::RLESeq& RV, const FastAln& aln) -> double {
        const int aln_len = aln.n_match + aln.n_sub + aln.n_indel;
        const int margin = (aln_len > 200) ? 40 : 0;
        const int ib_u = aln.u_beg + margin;
        const int ie_u = aln.u_end - margin;
        const int ib_v = aln.v_beg + margin;
        const int ie_v = aln.v_end - margin;
        int cu = aln.u_beg, cv = aln.v_beg;
        int last_ev_u = -1000000;
        double ll = 0.0;
        for (uint32_t cop : aln.cigar) {
            const uint32_t op = cop & 3u, len = cop >> 2;
            if (op == 0) {
                for (uint32_t k = 0; k < len; ++k) {
                    if (cu >= ib_u && cu < ie_u && cv >= ib_v && cv < ie_v) {
                        if (CU.bases[cu] != RV.bases[cv]) {
                            ll -= (cu - last_ev_u >= 50) ? 5.0 : 0.25;
                            last_ev_u = cu;
                        } else {
                            int dhp = std::abs((int)CU.runs[cu] - (int)RV.runs[cv]);
                            if (dhp >= 2) ll -= 1.0;
                        }
                    }
                    ++cu; ++cv;
                }
            } else {
                if (cu >= ib_u && cu < ie_u && cv >= ib_v && cv < ie_v) {
                    if (cu - last_ev_u >= 50) ll -= 5.5 + 0.25 * (double)(len - 1u);
                    else ll -= 0.25 * (double)len;
                    last_ev_u = cu;
                }
                if (op == 1) cv += (int)len;
                else cu += (int)len;
            }
        }
        return ll;
    };

    for (int round = 0; round < MAX_ROUNDS; ++round) {
        auto tr0 = std::chrono::steady_clock::now();
        const bool is_r0 = (round == 0);
        uint64_t tot_c_rle = 0;
        #pragma omp parallel for num_threads(n_threads) reduction(+:tot_c_rle) schedule(dynamic, 4)
        for (int cid = 0; cid < C; ++cid) {
            if (is_r0 || dirty[cid] || need_rle_refresh[cid]) {
                c_rle[cid] = carina::rle_encode(contigs[cid].seq);
                c_rle_bases[cid] = c_rle[cid].bases;
                need_rle_refresh[cid] = 0;
            }
            tot_c_rle += c_rle[cid].bases.size();
        }
        if (tot_c_rle == 0) break;

        // Map canonical raw-base edit bins to RLE-space bins for Round 2+ targeted re-alignment
        if (!is_r0) {
            rle_dbin_off.assign((size_t)C + 1, 0);
            for (int cid = 0; cid < C; ++cid) {
                uint64_t nb = dirty[cid] ? ((c_rle[cid].bases.size() >> DBIN_SHIFT) + 1ULL) : 0ULL;
                rle_dbin_off[(size_t)cid + 1] = rle_dbin_off[(size_t)cid] + nb;
            }
            rle_dirty_bins.assign(rle_dbin_off[(size_t)C], 0);
            #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 8)
            for (int cid = 0; cid < C; ++cid) {
                if (!dirty[cid]) continue;
                const auto& rdb = raw_dirty_bins[(size_t)cid];
                uint64_t bo = rle_dbin_off[(size_t)cid];
                uint64_t nb = rle_dbin_off[(size_t)cid + 1] - bo;
                if (contigs[cid].is_circular || rdb.empty()) {
                    std::memset(rle_dirty_bins.data() + bo, 1, nb);
                    continue;
                }
                const auto& runs = c_rle[cid].runs;
                size_t bp = 0;
                for (size_t p = 0; p < runs.size(); ++p) {
                    size_t rb = bp >> DBIN_SHIFT;
                    if (rb < rdb.size() && rdb[rb]) {
                        rle_dirty_bins[bo + (p >> DBIN_SHIFT)] = 1;
                    }
                    bp += runs[p];
                }
            }
        }

        auto is_rle_col_dirty = [&](int cid, uint32_t rle_p) -> bool {
            if (is_r0) return true;
            if (!dirty[cid]) return false;
            uint64_t bo = rle_dbin_off[(size_t)cid];
            uint64_t b = (uint64_t)(rle_p >> DBIN_SHIFT);
            uint64_t nb = rle_dbin_off[(size_t)cid + 1] - bo;
            return (b < nb) && (rle_dirty_bins[bo + b] != 0);
        };

        RleSeedParams sp = calibrate_rle_seed(tot_c_rle * 20ULL, emp_eps_rle);
        ShardedRleIndex cidx;
        cidx.build_from_contigs(c_rle_bases, sp.K, sp.W, n_threads, 64);

        uint64_t round_changed = 0, round_ins = 0, round_del = 0, round_sub = 0, round_hp = 0, round_trim = 0;
        std::vector<uint8_t> next_dirty(C, 0);
        std::vector<std::vector<uint8_t>> next_raw_dirty_bins((size_t)C);

        int c_start = 0;
        while (c_start < C) {
            int c_end = c_start;
            uint64_t chunk_rle = 0;
            while (c_end < C && (c_end == c_start || chunk_rle + c_rle[c_end].bases.size() <= CHUNK_MAX_RLE)) {
                chunk_rle += c_rle[c_end].bases.size();
                ++c_end;
            }
            const int Nc = c_end - c_start;
            bool any_dirty = false;
            for (int i = 0; i < Nc; ++i) if (dirty[c_start + i]) { any_dirty = true; break; }
            if (!any_dirty) { c_start = c_end; continue; }

            std::vector<uint64_t> c_off(Nc + 1, 0);
            std::vector<uint64_t> cov_off(Nc + 1, 0);
            for (int i = 0; i < Nc; ++i) {
                uint64_t lr = dirty[c_start + i] ? c_rle[c_start + i].bases.size() : 0ULL;
                c_off[i + 1] = c_off[i] + lr;
                uint64_t cb = (is_r0 && lr > 0 && !contigs[c_start + i].is_circular)
                    ? ((lr >> COV_SHIFT) + 1ULL) : 0ULL;
                cov_off[i + 1] = cov_off[i] + cb;
            }
            const uint64_t active_rle = c_off[Nc];
            std::vector<ColVote> votes(active_rle);
            std::memset(votes.data(), 0, votes.size() * sizeof(ColVote));
            std::vector<uint8_t> raw_cov(cov_off[Nc], 0);

            std::vector<std::vector<InsObs>> tl_ins((size_t)n_threads);
            std::vector<std::vector<uint8_t>> tl_ins_b((size_t)n_threads);
            std::vector<std::vector<uint16_t>> tl_ins_r((size_t)n_threads);
            std::vector<std::vector<LongRunObs>> tl_lrun((size_t)n_threads);

            #pragma omp parallel num_threads(n_threads)
            {
                const int tid = omp_get_thread_num();
                carina::RLESeq R_fwd, R_rc;
                std::vector<RleMin> mins;
                struct CHit { uint32_t cid; uint8_t rc; uint16_t w; int32_t diag; int32_t cp; int32_t rp; };
                std::vector<CHit> chits;
                struct CCand { uint64_t wsum; int nh; uint32_t cid; uint8_t rc; size_t beg, end; };
                std::vector<CCand> ccands;
                std::vector<std::pair<int32_t, int32_t>> anc;
                AlnScratch sc;
                PolGotohScratch gs;

                #pragma omp for schedule(dynamic, 64)
                for (uint32_t rid = 0; rid < N; ++rid) {
                    if (raw_store.meta[rid].rle_len < 200) continue;
                    raw_store.decode_rle(rid, R_fwd);
                    const int Lr = (int)R_fwd.bases.size();
                    extract_rle_minimizers(R_fwd.bases, sp.K, sp.W, mins);
                    if (mins.empty()) continue;

                    chits.clear();
                    for (const auto& m : mins) {
                        const auto* ke = cidx.find_span(m.key);
                        if (!ke) continue;
                        const uint16_t kw = (uint16_t)std::max<uint64_t>(1ULL, 2048ULL / std::max<uint64_t>(2ULL, (uint64_t)ke->raw_occ));
                        for (uint32_t j = 0; j < ke->len; ++j) {
                            uint64_t val = cidx.postings[ke->beg + j];
                            uint32_t cid = ShardedRleIndex::unpack_rid(val);
                            uint8_t cori = ShardedRleIndex::unpack_ori(val);
                            uint8_t rc = (m.ori != cori) ? 1u : 0u;
                            int32_t cp = (int32_t)ShardedRleIndex::unpack_pos(val);
                            int32_t rp = rc ? (Lr - (int32_t)m.pos - sp.K) : (int32_t)m.pos;
                            chits.push_back({cid, rc, kw, cp - rp, cp, rp});
                        }
                    }
                    if (chits.empty()) continue;
                    std::sort(chits.begin(), chits.end(), [](const CHit& a, const CHit& b) {
                        if (a.cid != b.cid) return a.cid < b.cid;
                        if (a.rc != b.rc) return a.rc < b.rc;
                        if (a.diag != b.diag) return a.diag < b.diag;
                        return a.cp < b.cp;
                    });

                    ccands.clear();
                    const int32_t max_dg = std::max<int32_t>(1500, (int32_t)(0.12 * Lr));
                    for (size_t i = 0; i < chits.size(); ) {
                        size_t j = i + 1;
                        uint64_t ws = chits[i].w;
                        while (j < chits.size() && chits[j].cid == chits[i].cid && chits[j].rc == chits[i].rc &&
                               chits[j].diag - chits[j - 1].diag <= max_dg) {
                            ws += chits[j].w;
                            ++j;
                        }
                        if (j - i >= 4) ccands.push_back({ws, (int)(j - i), chits[i].cid, chits[i].rc, i, j});
                        i = j;
                    }
                    if (ccands.empty()) continue;
                    std::sort(ccands.begin(), ccands.end(), [](const CCand& a, const CCand& b) {
                        if (a.wsum != b.wsum) return a.wsum > b.wsum;
                        if (a.nh != b.nh) return a.nh > b.nh;
                        if (a.cid != b.cid) return a.cid < b.cid;
                        if (a.rc != b.rc) return a.rc < b.rc;
                        return a.beg < b.beg;
                    });

                    const size_t top_k = std::min<size_t>(6, ccands.size());
                    bool touches_dirty = false;
                    for (size_t k = 0; k < top_k && !touches_dirty; ++k) {
                        const int cid = (int)ccands[k].cid;
                        if (cid < c_start || cid >= c_end || !dirty[cid]) continue;
                        if (is_r0) { touches_dirty = true; break; }
                        for (size_t p = ccands[k].beg; p < ccands[k].end; ++p) {
                            if (is_rle_col_dirty(cid, (uint32_t)chits[p].cp)) { touches_dirty = true; break; }
                        }
                    }
                    if (!touches_dirty) continue;

                    struct ScoredAln { double ll; int32_t n_match; int k; FastAln aln; };
                    std::vector<ScoredAln> salns;
                    salns.reserve(top_k);
                    bool rc_decoded = false;
                    int32_t max_match = 0;
                    const uint8_t r_thap = raw_store.meta[rid].trio_hap;

                    for (size_t k = 0; k < top_k; ++k) {
                        const auto& cc = ccands[k];
                        if (cc.rc && !rc_decoded) { raw_store.decode_rle_rc(rid, R_rc); rc_decoded = true; }
                        const auto& RR = cc.rc ? R_rc : R_fwd;
                        anc.clear();
                        for (size_t p = cc.beg; p < cc.end; ++p) anc.emplace_back(chits[p].cp, chits[p].rp);
                        FastAln aln;
                        if (!pol_align_rle_pair(c_rle[cc.cid], RR, anc, sp.K, 300, std::max(0.015, emp_eps_rle * 5.0), aln, sc, gs)) continue;
                        {
                            const int Lc_r = (int)c_rle[cc.cid].bases.size();
                            const int Lr_r = (int)RR.bases.size();
                            const int aln_l = aln.n_match + aln.n_sub + aln.n_indel;
                            const int max_oh = std::max(80, std::min(250, aln_l / 10));
                            if (std::min(aln.u_beg, aln.v_beg) > max_oh ||
                                std::min(Lc_r - aln.u_end, Lr_r - aln.v_end) > max_oh) continue;
                        }

                        double ll = score_aln_ll(c_rle[cc.cid], RR, aln);
                        if (contig_hap && r_thap != 0 && cc.cid < contig_hap->size()) {
                            uint8_t ch = (*contig_hap)[cc.cid];
                            if (ch == 1u || ch == 2u) {
                                ll += (ch == r_thap) ? 8.0 : -8.0;
                            }
                        }
                        if (aln.n_match > max_match) max_match = aln.n_match;
                        salns.push_back({ll, aln.n_match, (int)k, std::move(aln)});
                    }
                    if (salns.empty()) continue;

                    // Continuous log-odds softmax responsibility over candidate placements
                    double max_ll = -1e300;
                    for (auto& sa : salns) {
                        sa.ll += 0.02 * (double)(sa.n_match - max_match);
                        if (sa.ll > max_ll) max_ll = sa.ll;
                    }
                    double sum_exp = 0.0;
                    for (const auto& sa : salns) {
                        double d = sa.ll - max_ll;
                        if (d > -30.0) sum_exp += std::exp(d);
                    }
                    if (sum_exp <= 0.0) continue;

                    // Round 0: track uncorroborated single-read terminal coverage across all valid alignments
                    if (is_r0) {
                        for (const auto& sa : salns) {
                            const int rcid = (int)ccands[sa.k].cid;
                            if (rcid < c_start || rcid >= c_end) continue;
                            const int li = rcid - c_start;
                            const uint64_t cb_beg = cov_off[li], cb_end = cov_off[li + 1];
                            if (cb_beg == cb_end) continue;
                            const int Lc = (int)c_rle[rcid].bases.size();
                            const int ub = std::max<int>(0, sa.aln.u_beg);
                            const int ue = std::min<int>(Lc, sa.aln.u_end);
                            if (ue <= ub) continue;
                            const uint64_t b0 = cb_beg + (uint64_t)(ub >> COV_SHIFT);
                            const uint64_t b1 = std::min<uint64_t>(cb_end - 1ULL, cb_beg + (uint64_t)((ue - 1) >> COV_SHIFT));
                            for (uint64_t b = b0; b <= b1; ++b) {
                                uint8_t* ptr = &raw_cov[b];
                                if (__atomic_load_n(ptr, __ATOMIC_RELAXED) < 8u) {
                                    __atomic_fetch_add(ptr, 1u, __ATOMIC_RELAXED);
                                }
                            }
                        }
                    }

                    auto& my_ins = tl_ins[(size_t)tid];
                    auto& my_ins_b = tl_ins_b[(size_t)tid];
                    auto& my_ins_r = tl_ins_r[(size_t)tid];
                    auto& my_lrun = tl_lrun[(size_t)tid];

                    for (const auto& sa : salns) {
                        double d = sa.ll - max_ll;
                        if (d <= -30.0) continue;
                        double resp = std::exp(d) / sum_exp;
                        uint16_t wq = (uint16_t)std::clamp((int)std::llround(resp * (double)W_UNIT), 0, (int)W_UNIT);
                        if (wq == 0) continue;
                        const uint32_t win_cid = ccands[sa.k].cid;
                        if ((int)win_cid < c_start || (int)win_cid >= c_end || !dirty[win_cid]) continue;
                        const auto& RR = ccands[sa.k].rc ? R_rc : R_fwd;
                        const bool pneg = ((ccands[sa.k].rc != 0) ^ raw_store.is_flipped(rid));
                        const int Lrr = (int)RR.bases.size();
                        const uint64_t base_off = c_off[(int)win_cid - c_start];
                        const int Lc = (int)c_rle[win_cid].bases.size();
                        int cc_p = sa.aln.u_beg, rr_p = sa.aln.v_beg;
                        for (uint32_t cop : sa.aln.cigar) {
                            const uint32_t op = cop & 3u, len = cop >> 2;
                            if (op == 0) {
                                for (uint32_t k = 0; k < len; ++k) {
                                    if (cc_p >= 0 && cc_p < Lc && rr_p >= 2 && rr_p + 2 < Lrr &&
                                        is_rle_col_dirty((int)win_cid, (uint32_t)cc_p)) {
                                        uint8_t b = carina::base2code(RR.bases[rr_p]);
                                        auto& v = votes[base_off + (uint64_t)cc_p];
                                        if (pneg) {
                                            if (__atomic_load_n(&v.bn[b], __ATOMIC_RELAXED) <= 60000u) {
                                                #pragma omp atomic
                                                v.bn[b] += wq;
                                            }
                                        } else {
                                            if (__atomic_load_n(&v.bp[b], __ATOMIC_RELAXED) <= 60000u) {
                                                #pragma omp atomic
                                                v.bp[b] += wq;
                                            }
                                        }
                                        if (RR.bases[rr_p] == c_rle[win_cid].bases[cc_p]) {
                                            uint32_t rl = (uint32_t)RR.runs[rr_p];
                                            uint32_t bin = (rl < 11u) ? (rl - 1u) : 10u;
                                            if (pneg) {
                                                if (__atomic_load_n(&v.rhn[bin], __ATOMIC_RELAXED) <= 60000u) {
                                                    #pragma omp atomic
                                                    v.rhn[bin] += wq;
                                                }
                                            } else {
                                                if (__atomic_load_n(&v.rhp[bin], __ATOMIC_RELAXED) <= 60000u) {
                                                    #pragma omp atomic
                                                    v.rhp[bin] += wq;
                                                }
                                            }
                                            if (rl >= 11u) {
                                                my_lrun.push_back({
                                                    base_off + (uint64_t)cc_p,
                                                    (uint16_t)std::min<uint32_t>(rl, 65000u),
                                                    (uint8_t)(pneg ? 1u : 0u),
                                                    (uint8_t)wq
                                                });
                                            }
                                        }
                                    }
                                    ++cc_p; ++rr_p;
                                }
                            } else if (op == 1) {
                                if (len >= 1u && len <= MAX_INS_RLE && cc_p > 0 && cc_p < Lc &&
                                    rr_p >= 2 && rr_p + (int)len + 2 <= Lrr &&
                                    is_rle_col_dirty((int)win_cid, (uint32_t)cc_p)) {
                                    uint32_t toff = (uint32_t)my_ins_b.size();
                                    my_ins.push_back({
                                        base_off + (uint64_t)cc_p,
                                        toff,
                                        (uint16_t)len,
                                        (uint8_t)(pneg ? 1u : 0u),
                                        (uint8_t)wq
                                    });
                                    for (uint32_t k = 0; k < len; ++k) {
                                        my_ins_b.push_back(carina::base2code(RR.bases[rr_p + (int)k]));
                                        my_ins_r.push_back(RR.runs[rr_p + (int)k]);
                                    }
                                }
                                rr_p += (int)len;
                            } else {
                                for (uint32_t k = 0; k < len; ++k) {
                                    if (cc_p >= 0 && cc_p < Lc && is_rle_col_dirty((int)win_cid, (uint32_t)cc_p)) {
                                        auto& v = votes[base_off + (uint64_t)cc_p];
                                        if (pneg) {
                                            if (__atomic_load_n(&v.del_n, __ATOMIC_RELAXED) <= 60000u) {
                                                #pragma omp atomic
                                                v.del_n += wq;
                                            }
                                        } else {
                                            if (__atomic_load_n(&v.del_p, __ATOMIC_RELAXED) <= 60000u) {
                                                #pragma omp atomic
                                                v.del_p += wq;
                                            }
                                        }
                                    }
                                    ++cc_p;
                                }
                            }
                        }
                    }
                }
            }

            // Deterministic merge & sort of sparse variable-length insertions and long runs
            std::vector<InsObs> all_ins;
            std::vector<uint8_t> all_ins_b;
            std::vector<uint16_t> all_ins_r;
            std::vector<LongRunObs> all_lrun;
            {
                size_t ni = 0, nt = 0, nl = 0;
                for (int t = 0; t < n_threads; ++t) {
                    ni += tl_ins[(size_t)t].size();
                    nt += tl_ins_b[(size_t)t].size();
                    nl += tl_lrun[(size_t)t].size();
                }
                all_ins.reserve(ni);
                all_ins_b.reserve(nt);
                all_ins_r.reserve(nt);
                all_lrun.reserve(nl);
                uint32_t cur_tok = 0;
                for (int t = 0; t < n_threads; ++t) {
                    for (auto io : tl_ins[(size_t)t]) {
                        io.tok_off += cur_tok;
                        all_ins.push_back(io);
                    }
                    all_ins_b.insert(all_ins_b.end(), tl_ins_b[(size_t)t].begin(), tl_ins_b[(size_t)t].end());
                    all_ins_r.insert(all_ins_r.end(), tl_ins_r[(size_t)t].begin(), tl_ins_r[(size_t)t].end());
                    cur_tok += (uint32_t)tl_ins_b[(size_t)t].size();
                    tl_ins[(size_t)t].clear(); tl_ins[(size_t)t].shrink_to_fit();
                    tl_ins_b[(size_t)t].clear(); tl_ins_b[(size_t)t].shrink_to_fit();
                    tl_ins_r[(size_t)t].clear(); tl_ins_r[(size_t)t].shrink_to_fit();
                    all_lrun.insert(all_lrun.end(), tl_lrun[(size_t)t].begin(), tl_lrun[(size_t)t].end());
                    tl_lrun[(size_t)t].clear(); tl_lrun[(size_t)t].shrink_to_fit();
                }
                std::sort(all_ins.begin(), all_ins.end(), [&](const InsObs& a, const InsObs& b) {
                    if (a.pos_key != b.pos_key) return a.pos_key < b.pos_key;
                    if (a.len != b.len) return a.len < b.len;
                    int cmp = std::memcmp(all_ins_b.data() + a.tok_off, all_ins_b.data() + b.tok_off, a.len);
                    if (cmp != 0) return cmp < 0;
                    if (a.pneg != b.pneg) return a.pneg < b.pneg;
                    if (a.wq != b.wq) return a.wq < b.wq;
                    for (uint16_t k = 0; k < a.len; ++k) {
                        if (all_ins_r[a.tok_off + k] != all_ins_r[b.tok_off + k])
                            return all_ins_r[a.tok_off + k] < all_ins_r[b.tok_off + k];
                    }
                    return false;
                });
                std::sort(all_lrun.begin(), all_lrun.end(), [](const LongRunObs& a, const LongRunObs& b) {
                    if (a.pos_key != b.pos_key) return a.pos_key < b.pos_key;
                    if (a.rl != b.rl) return a.rl < b.rl;
                    if (a.pneg != b.pneg) return a.pneg < b.pneg;
                    return a.wq < b.wq;
                });
            }

            #pragma omp parallel for num_threads(n_threads) reduction(+:round_changed,round_ins,round_del,round_sub,round_hp,round_trim) schedule(dynamic, 4)
            for (int i = 0; i < Nc; ++i) {
                const int cid = c_start + i;
                if (!dirty[cid]) continue;
                const auto& CR = c_rle[cid];
                const uint64_t bo = c_off[i];
                const uint64_t cbo = cov_off[i];
                const bool have_cov = (cov_off[i + 1] > cbo);
                std::string pol;
                pol.reserve(contigs[cid].seq.size() + 64);
                uint64_t chg = 0;
                std::vector<size_t> edit_raw_pos;
                size_t first_out = SIZE_MAX, last_out = 0;
                uint64_t n_cov_ge4 = 0;
                size_t ins_ptr = (size_t)(std::lower_bound(all_ins.begin(), all_ins.end(), bo,
                    [](const InsObs& o, uint64_t key) { return o.pos_key < key; }) - all_ins.begin());
                size_t lr_ptr = (size_t)(std::lower_bound(all_lrun.begin(), all_lrun.end(), bo,
                    [](const LongRunObs& o, uint64_t key) { return o.pos_key < key; }) - all_lrun.begin());
                std::vector<std::pair<uint16_t, uint32_t>> r_obs;

                auto same_al = [&](const InsObs& x, const InsObs& y) -> bool {
                    return x.len == y.len &&
                           std::memcmp(all_ins_b.data() + x.tok_off, all_ins_b.data() + y.tok_off, x.len) == 0;
                };

                for (size_t p = 0; p < CR.bases.size(); ++p) {
                    const size_t pol_before = pol.size();
                    const uint8_t rcv = have_cov ? raw_cov[cbo + (p >> COV_SHIFT)] : 0u;
                    if (rcv >= 4u) ++n_cov_ge4;

                    if (!is_r0 && !is_rle_col_dirty(cid, (uint32_t)p)) {
                        pol.append(CR.runs[p], CR.bases[p]);
                        continue;
                    }

                    const uint64_t pkey = bo + p;
                    const auto& v = votes[pkey];
                    const uint8_t cur_b = carina::base2code(CR.bases[p]);
                    const uint32_t btot_p = (uint32_t)v.bp[0] + v.bp[1] + v.bp[2] + v.bp[3];
                    const uint32_t btot_n = (uint32_t)v.bn[0] + v.bn[1] + v.bn[2] + v.bn[3];
                    const uint32_t btot = btot_p + btot_n;
                    const uint32_t tot_p = btot_p + v.del_p;
                    const uint32_t tot_n = btot_n + v.del_n;
                    const uint32_t del_tot = (uint32_t)v.del_p + v.del_n;
                    const uint32_t tot = btot + del_tot;

                    // 1. Strand-concordant consensus insertion before column p (>=60% total, up to 128 RLE tokens)
                    while (ins_ptr < all_ins.size() && all_ins[ins_ptr].pos_key < pkey) ++ins_ptr;
                    size_t ins_end = ins_ptr;
                    while (ins_end < all_ins.size() && all_ins[ins_end].pos_key == pkey) ++ins_end;
                    if (ins_end > ins_ptr && tot >= 5u * W_UNIT) {
                        size_t best_gb = ins_ptr, best_ge = ins_ptr;
                        uint32_t best_w = 0, best_wp = 0, best_wn = 0;
                        for (size_t gb = ins_ptr; gb < ins_end; ) {
                            size_t ge = gb + 1;
                            while (ge < ins_end && same_al(all_ins[gb], all_ins[ge])) ++ge;
                            uint32_t wp = 0, wn = 0;
                            for (size_t q = gb; q < ge; ++q) {
                                if (all_ins[q].pneg) wn += all_ins[q].wq; else wp += all_ins[q].wq;
                            }
                            if (wp + wn > best_w) {
                                best_w = wp + wn; best_wp = wp; best_wn = wn; best_gb = gb; best_ge = ge;
                            }
                            gb = ge;
                        }
                        if (best_w * 5u >= tot * 3u && strand_ok(best_wp, best_wn, tot_p, tot_n)) {
                            const uint16_t ilen = all_ins[best_gb].len;
                            const uint32_t ref_off = all_ins[best_gb].tok_off;
                            edit_raw_pos.push_back(pol_before);
                            for (uint16_t k = 0; k < ilen; ++k) {
                                r_obs.clear();
                                for (size_t q = best_gb; q < best_ge; ++q) {
                                    uint16_t rk = all_ins_r[all_ins[q].tok_off + k];
                                    r_obs.emplace_back(std::max<uint16_t>(1, rk), (uint32_t)all_ins[q].wq);
                                }
                                int rl_k = std::clamp(weighted_med_u16(r_obs), 1, 65000);
                                pol.append((size_t)rl_k, carina::code2base(all_ins_b[ref_off + k]));
                                chg += (uint64_t)rl_k;
                                round_ins += (uint64_t)rl_k;
                            }
                        }
                    }
                    ins_ptr = ins_end;

                    // 2. Strict strand-concordant deletion (>=80% total)
                    if (tot >= 5u * W_UNIT && del_tot * 5u >= tot * 4u &&
                        strand_ok(v.del_p, v.del_n, tot_p, tot_n)) {
                        edit_raw_pos.push_back(pol_before);
                        chg += CR.runs[p];
                        round_del += CR.runs[p];
                        if (rcv >= 2u && pol.size() > pol_before) {
                            if (first_out == SIZE_MAX) first_out = pol_before;
                            last_out = pol.size();
                        }
                        continue;
                    }

                    // 3. Strict strand-concordant substitution (>=80% alt, <=12.5% ref)
                    uint8_t call_b = cur_b;
                    if (btot >= 5u * W_UNIT) {
                        uint8_t best_a = cur_b;
                        uint32_t best_c = (uint32_t)v.bp[cur_b] + v.bn[cur_b];
                        for (uint8_t a = 0; a < 4; ++a) {
                            uint32_t ca = (uint32_t)v.bp[a] + v.bn[a];
                            if (ca > best_c) { best_c = ca; best_a = a; }
                        }
                        uint32_t cur_c = (uint32_t)v.bp[cur_b] + v.bn[cur_b];
                        if (best_a != cur_b && best_c * 5u >= 4u * btot && cur_c * 8u <= btot &&
                            strand_ok(v.bp[best_a], v.bn[best_a], btot_p, btot_n)) {
                            edit_raw_pos.push_back(pol_before);
                            call_b = best_a;
                            chg++;
                            round_sub++;
                        }
                    }

                    // 4. Exact strand-concordant homopolymer run-length median (all run lengths,
                    //    including exact per-strand resolution for rl >= 11 and continuous dispersion margin)
                    uint16_t call_run = CR.runs[p];
                    if (call_b == cur_b) {
                        uint32_t rtp = 0, rtn = 0;
                        for (int r = 0; r < 11; ++r) { rtp += v.rhp[r]; rtn += v.rhn[r]; }
                        const uint32_t rtot = rtp + rtn;
                        if (rtot >= 6u * W_UNIT) {
                            auto hist_med = [](const auto* h, uint32_t n) -> int {
                                uint32_t acc = 0, half = (n + 1u) / 2u;
                                for (int r = 0; r < 11; ++r) { acc += (uint32_t)h[r]; if (acc >= half) return r + 1; }
                                return 1;
                            };
                            uint32_t h_all[11];
                            for (int r = 0; r < 11; ++r) h_all[r] = (uint32_t)v.rhp[r] + v.rhn[r];
                            int target_r = hist_med(h_all, rtot);
                            int mp = (rtp > 0) ? hist_med(v.rhp, rtp) : target_r;
                            int mn = (rtn > 0) ? hist_med(v.rhn, rtn) : target_r;

                            const bool need_lrun = (target_r == 11 || mp == 11 || mn == 11 || call_run >= 11u);
                            size_t lr_beg = lr_ptr, lr_end = lr_ptr;
                            bool can_edit = true;
                            if (need_lrun) {
                                while (lr_ptr < all_lrun.size() && all_lrun[lr_ptr].pos_key < pkey) ++lr_ptr;
                                lr_beg = lr_ptr;
                                lr_end = lr_ptr;
                                uint32_t lw = 0, lwp = 0, lwn = 0;
                                while (lr_end < all_lrun.size() && all_lrun[lr_end].pos_key == pkey) {
                                    uint32_t w = all_lrun[lr_end].wq;
                                    lw += w;
                                    if (all_lrun[lr_end].pneg) lwn += w; else lwp += w;
                                    ++lr_end;
                                }
                                lr_ptr = lr_end;

                                uint32_t below_all = rtot - h_all[10];
                                uint32_t below_p = rtp - v.rhp[10];
                                uint32_t below_n = rtn - v.rhn[10];
                                if (target_r == 11) {
                                    if (lw == 0) {
                                        can_edit = false;
                                    } else {
                                        uint64_t acc = below_all, half = ((uint64_t)below_all + lw + 1ULL) / 2ULL;
                                        target_r = (int)all_lrun[lr_end - 1].rl;
                                        for (size_t q = lr_beg; q < lr_end; ++q) {
                                            acc += all_lrun[q].wq;
                                            if (acc >= half) { target_r = (int)all_lrun[q].rl; break; }
                                        }
                                    }
                                }
                                if (can_edit && mp == 11 && lwp > 0) {
                                    uint64_t acc = below_p, half = ((uint64_t)below_p + lwp + 1ULL) / 2ULL;
                                    mp = (int)all_lrun[lr_end - 1].rl;
                                    for (size_t q = lr_beg; q < lr_end; ++q) {
                                        if (!all_lrun[q].pneg) {
                                            acc += all_lrun[q].wq;
                                            if (acc >= half) { mp = (int)all_lrun[q].rl; break; }
                                        }
                                    }
                                }
                                if (can_edit && mn == 11 && lwn > 0) {
                                    uint64_t acc = below_n, half = ((uint64_t)below_n + lwn + 1ULL) / 2ULL;
                                    mn = (int)all_lrun[lr_end - 1].rl;
                                    for (size_t q = lr_beg; q < lr_end; ++q) {
                                        if (all_lrun[q].pneg) {
                                            acc += all_lrun[q].wq;
                                            if (acc >= half) { mn = (int)all_lrun[q].rl; break; }
                                        }
                                    }
                                }
                            }

                            if (can_edit && target_r >= 1 && target_r != (int)call_run) {
                                const int dir = (target_r > (int)call_run) ? 1 : -1;
                                const bool strand_no_opp =
                                    (rtp < 3u * W_UNIT || (mp - (int)call_run) * dir >= 0) &&
                                    (rtn < 3u * W_UNIT || (mn - (int)call_run) * dir >= 0);
                                if (strand_no_opp) {
                                    uint32_t cur_sup = 0, tgt_sup = 0, sp_dir = 0, sn_dir = 0;
                                    for (int r = 1; r <= 10; ++r) {
                                        uint32_t wp = v.rhp[r - 1], wn = v.rhn[r - 1];
                                        if (r == (int)call_run) cur_sup += wp + wn;
                                        if (r == target_r) tgt_sup += wp + wn;
                                        if ((r - (int)call_run) * dir > 0) { sp_dir += wp; sn_dir += wn; }
                                    }
                                    if (need_lrun) {
                                        for (size_t q = lr_beg; q < lr_end; ++q) {
                                            int r = (int)all_lrun[q].rl;
                                            uint32_t w = all_lrun[q].wq;
                                            if (r == (int)call_run) cur_sup += w;
                                            if (r == target_r) tgt_sup += w;
                                            if ((r - (int)call_run) * dir > 0) {
                                                if (all_lrun[q].pneg) sn_dir += w; else sp_dir += w;
                                            }
                                        }
                                    } else {
                                        if (dir > 0) { sp_dir += v.rhp[10]; sn_dir += v.rhn[10]; }
                                    }
                                    const uint32_t n_other = (rtot > cur_sup + tgt_sup) ? (rtot - cur_sup - tgt_sup) : 0u;
                                    const bool dir_strand_ok = strand_ok(sp_dir, sn_dir, rtp, rtn);
                                    if (dir_strand_ok && tgt_sup > cur_sup &&
                                        cur_sup * 4u < rtot + 2u * n_other) {
                                        edit_raw_pos.push_back(pol_before);
                                        uint64_t dhp = (uint64_t)std::abs(target_r - (int)call_run);
                                        chg += dhp;
                                        round_hp += dhp;
                                        call_run = (uint16_t)target_r;
                                    }
                                }
                            }
                        }
                    }
                    pol.append(call_run, carina::code2base(call_b));
                    if (rcv >= 2u) {
                        if (first_out == SIZE_MAX) first_out = pol_before;
                        last_out = pol.size();
                    }
                }

                // Trim strictly uncorroborated single-read (raw_cov <= 1) terminal overhangs on linear contigs
                bool did_trim = false;
                size_t trim_shift = 0;
                if (is_r0 && have_cov && n_cov_ge4 >= 100 &&
                    first_out < last_out && last_out - first_out >= 250 &&
                    (first_out > 0 || last_out < pol.size())) {
                    round_trim += (uint64_t)(pol.size() - (last_out - first_out));
                    pol = pol.substr(first_out, last_out - first_out);
                    trim_shift = first_out;
                    did_trim = true;
                }
                if ((chg > 0 || did_trim) && !pol.empty()) {
                    std::string canon = carina::canonicalize_contig(pol, contigs[cid].is_circular);
                    const bool flipped = (!contigs[cid].is_circular && canon != pol);
                    const size_t new_len = canon.size();
                    contigs[cid].seq = std::move(canon);
                    round_changed += chg;
                    if (chg > 0) {
                        need_rle_refresh[cid] = 1;
                        if (contigs[cid].is_circular) {
                            next_dirty[cid] = 1;
                        } else if (new_len > 0) {
                            const int nbins = (int)((new_len >> DBIN_SHIFT) + 1ULL);
                            auto& rdb = next_raw_dirty_bins[(size_t)cid];
                            rdb.assign((size_t)nbins, 0);
                            bool any_in = false;
                            for (size_t ep : edit_raw_pos) {
                                if (did_trim) {
                                    if (ep < trim_shift || ep - trim_shift >= new_len) continue;
                                    ep -= trim_shift;
                                } else if (ep >= new_len) {
                                    ep = new_len - 1;
                                }
                                if (flipped) ep = new_len - 1 - ep;
                                int b = (int)(ep >> DBIN_SHIFT);
                                int lo = std::max(0, b - DBIN_PAD);
                                int hi = std::min(nbins - 1, b + DBIN_PAD);
                                for (int q = lo; q <= hi; ++q) rdb[(size_t)q] = 1;
                                any_in = true;
                            }
                            if (any_in) next_dirty[cid] = 1;
                            else { rdb.clear(); rdb.shrink_to_fit(); }
                        }
                    } else if (did_trim) {
                        need_rle_refresh[cid] = 1;
                    }
                }
            }
            c_start = c_end;
        }

        grand_changed += round_changed;
        grand_ins += round_ins;
        grand_del += round_del;
        grand_sub += round_sub;
        grand_hp += round_hp;
        grand_trim += round_trim;
        double dtr = std::chrono::duration<double>(std::chrono::steady_clock::now() - tr0).count();
        std::cerr << "[CARINA-EXT-POL] Round " << (round + 1) << "/" << MAX_ROUNDS
                  << " in " << dtr << "s | round_changed=" << round_changed
                  << " (ins=" << round_ins << " del=" << round_del
                  << " sub=" << round_sub << " hp=" << round_hp << ")\n";
        if (round_changed == 0 || (round >= 1 && round_changed * 200000ULL < tot_c_rle)) break;
        dirty.swap(next_dirty);
        raw_dirty_bins.swap(next_raw_dirty_bins);
    }

    double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_all0).count();
    std::cerr << "[CARINA-EXT-POL] Chunked strand-concordant polish in " << dt
              << "s | bases_changed=" << grand_changed
              << " (ins=" << grand_ins << " del=" << grand_del
              << " sub=" << grand_sub << " hp=" << grand_hp << ") | trim_bp=" << grand_trim << "\n";
    return grand_changed;
}

// =============================================================================
// 4. Write FASTA & Real Bidirected GFA v1.0 Helpers
// =============================================================================
static inline bool write_fasta_contigs(const std::string& path, const std::vector<carina::ContigOut>& contigs) {
    std::ofstream ofs(path);
    if (!ofs.is_open()) return false;
    for (const auto& c : contigs) {
        ofs << ">" << c.name << " len=" << c.seq.size()
            << " circ=" << (c.is_circular ? 1 : 0)
            << " dosage=" << c.dosage
            << " depth=" << std::fixed << std::setprecision(1) << c.mean_depth << "\n";
        const size_t W = 80;
        for (size_t p = 0; p < c.seq.size(); p += W) {
            ofs.write(c.seq.data() + p, (std::streamsize)std::min(W, c.seq.size() - p));
            ofs << "\n";
        }
    }
    ofs.flush();
    return ofs.good();
}

static inline bool write_ext_gfa1(const std::string& path, const ExtAssemblyOut& asm_out) {
    std::ofstream ofs(path);
    if (!ofs.is_open()) return false;
    ofs << "H\tVN:Z:1.0\n";
    for (const auto& s : asm_out.gfa_segs) {
        ofs << "S\t" << s.name << "\t" << s.seq << "\tLN:i:" << s.seq.size()
            << "\tRD:i:" << (int)std::llround(s.depth) << "\n";
    }
    for (const auto& l : asm_out.gfa_links) {
        ofs << "L\t" << l.from << "\t" << l.f_ori << "\t" << l.to << "\t" << l.t_ori
            << "\t" << l.ovl_bp << "M\n";
    }
    ofs.flush();
    return ofs.good();
}

} // namespace carina_ext

