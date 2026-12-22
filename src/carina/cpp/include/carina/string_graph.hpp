#pragma once
#include "common.hpp"
#include "em_regime.hpp"
#include "rle_overlap.hpp"
#include "bethe_potts_phase.hpp"
#include <queue>
#include <set>
#include <unordered_set>

namespace carina {

struct ContigOut {
    std::string name;
    std::string seq;
    bool is_circular = false;
    int dosage = 1;
    double mean_depth = 1.0;
    int n_templates = 0;
};

struct GraphStats {
    int n_non_contained = 0;
    int n_dovetail_edges = 0;
    int n_irred_edges = 0;
    int n_unitigs = 0;
    int n_circular = 0;
    int n_mate_resolved = 0;
};

static inline double log_nb_pmf(double k, double mu, double r) {
    k = std::max(0.0, k);
    mu = std::max(0.5, mu);
    r = std::max(1.0, r);
    double p = r / (r + mu);
    return std::lgamma(k + r) - std::lgamma(r) - std::lgamma(k + 1.0)
           + r * std::log(p) + k * std::log(1.0 - p);
}

// Reconstruct exact DNA sequence of a chain of denoised RLE templates,
// handling both linear chains and circular cycles cleanly!
static inline std::string stitch_rle_chain(
    const std::vector<int>& onodes,               // oriented template nodes: 2*t + strand
    const std::vector<int>& edge_ovl_rle,         // exact RLE overlap between onodes[i] and onodes[i+1]
    const std::vector<RLESeq>& denoised_rle,
    const std::vector<RLESeq>& denoised_rc_rle,
    const std::vector<Template>& templates,
    bool is_circular,
    int wrap_ovl_rle
) {
    if (onodes.empty()) return "";
    if (onodes.size() == 1) {
        int nd = onodes[0];
        const RLESeq& R = (nd & 1) ? denoised_rc_rle[nd >> 1] : denoised_rle[nd >> 1];
        std::string s = rle_decode(R);
        if (is_circular && wrap_ovl_rle > 0 && wrap_ovl_rle < (int)R.bases.size()) {
            RLESeq trimmed;
            int keep = (int)R.bases.size() - wrap_ovl_rle;
            trimmed.bases = R.bases.substr(0, (size_t)keep);
            trimmed.runs.assign(R.runs.begin(), R.runs.begin() + keep);
            s = rle_decode(trimmed);
        }
        return s;
    }

    auto get_rle = [&](int nd) -> const RLESeq& {
        return (nd & 1) ? denoised_rc_rle[nd >> 1] : denoised_rle[nd >> 1];
    };

    // Stitch denoised RLE sequences using exact local anchor alignment at each junction
    // (because denoising may have adjusted RLE length by a few bases relative to raw overlap!)
    RLESeq out = get_rle(onodes[0]);

    for (size_t i = 0; i + 1 < onodes.size(); ++i) {
        const RLESeq& nxt = get_rle(onodes[i + 1]);
        int est_ovl = edge_ovl_rle[i];
        int La = (int)out.bases.size();
        int Lb = (int)nxt.bases.size();
        if (est_ovl <= 0) est_ovl = 50;
        if (est_ovl >= Lb) continue;

        // Refine exact RLE overlap junction between suffix of `out` and prefix of `nxt`
        // Find an exact 15-mer anchor near the midpoint of the overlap to avoid any edge noise!
        int best_a_cut = La;
        int best_b_start = est_ovl;
        bool found_anchor = false;

        int K = std::min(19, std::max(9, est_ovl / 3));
        int mid_b = std::clamp(est_ovl / 2, 0, std::max(0, Lb - K));
        int expected_a = La - est_ovl + mid_b;
        int search_rad = std::max(80, est_ovl / 6);

        // Choose stitch cut bias toward the higher-accuracy template in multi-regime overlaps (e.g. HiFi+ONT in multi-technology hybrid data!)
        double err_a = templates[onodes[i] >> 1].rle_err_rate;
        double err_b = templates[onodes[i + 1] >> 1].rle_err_rate;
        double probes[5] = {0.5, 0.35, 0.65, 0.2, 0.8};
        if (err_b < 0.4 * err_a) {
            probes[0] = 0.12; probes[1] = 0.20; probes[2] = 0.30; probes[3] = 0.50; probes[4] = 0.70;
        } else if (err_a < 0.4 * err_b) {
            probes[0] = 0.88; probes[1] = 0.80; probes[2] = 0.70; probes[3] = 0.50; probes[4] = 0.30;
        }
        for (double frac : probes) {
            int pb = std::clamp((int)(frac * est_ovl), 0, std::max(0, Lb - K));
            if (pb + K > Lb) continue;
            int exp_pa = La - est_ovl + pb;
            int lo_a = std::max(0, exp_pa - search_rad);
            int hi_a = std::min(La - K, exp_pa + search_rad);
            int best_d = 1e9, hit_pa = -1;
            const char* needle = nxt.bases.data() + pb;
            for (int pa = lo_a; pa <= hi_a; ++pa) {
                if (std::memcmp(out.bases.data() + pa, needle, (size_t)K) == 0) {
                    int d = std::abs(pa - exp_pa);
                    if (d < best_d) { best_d = d; hit_pa = pa; }
                }
            }
            if (hit_pa >= 0) {
                best_a_cut = hit_pa;
                best_b_start = pb;
                found_anchor = true;
                break;
            }
        }
        (void)expected_a;

        if (!found_anchor) {
            // Fallback: shorter 9-mer anchor near end of overlap
            int K2 = std::min(11, std::max(7, est_ovl / 4));
            int pb = std::clamp(est_ovl / 2, 0, std::max(0, Lb - K2));
            int exp_pa = La - est_ovl + pb;
            int lo_a = std::max(0, exp_pa - search_rad * 2);
            int hi_a = std::min(La - K2, exp_pa + search_rad * 2);
            int best_d = 1e9, hit_pa = -1;
            if (pb + K2 <= Lb) for (int pa = lo_a; pa <= hi_a; ++pa) {
                if (std::memcmp(out.bases.data() + pa, nxt.bases.data() + pb, (size_t)K2) == 0) {
                    int d = std::abs(pa - exp_pa);
                    if (d < best_d) { best_d = d; hit_pa = pa; }
                }
            }
            if (hit_pa >= 0) {
                best_a_cut = hit_pa;
                best_b_start = pb;
            } else {
                best_a_cut = La;
                best_b_start = std::clamp(est_ovl, 0, Lb);
            }
        }

        // Trim `out` at best_a_cut and append `nxt` from best_b_start
        out.bases.resize((size_t)best_a_cut);
        out.runs.resize((size_t)best_a_cut);
        for (int p = best_b_start; p < Lb; ++p) {
            char cb = nxt.bases[p];
            uint16_t rl = nxt.runs[p];
            if (!out.bases.empty() && out.bases.back() == cb) {
                out.runs.back() = (uint16_t)std::min(65000, (int)out.runs.back() + (int)rl);
            } else {
                out.bases.push_back(cb);
                out.runs.push_back(rl);
            }
        }
    }

    // Exact circular overlap trim if this chain closes back onto onodes[0]!
    if (is_circular && wrap_ovl_rle > 0) {
        int Ltot = (int)out.bases.size();
        int K = std::min(25, std::max(11, wrap_ovl_rle / 4));
        int est_cut = Ltot - wrap_ovl_rle;
        if (est_cut > K && wrap_ovl_rle < Ltot - K) {
            int search_rad = std::max(150, wrap_ovl_rle / 4);
            int lo = std::max(K, est_cut - search_rad);
            int hi = std::min(Ltot - K, est_cut + search_rad);
            int best_d = 1e9, hit = -1;
            for (int p = lo; p <= hi; ++p) {
                if (std::memcmp(out.bases.data() + p, out.bases.data(), (size_t)K) == 0) {
                    int d = std::abs(p - est_cut);
                    if (d < best_d) { best_d = d; hit = p; }
                }
            }
            if (hit > 0) {
                out.bases.resize((size_t)hit);
                out.runs.resize((size_t)hit);
            } else if (est_cut > 0 && est_cut < Ltot) {
                out.bases.resize((size_t)est_cut);
                out.runs.resize((size_t)est_cut);
            }
        }
    }

    return rle_decode(out);
}

// Stage 4: Probabilistic Bidirected Myers String Graph + Exact Transitive Reduction
//        + Mate-Pair Hyperedge Resolution + NB Dosage + MAP RLE Consensus + Circular Closure
static inline std::pair<std::vector<ContigOut>, GraphStats> build_string_graph_and_assemble(
    const std::vector<Template>& templates,
    const std::vector<Overlap>& overlaps,
    const PhaseSummary& phase,
    const std::vector<MateHyperedge>& mate_edges,
    double est_insert_mean,
    double est_insert_std
) {
    GraphStats stats;
    std::vector<ContigOut> contigs;
    int Nt = (int)templates.size();
    if (Nt == 0) return {contigs, stats};

    // -------------------------------------------------------------------------
    // Step 1: Phase-Consistent Strict Containment Removal
    // -------------------------------------------------------------------------
    std::vector<uint8_t> is_contained(Nt, 0);
    std::vector<int> contained_in(Nt, -1);
    std::vector<double> extra_depth(Nt, 0.0);

    for (const auto& ov : overlaps) {
        if (!ov.keep_edge || ov.type != OvlType::CONTAINMENT) continue;
        if (templates[ov.u].is_chimeric || templates[ov.v].is_chimeric) continue;

        int Lu = ov.u_len, Lv = ov.v_len;
        int oh_uL = ov.u_beg, oh_uR = Lu - ov.u_end;
        int oh_vL = ov.v_beg, oh_vR = Lv - ov.v_end;
        int max_oh = std::max(80, std::min(250, ov.aln_len / 10));

        bool v_in_u = (oh_vL <= max_oh && oh_vR <= max_oh);
        bool u_in_v = (oh_uL <= max_oh && oh_uR <= max_oh);

        int child = -1, parent = -1;
        if (v_in_u && !u_in_v) { child = ov.v; parent = ov.u; }
        else if (u_in_v && !v_in_u) { child = ov.u; parent = ov.v; }
        else if (v_in_u && u_in_v) {
            // Both essentially equal length: strictly longer wins, else smaller canonical ID wins (acyclic!)
            if (Lu > Lv || (Lu == Lv && ov.u < ov.v)) { child = ov.v; parent = ov.u; }
            else { child = ov.u; parent = ov.v; }
        }
        if (child >= 0 && parent >= 0) {
            // Never mark a strictly longer template as contained in a shorter one
            if (templates[child].rle.bases.size() <= templates[parent].rle.bases.size() + 30) {
                is_contained[child] = 1;
                if (contained_in[child] < 0 || parent < contained_in[child]) {
                    contained_in[child] = parent;
                }
            }
        }
    }

    // Break any rare mutual-containment cycle by un-containing the longest / smallest-ID member
    for (int u = 0; u < Nt; ++u) {
        if (!is_contained[u]) continue;
        int cur = u;
        int steps = 0;
        while (cur >= 0 && is_contained[cur] && steps <= Nt) {
            cur = contained_in[cur];
            ++steps;
            if (cur == u) {
                is_contained[u] = 0;
                contained_in[u] = -1;
                break;
            }
        }
    }

    for (int u = 0; u < Nt; ++u) {
        if (!is_contained[u] && !templates[u].is_chimeric) stats.n_non_contained++;
    }

    // -------------------------------------------------------------------------
    // Step 2: Build Exact Bidirected Dovetail Overlap Graph on Non-Contained Templates
    // -------------------------------------------------------------------------
    struct Edge {
        int to;          // oriented target vertex in [0, 2*Nt)
        int ext;         // extension length in RLE bases
        int shift;       // shift of target start on source in RLE bases
        int ovl;         // RLE overlap length
        double score;    // quality/phase weight
        bool transitive = false;
    };

    int N2 = 2 * Nt;
    std::vector<std::vector<Edge>> adj(N2);

    auto add_bidirected_edge = [&](int a, int b, int ext_fwd, int shift_fwd, int ovl, double score) {
        if (a == b || a == (b ^ 1)) return;
        if (ext_fwd <= 0 || shift_fwd <= 0) return;
        adj[a].push_back({b, ext_fwd, shift_fwd, ovl, score, false});
        // Exact reverse-complement twin: b^1 -> a^1 has ext = shift_fwd, shift = ext_fwd!
        adj[b ^ 1].push_back({a ^ 1, shift_fwd, ext_fwd, ovl, score, false});
        stats.n_dovetail_edges++;
    };

    for (const auto& ov : overlaps) {
        if (!ov.keep_edge || ov.type != OvlType::DOVETAIL) continue;
        if (templates[ov.u].is_chimeric || templates[ov.v].is_chimeric) continue;
        if (is_contained[ov.u] || is_contained[ov.v]) continue;

        int Lu = ov.u_len, Lv = ov.v_len;
        int ovl_len = (ov.u_end - ov.u_beg + ov.v_end - ov.v_beg) / 2;
        double score = ov.ovl_llr * std::max(0.1, ov.phase_prob);

        if (ov.u_suffix) {
            // u+ suffix overlaps v_orient prefix
            int a = 2 * ov.u;
            int b = 2 * ov.v + (ov.rc ? 1 : 0);
            int shift_fwd = ov.u_beg - ov.v_beg;
            int ext_fwd = (Lv - ov.v_end) - (Lu - ov.u_end);
            add_bidirected_edge(a, b, ext_fwd, shift_fwd, ovl_len, score);
        } else {
            // v_orient suffix overlaps u+ prefix
            int a = 2 * ov.v + (ov.rc ? 1 : 0);
            int b = 2 * ov.u;
            int shift_fwd = ov.v_beg - ov.u_beg;
            int ext_fwd = (Lu - ov.u_end) - (Lv - ov.v_end);
            add_bidirected_edge(a, b, ext_fwd, shift_fwd, ovl_len, score);
        }
    }

    // Deduplicate parallel edges (keep longest overlap / highest score deterministically)
    for (int x = 0; x < N2; ++x) {
        std::sort(adj[x].begin(), adj[x].end(), [](const Edge& a, const Edge& b) {
            if (a.to != b.to) return a.to < b.to;
            if (a.ovl != b.ovl) return a.ovl > b.ovl;
            return a.ext < b.ext;
        });
        std::vector<Edge> uniq;
        for (const auto& e : adj[x]) {
            if (uniq.empty() || uniq.back().to != e.to) uniq.push_back(e);
        }
        // Sort by extension length ascending for Myers Transitive Reduction!
        std::sort(uniq.begin(), uniq.end(), [](const Edge& a, const Edge& b) {
            if (a.ext != b.ext) return a.ext < b.ext;
            return a.to < b.to;
        });
        adj[x] = std::move(uniq);
    }

    // -------------------------------------------------------------------------
    // Step 3: Exact Bidirected Myers O(E * d) Transitive Reduction!
    // -------------------------------------------------------------------------
    // Build fast lookup map of edge (y -> z)
    std::vector<std::unordered_map<int, int>> edge_ext(N2);
    for (int x = 0; x < N2; ++x) {
        edge_ext[x].reserve(adj[x].size() * 2 + 4);
        for (const auto& e : adj[x]) edge_ext[x][e.to] = e.ext;
    }

    // Exact multi-hop Bidirected Myers Transitive Reduction (checks 2-hop and 3-hop chords!)
    for (int x = 0; x < N2; ++x) {
        auto& ex = adj[x];
        int deg = (int)ex.size();
        if (deg < 2) continue;

        int max_ext = ex.back().ext;
        // 1. Standard 2-hop Myers check: x -> y -> z
        for (int i = 0; i < deg; ++i) {
            if (ex[i].transitive) continue;
            int y = ex[i].to;
            int ext_xy = ex[i].ext;
            for (int j = i + 1; j < deg; ++j) {
                if (ex[j].transitive) continue;
                int z = ex[j].to;
                int ext_xz = ex[j].ext;
                int fuzz = std::max(150, (int)(0.10 * std::max(ext_xz, ex[j].ovl)));
                auto it = edge_ext[y].find(z);
                if (it != edge_ext[y].end()) {
                    if (std::abs((ext_xy + it->second) - ext_xz) <= fuzz) {
                        ex[j].transitive = true;
                        continue;
                    }
                }
                // 2. 3-hop check: x -> y -> w -> z (catches rare chords when one intermediate edge missed)
                for (const auto& ew : adj[y]) {
                    int ext_xyw = ext_xy + ew.ext;
                    if (ext_xyw > max_ext + fuzz) break;
                    auto it2 = edge_ext[ew.to].find(z);
                    if (it2 != edge_ext[ew.to].end()) {
                        if (std::abs((ext_xyw + it2->second) - ext_xz) <= fuzz) {
                            ex[j].transitive = true;
                            break;
                        }
                    }
                }
            }
        }
    }

    // Enforce exact twin symmetry on transitive marking: if x->z is transitive, z^1->x^1 is also transitive!
    std::vector<std::unordered_set<int>> trans_set(N2);
    for (int x = 0; x < N2; ++x) {
        for (const auto& e : adj[x]) {
            if (e.transitive) {
                trans_set[x].insert(e.to);
                trans_set[e.to ^ 1].insert(x ^ 1);
            }
        }
    }

    std::vector<std::vector<Edge>> irred(N2);
    for (int x = 0; x < N2; ++x) {
        for (const auto& e : adj[x]) {
            if (!trans_set[x].count(e.to)) {
                irred[x].push_back(e);
            }
        }
    }

    // Exact Bidirected Dominated-Chord Pruning (Myers / Best-Overlap-Graph theorem):
    // Prune a cross-bridge edge u->v (symmetrically with twin v^1->u^1!) ONLY when BOTH
    // out_deg(u) >= 2 AND in_deg(v) >= 2 AND ovl(u->v) < 0.65 * min(best_out_ovl(u), best_in_ovl(v))!
    // Eliminates spanned-repeat cross-copy chords and short SNP-free cross-haplotype chords,
    // while strictly preserving unlinked repeats (out_deg=1) and true heterozygous SV forks (in_deg=1)
    for (int iter = 0; iter < 3; ++iter) {
        std::vector<int> best_out(N2, 0), out_deg(N2, 0);
        for (int x = 0; x < N2; ++x) {
            out_deg[x] = (int)irred[x].size();
            for (const auto& e : irred[x]) if (e.ovl > best_out[x]) best_out[x] = e.ovl;
        }
        std::vector<std::vector<Edge>> pruned(N2);
        int n_pruned = 0;
        for (int x = 0; x < N2; ++x) {
            for (const auto& e : irred[x]) {
                int y = e.to;
                int y_in_deg = out_deg[y ^ 1];
                int y_best_in = best_out[y ^ 1];
                bool dominated = (out_deg[x] >= 2 && y_in_deg >= 2 &&
                                  (double)e.ovl < 0.65 * (double)std::min(best_out[x], y_best_in));
                if (!dominated) pruned[x].push_back(e);
                else ++n_pruned;
            }
        }
        irred.swap(pruned);
        if (n_pruned == 0) break;
    }

    stats.n_irred_edges = 0;
    for (int x = 0; x < N2; ++x) stats.n_irred_edges += (int)irred[x].size();
    stats.n_irred_edges /= 2;

    // -------------------------------------------------------------------------
    // Step 4: Gentle MDL Dead-End Tip Clipping (Preserving True Branches & SVs!)
    // -------------------------------------------------------------------------
    std::vector<uint8_t> dead_node(N2, 0);
    for (int t = 0; t < Nt; ++t) {
        if (is_contained[t] || templates[t].is_chimeric) {
            dead_node[2 * t] = 1;
            dead_node[2 * t + 1] = 1;
        }
    }

    // Compute median template RLE length for scale-free tip length reference
    std::vector<int> live_lens;
    for (int t = 0; t < Nt; ++t) {
        if (!dead_node[2 * t]) live_lens.push_back((int)templates[t].rle.bases.size());
    }
    int med_L = 5000;
    if (!live_lens.empty()) {
        std::sort(live_lens.begin(), live_lens.end());
        med_L = live_lens[live_lens.size() / 2];
    }

    // Alternating Iterative Dead-End Tip Clipping + Zero-Tuning NB/BIC Residual-Error Bubble Popping!
    // Preserves 100% of diploid (1:1), tetraploid (3:1 AAAB / 2:2 AABB), SV bubbles, and unlinked repeats,
    // while removing 1-6 node dead-end error tips and low-support residual error/indel bubbles!
    for (int outer = 0; outer < 6; ++outer) {
        int changed = 0;

        // Pass A: Iterative Scale-Free Dead-End Tip Clipping (up to 6 nodes, < 2.5 * med_L)
        for (int round = 0; round < 6; ++round) {
            int clipped = 0;
            for (int u = 0; u < N2; ++u) {
                if (dead_node[u]) continue;
                std::vector<Edge> outs;
                for (const auto& e : irred[u]) if (!dead_node[e.to]) outs.push_back(e);
                if (outs.size() < 2) continue;

                struct BrInfo {
                    std::vector<int> nodes;
                    int ext_len = 0;
                    bool is_dead_end = false;
                    double max_ovl = 0;
                };
                std::vector<BrInfo> brs(outs.size());
                int max_ext = 0;
                bool any_non_dead = false;

                for (size_t bi = 0; bi < outs.size(); ++bi) {
                    brs[bi].ext_len = outs[bi].ext;
                    brs[bi].max_ovl = outs[bi].ovl;
                    int cur = outs[bi].to;
                    for (int step = 0; step < 7; ++step) {
                        brs[bi].nodes.push_back(cur);
                        int lo = 0, nxt = -1, nxt_ext = 0;
                        for (const auto& e : irred[cur]) if (!dead_node[e.to]) { ++lo; nxt = e.to; nxt_ext = e.ext; }
                        int li = 0;
                        for (const auto& e : irred[cur ^ 1]) if (!dead_node[e.to]) ++li;
                        if (step > 0 && li > 1) break; // merges back -> bubble, NOT a tip!
                        if (lo == 0) { brs[bi].is_dead_end = true; break; }
                        if (lo > 1) break;
                        brs[bi].ext_len += nxt_ext;
                        cur = nxt;
                    }
                    if (!brs[bi].is_dead_end) any_non_dead = true;
                    if (brs[bi].ext_len > max_ext) max_ext = brs[bi].ext_len;
                }

                for (size_t bi = 0; bi < outs.size(); ++bi) {
                    if (brs[bi].is_dead_end && brs[bi].nodes.size() <= 6 &&
                        brs[bi].ext_len < (int)(2.5 * med_L) &&
                        (any_non_dead || max_ext > brs[bi].ext_len + med_L / 2)) {
                        for (int bn : brs[bi].nodes) {
                            if (!dead_node[bn]) {
                                dead_node[bn] = 1;
                                dead_node[bn ^ 1] = 1;
                                ++clipped;
                            }
                        }
                    }
                }
            }
            changed += clipped;
            if (clipped == 0) break;
        }

        // Pass B: Residual-Error Superbubble Popping via Negative-Binomial Likelihood Ratio
        // For simple bubbles u -> {B_a, B_b} -> w of <= 6 nodes (< 3.0 * med_L),
        // pop the weaker branch when the NB noise model beats the allelic haplotype model by > 0.5*log(ds).
        int popped = 0;
        for (int u = 0; u < N2; ++u) {
            if (dead_node[u]) continue;
            std::vector<Edge> outs;
            for (const auto& e : irred[u]) if (!dead_node[e.to]) outs.push_back(e);
            if (outs.size() < 2) continue;

            struct BubBr {
                std::vector<int> internal;
                int sink = -1;
                int ext_len = 0;
                double mean_depth = 1.0;
                double mean_eps = 0.005;
                int edge_ovl = 0;
            };
            std::vector<BubBr> bbs;
            bbs.reserve(outs.size());

            for (const auto& e0 : outs) {
                BubBr b;
                b.ext_len = e0.ext;
                b.edge_ovl = e0.ovl;
                int cur = e0.to;
                double dsum = 0.0, esum = 0.0;
                int dcnt = 0;
                bool ok = false;
                for (int step = 0; step < 7; ++step) {
                    int li = 0;
                    for (const auto& e : irred[cur ^ 1]) if (!dead_node[e.to]) ++li;
                    if (step > 0 && li >= 2) {
                        b.sink = cur;
                        ok = true;
                        break;
                    }
                    // Also handle 0-internal-node shortcut edge u -> w directly
                    if (step == 0 && li >= 2) {
                        b.sink = cur;
                        ok = true;
                        break;
                    }
                    b.internal.push_back(cur);
                    dsum += phase.hap_depth[cur >> 1];
                    esum += templates[cur >> 1].rle_err_rate;
                    ++dcnt;
                    int lo = 0, nxt = -1, nxt_ext = 0;
                    for (const auto& e : irred[cur]) if (!dead_node[e.to]) { ++lo; nxt = e.to; nxt_ext = e.ext; }
                    if (lo != 1) break;
                    b.ext_len += nxt_ext;
                    if (b.ext_len > (int)(3.0 * med_L)) break;
                    cur = nxt;
                }
                if (ok && b.sink >= 0 && b.sink != u && b.sink != (u ^ 1)) {
                    b.mean_depth = (dcnt > 0) ? (dsum / dcnt) : phase.hap_depth[u >> 1];
                    b.mean_eps = (dcnt > 0) ? (esum / dcnt) : templates[u >> 1].rle_err_rate;
                    bbs.push_back(std::move(b));
                }
            }
            if (bbs.size() < 2) continue;

            // Group branches sharing the exact same sink w
            for (size_t i = 0; i < bbs.size(); ++i) {
                for (size_t j = i + 1; j < bbs.size(); ++j) {
                    if (bbs[i].sink != bbs[j].sink) continue;
                    // Identify stronger vs weaker branch (must have at least 1 internal node to pop!)
                    size_t strong = i, weak = j;
                    if (bbs[j].mean_depth > bbs[i].mean_depth + 1e-6 ||
                        (std::abs(bbs[j].mean_depth - bbs[i].mean_depth) <= 1e-6 && bbs[j].edge_ovl > bbs[i].edge_ovl)) {
                        strong = j; weak = i;
                    }
                    if (bbs[weak].internal.empty()) continue;
                    double ds = bbs[strong].mean_depth;
                    double dw = bbs[weak].mean_depth;
                    double ew = bbs[weak].mean_eps;
                    // Unified Negative-Binomial BIC Bayes factor:
                    // Compare H0 (weak branch is residual sequencing noise, mu0 = max(1.0, (ew + 0.02) * ds))
                    // vs H1 (weak branch is a genuine allelic haplotype, mu1 = ds / max(2, local_ploidy)).
                    int loc_p = std::max({2, phase.k_loc[u >> 1], phase.k_loc[bbs[strong].sink >> 1]});
                    double mu_err = std::clamp(std::max(1.0, (ew + 0.02) * ds), 1.0, 0.22 * std::max(5.0, ds));
                    double mu_hap = std::max(mu_err + 1.5, ds / (double)loc_p);
                    double ll_err = log_nb_pmf(dw, mu_err, 8.0);
                    double ll_hap = log_nb_pmf(dw, mu_hap, 8.0);
                    double bic_pen = 0.5 * std::log(std::max(4.0, ds));
                    if (ds >= 6.0 && (ll_err - ll_hap) > bic_pen) {
                        for (int bn : bbs[weak].internal) {
                            if (!dead_node[bn]) {
                                dead_node[bn] = 1;
                                dead_node[bn ^ 1] = 1;
                                ++popped;
                            }
                        }
                    }
                }
            }
        }
        changed += popped;
        if (changed == 0) break;
    }

    // -------------------------------------------------------------------------
    // Step 5: Compact Maximal Non-Branching Bidirected Unitigs + Exact Circular Cycles!
    // -------------------------------------------------------------------------
    auto live_outs = [&](int x) {
        std::vector<Edge> out;
        for (const auto& e : irred[x]) if (!dead_node[e.to]) out.push_back(e);
        return out;
    };
    auto live_indeg = [&](int x) {
        int d = 0;
        for (const auto& e : irred[x ^ 1]) if (!dead_node[e.to]) ++d;
        return d;
    };

    struct Unitig {
        int id = 0;
        std::vector<int> onodes;     // oriented template vertices
        std::vector<int> ovls;       // RLE overlap between onodes[i] and onodes[i+1]
        bool is_circular = false;
        int wrap_ovl = 0;
        double mean_depth = 1.0;
        int dosage = 1;
        std::string seq;
    };

    std::vector<Unitig> unitigs;
    std::vector<uint8_t> visited(N2, 0);

    auto trace_unitig = [&](int start) {
        Unitig U;
        U.onodes.push_back(start);
        visited[start] = 1;
        visited[start ^ 1] = 1;

        int cur = start;
        while (true) {
            auto outs = live_outs(cur);
            if (outs.size() != 1) break;
            int nxt = outs[0].to;
            int ovl = outs[0].ovl;
            if (nxt == start) {
                U.is_circular = true;
                U.wrap_ovl = ovl;
                break;
            }
            if (nxt == (start ^ 1)) break; // hairpin
            if (visited[nxt]) break;
            if (live_indeg(nxt) != 1) break;
            U.ovls.push_back(ovl);
            U.onodes.push_back(nxt);
            visited[nxt] = 1;
            visited[nxt ^ 1] = 1;
            cur = nxt;
        }

        // Check if single-node self-loop or small 2-node cycle where cur has a direct edge to start
        if (!U.is_circular && U.onodes.size() >= 2) {
            auto outs = live_outs(cur);
            for (const auto& e : outs) {
                if (e.to == start && live_indeg(start) == 1 && outs.size() == 1) {
                    U.is_circular = true;
                    U.wrap_ovl = e.ovl;
                    break;
                }
            }
        }
        U.id = (int)unitigs.size();
        unitigs.push_back(std::move(U));
    };

    // Pass A: all non-1-in-1-out start nodes (deterministic canonical order)
    for (int x = 0; x < N2; ++x) {
        if (dead_node[x] || visited[x]) continue;
        int ind = live_indeg(x);
        bool is_start = (ind != 1);
        if (!is_start && ind == 1) {
            int pred = -1;
            for (const auto& e : irred[x ^ 1]) if (!dead_node[e.to]) pred = e.to ^ 1;
            if (pred >= 0 && live_outs(pred).size() != 1) is_start = true;
        }
        if (is_start) trace_unitig(x);
    }
    // Pass B: pure circular cycles (every vertex has in-deg 1 and out-deg 1)
    for (int x = 0; x < N2; ++x) {
        if (dead_node[x] || visited[x]) continue;
        trace_unitig(x);
    }

    // Precompute reverse-complement denoised RLE sequences for fast stitching
    std::vector<RLESeq> denoised_rc_rle(Nt);
    for (int t = 0; t < Nt; ++t) denoised_rc_rle[t] = rle_revcomp(phase.denoised_rle[t]);

    // Stitch every unitig sequence and compute its local depth
    for (auto& U : unitigs) {
        U.seq = stitch_rle_chain(U.onodes, U.ovls, phase.denoised_rle, denoised_rc_rle, templates, U.is_circular, U.wrap_ovl);
        double dsum = 0.0;
        for (int nd : U.onodes) {
            int tid = nd >> 1;
            dsum += templates[tid].is_superread ? templates[tid].weight : phase.hap_depth[tid];
        }
        U.mean_depth = dsum / std::max<size_t>(1, U.onodes.size());
    }

    // -------------------------------------------------------------------------
    // Step 6: Build Unitig Graph & Resolve Mate-Pair Bridged Repeats/Bubbles (Short PE!)
    // -------------------------------------------------------------------------
    int Nu = (int)unitigs.size();
    // Map oriented template node -> (oriented unitig node, is_start, is_end, approx_offset_in_unitig)
    struct NodeToU {
        int u_orient = -1; // 2*uid + strand
        int approx_off = 0;
    };
    std::vector<NodeToU> node_to_u(N2);
    for (int uid = 0; uid < Nu; ++uid) {
        const auto& U = unitigs[uid];
        int acc = 0;
        int Lseq = (int)U.seq.size();
        for (size_t i = 0; i < U.onodes.size(); ++i) {
            int nd = U.onodes[i];
            int tlen = (int)templates[nd >> 1].seq.size();
            node_to_u[nd] = {2 * uid, acc};
            node_to_u[nd ^ 1] = {2 * uid + 1, std::max(0, Lseq - acc - tlen)};
            if (i < U.ovls.size()) {
                int step = std::max(1, tlen - (int)(U.ovls[i] * 1.33));
                acc += step;
            }
        }
    }

    // Unitig-level adjacency (2*Nu oriented unitig vertices)
    struct UEdge {
        int to;
        int ovl_rle;
    };
    std::vector<std::vector<UEdge>> u_adj(2 * Nu);
    for (int uid = 0; uid < Nu; ++uid) {
        if (unitigs[uid].is_circular) continue;
        // Forward end of uid (2*uid) -> last template's outgoing edges
        int last_f = unitigs[uid].onodes.back();
        for (const auto& e : live_outs(last_f)) {
            int to_u = node_to_u[e.to].u_orient;
            if (to_u >= 0 && to_u != 2 * uid && to_u != (2 * uid + 1)) {
                u_adj[2 * uid].push_back({to_u, e.ovl});
            }
        }
        // Reverse end of uid (2*uid + 1) -> first template's reverse twin outgoing edges
        int last_r = unitigs[uid].onodes.front() ^ 1;
        for (const auto& e : live_outs(last_r)) {
            int to_u = node_to_u[e.to].u_orient;
            if (to_u >= 0 && to_u != 2 * uid && to_u != (2 * uid + 1)) {
                u_adj[2 * uid + 1].push_back({to_u, e.ovl});
            }
        }
    }
    // Deduplicate unitig edges
    for (int ux = 0; ux < 2 * Nu; ++ux) {
        std::sort(u_adj[ux].begin(), u_adj[ux].end(), [](const UEdge& a, const UEdge& b) {
            return a.to < b.to || (a.to == b.to && a.ovl_rle > b.ovl_rle);
        });
        std::vector<UEdge> ded;
        for (const auto& e : u_adj[ux]) if (ded.empty() || ded.back().to != e.to) ded.push_back(e);
        u_adj[ux] = std::move(ded);
    }

    // If mate-pair hyperedges exist (paired-end short reads!), resolve 2-in/2-out short repeats & het-touch bridges!
    std::vector<uint8_t> u_consumed(Nu, 0);
    std::vector<Unitig> resolved_unitigs;

    if (!mate_edges.empty() && Nu > 1) {
        // Count directed concordant mate-pair links between oriented unitigs (ua -> ub)
        // A mate pair with read1 near the END of ua and read2 near the START of ub (pointing inward!) supports ua -> ub!
        std::unordered_map<uint64_t, int> mate_link_cnt;
        auto pair_key = [](int a, int b) -> uint64_t {
            return ((uint64_t)(uint32_t)a << 32) | (uint64_t)(uint32_t)b;
        };
        double max_span = est_insert_mean + 3.5 * est_insert_std;

        for (const auto& me : mate_edges) {
            if (me.u < 0 || me.u >= Nt || me.v < 0 || me.v >= Nt) continue;
            // Map me.u (oriented as read1) and me.v (oriented as read2) to oriented unitigs
            auto mu_pos = node_to_u[2 * me.u];
            auto mv_pos = node_to_u[2 * me.v];
            if (mu_pos.u_orient < 0 || mv_pos.u_orient < 0) continue;

            // Check both orientations of the DNA fragment (read1 -> read2 and read2 -> read1)
            // On template u, read1 is at offset me.off_u with strand me.dir_u.
            // In unitig ua = mu_pos.u_orient (strand su = ua & 1):
            // If su == 0: read1 offset is mu_pos.approx_off + me.off_u, strand on ua is me.dir_u.
            // If su == 1: read1 offset is len(ua) - (mu_pos.approx_off + me.off_u), strand on ua is !me.dir_u.
            int uid_u = mu_pos.u_orient >> 1;
            int uid_v = mv_pos.u_orient >> 1;
            if (uid_u == uid_v) continue;

            int Lu_seq = (int)unitigs[uid_u].seq.size();
            int Lv_seq = (int)unitigs[uid_v].seq.size();

            // Position & direction of read1 on canonical unitig (uid_u, +)
            bool su = (mu_pos.u_orient & 1) != 0;
            int pos1 = su ? (Lu_seq - mu_pos.approx_off - me.off_u) : (mu_pos.approx_off + me.off_u);
            bool d1 = (me.dir_u != su);

            bool sv = (mv_pos.u_orient & 1) != 0;
            int pos2 = sv ? (Lv_seq - mv_pos.approx_off - me.off_v) : (mv_pos.approx_off + me.off_v);
            bool d2 = (me.dir_v != sv);

            // Relative orientation rule: on DNA, read1 and read2 have `same_strand` relation.
            // When read1 points forward (toward right end of ua) and read2 points backward (toward left end of ub),
            // let's orient ua so read1 is near ua's RIGHT end, and orient ub so read2 is near ub's LEFT end!
            // Try all 4 oriented pairs (ua, ub) of (uid_u, uid_v):
            for (int ou = 0; ou < 2; ++ou) {
                int dist_to_end_u = (ou == 0) ? (Lu_seq - pos1) : pos1;
                if (dist_to_end_u < 0 || dist_to_end_u > max_span) continue;
                bool d1_o = (ou == 0) ? d1 : !d1;
                for (int ov = 0; ov < 2; ++ov) {
                    int dist_from_start_v = (ov == 0) ? pos2 : (Lv_seq - pos2);
                    if (dist_from_start_v < 0 || dist_from_start_v > max_span) continue;
                    if (dist_to_end_u + dist_from_start_v > max_span) continue;
                    bool d2_o = (ov == 0) ? d2 : !d2;
                    // On the joined contig ua -> ub, read1 and read2 must satisfy expected relative orientation!
                    if ((d1_o == d2_o) == me.same_strand) {
                        int ua = 2 * uid_u + ou;
                        int ub = 2 * uid_v + ov;
                        mate_link_cnt[pair_key(ua, ub)]++;
                        mate_link_cnt[pair_key(ub ^ 1, ua ^ 1)]++;
                    }
                }
            }
        }

        // Iteratively unwind short repeat/homozygous bridge unitigs R (len < max_span) with 2-in/2-out
        // when mate-pair links decisively pick a 1-to-1 pairing (in0->out0 & in1->out1 vs swapped)!
        std::vector<std::vector<UEdge>> cur_adj = u_adj;
        auto get_in = [&](int ux) {
            std::vector<UEdge> ins;
            for (const auto& e : cur_adj[ux ^ 1]) ins.push_back({e.to ^ 1, e.ovl_rle});
            return ins;
        };

        // Mark resolved pairs (in_u -> R -> out_u) as direct bridge decisions
        struct ResolvedBridge {
            int in_u;
            int mid_u;
            int out_u;
            int ovl1;
            int ovl2;
        };
        std::vector<ResolvedBridge> bridges;
        std::vector<uint8_t> is_bridge_mid(Nu, 0);

        for (int r_uid = 0; r_uid < Nu; ++r_uid) {
            if (unitigs[r_uid].is_circular) continue;
            if ((int)unitigs[r_uid].seq.size() > (int)max_span) continue;
            int R = 2 * r_uid;
            auto ins = get_in(R);
            auto outs = cur_adj[R];
            if (ins.size() != 2 || outs.size() != 2) continue;
            // Ensure distinct flanking unitigs (not self-loops)
            if ((ins[0].to >> 1) == r_uid || (ins[1].to >> 1) == r_uid ||
                (outs[0].to >> 1) == r_uid || (outs[1].to >> 1) == r_uid) continue;

            int i0 = ins[0].to, i1 = ins[1].to;
            int o0 = outs[0].to, o1 = outs[1].to;
            int c00 = mate_link_cnt[pair_key(i0, o0)];
            int c11 = mate_link_cnt[pair_key(i1, o1)];
            int c01 = mate_link_cnt[pair_key(i0, o1)];
            int c10 = mate_link_cnt[pair_key(i1, o0)];

            int diag1 = c00 + c11;
            int diag2 = c01 + c10;
            // Mate-pair support threshold: winning pairing needs >= 3 mates and >= 4x more mates than losing pairing!
            if (diag1 >= 3 && diag1 >= 4 * std::max(1, diag2) && (c00 >= 1 || c11 >= 1)) {
                bridges.push_back({i0, R, o0, ins[0].ovl_rle, outs[0].ovl_rle});
                bridges.push_back({i1, R, o1, ins[1].ovl_rle, outs[1].ovl_rle});
                is_bridge_mid[r_uid] = 1;
                stats.n_mate_resolved++;
            } else if (diag2 >= 3 && diag2 >= 4 * std::max(1, diag1) && (c01 >= 1 || c10 >= 1)) {
                bridges.push_back({i0, R, o1, ins[0].ovl_rle, outs[1].ovl_rle});
                bridges.push_back({i1, R, o0, ins[1].ovl_rle, outs[0].ovl_rle});
                is_bridge_mid[r_uid] = 1;
                stats.n_mate_resolved++;
            }
        }

        if (!bridges.empty()) {
            // Build next/prev pointer map over non-bridge unitigs for clean linear/circular path assembly!
            std::unordered_map<int, std::tuple<int, int, int, int>> nxt_map; // in_u -> (mid_u, out_u, ovl1, ovl2)
            std::unordered_map<int, int> prev_map;
            for (const auto& b : bridges) {
                if (nxt_map.count(b.in_u) || prev_map.count(b.out_u)) continue;
                nxt_map[b.in_u] = {b.mid_u, b.out_u, b.ovl1, b.ovl2};
                prev_map[b.out_u] = b.in_u;
                // Add exact twin!
                int r_in = b.out_u ^ 1;
                int r_mid = b.mid_u ^ 1;
                int r_out = b.in_u ^ 1;
                if (!nxt_map.count(r_in) && !prev_map.count(r_out)) {
                    nxt_map[r_in] = {r_mid, r_out, b.ovl2, b.ovl1};
                    prev_map[r_out] = r_in;
                }
            }

            // Also include unambiguous 1-to-1 edges between non-bridge unitigs? (Already compacted into unitigs!)
            std::vector<uint8_t> vis_u(Nu, 0);
            auto emit_chained_unitig = [&](int start_ou) {
                std::vector<int> chain_onodes;
                std::vector<int> chain_ovls;
                bool is_circ = false;
                int wrap_o = 0;

                auto append_u = [&](int ou, int ovl_in) {
                    int uid = ou >> 1;
                    bool rev = (ou & 1) != 0;
                    const auto& U = unitigs[uid];
                    if (!chain_onodes.empty()) chain_ovls.push_back(ovl_in);
                    if (!rev) {
                        for (size_t k = 0; k < U.onodes.size(); ++k) {
                            if (k > 0) chain_ovls.push_back(U.ovls[k - 1]);
                            chain_onodes.push_back(U.onodes[k]);
                        }
                    } else {
                        for (int k = (int)U.onodes.size() - 1; k >= 0; --k) {
                            if (k < (int)U.onodes.size() - 1) chain_ovls.push_back(U.ovls[k]);
                            chain_onodes.push_back(U.onodes[k] ^ 1);
                        }
                    }
                };

                int cur = start_ou;
                append_u(cur, 0);
                vis_u[cur >> 1] = 1;
                while (nxt_map.count(cur)) {
                    auto [mid, nxt, ovl1, ovl2] = nxt_map[cur];
                    append_u(mid, ovl1);
                    if (nxt == start_ou) {
                        is_circ = true;
                        wrap_o = ovl2;
                        break;
                    }
                    if (vis_u[nxt >> 1]) break;
                    append_u(nxt, ovl2);
                    vis_u[nxt >> 1] = 1;
                    cur = nxt;
                }

                Unitig nu;
                nu.onodes = std::move(chain_onodes);
                nu.ovls = std::move(chain_ovls);
                nu.is_circular = is_circ;
                nu.wrap_ovl = wrap_o;
                nu.seq = stitch_rle_chain(nu.onodes, nu.ovls, phase.denoised_rle, denoised_rc_rle, templates, nu.is_circular, nu.wrap_ovl);
                nu.mean_depth = unitigs[start_ou >> 1].mean_depth;
                resolved_unitigs.push_back(std::move(nu));
            };

            // Pass 1: start from chain heads (in nxt_map but not in prev_map)
            for (int uid = 0; uid < Nu; ++uid) {
                if (is_bridge_mid[uid] || vis_u[uid]) continue;
                for (int s = 0; s < 2; ++s) {
                    int ou = 2 * uid + s;
                    if (nxt_map.count(ou) && !prev_map.count(ou)) {
                        emit_chained_unitig(ou);
                        break;
                    }
                }
            }
            // Pass 2: pure circular resolved chains
            for (int uid = 0; uid < Nu; ++uid) {
                if (is_bridge_mid[uid] || vis_u[uid]) continue;
                if (nxt_map.count(2 * uid)) {
                    emit_chained_unitig(2 * uid);
                }
            }
            // Pass 3: remaining untouched unitigs
            for (int uid = 0; uid < Nu; ++uid) {
                if (is_bridge_mid[uid] || vis_u[uid]) continue;
                resolved_unitigs.push_back(unitigs[uid]);
            }
            unitigs = std::move(resolved_unitigs);
            Nu = (int)unitigs.size();
        }

        // Round 2+: Unambiguous Mate-Pair Direct Bridging & Overlap Closure across short coverage gaps / resolved ends!
        // Only merges oriented dead-end (ua -> ub) when >= 5 concordant mates support ua->ub,
        // it accounts for >= 85% of all outgoing mates from ua and incoming mates to ub, and there is no ambiguity!
        for (int scaf_round = 0; scaf_round < 5; ++scaf_round) {
            // Re-index template -> current unitig
            std::vector<NodeToU> cur_n2u(N2);
            for (int uid = 0; uid < Nu; ++uid) {
                const auto& U = unitigs[uid];
                int acc = 0;
                int Lseq = (int)U.seq.size();
                for (size_t i = 0; i < U.onodes.size(); ++i) {
                    int nd = U.onodes[i];
                    int tlen = (int)templates[nd >> 1].seq.size();
                    cur_n2u[nd] = {2 * uid, acc};
                    cur_n2u[nd ^ 1] = {2 * uid + 1, std::max(0, Lseq - acc - tlen)};
                    if (i < U.ovls.size()) acc += std::max(1, tlen - (int)(U.ovls[i] * 1.33));
                }
            }

            std::unordered_map<uint64_t, int> link_cnt;
            std::unordered_map<uint64_t, double> link_gap_sum;
            std::vector<int> out_tot(2 * Nu, 0), in_tot(2 * Nu, 0);
            for (const auto& me : mate_edges) {
                if (me.u < 0 || me.u >= Nt || me.v < 0 || me.v >= Nt) continue;
                auto mu_p = cur_n2u[2 * me.u];
                auto mv_p = cur_n2u[2 * me.v];
                if (mu_p.u_orient < 0 || mv_p.u_orient < 0) continue;
                int uid_u = mu_p.u_orient >> 1, uid_v = mv_p.u_orient >> 1;
                if (uid_u == uid_v || unitigs[uid_u].is_circular || unitigs[uid_v].is_circular) continue;
                int Lu_seq = (int)unitigs[uid_u].seq.size();
                int Lv_seq = (int)unitigs[uid_v].seq.size();
                bool su = (mu_p.u_orient & 1) != 0;
                int pos1 = su ? (Lu_seq - mu_p.approx_off - me.off_u) : (mu_p.approx_off + me.off_u);
                bool d1 = (me.dir_u != su);
                bool sv = (mv_p.u_orient & 1) != 0;
                int pos2 = sv ? (Lv_seq - mv_p.approx_off - me.off_v) : (mv_p.approx_off + me.off_v);
                bool d2 = (me.dir_v != sv);

                for (int ou = 0; ou < 2; ++ou) {
                    int de_u = (ou == 0) ? (Lu_seq - pos1) : pos1;
                    if (de_u < 0 || de_u > max_span) continue;
                    bool d1_o = (ou == 0) ? d1 : !d1;
                    for (int ov = 0; ov < 2; ++ov) {
                        int ds_v = (ov == 0) ? pos2 : (Lv_seq - pos2);
                        if (ds_v < 0 || ds_v > max_span || de_u + ds_v > max_span) continue;
                        bool d2_o = (ov == 0) ? d2 : !d2;
                        if ((d1_o == d2_o) == me.same_strand) {
                            int ua = 2 * uid_u + ou, ub = 2 * uid_v + ov;
                            double est_gap = est_insert_mean - (double)(de_u + ds_v);
                            link_cnt[pair_key(ua, ub)]++;
                            link_gap_sum[pair_key(ua, ub)] += est_gap;
                            out_tot[ua]++;
                            in_tot[ub]++;
                            link_cnt[pair_key(ub ^ 1, ua ^ 1)]++;
                            link_gap_sum[pair_key(ub ^ 1, ua ^ 1)] += est_gap;
                            out_tot[ub ^ 1]++;
                            in_tot[ua ^ 1]++;
                        }
                    }
                }
            }

            // Pick mutually-best unambiguous mate links (cnt >= 5, >= 85% of both ua's out and ub's in!)
            std::vector<int> best_next(2 * Nu, -1), best_prev(2 * Nu, -1);
            std::vector<int> best_next_cnt(2 * Nu, 0), best_prev_cnt(2 * Nu, 0);
            for (const auto& kv : link_cnt) {
                int ua = (int)(kv.first >> 32);
                int ub = (int)(kv.first & 0xFFFFFFFFu);
                int c = kv.second;
                if (c > best_next_cnt[ua] || (c == best_next_cnt[ua] && ub < best_next[ua])) {
                    best_next_cnt[ua] = c; best_next[ua] = ub;
                }
                if (c > best_prev_cnt[ub] || (c == best_prev_cnt[ub] && ua < best_prev[ub])) {
                    best_prev_cnt[ub] = c; best_prev[ub] = ua;
                }
            }

            std::unordered_map<int, int> merge_nxt, merge_prv;
            for (int ua = 0; ua < 2 * Nu; ++ua) {
                int ub = best_next[ua];
                if (ub < 0 || (ua >> 1) == (ub >> 1)) continue;
                int c = best_next_cnt[ua];
                if (c < 5) continue;
                if (best_prev[ub] != ua) continue;
                if ((double)c < 0.85 * (double)out_tot[ua] || (double)c < 0.85 * (double)in_tot[ub]) continue;
                // Only merge if ends share an exact overlap >= 8 bp (gap-free!) OR clean small gap <= 250 bp
                // Never merge if implied gap is absurdly negative (< -200) unless exact overlap confirms!
                double mgap = link_gap_sum[pair_key(ua, ub)] / (double)c;
                if (mgap < -300.0 || mgap > 250.0) continue;
                if (merge_nxt.count(ua) || merge_prv.count(ub)) continue;
                // Check twin doesn't conflict
                if (merge_nxt.count(ub ^ 1) || merge_prv.count(ua ^ 1)) continue;
                merge_nxt[ua] = ub;
                merge_prv[ub] = ua;
                merge_nxt[ub ^ 1] = ua ^ 1;
                merge_prv[ua ^ 1] = ub ^ 1;
            }
            if (merge_nxt.empty()) break;

            // Stitch unambiguous mate-bridged chains (closing short overlaps 8..160bp seamlessly!)
            std::vector<uint8_t> vis_s(Nu, 0);
            std::vector<Unitig> next_unitigs;
            auto get_orient_seq = [&](int ou) {
                return (ou & 1) ? revcomp(unitigs[ou >> 1].seq) : unitigs[ou >> 1].seq;
            };
            auto build_scaf = [&](int start_ou) {
                Unitig su;
                std::string s = get_orient_seq(start_ou);
                auto add_nodes = [&](int ou) {
                    const auto& U = unitigs[ou >> 1];
                    if ((ou & 1) == 0) {
                        for (int nd : U.onodes) su.onodes.push_back(nd);
                    } else {
                        for (int k = (int)U.onodes.size() - 1; k >= 0; --k) su.onodes.push_back(U.onodes[k] ^ 1);
                    }
                };
                add_nodes(start_ou);
                su.mean_depth = unitigs[start_ou >> 1].mean_depth;
                vis_s[start_ou >> 1] = 1;
                int cur = start_ou;
                while (merge_nxt.count(cur)) {
                    int nxt = merge_nxt[cur];
                    if (nxt == start_ou) {
                        // Circular closure via mate pairs! Check exact suffix-prefix overlap
                        int max_o = std::min((int)s.size() / 2, 180);
                        int found_o = 0;
                        for (int o = max_o; o >= 12; --o) {
                            if (s.compare(s.size() - o, o, s, 0, o) == 0) { found_o = o; break; }
                        }
                        if (found_o > 0) s.resize(s.size() - found_o);
                        su.is_circular = true;
                        break;
                    }
                    if (vis_s[nxt >> 1]) break;
                    std::string ns = get_orient_seq(nxt);
                    // Search for exact suffix-prefix overlap between s and ns (160 down to 10 bp)
                    int max_o = std::min({(int)s.size() - 1, (int)ns.size() - 1, 180});
                    int found_o = 0;
                    for (int o = max_o; o >= 10; --o) {
                        if (s.compare(s.size() - o, o, ns, 0, o) == 0) { found_o = o; break; }
                    }
                    if (found_o > 0) {
                        s.append(ns, found_o, std::string::npos);
                    } else {
                        // Only merge without exact overlap if gap > 0 (tiny coverage gap bridged by >= 5 mates)
                        double mgap = link_gap_sum[pair_key(cur, nxt)] / std::max(1, link_cnt[pair_key(cur, nxt)]);
                        int ng = std::clamp((int)std::llround(mgap), 10, 200);
                        s.append((size_t)ng, 'N');
                        s.append(ns);
                    }
                    add_nodes(nxt);
                    vis_s[nxt >> 1] = 1;
                    cur = nxt;
                    stats.n_mate_resolved++;
                }
                su.seq = std::move(s);
                next_unitigs.push_back(std::move(su));
            };

            for (int uid = 0; uid < Nu; ++uid) {
                if (vis_s[uid]) continue;
                for (int s = 0; s < 2; ++s) {
                    int ou = 2 * uid + s;
                    if (merge_nxt.count(ou) && !merge_prv.count(ou)) { build_scaf(ou); break; }
                }
            }
            for (int uid = 0; uid < Nu; ++uid) {
                if (vis_s[uid]) continue;
                if (merge_nxt.count(2 * uid)) build_scaf(2 * uid);
            }
            for (int uid = 0; uid < Nu; ++uid) {
                if (vis_s[uid]) continue;
                next_unitigs.push_back(std::move(unitigs[uid]));
            }
            unitigs = std::move(next_unitigs);
            Nu = (int)unitigs.size();
        }
    }

    // -------------------------------------------------------------------------
    // Step 6.5: Ploidy-Aware Unitig-Level Closed Ultrabubble & Triangle-Bubble Chain Traversal!
    // - Handles BOTH symmetric 2-arm bubbles (ou -> {oa, ob} -> ow) AND triangle bubbles (ou -> {oa, ow}, oa -> ow)
    // - Ploidy-aware: if the bubble has phased K_loc >= 2 reads & balanced diploid depth, unzips BOTH haplotypes
    //   (H0-A1-H1-A2-... and H0-B1-H1-B2-...); if haploid (K_loc == 1 residual bubble), collapses cleanly to 1
    //   primary path (prevents duplicating haploid chromosomes while closing residual breaks)
    // - Strictly zero-chimera: ONLY traverses closed reconverging bubbles (never unlinked repeats whose branches do not reconverge)
    // -------------------------------------------------------------------------
    if (Nu >= 3 && mate_edges.empty()) {
        // Compute per-unitig fraction of phased (K_loc >= 2) templates
        std::vector<double> u_phased_frac(Nu, 0.0);
        for (int uid = 0; uid < Nu; ++uid) {
            if (unitigs[uid].onodes.empty()) continue;
            int ph = 0;
            for (int nd : unitigs[uid].onodes) if (phase.k_loc[nd >> 1] >= 2) ++ph;
            u_phased_frac[uid] = (double)ph / (double)unitigs[uid].onodes.size();
        }

        std::unordered_map<int, int> head_to_ou;
        head_to_ou.reserve((size_t)Nu * 2 + 16);
        for (int uid = 0; uid < Nu; ++uid) {
            if (unitigs[uid].onodes.empty() || unitigs[uid].is_circular) continue;
            head_to_ou[unitigs[uid].onodes.front()] = 2 * uid;
            head_to_ou[unitigs[uid].onodes.back() ^ 1] = 2 * uid + 1;
        }

        struct UEdge { int to_ou; int ovl_rle; };
        std::vector<std::vector<UEdge>> u_adj((size_t)Nu * 2);
        for (int uid = 0; uid < Nu; ++uid) {
            if (unitigs[uid].onodes.empty() || unitigs[uid].is_circular) continue;
            for (int dir = 0; dir < 2; ++dir) {
                int ou = 2 * uid + dir;
                int tail_nd = (dir == 0) ? unitigs[uid].onodes.back() : (unitigs[uid].onodes.front() ^ 1);
                for (const auto& e : live_outs(tail_nd)) {
                    auto it = head_to_ou.find(e.to);
                    if (it != head_to_ou.end() && (it->second >> 1) != uid) {
                        u_adj[ou].push_back({it->second, e.ovl});
                    }
                }
                std::sort(u_adj[ou].begin(), u_adj[ou].end(), [](const UEdge& a, const UEdge& b) {
                    if (a.to_ou != b.to_ou) return a.to_ou < b.to_ou;
                    return a.ovl_rle > b.ovl_rle;
                });
                u_adj[ou].erase(std::unique(u_adj[ou].begin(), u_adj[ou].end(),
                    [](const UEdge& a, const UEdge& b) { return a.to_ou == b.to_ou; }), u_adj[ou].end());
            }
        }

        auto get_ou_seq = [&](int ou) -> std::string {
            return (ou & 1) ? revcomp(unitigs[ou >> 1].seq) : unitigs[ou >> 1].seq;
        };

        auto stitch_unitig_pair = [&](std::string& acc, const std::string& nxt, int est_rle_ovl) {
            if (acc.empty()) { acc = nxt; return; }
            if (nxt.empty()) return;
            int La = (int)acc.size(), Lb = (int)nxt.size();
            int max_ov = std::max(1, std::min(La, Lb) - 1);
            int est_bp = std::clamp((int)(est_rle_ovl * 1.35), std::min(20, max_ov), max_ov);
            int K = 21;
            int best_cut = -1, best_start = -1, best_err = 1e9;
            int rad = std::max(500, est_bp / 2);
            double fracs[5] = {0.5, 0.3, 0.7, 0.15, 0.85};
            for (double fr : fracs) {
                int pb = std::clamp((int)(fr * est_bp), 0, std::max(0, Lb - K));
                if (pb + K > Lb) continue;
                int exp_pa = La - est_bp + pb;
                int lo = std::max(0, exp_pa - rad);
                int hi = std::min(La - K, exp_pa + rad);
                const char* needle = nxt.data() + pb;
                for (int pa = lo; pa <= hi; ++pa) {
                    if (std::memcmp(acc.data() + pa, needle, (size_t)K) == 0) {
                        int d = std::abs(pa - exp_pa);
                        if (d < best_err) { best_err = d; best_cut = pa; best_start = pb; }
                    }
                }
                if (best_cut >= 0) break;
            }
            if (best_cut >= 0) {
                acc.resize((size_t)best_cut);
                acc.append(nxt, (size_t)best_start, std::string::npos);
            } else {
                int trim = std::min(est_bp, Lb);
                acc.append(nxt, (size_t)trim, std::string::npos);
            }
        };

        // Detect closed 2-way ultrabubbles AND triangle bubbles:
        // Type 0 (symmetric): ou -> {oa, ob} -> ow (ob >= 0)
        // Type 1 (triangle):  ou -> {oa, ow} and oa -> ow (ob == -1, direct edge ou -> ow acts as 2nd arm!)
        struct UltraBubble {
            int ou;
            int oa;         // primary/first arm (>= 0)
            int ob;         // second arm (>= 0 for symmetric, -1 for direct triangle edge ou -> ow)
            int ow;         // sink oriented unitig
            int ovl_ua, ovl_ub;
            int ovl_aw, ovl_bw;
            bool is_diploid; // true => unzip both haplotypes; false => collapse haploid residual bubble to primary!
        };
        std::unordered_map<int, UltraBubble> bub_from;
        std::unordered_set<int> bub_sinks;
        std::unordered_set<int> bub_arm_uids;

        for (int ou = 0; ou < 2 * Nu; ++ou) {
            if (u_adj[ou].size() != 2) continue;
            int e0_to = u_adj[ou][0].to_ou, e0_ov = u_adj[ou][0].ovl_rle;
            int e1_to = u_adj[ou][1].to_ou, e1_ov = u_adj[ou][1].ovl_rle;
            int u0 = e0_to >> 1, u1 = e1_to >> 1, us = ou >> 1;
            if (u0 == u1 || u0 == us || u1 == us) continue;

            // Check Type 0: symmetric bubble ou -> {e0_to, e1_to} -> ow
            if (u_adj[e0_to].size() == 1 && u_adj[e1_to].size() == 1 &&
                u_adj[e0_to ^ 1].size() == 1 && u_adj[e1_to ^ 1].size() == 1 &&
                u_adj[e0_to][0].to_ou == u_adj[e1_to][0].to_ou &&
                u_adj[e0_to ^ 1][0].to_ou == (ou ^ 1) && u_adj[e1_to ^ 1][0].to_ou == (ou ^ 1))
            {
                int ow = u_adj[e0_to][0].to_ou;
                int ut = ow >> 1;
                if (ut != us && ut != u0 && ut != u1 && u_adj[ow ^ 1].size() == 2) {
                    int oa = e0_to, ob = e1_to;
                    int ovl_ua = e0_ov, ovl_ub = e1_ov;
                    int ovl_aw = u_adj[e0_to][0].ovl_rle, ovl_bw = u_adj[e1_to][0].ovl_rle;
                    // Decide diploid vs haploid residual bubble strictly from Bethe-Potts K_loc & depth!
                    double da = unitigs[oa >> 1].mean_depth, db = unitigs[ob >> 1].mean_depth;
                    double ds = unitigs[us].mean_depth, dt_w = unitigs[ut].mean_depth;
                    bool has_k2 = (u_phased_frac[oa >> 1] >= 0.25 || u_phased_frac[ob >> 1] >= 0.25 ||
                                   u_phased_frac[us] >= 0.25 || u_phased_frac[ut] >= 0.25);
                    bool balanced = (std::min(da, db) >= 4.0 && std::min(da, db) >= 0.30 * std::max(da, db));
                    bool dip_drop = (std::max(ds, dt_w) >= 1.35 * std::min(da, db));
                    bool is_dip = has_k2 && balanced && dip_drop;

                    if (is_dip) {
                        // Canonical sequence ordering for bit-exact invariance
                        if (get_ou_seq(ob) < get_ou_seq(oa)) {
                            std::swap(oa, ob); std::swap(ovl_ua, ovl_ub); std::swap(ovl_aw, ovl_bw);
                        }
                    } else {
                        // Put higher-depth primary arm first so haploid collapse keeps the true backbone!
                        if (db > da + 1e-6 || (std::abs(db - da) <= 1e-6 && get_ou_seq(ob) < get_ou_seq(oa))) {
                            std::swap(oa, ob); std::swap(ovl_ua, ovl_ub); std::swap(ovl_aw, ovl_bw);
                        }
                    }
                    bub_from[ou] = {ou, oa, ob, ow, ovl_ua, ovl_ub, ovl_aw, ovl_bw, is_dip};
                    bub_sinks.insert(ow);
                    bub_arm_uids.insert(oa >> 1);
                    bub_arm_uids.insert(ob >> 1);
                    continue;
                }
            }

            // Check Type 1: triangle bubble ou -> {oa, ow} where oa -> ow (shortcut edge!)
            for (int sw = 0; sw < 2; ++sw) {
                int oa = (sw == 0) ? e0_to : e1_to;
                int ow = (sw == 0) ? e1_to : e0_to;
                int ov_ua = (sw == 0) ? e0_ov : e1_ov;
                int ov_uw = (sw == 0) ? e1_ov : e0_ov;
                if (u_adj[oa].size() == 1 && u_adj[oa][0].to_ou == ow &&
                    u_adj[oa ^ 1].size() == 1 && u_adj[oa ^ 1][0].to_ou == (ou ^ 1) &&
                    u_adj[ow ^ 1].size() == 2)
                {
                    int ua = oa >> 1, ut = ow >> 1;
                    double da = unitigs[ua].mean_depth;
                    double ds = std::max(unitigs[us].mean_depth, unitigs[ut].mean_depth);
                    // Only treat triangle as diploid if alt arm is genuinely phased & >= 30% of flanking depth
                    bool is_dip = (u_phased_frac[ua] >= 0.30 && da >= 5.0 && da >= 0.30 * ds && ds >= 1.4 * da);
                    bub_from[ou] = {ou, oa, -1, ow, ov_ua, ov_uw, u_adj[oa][0].ovl_rle, 0, is_dip};
                    bub_sinks.insert(ow);
                    bub_arm_uids.insert(ua);
                    break;
                }
            }
        }

        if (!bub_from.empty()) {
            std::vector<uint8_t> used_u(Nu, 0);
            std::vector<Unitig> phased_unitigs;
            int n_bub_zipped = 0;

            for (int uid = 0; uid < Nu; ++uid) {
                if (used_u[uid] || bub_arm_uids.count(uid)) continue;
                int start_ou = -1;
                for (int dir = 0; dir < 2; ++dir) {
                    int ou = 2 * uid + dir;
                    if (bub_from.count(ou) && !bub_sinks.count(ou)) { start_ou = ou; break; }
                }
                if (start_ou < 0) continue;

                std::string hap1_seq = get_ou_seq(start_ou);
                std::string hap2_seq = hap1_seq;
                bool chain_is_diploid = false;
                Unitig u_h1, u_h2;
                auto append_ou_nodes = [&](Unitig& dst, int ou_id) {
                    const auto& src = unitigs[ou_id >> 1].onodes;
                    if ((ou_id & 1) == 0) {
                        for (int nd : src) dst.onodes.push_back(nd);
                    } else {
                        for (int k = (int)src.size() - 1; k >= 0; --k) dst.onodes.push_back(src[k] ^ 1);
                    }
                };
                append_ou_nodes(u_h1, start_ou);
                append_ou_nodes(u_h2, start_ou);
                double d_sum1 = unitigs[start_ou >> 1].mean_depth;
                double d_sum2 = d_sum1;
                int d_cnt = 1;
                used_u[start_ou >> 1] = 1;

                int cur_ou = start_ou;
                while (true) {
                    auto bit = bub_from.find(cur_ou);
                    if (bit != bub_from.end()) {
                        const auto& B = bit->second;
                        if (used_u[B.oa >> 1] || used_u[B.ow >> 1]) break;
                        if (B.ob >= 0 && used_u[B.ob >> 1]) break;
                        used_u[B.oa >> 1] = 1;
                        if (B.ob >= 0) used_u[B.ob >> 1] = 1;
                        used_u[B.ow >> 1] = 1;

                        if (B.is_diploid) {
                            chain_is_diploid = true;
                            stitch_unitig_pair(hap1_seq, get_ou_seq(B.oa), B.ovl_ua);
                            stitch_unitig_pair(hap1_seq, get_ou_seq(B.ow), B.ovl_aw);
                            append_ou_nodes(u_h1, B.oa); append_ou_nodes(u_h1, B.ow);
                            if (B.ob >= 0) {
                                stitch_unitig_pair(hap2_seq, get_ou_seq(B.ob), B.ovl_ub);
                                stitch_unitig_pair(hap2_seq, get_ou_seq(B.ow), B.ovl_bw);
                                append_ou_nodes(u_h2, B.ob); append_ou_nodes(u_h2, B.ow);
                                d_sum2 += unitigs[B.ob >> 1].mean_depth;
                            } else {
                                // Direct triangle edge ou -> ow
                                stitch_unitig_pair(hap2_seq, get_ou_seq(B.ow), B.ovl_ub);
                                append_ou_nodes(u_h2, B.ow);
                                d_sum2 += unitigs[B.ow >> 1].mean_depth;
                            }
                            d_sum1 += unitigs[B.oa >> 1].mean_depth;
                        } else {
                            // Haploid residual bubble: collapse cleanly to single primary backbone!
                            if (B.ob >= 0) {
                                stitch_unitig_pair(hap1_seq, get_ou_seq(B.oa), B.ovl_ua);
                                stitch_unitig_pair(hap1_seq, get_ou_seq(B.ow), B.ovl_aw);
                                stitch_unitig_pair(hap2_seq, get_ou_seq(B.oa), B.ovl_ua);
                                stitch_unitig_pair(hap2_seq, get_ou_seq(B.ow), B.ovl_aw);
                                append_ou_nodes(u_h1, B.oa); append_ou_nodes(u_h1, B.ow);
                                append_ou_nodes(u_h2, B.oa); append_ou_nodes(u_h2, B.ow);
                            } else {
                                // Triangle shortcut: follow direct edge ou -> ow
                                stitch_unitig_pair(hap1_seq, get_ou_seq(B.ow), B.ovl_ub);
                                stitch_unitig_pair(hap2_seq, get_ou_seq(B.ow), B.ovl_ub);
                                append_ou_nodes(u_h1, B.ow);
                                append_ou_nodes(u_h2, B.ow);
                            }
                            d_sum1 += unitigs[B.ow >> 1].mean_depth;
                            d_sum2 += unitigs[B.ow >> 1].mean_depth;
                        }
                        d_cnt++;
                        n_bub_zipped++;
                        cur_ou = B.ow;
                    } else if (u_adj[cur_ou].size() == 1) {
                        int nxt_ou = u_adj[cur_ou][0].to_ou;
                        if (used_u[nxt_ou >> 1] || bub_arm_uids.count(nxt_ou >> 1)) break;
                        if (u_adj[nxt_ou ^ 1].size() != 1) break;
                        used_u[nxt_ou >> 1] = 1;
                        int ovl = u_adj[cur_ou][0].ovl_rle;
                        std::string ns = get_ou_seq(nxt_ou);
                        stitch_unitig_pair(hap1_seq, ns, ovl);
                        stitch_unitig_pair(hap2_seq, ns, ovl);
                        append_ou_nodes(u_h1, nxt_ou); append_ou_nodes(u_h2, nxt_ou);
                        cur_ou = nxt_ou;
                    } else {
                        break;
                    }
                }
                u_h1.seq = std::move(hap1_seq);
                u_h1.mean_depth = d_sum1 / std::max(1, d_cnt);
                u_h1.dosage = 1;
                phased_unitigs.push_back(std::move(u_h1));
                if (chain_is_diploid) {
                    u_h2.seq = std::move(hap2_seq);
                    u_h2.mean_depth = d_sum2 / std::max(1, d_cnt);
                    u_h2.dosage = 1;
                    phased_unitigs.push_back(std::move(u_h2));
                }
            }
            if (n_bub_zipped > 0) {
                for (int uid = 0; uid < Nu; ++uid) {
                    if (!used_u[uid]) phased_unitigs.push_back(std::move(unitigs[uid]));
                }
                unitigs = std::move(phased_unitigs);
                Nu = (int)unitigs.size();
            }
        }
    }

    // -------------------------------------------------------------------------
    // Step 7: Component-Local Negative-Binomial Dosage Coupling (P_loc = sum c_a)
    // -------------------------------------------------------------------------
    // Compute connected components of the unitig graph for local baseline depth estimation
    // (critical for uneven coverage, high-copy plasmids/organelles, and polyploid dosage)
    std::vector<int> comp_id(Nu, -1);
    int n_comp = 0;
    // Rebuild simple undirected adjacency between current unitigs via shared endpoint neighbors
    std::unordered_map<int, int> node_to_cur_u;
    for (int uid = 0; uid < Nu; ++uid) {
        for (int nd : unitigs[uid].onodes) {
            node_to_cur_u[nd] = uid;
            node_to_cur_u[nd ^ 1] = uid;
        }
    }
    std::vector<std::vector<int>> comp_adj(Nu);
    for (int uid = 0; uid < Nu; ++uid) {
        if (unitigs[uid].onodes.empty()) continue;
        int ends[2] = {unitigs[uid].onodes.back(), unitigs[uid].onodes.front() ^ 1};
        for (int en : ends) {
            for (const auto& e : live_outs(en)) {
                auto it = node_to_cur_u.find(e.to);
                if (it != node_to_cur_u.end() && it->second != uid) {
                    comp_adj[uid].push_back(it->second);
                    comp_adj[it->second].push_back(uid);
                }
            }
        }
    }
    for (int uid = 0; uid < Nu; ++uid) {
        if (comp_id[uid] >= 0) continue;
        std::queue<int> q;
        q.push(uid);
        comp_id[uid] = n_comp;
        while (!q.empty()) {
            int cur = q.front(); q.pop();
            for (int nb : comp_adj[cur]) {
                if (comp_id[nb] < 0) { comp_id[nb] = n_comp; q.push(nb); }
            }
        }
        ++n_comp;
    }

    // Estimate component-local haploid unit depth d1_comp and integer NB dosage c(U).
    // Circular replicons (e.g. high-copy plasmids/organelles) stay strictly isolated in their own component (dosage=1).
    // For linear phased unitigs (K_loc >= 2) whose component split at a long homozygous/polyploid block boundary (e.g. polyploid shared-allele blocks),
    // pool linear phased unitig depths to calibrate the haploid unit depth d1 cleanly!
    std::vector<double> linear_phased_depths;
    for (int uid = 0; uid < Nu; ++uid) {
        if (unitigs[uid].is_circular || (int)unitigs[uid].seq.size() < 5000) continue;
        int n_ph = 0;
        for (int nd : unitigs[uid].onodes) if (phase.k_loc[nd >> 1] >= 2) ++n_ph;
        if (n_ph * 2 >= (int)unitigs[uid].onodes.size()) {
            linear_phased_depths.push_back(unitigs[uid].mean_depth);
        }
    }
    double global_phased_d1 = -1.0;
    if (linear_phased_depths.size() >= 3) {
        std::sort(linear_phased_depths.begin(), linear_phased_depths.end());
        global_phased_d1 = std::max(2.0, linear_phased_depths[linear_phased_depths.size() / 4]);
    }

    for (int cid = 0; cid < n_comp; ++cid) {
        std::vector<int> members;
        std::vector<double> depths;
        bool any_circ = false;
        for (int uid = 0; uid < Nu; ++uid) {
            if (comp_id[uid] == cid && (int)unitigs[uid].seq.size() >= 1000) {
                members.push_back(uid);
                depths.push_back(unitigs[uid].mean_depth);
                if (unitigs[uid].is_circular) any_circ = true;
            }
        }
        if (members.empty() || any_circ) continue;
        double d1 = -1.0;
        if (members.size() >= 2) {
            std::sort(depths.begin(), depths.end());
            d1 = std::max(2.0, depths[depths.size() / 4]);
        } else if (global_phased_d1 > 0.0) {
            int uid = members[0];
            int n_ph = 0;
            for (int nd : unitigs[uid].onodes) if (phase.k_loc[nd >> 1] >= 2) ++n_ph;
            if (n_ph * 2 >= (int)unitigs[uid].onodes.size()) d1 = global_phased_d1;
        }
        if (d1 <= 0.0) continue;
        double emp_r_nb = 10.0;
        {
            std::vector<double> hap_d;
            for (int uid : members) {
                if (unitigs[uid].mean_depth >= 0.5 * d1 && unitigs[uid].mean_depth <= 1.5 * d1)
                    hap_d.push_back(unitigs[uid].mean_depth);
            }
            if (hap_d.size() >= 4) {
                double mu = 0.0, var = 0.0;
                for (double x : hap_d) mu += x;
                mu /= (double)hap_d.size();
                for (double x : hap_d) var += (x - mu) * (x - mu);
                var /= (double)(hap_d.size() - 1);
                emp_r_nb = std::clamp(mu * mu / std::max(1e-6, var - mu), 4.0, 40.0);
            }
        }
        for (int uid : members) {
            double d = unitigs[uid].mean_depth;
            int best_c = 1;
            double best_ll = log_nb_pmf(d, d1, emp_r_nb);
            for (int c = 2; c <= 6; ++c) {
                double ll = log_nb_pmf(d, c * d1, emp_r_nb) - 0.5 * std::log((double)std::max<size_t>(2, members.size()));
                if (ll > best_ll) { best_ll = ll; best_c = c; }
            }
            unitigs[uid].dosage = best_c;
        }
    }

    // -------------------------------------------------------------------------
    // Step 8: Filter Tiny Unconnected Singleton Noise & Canonicalize Bit-Exact Output!
    // -------------------------------------------------------------------------
    // Universal single-template coverage filter (same rule for every input, including pure noise):
    // Any unlinked 1-template fragment with < 2.5x supporting depth (or short < 400 bp super-read with < 3 reads)
    // is unsupported by overlapping read evidence and excluded.
    for (const auto& U : unitigs) {
        if (U.seq.size() < 250) continue;
        if (U.onodes.size() == 1) {
            int tid = U.onodes[0] >> 1;
            if (!templates[tid].is_superread && phase.total_depth[tid] < 2.5) continue;
            if (templates[tid].is_superread && U.seq.size() < 400 && templates[tid].support_reads < 3) continue;
        }

        ContigOut co;
        co.seq = canonicalize_contig(U.seq, U.is_circular);
        co.is_circular = U.is_circular;
        co.dosage = U.dosage;
        co.mean_depth = U.mean_depth;
        co.n_templates = (int)U.onodes.size();
        if (co.is_circular) stats.n_circular++;
        contigs.push_back(std::move(co));
    }

    // Exact deterministic canonical sort (longest first, then exact lexicographical sequence tie-break)
    std::sort(contigs.begin(), contigs.end(), [](const ContigOut& a, const ContigOut& b) {
        if (a.seq.size() != b.seq.size()) return a.seq.size() > b.seq.size();
        return a.seq < b.seq;
    });

    for (size_t i = 0; i < contigs.size(); ++i) {
        std::ostringstream oss;
        oss << "ctg_" << (i + 1)
            << (contigs[i].is_circular ? "_circ" : "_lin")
            << "_c" << contigs[i].dosage;
        contigs[i].name = oss.str();
    }

    stats.n_unitigs = (int)contigs.size();
    return {contigs, stats};
}


// Write GFA v1.0 contig segments (S) and circular self-links (L)
static inline bool write_gfa1(const std::string& path, const std::vector<ContigOut>& contigs) {
    std::ofstream ofs(path);
    if (!ofs.is_open()) return false;
    ofs << "H\tVN:Z:1.0\n";
    for (const auto& c : contigs) {
        ofs << "S\t" << c.name << "\t" << c.seq
            << "\tLN:i:" << c.seq.size()
            << "\tDP:f:" << std::fixed << std::setprecision(2) << c.mean_depth
            << "\tCN:i:" << c.dosage << "\n";
        if (c.is_circular) {
            ofs << "L\t" << c.name << "\t+\t" << c.name << "\t+\t0M\n";
        }
    }
    return true;
}

} // namespace carina
