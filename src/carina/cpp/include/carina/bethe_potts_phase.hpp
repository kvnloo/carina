#pragma once
#include "common.hpp"
#include "em_regime.hpp"
#include "rle_overlap.hpp"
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

struct PhaseSummary {
    std::vector<int> k_loc;            // local distinct allelic states per template
    std::vector<double> hap_depth;     // local coverage depth of template's own haplotype cluster
    std::vector<double> total_depth;   // local total coverage depth across all haplotypes
    std::vector<RLESeq> denoised_rle;  // haplotype-partitioned denoised RLE sequence per template
    int n_chimeras_cut = 0;
    int n_cross_hap_cut = 0;
    int n_poly_sites_total = 0;
    double est_chim_rate = 0.0;
};

static inline double log_beta_fn(double a, double b) {
    return std::lgamma(a) + std::lgamma(b) - std::lgamma(a + b);
}

static inline double log_choose(int n, int k) {
    if (k < 0 || k > n) return -1e30;
    return std::lgamma((double)(n + 1)) - std::lgamma((double)(k + 1)) - std::lgamma((double)(n - k + 1));
}

// Exact log Beta-Binomial PMF: k successes in n trials with mean mu and overdispersion phi in (0, 1)
static inline double log_bb_pmf(int k, int n, double mu, double phi) {
    if (n <= 0) return 0.0;
    mu = std::clamp(mu, 1e-5, 1.0 - 1e-5);
    phi = std::clamp(phi, 1e-4, 0.5);
    double M = (1.0 - phi) / phi;
    double a = mu * M;
    double b = (1.0 - mu) * M;
    return log_choose(n, k) + log_beta_fn((double)k + a, (double)(n - k) + b) - log_beta_fn(a, b);
}

static inline double log_sum_exp(const double* vals, int n) {
    double mx = -1e300;
    for (int i = 0; i < n; ++i) if (vals[i] > mx) mx = vals[i];
    double s = 0.0;
    for (int i = 0; i < n; ++i) s += std::exp(std::max(-60.0, vals[i] - mx));
    return mx + std::log(std::max(1e-300, s));
}

// Two-part Exact Strand-Stratified Beta-Binomial Polymorphism Test:
// Returns (llr_vs_h0, llr_vs_strand_bias):
//   llr_vs_h0: log P(data | H1 shared freq f) - log P(data | H0 monomorphic eps0)   [1 extra param -> BIC]
//   llr_vs_sb: log P(data | H1 shared freq f) - log P(data | H_sb 1-strand motif)   [equal dim -> pure BF]
static inline std::pair<double, double> strand_stratified_bb_test(
    int k_pos, int n_pos,
    int k_neg, int n_neg,
    double eps0, double phi_bb
) {
    if (n_pos + n_neg < 4 || k_pos + k_neg < 2) return {-10.0, -10.0};
    eps0 = std::clamp(eps0, 0.003, 0.15);

    double ll_h0 = log_bb_pmf(k_pos, n_pos, eps0, phi_bb) + log_bb_pmf(k_neg, n_neg, eps0, phi_bb);

    static const double F_GRID[8] = {0.14, 0.19, 0.25, 0.31, 0.37, 0.43, 0.48, 0.50};
    double h1_terms[8];
    for (int g = 0; g < 8; ++g) {
        double f = F_GRID[g];
        double p = f * (1.0 - eps0) + (1.0 - f) * (eps0 / 3.0);
        h1_terms[g] = log_bb_pmf(k_pos, n_pos, p, phi_bb) + log_bb_pmf(k_neg, n_neg, p, phi_bb) - std::log(8.0);
    }
    double ll_h1 = log_sum_exp(h1_terms, 8);

    double llr_h0 = ll_h1 - ll_h0;
    double llr_sb = llr_h0;
    if (n_pos >= 3 && n_neg >= 3) {
        static const double SB_GRID[8] = {0.05, 0.10, 0.15, 0.22, 0.30, 0.38, 0.46, 0.54};
        double sb_pos_terms[8], sb_neg_terms[8];
        double lp_neg_err = log_bb_pmf(k_neg, n_neg, eps0, phi_bb);
        double lp_pos_err = log_bb_pmf(k_pos, n_pos, eps0, phi_bb);
        for (int g = 0; g < 8; ++g) {
            sb_pos_terms[g] = log_bb_pmf(k_pos, n_pos, SB_GRID[g], phi_bb) + lp_neg_err - std::log(8.0);
            sb_neg_terms[g] = lp_pos_err + log_bb_pmf(k_neg, n_neg, SB_GRID[g], phi_bb) - std::log(8.0);
        }
        double ll_sb = std::max(log_sum_exp(sb_pos_terms, 8), log_sum_exp(sb_neg_terms, 8));
        llr_sb = ll_h1 - ll_sb;
    }
    return {llr_h0, llr_sb};
}

// Exact, thread-safe, deterministic symmetric eigensolver (Householder tred2 + implicit shift QL tql2).
static inline bool symmetric_eigh(int n, std::vector<double>& A, std::vector<double>& eigvals) {
    if (n <= 0) return false;
    eigvals.assign((size_t)n, 0.0);
    std::vector<double> e((size_t)n, 0.0);
    std::vector<double> z((size_t)n * (size_t)n, 0.0);
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            z[(size_t)i * n + j] = 0.5 * (A[(size_t)j * n + i] + A[(size_t)i * n + j]);
        }
    }

    for (int i = n - 1; i > 0; --i) {
        int l = i - 1;
        double h = 0.0, scale = 0.0;
        if (l > 0) {
            for (int k = 0; k <= l; ++k) scale += std::abs(z[(size_t)i * n + k]);
            if (scale == 0.0) {
                e[i] = z[(size_t)i * n + l];
            } else {
                for (int k = 0; k <= l; ++k) {
                    z[(size_t)i * n + k] /= scale;
                    h += z[(size_t)i * n + k] * z[(size_t)i * n + k];
                }
                double f = z[(size_t)i * n + l];
                double g = (f >= 0.0) ? -std::sqrt(h) : std::sqrt(h);
                e[i] = scale * g;
                h -= f * g;
                z[(size_t)i * n + l] = f - g;
                f = 0.0;
                for (int j = 0; j <= l; ++j) {
                    z[(size_t)j * n + i] = z[(size_t)i * n + j] / h;
                    g = 0.0;
                    for (int k = 0; k <= j; ++k) g += z[(size_t)j * n + k] * z[(size_t)i * n + k];
                    for (int k = j + 1; k <= l; ++k) g += z[(size_t)k * n + j] * z[(size_t)i * n + k];
                    e[j] = g / h;
                    f += e[j] * z[(size_t)i * n + j];
                }
                double hh = f / (h + h);
                for (int j = 0; j <= l; ++j) {
                    f = z[(size_t)i * n + j];
                    e[j] = g = e[j] - hh * f;
                    for (int k = 0; k <= j; ++k) {
                        z[(size_t)j * n + k] -= (f * e[k] + g * z[(size_t)i * n + k]);
                    }
                }
            }
        } else {
            e[i] = z[(size_t)i * n + l];
        }
        eigvals[i] = h;
    }
    eigvals[0] = 0.0;
    e[0] = 0.0;
    for (int i = 0; i < n; ++i) {
        int l = i - 1;
        if (eigvals[i] != 0.0) {
            for (int j = 0; j <= l; ++j) {
                double g = 0.0;
                for (int k = 0; k <= l; ++k) g += z[(size_t)i * n + k] * z[(size_t)k * n + j];
                for (int k = 0; k <= l; ++k) z[(size_t)k * n + j] -= g * z[(size_t)k * n + i];
            }
        }
        eigvals[i] = z[(size_t)i * n + i];
        z[(size_t)i * n + i] = 1.0;
        for (int j = 0; j <= l; ++j) {
            z[(size_t)j * n + i] = 0.0;
            z[(size_t)i * n + j] = 0.0;
        }
    }

    for (int i = 1; i < n; ++i) e[i - 1] = e[i];
    e[n - 1] = 0.0;

    for (int l = 0; l < n; ++l) {
        int iter = 0;
        while (true) {
            int m = l;
            for (; m < n - 1; ++m) {
                double dd = std::abs(eigvals[m]) + std::abs(eigvals[m + 1]);
                if (std::abs(e[m]) <= 1e-14 * dd) break;
            }
            if (m == l) break;
            if (++iter > 60) break;
            double g = (eigvals[l + 1] - eigvals[l]) / (2.0 * e[l]);
            double r = std::hypot(g, 1.0);
            g = eigvals[m] - eigvals[l] + e[l] / (g + std::copysign(r, g));
            double s = 1.0, c = 1.0, p = 0.0;
            for (int i = m - 1; i >= l; --i) {
                double f = s * e[i];
                double b = c * e[i];
                r = std::hypot(f, g);
                e[i + 1] = r;
                if (r == 0.0) {
                    eigvals[i + 1] -= p;
                    e[m] = 0.0;
                    break;
                }
                s = f / r;
                c = g / r;
                g = eigvals[i + 1] - p;
                r = (eigvals[i] - g) * s + 2.0 * c * b;
                p = s * r;
                eigvals[i + 1] = g + p;
                g = c * r - b;
                for (int k = 0; k < n; ++k) {
                    f = z[(size_t)k * n + (i + 1)];
                    z[(size_t)k * n + (i + 1)] = s * z[(size_t)k * n + i] + c * f;
                    z[(size_t)k * n + i] = c * z[(size_t)k * n + i] - s * f;
                }
            }
            if (r == 0.0 && m > l) continue;
            eigvals[l] -= p;
            e[l] = g;
            e[m] = 0.0;
        }
    }

    std::vector<int> perm(n);
    std::iota(perm.begin(), perm.end(), 0);
    std::sort(perm.begin(), perm.end(), [&](int a, int b) {
        if (eigvals[a] != eigvals[b]) return eigvals[a] < eigvals[b];
        return a < b;
    });
    std::vector<double> sorted_w(n);
    for (int col = 0; col < n; ++col) {
        int oc = perm[col];
        sorted_w[col] = eigvals[oc];
        double* dst = A.data() + (size_t)col * (size_t)n;
        for (int row = 0; row < n; ++row) dst[row] = z[(size_t)row * n + oc];
        for (int row = 0; row < n; ++row) {
            if (std::abs(dst[row]) > 1e-6) {
                if (dst[row] < 0.0) {
                    for (int r = 0; r < n; ++r) dst[r] = -dst[r];
                }
                break;
            }
        }
    }
    eigvals.swap(sorted_w);
    return true;
}

// Stage 3: MDL Chimera Cutting + Strand-Stratified Beta-Binomial Screening (SNPs only!)
//        + Core-Window Weighted Bethe-Hessian Spectral Rank + Full-Neighborhood Damped Potts BP
//        + Exact Deletion-Restoring Strand-Balanced MAP RLE Denoising
static inline PhaseSummary run_bethe_potts_phasing(
    std::vector<Template>& templates,
    std::vector<Overlap>& overlaps,
    RegimeMixture& mix,
    int n_threads = 8
) {
    PhaseSummary sum;
    int Nt = (int)templates.size();
    sum.k_loc.assign(Nt, 1);
    sum.hap_depth.assign(Nt, 1.0);
    sum.total_depth.assign(Nt, 1.0);
    sum.denoised_rle.resize(Nt);
    for (int i = 0; i < Nt; ++i) sum.denoised_rle[i] = templates[i].rle;

    if (Nt == 0 || overlaps.empty()) return sum;

    struct OvlRef {
        int ovl_idx;
        int other;
        bool u_is_this;
    };
    std::vector<std::vector<OvlRef>> inc(Nt);
    for (int oi = 0; oi < (int)overlaps.size(); ++oi) {
        const auto& ov = overlaps[oi];
        inc[ov.u].push_back({oi, ov.v, true});
        inc[ov.v].push_back({oi, ov.u, false});
    }

    // -------------------------------------------------------------------------
    // Step 1: Breakpoint-Cluster Chimera Screening Using BOTH aln_cov AND span_cov!
    // (Screens discordant soft-clip breakpoint clusters including short-arm chimeras while preserving true heterozygous SVs)
    // -------------------------------------------------------------------------
    const int BIN = 200;
    struct ChimCandidate {
        int tid;
        int min_span;
        int flank_aln;
        int clips;
    };
    std::vector<ChimCandidate> suspects;
    int n_long_templates = 0;

    for (int u = 0; u < Nt; ++u) {
        if (templates[u].is_superread) continue;
        int Lu = (int)templates[u].rle.bases.size();
        if (Lu < 800) continue;
        ++n_long_templates;
        int nb = (Lu + BIN - 1) / BIN;
        std::vector<int> span_cov(nb, 0);
        std::vector<int> aln_cov(nb, 0);
        std::vector<int> clip_cnt(nb, 0);

        for (const auto& ref : inc[u]) {
            const auto& ov = overlaps[ref.ovl_idx];
            int ub = ref.u_is_this ? ov.u_beg : (ov.rc ? (Lu - ov.v_end) : ov.v_beg);
            int ue = ref.u_is_this ? ov.u_end : (ov.rc ? (Lu - ov.v_beg) : ov.v_end);
            int ob = ref.u_is_this ? ov.v_beg : ov.u_beg;
            int oe = ref.u_is_this ? ov.v_end : ov.u_end;
            int oL = ref.u_is_this ? ov.v_len : ov.u_len;

            // Every valid alignment (including INTERNAL_BREAK) contributes to flank aligned coverage
            int ab = std::max(0, (ub + 100) / BIN);
            int ae = std::min(nb - 1, (ue - 100) / BIN);
            for (int b = ab; b <= ae; ++b) aln_cov[b]++;

            if (ov.type == OvlType::DOVETAIL || ov.type == OvlType::CONTAINMENT) {
                int sb = (ub + 250) / BIN;
                int se = (ue - 250) / BIN;
                for (int b = std::max(0, sb); b <= std::min(nb - 1, se); ++b) span_cov[b]++;
            } else if (ov.type == OvlType::INTERNAL_BREAK) {
                int other_oh_L = ref.u_is_this ? ob : (ov.rc ? (oL - oe) : ob);
                int other_oh_R = ref.u_is_this ? (oL - oe) : (ov.rc ? ob : (oL - oe));
                if (ub > 250 && other_oh_L > 250) {
                    clip_cnt[std::clamp(ub / BIN, 0, nb - 1)]++;
                }
                if (Lu - ue > 250 && other_oh_R > 250) {
                    clip_cnt[std::clamp(ue / BIN, 0, nb - 1)]++;
                }
            }
        }

        // Scan ALL bins [0 .. nb-1] for either two-sided chimeras or one-sided unspanned messy overhangs
        int worst_span = 1e9, best_flank = 0, worst_clips = 0;
        for (int b = 0; b < nb; ++b) {
            int left_aln = 0, right_aln = 0;
            for (int k = 0; k < b; ++k) left_aln = std::max(left_aln, aln_cov[k]);
            for (int k = b + 1; k < nb; ++k) right_aln = std::max(right_aln, aln_cov[k]);
            int fl_two = std::min(left_aln, right_aln);
            int fl_one = std::max(left_aln, right_aln);
            int cl = clip_cnt[b];
            if (b > 0) cl += clip_cnt[b - 1];
            if (b + 1 < nb) cl += clip_cnt[b + 1];
            int sp = span_cov[b];
            bool two_sided = (b > 0 && b + 1 < nb && fl_two >= 4 && cl >= 4 && sp <= 2);
            bool one_sided = (fl_one >= 4 && cl >= 4 && sp == 0);
            if (two_sided || one_sided) {
                int fl_eff = two_sided ? fl_two : fl_one;
                if (sp < worst_span || (sp == worst_span && cl > worst_clips)) {
                    worst_span = sp;
                    best_flank = fl_eff;
                    worst_clips = cl;
                }
            }
        }
        if (worst_span <= 2 && best_flank >= 4 && worst_clips >= 4) {
            suspects.push_back({u, worst_span, best_flank, worst_clips});
        }
    }

    int n_clear_chim = 0;
    for (const auto& s : suspects) {
        if (s.min_span == 0 && s.flank_aln >= 5 && s.clips >= 5) ++n_clear_chim;
    }
    double eps_chim = std::clamp((double)(n_clear_chim + 1) / (double)std::max(50, n_long_templates), 0.003, 0.10);
    sum.est_chim_rate = eps_chim;
    for (auto& rp : mix.regimes) rp.eps_chim = eps_chim;

    double log2_njunc = std::log2((double)std::max(10, n_long_templates));
    for (const auto& s : suspects) {
        int D = std::max(s.flank_aln, s.clips);
        int k = s.min_span;
        double p_true = 0.25;
        double ll_true = (k * std::log2(p_true) + std::max(0, D - k) * std::log2(1.0 - p_true));
        double ll_chim = (k * std::log2(eps_chim) + std::max(0, D - k) * std::log2(1.0 - eps_chim));
        double delta_mdl = ll_true - ll_chim;
        if (delta_mdl < log2_njunc && k <= 2 && (double)(k + 1) / std::max(1, D) < 0.20) {
            templates[s.tid].is_chimeric = true;
            sum.n_chimeras_cut++;
        }
    }

    for (auto& ov : overlaps) {
        if (ov.type == OvlType::INTERNAL_BREAK ||
            templates[ov.u].is_chimeric || templates[ov.v].is_chimeric) {
            ov.keep_edge = false;
        }
    }

    // -------------------------------------------------------------------------
    // Step 2: Precompute Reverse-Complement RLE Sequences
    // -------------------------------------------------------------------------
    std::vector<RLESeq> rc_rles(Nt);
    #pragma omp parallel for num_threads(n_threads) schedule(static)
    for (int i = 0; i < Nt; ++i) rc_rles[i] = rle_revcomp(templates[i].rle);

    struct PhaseVote {
        double prob_u = 1.0;
        double prob_v = 1.0;
        double j_u = 0.0;
        double j_v = 0.0;
        int poly_u = 0;
        int poly_v = 0;
        int mm_u = 0;
        int mm_v = 0;
    };
    std::vector<PhaseVote> votes(overlaps.size());
    // -------------------------------------------------------------------------
    // Step 2.5: Empirical Untrimmed Method-of-Moments Beta-Binomial Overdispersion (phi_bb)
    // Uses physical sequencing strand orientation (ov.rc ^ u.flipped_canon ^ v.flipped_canon) and
    // accumulates exact per-thread sums (deterministic across thread counts, zero null-tail trim!).
    {
        std::vector<std::vector<double>> tl_p_sum(n_threads, std::vector<double>(mix.M, 0.0));
        std::vector<std::vector<double>> tl_p2_sum(n_threads, std::vector<double>(mix.M, 0.0));
        std::vector<std::vector<double>> tl_inv_n(n_threads, std::vector<double>(mix.M, 0.0));
        std::vector<std::vector<int64_t>> tl_cnt(n_threads, std::vector<int64_t>(mix.M, 0));
        int step_u = std::max(1, Nt / 240);
        #pragma omp parallel num_threads(n_threads)
        {
            int tid = omp_get_thread_num();
            #pragma omp for schedule(static)
            for (int u = 0; u < Nt; u += step_u) {
                if (templates[u].is_chimeric || templates[u].is_superread) continue;
                int reg = templates[u].regime;
                if (reg < 0 || reg >= mix.M) continue;
                const RLESeq& RU = templates[u].rle;
                int Lu = (int)RU.bases.size();
                if (Lu < 200 || inc[u].size() < 6) continue;
                std::vector<std::array<int, 4>> cp(Lu, {0,0,0,0}), cn(Lu, {0,0,0,0});
                std::vector<int> gc(Lu, 0);
                // Physical strand of u: + if !flipped_canon, - if flipped_canon (symmetric!)
                for (int t = 0; t < Lu; ++t) {
                    if (!templates[u].flipped_canon) cp[t][base2code(RU.bases[t])]++;
                    else cn[t][base2code(RU.bases[t])]++;
                }
                int used_nb = 0;
                for (const auto& ref : inc[u]) {
                    const auto& ov = overlaps[ref.ovl_idx];
                    if (!ov.keep_edge) continue;
                    if (ov.type != OvlType::DOVETAIL && ov.type != OvlType::CONTAINMENT) continue;
                    int other = ref.other;
                    if (templates[other].is_chimeric) continue;
                    bool is_u = (ov.u == u);
                    // True physical strand of aligned neighbor on u's coordinate frame:
                    bool other_phys_neg = ov.rc ^ templates[other].flipped_canon;
                    int cu = ov.u_beg, cv = ov.v_beg;
                    const RLESeq& R_ov_u = templates[ov.u].rle;
                    const RLESeq& R_ov_v = ov.rc ? rc_rles[ov.v] : templates[ov.v].rle;
                    for (uint32_t cop : ov.cigar) {
                        uint32_t op = cop & 3u, len = cop >> 2;
                        if (op == 0) {
                            for (uint32_t k = 0; k < len; ++k) {
                                if (is_u) {
                                    if (cu >= 0 && cu < Lu && cv >= 0 && cv < (int)R_ov_v.bases.size()) {
                                        uint8_t a = base2code(R_ov_v.bases[cv]);
                                        if (a < 4) { if (!other_phys_neg) cp[cu][a]++; else cn[cu][a]++; }
                                    }
                                } else {
                                    int t_pos = ov.rc ? (Lu - 1 - cv) : cv;
                                    if (t_pos >= 0 && t_pos < Lu && cu >= 0 && cu < (int)R_ov_u.bases.size()) {
                                        char b = ov.rc ? comp_base(R_ov_u.bases[cu]) : R_ov_u.bases[cu];
                                        uint8_t a = base2code(b);
                                        if (a < 4) { if (!other_phys_neg) cp[t_pos][a]++; else cn[t_pos][a]++; }
                                    }
                                }
                                ++cu; ++cv;
                            }
                        } else if (op == 1) {
                            for (uint32_t k = 0; k < len; ++k) {
                                if (!is_u) {
                                    int t_pos = ov.rc ? (Lu - 1 - cv) : cv;
                                    if (t_pos >= 0 && t_pos < Lu) gc[t_pos]++;
                                }
                                ++cv;
                            }
                        } else {
                            for (uint32_t k = 0; k < len; ++k) {
                                if (is_u && cu >= 0 && cu < Lu) gc[cu]++;
                                ++cu;
                            }
                        }
                    }
                    if (++used_nb >= 40) break;
                }
                // Untrimmed empirical error-rate mean & variance across all non-gap columns (err_frac < 0.50)
                // Also evaluate per-strand error rates so systematic context/strand noise contributes directly to phi_bb!
                for (int t = 0; t < Lu; ++t) {
                    int tot_a[4], tot = 0;
                    for (int a = 0; a < 4; ++a) { tot_a[a] = cp[t][a] + cn[t][a]; tot += tot_a[a]; }
                    if (tot < 10 || gc[t] * 5 >= tot + gc[t]) continue;
                    int b1 = 0;
                    for (int a = 1; a < 4; ++a) if (tot_a[a] > tot_a[b1]) b1 = a;
                    double err_frac = (double)(tot - tot_a[b1]) / (double)tot;
                    if (err_frac < 0.50) {
                        tl_p_sum[tid][reg] += err_frac;
                        tl_p2_sum[tid][reg] += err_frac * err_frac;
                        tl_inv_n[tid][reg] += 1.0 / (double)tot;
                        tl_cnt[tid][reg] += 1;
                    }
                }
            }
        }
        // Deterministic ordered reduction across threads 0..n_threads-1
        for (int m = 0; m < mix.M; ++m) {
            double ps = 0.0, p2s = 0.0, invn = 0.0;
            int64_t cnt = 0;
            for (int t = 0; t < n_threads; ++t) {
                ps += tl_p_sum[t][m];
                p2s += tl_p2_sum[t][m];
                invn += tl_inv_n[t][m];
                cnt += tl_cnt[t][m];
            }
            if (cnt >= 500) {
                double p_bar = ps / (double)cnt;
                double obs_var = std::max(0.0, p2s / (double)cnt - p_bar * p_bar);
                double mean_inv_n = invn / (double)cnt;
                double pq = std::max(1e-6, p_bar * (1.0 - p_bar));
                double emp_phi = (obs_var / pq - mean_inv_n) / std::max(0.05, 1.0 - mean_inv_n);
                mix.regimes[m].phi_bb = std::clamp(emp_phi, 0.002, 0.35);
            }
        }
    }

    int total_poly_acc = 0;

    // -------------------------------------------------------------------------
    // Step 3: Per-Template Column Screening + Core Bethe Hessian + Full Potts BP + MAP RLE Denoise
    // -------------------------------------------------------------------------
    #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 4) reduction(+:total_poly_acc)
    for (int u = 0; u < Nt; ++u) {
        if (templates[u].is_chimeric || templates[u].is_superread) continue;
        const RLESeq& RU = templates[u].rle;
        int Lu = (int)RU.bases.size();
        if (Lu < 200) continue;

        struct InsEvent {
            int32_t u_pos;     // inserted right BEFORE u_pos
            uint8_t base;      // 0..3
            uint16_t run;
        };

        struct NbrEntry {
            int ovl_idx;
            int tid;
            bool rc_rel;
            int u_beg, u_end;
            double eps_rle;
            double hp_sigma;
            double weight;
            std::vector<uint8_t> alleles;
            std::vector<uint16_t> runs;
            std::vector<InsEvent> ins_events; // short (<=3) RLE insertions for restoring deletions
            std::vector<int32_t> all_ins_pos; // all neighbor insertion positions (any length) for indel-window masking
        };

        // When ultra-high-copy repeats/rDNA exceed 180 neighbors, keep top 180 by overlap length deterministically
        std::vector<size_t> inc_sel;
        if (inc[u].size() <= 180) {
            inc_sel.resize(inc[u].size());
            std::iota(inc_sel.begin(), inc_sel.end(), 0);
        } else {
            inc_sel.resize(inc[u].size());
            std::iota(inc_sel.begin(), inc_sel.end(), 0);
            std::partial_sort(inc_sel.begin(), inc_sel.begin() + 180, inc_sel.end(), [&](size_t a, size_t b) {
                const auto& oa = overlaps[inc[u][a].ovl_idx];
                const auto& ob = overlaps[inc[u][b].ovl_idx];
                int la = (oa.u == u) ? (oa.u_end - oa.u_beg) : (oa.v_end - oa.v_beg);
                int lb = (ob.u == u) ? (ob.u_end - ob.u_beg) : (ob.v_end - ob.v_beg);
                if (la != lb) return la > lb;
                return inc[u][a].other < inc[u][b].other;
            });
            inc_sel.resize(180);
            std::sort(inc_sel.begin(), inc_sel.end());
        }
        std::vector<NbrEntry> nbrs;
        nbrs.reserve(inc_sel.size());

        for (size_t idx_s : inc_sel) {
            const auto& ref = inc[u][idx_s];
            const auto& ov = overlaps[ref.ovl_idx];
            if (!ov.keep_edge) continue;
            if (ov.type != OvlType::DOVETAIL && ov.type != OvlType::CONTAINMENT) continue;
            int other = ref.other;
            if (templates[other].is_chimeric) continue;

            NbrEntry ne;
            ne.ovl_idx = ref.ovl_idx;
            ne.tid = other;
            ne.rc_rel = (ov.rc ^ templates[u].flipped_canon ^ templates[other].flipped_canon);
            ne.eps_rle = templates[other].rle_err_rate;
            ne.hp_sigma = templates[other].hp_sigma;
            ne.weight = templates[other].is_superread ? std::min(5.0, templates[other].weight) : 1.0;

            const RLESeq& R_other = ov.rc ? rc_rles[other] : templates[other].rle;
            if (ref.u_is_this) {
                ne.u_beg = ov.u_beg;
                ne.u_end = ov.u_end;
                int span = ne.u_end - ne.u_beg;
                if (span < 60) continue;
                ne.alleles.assign((size_t)span, 255);
                ne.runs.assign((size_t)span, 0);

                int cu = ov.u_beg;
                int cv = ov.v_beg;
                for (uint32_t cop : ov.cigar) {
                    uint32_t op = cop & 3u;
                    uint32_t len = cop >> 2;
                    if (op == 0) {
                        for (uint32_t k = 0; k < len; ++k) {
                            if (cu >= ne.u_beg && cu < ne.u_end && cv >= 0 && cv < (int)R_other.bases.size()) {
                                ne.alleles[cu - ne.u_beg] = base2code(R_other.bases[cv]);
                                ne.runs[cu - ne.u_beg] = R_other.runs[cv];
                            }
                            ++cu; ++cv;
                        }
                    } else if (op == 1) {
                        if (cu > ne.u_beg && cu < ne.u_end) ne.all_ins_pos.push_back(cu);
                        if (len <= 3 && cu > ne.u_beg && cu < ne.u_end) {
                            for (uint32_t k = 0; k < len; ++k) {
                                if (cv + (int)k >= 0 && cv + (int)k < (int)R_other.bases.size()) {
                                    ne.ins_events.push_back({cu, base2code(R_other.bases[cv + k]), R_other.runs[cv + k]});
                                }
                            }
                        }
                        cv += (int)len;
                    } else {
                        for (uint32_t k = 0; k < len; ++k) {
                            if (cu >= ne.u_beg && cu < ne.u_end) {
                                ne.alleles[cu - ne.u_beg] = 4;
                                ne.runs[cu - ne.u_beg] = 0;
                            }
                            ++cu;
                        }
                    }
                }
            } else {
                if (!ov.rc) {
                    ne.u_beg = ov.v_beg;
                    ne.u_end = ov.v_end;
                } else {
                    ne.u_beg = Lu - ov.v_end;
                    ne.u_end = Lu - ov.v_beg;
                }
                int span = ne.u_end - ne.u_beg;
                if (span < 60) continue;
                ne.alleles.assign((size_t)span, 255);
                ne.runs.assign((size_t)span, 0);

                const RLESeq& R_ov_u = templates[ov.u].rle;
                int cu = ov.u_beg;
                int cv = ov.v_beg;
                for (uint32_t cop : ov.cigar) {
                    uint32_t op = cop & 3u;
                    uint32_t len = cop >> 2;
                    if (op == 0) {
                        for (uint32_t k = 0; k < len; ++k) {
                            int t_pos = ov.rc ? (Lu - 1 - cv) : cv;
                            if (t_pos >= ne.u_beg && t_pos < ne.u_end && cu >= 0 && cu < (int)R_ov_u.bases.size()) {
                                char b = ov.rc ? comp_base(R_ov_u.bases[cu]) : R_ov_u.bases[cu];
                                ne.alleles[t_pos - ne.u_beg] = base2code(b);
                                ne.runs[t_pos - ne.u_beg] = R_ov_u.runs[cu];
                            }
                            ++cu; ++cv;
                        }
                    } else if (op == 1) {
                        for (uint32_t k = 0; k < len; ++k) {
                            int t_pos = ov.rc ? (Lu - 1 - cv) : cv;
                            if (t_pos >= ne.u_beg && t_pos < ne.u_end) {
                                ne.alleles[t_pos - ne.u_beg] = 4;
                                ne.runs[t_pos - ne.u_beg] = 0;
                            }
                            ++cv;
                        }
                    } else {
                        int t_pos_all = ov.rc ? (Lu - cv) : cv;
                        if (t_pos_all > ne.u_beg && t_pos_all < ne.u_end) ne.all_ins_pos.push_back(t_pos_all);
                        if (len <= 3) {
                            int t_pos = ov.rc ? (Lu - cv) : cv;
                            if (t_pos > ne.u_beg && t_pos < ne.u_end) {
                                if (!ov.rc) {
                                    for (uint32_t k = 0; k < len; ++k) {
                                        if (cu + (int)k < (int)R_ov_u.bases.size()) {
                                            ne.ins_events.push_back({t_pos, base2code(R_ov_u.bases[cu + k]), R_ov_u.runs[cu + k]});
                                        }
                                    }
                                } else {
                                    for (int k = (int)len - 1; k >= 0; --k) {
                                        if (cu + k < (int)R_ov_u.bases.size()) {
                                            ne.ins_events.push_back({t_pos, base2code(comp_base(R_ov_u.bases[cu + k])), R_ov_u.runs[cu + k]});
                                        }
                                    }
                                }
                            }
                        }
                        cu += (int)len;
                    }
                }
            }
            nbrs.push_back(std::move(ne));
        }

        std::sort(nbrs.begin(), nbrs.end(), [](const NbrEntry& a, const NbrEntry& b) {
            if (a.tid != b.tid) return a.tid < b.tid;
            return a.ovl_idx < b.ovl_idx;
        });

        double tot_cov_bases = (double)Lu;
        for (const auto& ne : nbrs) tot_cov_bases += (double)(ne.u_end - ne.u_beg) * ne.weight;
        sum.total_depth[u] = tot_cov_bases / (double)Lu;
        sum.hap_depth[u] = sum.total_depth[u];

        if (nbrs.empty()) continue;

        // ---------------------------------------------------------------------
        // Step 3a: SNP-Only Two-Part Strand-Stratified Beta-Binomial Screening!
        // ---------------------------------------------------------------------
        std::vector<std::array<int, 4>> cnt_pos(Lu, {0, 0, 0, 0});
        std::vector<std::array<int, 4>> cnt_neg(Lu, {0, 0, 0, 0});
        // Per-regime allele counts when M >= 2 (for Regime-Concordance G-test against platform/methylation artifacts!)
        const int M_reg = std::max(1, mix.M);
        std::vector<std::array<int, 4>> cnt_reg;
        if (M_reg >= 2) cnt_reg.assign((size_t)Lu * M_reg, {0, 0, 0, 0});
        std::vector<int> gap_cnt(Lu, 0);
        std::vector<int> ins_cnt(Lu, 0);
        std::vector<double> eps_sum(Lu, 0.0);
        std::vector<int> eps_cnt(Lu, 0);

        int reg_u = std::clamp(templates[u].regime, 0, M_reg - 1);
        for (int t = 0; t < Lu; ++t) {
            uint8_t bu = base2code(RU.bases[t]);
            cnt_pos[t][bu]++;
            if (M_reg >= 2) cnt_reg[(size_t)t * M_reg + reg_u][bu]++;
            eps_sum[t] += templates[u].rle_err_rate;
            eps_cnt[t]++;
        }
        for (const auto& ne : nbrs) {
            int reg_v = std::clamp(templates[ne.tid].regime, 0, M_reg - 1);
            for (int t = ne.u_beg; t < ne.u_end; ++t) {
                uint8_t a = ne.alleles[t - ne.u_beg];
                if (a == 4) { gap_cnt[t]++; continue; }
                if (a > 4) continue;
                if (!ne.rc_rel) cnt_pos[t][a]++;
                else cnt_neg[t][a]++;
                if (M_reg >= 2) cnt_reg[(size_t)t * M_reg + reg_v][a]++;
                eps_sum[t] += ne.eps_rle;
                eps_cnt[t]++;
            }
            for (int32_t ip : ne.all_ins_pos) {
                if (ip >= 0 && ip < Lu) ins_cnt[ip]++;
            }
        }

        struct PolySite {
            int pos;
            uint8_t maj_a;
            uint8_t min_a;
            double maf;
            double llr;
        };
        std::vector<PolySite> poly_sites;
        poly_sites.reserve(Lu / 80 + 8);

        double phi_u = (templates[u].regime >= 0 && templates[u].regime < mix.M) ? mix.regimes[templates[u].regime].phi_bb : 0.01;

        for (int t = 0; t < Lu; ++t) {
            int tot_a[4];
            int tot = 0;
            for (int a = 0; a < 4; ++a) {
                tot_a[a] = cnt_pos[t][a] + cnt_neg[t][a];
                tot += tot_a[a];
            }
            if (tot < 4) continue;
            // Mask indel-ambiguity windows: if any column within +/-2 RLE bases has >= 15% deletions OR
            // neighbor insertions (which happen when template u itself has an RLE deletion error!), skip
            // so a single 1-bp indel alignment shift never generates correlated false SNP pairs!
            bool near_indel = false;
            int w_lo = std::max(0, t - 2), w_hi = std::min(Lu - 1, t + 2);
            for (int tw = w_lo; tw <= w_hi; ++tw) {
                int tw_tot = cnt_pos[tw][0] + cnt_pos[tw][1] + cnt_pos[tw][2] + cnt_pos[tw][3]
                           + cnt_neg[tw][0] + cnt_neg[tw][1] + cnt_neg[tw][2] + cnt_neg[tw][3] + gap_cnt[tw];
                if (tw_tot >= 4 && (gap_cnt[tw] + ins_cnt[tw]) * 20 >= tw_tot * 3) {
                    near_indel = true;
                    break;
                }
            }
            if (near_indel) continue;

            int b1 = 0, b2 = 1;
            if (tot_a[b2] > tot_a[b1]) std::swap(b1, b2);
            for (int a = 2; a < 4; ++a) {
                if (tot_a[a] > tot_a[b1]) { b2 = b1; b1 = a; }
                else if (tot_a[a] > tot_a[b2]) { b2 = a; }
            }
            int c1 = tot_a[b1], c2 = tot_a[b2];
            if (c2 < 2) continue;
            double maf = (double)c2 / (double)std::max(1, c1 + c2);
            if (maf < 0.12) continue;

            int kp = cnt_pos[t][b2], np = cnt_pos[t][b1] + cnt_pos[t][b2];
            int kn = cnt_neg[t][b2], nn = cnt_neg[t][b1] + cnt_neg[t][b2];
            // Reject pure single-strand errors when both strands have >= 4 reads
            if (np >= 4 && nn >= 4 && (kp == 0 || kn == 0)) continue;

            double eps_col = std::clamp(eps_sum[t] / std::max(1, eps_cnt[t]), 0.004, 0.12);
            auto [llr_h0, llr_sb] = strand_stratified_bb_test(kp, np, kn, nn, eps_col, phi_u);

            // Exact strand-concordance G-test (rejects single-strand motif errors even with 1 random opposite-strand hit!)
            bool strand_ok = true;
            if (np >= 4 && nn >= 4) {
                double p_pool = (double)(kp + kn) / (double)(np + nn);
                auto xlogx = [](double x, double q) -> double {
                    return (x > 0.0 && q > 1e-12) ? x * std::log(x / q) : 0.0;
                };
                double g_stat = 2.0 * (
                    xlogx(kp, np * p_pool) + xlogx(np - kp, np * (1.0 - p_pool)) +
                    xlogx(kn, nn * p_pool) + xlogx(nn - kn, nn * (1.0 - p_pool))
                );
                double rp = (double)kp / np, rn = (double)kn / nn;
                if (g_stat > 10.83 && (std::min(rp, rn) < 0.06 || std::max(rp, rn) > 5.0 * std::min(rp, rn) + 0.05)) {
                    strand_ok = false;
                }
            }
            // Regime-concordance G-test (M >= 2): a biological variant segregates across regimes
            bool regime_ok = true;
            if (strand_ok && M_reg >= 2) {
                double p_pool = (double)c2 / (double)std::max(1, c1 + c2);
                auto xlogx_r = [](double x, double q) -> double {
                    return (x > 0.0 && q > 1e-12) ? x * std::log(x / q) : 0.0;
                };
                double g_reg = 0.0;
                double min_maf_r = 1.0, max_maf_r = 0.0;
                int active_regs = 0;
                for (int m = 0; m < M_reg; ++m) {
                    int k1 = cnt_reg[(size_t)t * M_reg + m][b1];
                    int k2 = cnt_reg[(size_t)t * M_reg + m][b2];
                    int nm = k1 + k2;
                    if (nm < 3) continue;
                    active_regs++;
                    double rm = (double)k2 / (double)nm;
                    min_maf_r = std::min(min_maf_r, rm);
                    max_maf_r = std::max(max_maf_r, rm);
                    g_reg += 2.0 * (xlogx_r(k2, nm * p_pool) + xlogx_r(k1, nm * (1.0 - p_pool)));
                }
                if (active_regs >= 2 && g_reg > 10.83 && min_maf_r < 0.06) {
                    regime_ok = false;
                }
            }
            // Single calibrated two-part BIC + strand-stratified Beta-Binomial Bayes factor (zero cliff switches)
            double tau_h0 = 0.5 * std::log((double)(np + nn)) + 3.0;
            if (strand_ok && regime_ok && llr_h0 > tau_h0 && llr_sb > 1.5) {
                // Collapse local MNP/alignment-shift clusters within <= 5 RLE bases into a single polymorphic event
                if (!poly_sites.empty() && t - poly_sites.back().pos <= 5) {
                    if (llr_h0 > poly_sites.back().llr) {
                        poly_sites.back() = {t, (uint8_t)b1, (uint8_t)b2, maf, llr_h0};
                    }
                } else {
                    poly_sites.push_back({t, (uint8_t)b1, (uint8_t)b2, maf, llr_h0});
                }
            }
        }

        total_poly_acc += (int)poly_sites.size();

        // ---------------------------------------------------------------------
        // Step 3b: Core-Window Weighted Bethe-Hessian Spectral Rank + Full Damped Potts BP!
        // ---------------------------------------------------------------------
        int M_nbrs = (int)nbrs.size();
        std::vector<double> same_hap_prob(M_nbrs, 1.0);
        int K_loc = 1;

        if ((int)poly_sites.size() >= 2) {
            int S_poly = (int)poly_sites.size();

            // Count screened polymorphic sites covered by each neighbor
            std::vector<int> all_active;
            std::vector<int> nbr_poly_cnt(M_nbrs, 0);
            for (int j = 0; j < M_nbrs; ++j) {
                int c = 0;
                for (const auto& ps : poly_sites) {
                    if (ps.pos >= nbrs[j].u_beg && ps.pos < nbrs[j].u_end) {
                        uint8_t a = nbrs[j].alleles[ps.pos - nbrs[j].u_beg];
                        if (a < 4) ++c;
                    }
                }
                nbr_poly_cnt[j] = c;
                if (c >= 1) all_active.push_back(j);
            }

            // Select CORE neighbors for Bethe Hessian (eliminates 1D interval-graph spatial Fiedler artifact!)
            // Core = reads covering >= 35% of u's polymorphic sites (or >= 3 sites if S_poly is small)
            int min_core_sites = std::max(2, (int)std::floor(0.35 * S_poly));
            std::vector<int> core_idx;
            for (int j : all_active) {
                if (nbr_poly_cnt[j] >= min_core_sites) core_idx.push_back(j);
            }
            if ((int)core_idx.size() < 6) {
                // Fallback: pick neighbors covering the midpoint polymorphic site!
                int mid_pos = poly_sites[S_poly / 2].pos;
                core_idx.clear();
                for (int j : all_active) {
                    if (nbrs[j].u_beg <= mid_pos && nbrs[j].u_end > mid_pos && nbr_poly_cnt[j] >= 2) {
                        core_idx.push_back(j);
                    }
                }
            }
            if ((int)core_idx.size() < 4) core_idx = all_active;
            if ((int)core_idx.size() > 96) {
                std::sort(core_idx.begin(), core_idx.end(), [&](int a, int b) {
                    if (nbr_poly_cnt[a] != nbr_poly_cnt[b]) return nbr_poly_cnt[a] > nbr_poly_cnt[b];
                    return nbrs[a].tid < nbrs[b].tid;
                });
                core_idx.resize(96);
                std::sort(core_idx.begin(), core_idx.end());
            }

            int nc = 1 + (int)core_idx.size(); // node 0 = u, nodes 1..nc-1 = core neighbors
            if (nc >= 4) {
                // Allele matrix on core reads
                std::vector<uint8_t> Yc((size_t)nc * (size_t)S_poly, 255);
                std::vector<double> eps_c(nc, std::clamp(templates[u].rle_err_rate, 0.003, 0.12));
                for (int s = 0; s < S_poly; ++s) Yc[s] = base2code(RU.bases[poly_sites[s].pos]);
                for (int a = 1; a < nc; ++a) {
                    const auto& ne = nbrs[core_idx[a - 1]];
                    eps_c[a] = std::clamp(ne.eps_rle, 0.003, 0.12);
                    for (int s = 0; s < S_poly; ++s) {
                        int p = poly_sites[s].pos;
                        if (p >= ne.u_beg && p < ne.u_end) {
                            uint8_t al = ne.alleles[p - ne.u_beg];
                            if (al < 4) Yc[(size_t)a * S_poly + s] = al;
                        }
                    }
                }

                // Exact multi-allelic signed Bayesian LLR coupling matrix J on core reads
                std::vector<double> J((size_t)nc * (size_t)nc, 0.0);
                std::vector<int> sh_c((size_t)nc * (size_t)nc, 0);
                double max_abs_J = 0.0;
                for (int a = 0; a < nc; ++a) {
                    for (int b = a + 1; b < nc; ++b) {
                        double eps_ab = std::clamp(eps_c[a] + eps_c[b], 0.006, 0.18);
                        double jab = 0.0;
                        int sh = 0;
                        const uint8_t* Ya = Yc.data() + (size_t)a * S_poly;
                        const uint8_t* Yb = Yc.data() + (size_t)b * S_poly;
                        for (int s = 0; s < S_poly; ++s) {
                            uint8_t ca = Ya[s], cb = Yb[s];
                            if (ca == 255 || cb == 255) continue;
                            ++sh;
                            double f = poly_sites[s].maf;
                            double p_agree_diff = std::clamp(1.0 - 2.0 * f * (1.0 - f), 0.35, 0.80);
                            if (ca == cb) jab += std::log((1.0 - eps_ab) / p_agree_diff);
                            else jab += std::log(eps_ab / (1.0 - p_agree_diff));
                        }
                        if (sh >= 2) {
                            J[(size_t)a * nc + b] = jab;
                            J[(size_t)b * nc + a] = jab;
                            sh_c[(size_t)a * nc + b] = sh;
                            sh_c[(size_t)b * nc + a] = sh;
                            if (std::abs(jab) > max_abs_J) max_abs_J = std::abs(jab);
                        }
                    }
                }

                if (max_abs_J > 1e-6) {
                    // Sign-balanced per-site normalized coupling J_bal so same-haplotype attraction (+1)
                    // and cross-haplotype repulsion (-1) carry equal spectral weight in H_Bethe(beta_c)!
                    // (Defeats the polyploid log-odds asymmetry |w-| >> w+ that compressed the 3rd ABCD mode!)
                    double pos_sum = 0.0, neg_sum = 0.0;
                    int pos_n = 0, neg_n = 0;
                    std::vector<double> Jbal((size_t)nc * (size_t)nc, 0.0);
                    for (int a = 0; a < nc; ++a) {
                        for (int b = a + 1; b < nc; ++b) {
                            int sh = sh_c[(size_t)a * nc + b];
                            if (sh < 2) continue;
                            double jnorm = J[(size_t)a * nc + b] / std::sqrt((double)sh);
                            if (jnorm > 0.0) { pos_sum += jnorm; ++pos_n; }
                            else if (jnorm < 0.0) { neg_sum += -jnorm; ++neg_n; }
                        }
                    }
                    double pos_scale = (pos_n > 0) ? std::max(0.25, pos_sum / pos_n) : 1.0;
                    double neg_scale = (neg_n > 0) ? std::max(0.25, neg_sum / neg_n) : 1.0;
                    for (int a = 0; a < nc; ++a) {
                        for (int b = a + 1; b < nc; ++b) {
                            int sh = sh_c[(size_t)a * nc + b];
                            if (sh < 2) continue;
                            double jnorm = J[(size_t)a * nc + b] / std::sqrt((double)sh);
                            double jb = (jnorm >= 0.0) ? (jnorm / pos_scale) : (jnorm / neg_scale);
                            jb = std::clamp(jb, -3.0, 3.0);
                            Jbal[(size_t)a * nc + b] = jb;
                            Jbal[(size_t)b * nc + a] = jb;
                        }
                    }

                    // Calibrate exact Bethe critical inverse temperature beta_c:
                    // (1/nc) * sum_a sum_b tanh(beta_c * Jbal_ab)^2 = 1.0
                    double blo = 1e-4, bhi = 2.0;
                    for (int ex = 0; ex < 12; ++ex) {
                        double s2 = 0.0;
                        for (int a = 0; a < nc; ++a)
                            for (int b = a + 1; b < nc; ++b) {
                                double th = std::tanh(bhi * Jbal[(size_t)a * nc + b]);
                                s2 += 2.0 * th * th;
                            }
                        if (s2 / nc >= 1.0) break;
                        bhi *= 2.0;
                    }
                    for (int it = 0; it < 30; ++it) {
                        double mid = 0.5 * (blo + bhi);
                        double s2 = 0.0;
                        for (int a = 0; a < nc; ++a)
                            for (int b = a + 1; b < nc; ++b) {
                                double th = std::tanh(mid * Jbal[(size_t)a * nc + b]);
                                s2 += 2.0 * th * th;
                            }
                        if (s2 / nc < 1.0) blo = mid; else bhi = mid;
                    }
                    double beta_c = 0.5 * (blo + bhi);

                    // Weighted Bethe-Hessian Spectral Rank H_Bethe(beta_c)
                    std::vector<double> H((size_t)nc * (size_t)nc, 0.0);
                    for (int a = 0; a < nc; ++a) {
                        double diag = 1.0;
                        for (int b = 0; b < nc; ++b) {
                            if (a == b) continue;
                            double jb = Jbal[(size_t)a * nc + b];
                            if (jb == 0.0) continue;
                            double th = std::clamp(std::tanh(beta_c * jb), -0.96, 0.96);
                            double denom = 1.0 - th * th;
                            diag += (th * th) / denom;
                            H[(size_t)b * nc + a] = -th / denom;
                        }
                        H[(size_t)a * nc + a] = diag;
                    }

                    std::vector<double> eigvals;
                    if (symmetric_eigh(nc, H, eigvals)) {
                        // Analytical bulk edge of H_Bethe(beta_c) is 0.0; select negative eigenvalues below -0.05!
                        std::vector<int> contrast_cols;
                        for (int col = 0; col < std::min(nc, 6); ++col) {
                            if (eigvals[col] >= -0.05) break;
                            const double* v = H.data() + (size_t)col * (size_t)nc;
                            int n_pos = 0, n_neg = 0;
                            double thr = 0.25 / std::sqrt((double)nc);
                            for (int r = 0; r < nc; ++r) {
                                if (v[r] > thr) ++n_pos;
                                else if (v[r] < -thr) ++n_neg;
                            }
                            if (n_pos >= 2 && n_neg >= 2) {
                                double cross_j = 0.0; int cross_n = 0;
                                for (int r1 = 0; r1 < nc; ++r1) {
                                    if (v[r1] <= thr) continue;
                                    for (int r2 = 0; r2 < nc; ++r2) {
                                        if (v[r2] >= -thr) continue;
                                        if (sh_c[(size_t)r1 * nc + r2] > 0) {
                                            cross_j += J[(size_t)r1 * nc + r2];
                                            ++cross_n;
                                        }
                                    }
                                }
                                if (cross_n > 0 && cross_j / cross_n < -1.5) {
                                    contrast_cols.push_back(col);
                                }
                            }
                        }

                        K_loc = std::clamp(1 + (int)contrast_cols.size(), 1, 6);

                        if (K_loc >= 2) {
                            // Spectral embedding on core reads -> deterministic farthest-point k-means++
                            int dim = (int)contrast_cols.size();
                            std::vector<std::vector<double>> X(nc, std::vector<double>(dim, 0.0));
                            for (int a = 0; a < nc; ++a) {
                                double norm2 = 0.0;
                                for (int d = 0; d < dim; ++d) {
                                    double val = H[(size_t)contrast_cols[d] * nc + a] * std::sqrt(std::abs(eigvals[contrast_cols[d]]));
                                    X[a][d] = val;
                                    norm2 += val * val;
                                }
                                double inv = 1.0 / std::sqrt(norm2 + 1e-12);
                                for (int d = 0; d < dim; ++d) X[a][d] *= inv;
                            }

                            std::vector<int> centers;
                            int c0 = 0; double best_n = -1.0;
                            for (int a = 0; a < nc; ++a) {
                                double s = 0.0;
                                for (int d = 0; d < dim; ++d) s += std::abs(H[(size_t)contrast_cols[d] * nc + a]);
                                if (s > best_n) { best_n = s; c0 = a; }
                            }
                            centers.push_back(c0);
                            for (int k = 1; k < K_loc; ++k) {
                                int far_a = 0; double far_d = -1.0;
                                for (int a = 0; a < nc; ++a) {
                                    double dmin = 1e300;
                                    for (int c : centers) {
                                        double dist = 0.0;
                                        for (int d = 0; d < dim; ++d) { double df = X[a][d] - X[c][d]; dist += df * df; }
                                        if (dist < dmin) dmin = dist;
                                    }
                                    if (dmin > far_d) { far_d = dmin; far_a = a; }
                                }
                                centers.push_back(far_a);
                            }

                            std::vector<std::vector<double>> cent(K_loc, std::vector<double>(dim, 0.0));
                            for (int k = 0; k < K_loc; ++k) cent[k] = X[centers[k]];
                            std::vector<int> cl_core(nc, 0);
                            for (int it = 0; it < 10; ++it) {
                                for (int a = 0; a < nc; ++a) {
                                    int bk = 0; double bd = 1e300;
                                    for (int k = 0; k < K_loc; ++k) {
                                        double dist = 0.0;
                                        for (int d = 0; d < dim; ++d) { double df = X[a][d] - cent[k][d]; dist += df * df; }
                                        if (dist < bd) { bd = dist; bk = k; }
                                    }
                                    cl_core[a] = bk;
                                }
                                for (int k = 0; k < K_loc; ++k) {
                                    std::fill(cent[k].begin(), cent[k].end(), 0.0);
                                    int cnt_k = 0;
                                    for (int a = 0; a < nc; ++a) {
                                        if (cl_core[a] == k) {
                                            ++cnt_k;
                                            for (int d = 0; d < dim; ++d) cent[k][d] += X[a][d];
                                        }
                                    }
                                    if (cnt_k > 0) for (int d = 0; d < dim; ++d) cent[k][d] /= cnt_k;
                                }
                            }

                            // Now build FULL active neighborhood allele matrix (node 0 = u, 1..nf-1 = all_active)
                            // Initialize core nodes from Bethe-Hessian k-means, non-core tail nodes uniformly!
                            int nf = 1 + (int)all_active.size();
                            std::vector<uint8_t> Yf((size_t)nf * (size_t)S_poly, 255);
                            std::vector<double> eps_f(nf, std::clamp(templates[u].rle_err_rate, 0.003, 0.12));
                            std::vector<double> w_f(nf, 1.0);
                            for (int s = 0; s < S_poly; ++s) Yf[s] = base2code(RU.bases[poly_sites[s].pos]);

                            std::unordered_map<int, int> nbr_to_core;
                            for (int a = 1; a < nc; ++a) nbr_to_core[core_idx[a - 1]] = a;

                            std::vector<std::vector<double>> belief(nf, std::vector<double>(K_loc, 1.0 / K_loc));
                            for (int k = 0; k < K_loc; ++k) belief[0][k] = (k == cl_core[0]) ? 0.85 : (0.15 / (K_loc - 1));

                            for (int a = 1; a < nf; ++a) {
                                int ni = all_active[a - 1];
                                const auto& ne = nbrs[ni];
                                eps_f[a] = std::clamp(ne.eps_rle, 0.003, 0.12);
                                w_f[a] = ne.weight;
                                for (int s = 0; s < S_poly; ++s) {
                                    int p = poly_sites[s].pos;
                                    if (p >= ne.u_beg && p < ne.u_end) {
                                        uint8_t al = ne.alleles[p - ne.u_beg];
                                        if (al < 4) Yf[(size_t)a * S_poly + s] = al;
                                    }
                                }
                                auto it = nbr_to_core.find(ni);
                                if (it != nbr_to_core.end()) {
                                    int ccl = cl_core[it->second];
                                    for (int k = 0; k < K_loc; ++k) belief[a][k] = (k == ccl) ? 0.85 : (0.15 / (K_loc - 1));
                                }
                            }

                            // Damped Leave-One-Out Potts Mean-Field on full Bipartite Read-Polymorphic-Column Factor Graph!
                            auto run_potts_bp = [&](int& K_cur, std::vector<std::vector<double>>& b) {
                                const double damp = 0.5;
                                std::vector<double> pi(K_cur, 1.0 / K_cur);
                                std::vector<std::vector<std::array<double, 4>>> L_col(
                                    S_poly, std::vector<std::array<double, 4>>(K_cur, {0, 0, 0, 0}));

                                for (int iter = 0; iter < 25; ++iter) {
                                    for (int k = 0; k < K_cur; ++k) {
                                        double sk = 0.5;
                                        for (int a = 0; a < nf; ++a) sk += b[a][k];
                                        pi[k] = sk / (nf + 0.5 * K_cur);
                                    }
                                    for (int s = 0; s < S_poly; ++s) {
                                        for (int k = 0; k < K_cur; ++k) L_col[s][k] = {0, 0, 0, 0};
                                        for (int a = 0; a < nf; ++a) {
                                            uint8_t y = Yf[(size_t)a * S_poly + s];
                                            if (y >= 4) continue;
                                            double lp_hit = std::log(1.0 - eps_f[a]);
                                            double lp_miss = std::log(eps_f[a] / 3.0);
                                            for (int k = 0; k < K_cur; ++k) {
                                                double bk = b[a][k] * w_f[a];
                                                if (bk < 1e-6) continue;
                                                for (int c = 0; c < 4; ++c) {
                                                    L_col[s][k][c] += bk * ((c == y) ? lp_hit : lp_miss);
                                                }
                                            }
                                        }
                                    }

                                    double max_diff = 0.0;
                                    for (int a = 0; a < nf; ++a) {
                                        double log_b_new[8];
                                        double lp_hit = std::log(1.0 - eps_f[a]);
                                        double lp_miss = std::log(eps_f[a] / 3.0);
                                        for (int k = 0; k < K_cur; ++k) {
                                            double lb = std::log(std::max(1e-9, pi[k]));
                                            double bk = b[a][k] * w_f[a];
                                            for (int s = 0; s < S_poly; ++s) {
                                                uint8_t y = Yf[(size_t)a * S_poly + s];
                                                if (y >= 4) continue;
                                                double cav[4];
                                                for (int c = 0; c < 4; ++c) {
                                                    cav[c] = L_col[s][k][c] - bk * ((c == y) ? lp_hit : lp_miss);
                                                }
                                                double lse_cav = log_sum_exp(cav, 4);
                                                double terms[4];
                                                for (int c = 0; c < 4; ++c) {
                                                    terms[c] = (cav[c] - lse_cav) + ((c == y) ? lp_hit : lp_miss);
                                                }
                                                lb += log_sum_exp(terms, 4);
                                            }
                                            log_b_new[k] = lb;
                                        }
                                        double lse = log_sum_exp(log_b_new, K_cur);
                                        for (int k = 0; k < K_cur; ++k) {
                                            double p_new = std::exp(std::max(-50.0, log_b_new[k] - lse));
                                            double p_damped = (1.0 - damp) * b[a][k] + damp * p_new;
                                            double df = std::abs(p_damped - b[a][k]);
                                            if (df > max_diff) max_diff = df;
                                            b[a][k] = p_damped;
                                        }
                                        double sb = 0.0;
                                        for (int k = 0; k < K_cur; ++k) sb += b[a][k];
                                        for (int k = 0; k < K_cur; ++k) b[a][k] /= std::max(1e-12, sb);
                                    }
                                    if (max_diff < 1e-4) break;
                                }
                            };

                            run_potts_bp(K_loc, belief);

                            // Self-calibrating guard: merge empty states or states with < 2 confident allele differences!
                            bool merged_any = true;
                            while (merged_any && K_loc > 1) {
                                merged_any = false;
                                std::vector<double> eff_n(K_loc, 0.0);
                                std::vector<std::vector<int>> prof(K_loc, std::vector<int>(S_poly, -1));
                                for (int k = 0; k < K_loc; ++k) {
                                    for (int a = 0; a < nf; ++a) eff_n[k] += belief[a][k];
                                    for (int s = 0; s < S_poly; ++s) {
                                        double cnt[4] = {0, 0, 0, 0};
                                        double tot = 0.0;
                                        for (int a = 0; a < nf; ++a) {
                                            uint8_t y = Yf[(size_t)a * S_poly + s];
                                            if (y < 4) { cnt[y] += belief[a][k]; tot += belief[a][k]; }
                                        }
                                        if (tot >= 1.5) {
                                            int bc = 0;
                                            for (int c = 1; c < 4; ++c) if (cnt[c] > cnt[bc]) bc = c;
                                            if (cnt[bc] / tot >= 0.70) prof[k][s] = bc;
                                        }
                                    }
                                }

                                int drop_k = -1, merge_into = -1;
                                for (int k = 0; k < K_loc; ++k) {
                                    if (eff_n[k] < 1.5) { drop_k = k; merge_into = (k == 0) ? 1 : 0; break; }
                                }
                                if (drop_k < 0) {
                                    for (int k1 = 0; k1 < K_loc && drop_k < 0; ++k1) {
                                        for (int k2 = k1 + 1; k2 < K_loc; ++k2) {
                                            int n_diff = 0;
                                            for (int s = 0; s < S_poly; ++s) {
                                                if (prof[k1][s] >= 0 && prof[k2][s] >= 0 && prof[k1][s] != prof[k2][s]) {
                                                    ++n_diff;
                                                }
                                            }
                                            if (n_diff < 1 || (S_poly >= 10 && n_diff < 2)) {
                                                drop_k = k2;
                                                merge_into = k1;
                                                break;
                                            }
                                        }
                                    }
                                }
                                if (drop_k >= 0) {
                                    for (int a = 0; a < nf; ++a) {
                                        belief[a][merge_into] += belief[a][drop_k];
                                        belief[a].erase(belief[a].begin() + drop_k);
                                    }
                                    --K_loc;
                                    merged_any = true;
                                    if (K_loc >= 2) run_potts_bp(K_loc, belief);
                                }
                            }

                            if (K_loc >= 2) {
                                int ku = 0;
                                for (int k = 1; k < K_loc; ++k) if (belief[0][k] > belief[0][ku]) ku = k;

                                // Compute pairwise J(u, a) for EVERY active neighbor and emit directional vote!
                                const uint8_t* Y0 = Yf.data();
                                for (int a = 1; a < nf; ++a) {
                                    int ni = all_active[a - 1];
                                    double p_same = belief[a][ku];
                                    same_hap_prob[ni] = p_same;

                                    double eps_0a = std::clamp(eps_f[0] + eps_f[a], 0.006, 0.18);
                                    double j0a = 0.0;
                                    int sh = 0, mm = 0;
                                    const uint8_t* Ya = Yf.data() + (size_t)a * S_poly;
                                    for (int s = 0; s < S_poly; ++s) {
                                        uint8_t c0 = Y0[s], ca = Ya[s];
                                        if (c0 == 255 || ca == 255) continue;
                                        ++sh;
                                        double f = poly_sites[s].maf;
                                        double p_agree_diff = std::clamp(1.0 - 2.0 * f * (1.0 - f), 0.35, 0.80);
                                        if (c0 == ca) j0a += std::log((1.0 - eps_0a) / p_agree_diff);
                                        else { ++mm; j0a += std::log(eps_0a / (1.0 - p_agree_diff)); }
                                    }

                                    int oi = nbrs[ni].ovl_idx;
                                    bool u_is_ov_u = (overlaps[oi].u == u);
                                    if (u_is_ov_u) {
                                        votes[oi].prob_u = p_same;
                                        votes[oi].j_u = j0a;
                                        votes[oi].poly_u = sh;
                                        votes[oi].mm_u = mm;
                                    } else {
                                        votes[oi].prob_v = p_same;
                                        votes[oi].j_v = j0a;
                                        votes[oi].poly_v = sh;
                                        votes[oi].mm_v = mm;
                                    }
                                }

                                double hap_cov_bases = (double)Lu;
                                for (int j = 0; j < M_nbrs; ++j) {
                                    hap_cov_bases += same_hap_prob[j] * (double)(nbrs[j].u_end - nbrs[j].u_beg) * nbrs[j].weight;
                                }
                                sum.hap_depth[u] = hap_cov_bases / (double)Lu;
                            }
                        }
                    }
                }
            }
        }

        sum.k_loc[u] = K_loc;

        // ---------------------------------------------------------------------
        // Step 3d: Deletion-Restoring, Strand-Balanced, Regime-Weighted MAP RLE Denoising!
        // ---------------------------------------------------------------------
        RLESeq den = RU;
        std::vector<std::array<double, 5>> w_pos(Lu, {0, 0, 0, 0, 0});
        std::vector<std::array<double, 5>> w_neg(Lu, {0, 0, 0, 0, 0});
        std::vector<double> w_tot_pos(Lu, 0.0), w_tot_neg(Lu, 0.0);
        std::vector<int> n_pos_col(Lu, 0), n_neg_col(Lu, 0);

        // Track consensus insertions before each column t (for restoring deletions in read u!)
        std::vector<std::array<double, 4>> ins_w_pos(Lu, {0, 0, 0, 0});
        std::vector<std::array<double, 4>> ins_w_neg(Lu, {0, 0, 0, 0});
        std::vector<double> ins_run_sum(Lu, 0.0), ins_run_w(Lu, 0.0);

        // Mark screened polymorphic columns so unphased short super-reads (0 shared SNPs)
        // polish monomorphic & homopolymer columns cleanly without ever contaminating phased het SNPs!
        std::vector<uint8_t> is_poly_col(Lu, 0);
        for (const auto& ps : poly_sites) is_poly_col[ps.pos] = 1;

        auto regime_w = [](double eps) {
            double e = std::max(0.002, eps);
            return 1.0 / e;
        };
        double wu_self = regime_w(templates[u].rle_err_rate);
        for (int t = 0; t < Lu; ++t) {
            w_pos[t][base2code(RU.bases[t])] += wu_self;
            w_tot_pos[t] += wu_self;
            n_pos_col[t] = 1;
        }
        for (int j = 0; j < M_nbrs; ++j) {
            double ps = same_hap_prob[j];
            const auto& ne = nbrs[j];
            bool is_sr = templates[ne.tid].is_superread;
            if (K_loc >= 2) {
                if (is_sr && ps < 0.88) continue;
                if (!is_sr && ps < 0.70) continue;
            }
            // For short super-reads that shared 0 screened SNPs on a phased read (ps stayed 1.0 by default),
            // allow them to polish monomorphic columns & homopolymers, NEVER polymorphic SNP columns!
            bool unphased_sr = (K_loc >= 2 && is_sr && ps == 1.0);
            double w = ps * ne.weight * regime_w(ne.eps_rle);
            for (int t = ne.u_beg; t < ne.u_end; ++t) {
                if (unphased_sr && is_poly_col[t]) continue;
                uint8_t a = ne.alleles[t - ne.u_beg];
                if (a > 4) continue;
                if (!ne.rc_rel) { w_pos[t][a] += w; w_tot_pos[t] += w; n_pos_col[t]++; }
                else { w_neg[t][a] += w; w_tot_neg[t] += w; n_neg_col[t]++; }
            }
            for (const auto& ie : ne.ins_events) {
                if (ie.u_pos <= 0 || ie.u_pos >= Lu || ie.base >= 4) continue;
                if (unphased_sr && is_poly_col[ie.u_pos]) continue;
                if (!ne.rc_rel) ins_w_pos[ie.u_pos][ie.base] += w;
                else ins_w_neg[ie.u_pos][ie.base] += w;
                double whp = ps * ne.weight * regime_w(ne.eps_rle);
                ins_run_sum[ie.u_pos] += whp * (double)ie.run;
                ins_run_w[ie.u_pos] += whp;
            }
        }

        std::string new_b;
        std::vector<uint16_t> new_r;
        new_b.reserve((size_t)Lu + 64);
        new_r.reserve((size_t)Lu + 64);

        auto push_rle_base = [&](char cb, uint16_t rl) {
            if (rl == 0) rl = 1;
            if (!new_b.empty() && new_b.back() == cb) {
                new_r.back() = (uint16_t)std::min(65000, (int)new_r.back() + (int)rl);
            } else {
                new_b.push_back(cb);
                new_r.push_back(rl);
            }
        };

        for (int t = 0; t < Lu; ++t) {
            // Apply 50/50 strand balance ONLY when both strands have >= 3 reads AND comparable regime precision
            // (defeats single-strand motif errors while letting high-accuracy regimes dominate noisy ones)
            bool balance_strands = (n_pos_col[t] >= 3 && n_neg_col[t] >= 3 &&
                                    w_tot_pos[t] <= 5.0 * w_tot_neg[t] && w_tot_neg[t] <= 5.0 * w_tot_pos[t]);

            // 1. Restore deleted RLE base before column t if >50% of same-haplotype precision-weighted neighbors insert it!
            if (t > 0) {
                double tot_ins_p = ins_w_pos[t][0] + ins_w_pos[t][1] + ins_w_pos[t][2] + ins_w_pos[t][3];
                double tot_ins_n = ins_w_neg[t][0] + ins_w_neg[t][1] + ins_w_neg[t][2] + ins_w_neg[t][3];
                double frac_ins = balance_strands
                    ? 0.5 * (tot_ins_p / std::max(1e-9, w_tot_pos[t])) + 0.5 * (tot_ins_n / std::max(1e-9, w_tot_neg[t]))
                    : (tot_ins_p + tot_ins_n) / std::max(1e-9, w_tot_pos[t] + w_tot_neg[t]);
                if (frac_ins > 0.50) {
                    int bi = 0;
                    double best_iw = -1.0;
                    for (int b = 0; b < 4; ++b) {
                        double iw = ins_w_pos[t][b] + ins_w_neg[t][b];
                        if (iw > best_iw) { best_iw = iw; bi = b; }
                    }
                    uint16_t rl_ins = (ins_run_w[t] > 0.0)
                        ? (uint16_t)std::clamp((int)std::llround(ins_run_sum[t] / ins_run_w[t]), 1, 31)
                        : 1;
                    push_rle_base(code2base((uint8_t)bi), rl_ins);
                }
            }

            // 2. Call regime-precision-weighted, guarded-strand-balanced MAP RLE base at column t
            int best_a = base2code(RU.bases[t]);
            double best_s = -1.0;
            for (int a = 0; a < 5; ++a) {
                double sc = balance_strands
                    ? 0.5 * (w_pos[t][a] / w_tot_pos[t]) + 0.5 * (w_neg[t][a] / w_tot_neg[t])
                    : (w_pos[t][a] + w_neg[t][a]) / std::max(1e-9, w_tot_pos[t] + w_tot_neg[t]);
                if (sc > best_s) { best_s = sc; best_a = a; }
            }
            if (best_a == 4) continue; // spurious RLE insertion in u -> delete

            // 3. Precision-weighted median run-length (uncapped uint16_t: preserves 45-70+ bp homopolymers!)
            std::vector<std::pair<uint16_t, double>> rl_obs;
            rl_obs.reserve(M_nbrs + 1);
            double wsum = 0.0;
            double w_self_hp = regime_w(templates[u].rle_err_rate);
            if (base2code(RU.bases[t]) == best_a && t > 1 && t + 2 < Lu) {
                rl_obs.emplace_back(RU.runs[t], w_self_hp);
                wsum += w_self_hp;
            }
            for (int j = 0; j < M_nbrs; ++j) {
                if (same_hap_prob[j] < 0.5) continue;
                const auto& ne = nbrs[j];
                // Exclude read boundary positions (within 2 RLE bases of overlap end) to prevent truncated-run bias
                if (t <= ne.u_beg + 1 || t >= ne.u_end - 2) continue;
                if (ne.alleles[t - ne.u_beg] == best_a) {
                    uint16_t rl = std::max<uint16_t>(1, ne.runs[t - ne.u_beg]);
                    double whp = same_hap_prob[j] * ne.weight * regime_w(ne.eps_rle);
                    rl_obs.emplace_back(rl, whp);
                    wsum += whp;
                }
            }
            uint16_t best_rl = RU.runs[t];
            if (!rl_obs.empty() && wsum > 0.0) {
                std::sort(rl_obs.begin(), rl_obs.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
                double acc = 0.0;
                for (const auto& [rl, wv] : rl_obs) {
                    acc += wv;
                    if (acc >= 0.5 * wsum) { best_rl = rl; break; }
                }
            }
            push_rle_base(code2base((uint8_t)best_a), best_rl);
        }

        den.bases = std::move(new_b);
        den.runs = std::move(new_r);
        int rlen = 0;
        for (uint16_t rv : den.runs) rlen += rv;
        den.raw_len = rlen;
        sum.denoised_rle[u] = std::move(den);
    }

    sum.n_poly_sites_total = total_poly_acc;

    // -------------------------------------------------------------------------
    // Step 4: Symmetrized Cross-Haplotype Edge Cutting!
    // -------------------------------------------------------------------------
    for (size_t oi = 0; oi < overlaps.size(); ++oi) {
        auto& ov = overlaps[oi];
        if (!ov.keep_edge) continue;
        const auto& vt = votes[oi];

        int max_poly = std::max(vt.poly_u, vt.poly_v);

        ov.phase_prob = 0.5 * (vt.prob_u + vt.prob_v);
        ov.j_llr = 0.5 * (vt.j_u + vt.j_v);
        ov.shared_poly = max_poly;

        // Symmetric reciprocal cross-haplotype edge cut:
        // Both endpoints u and v observe the same shared polymorphic window, so a true cross-haplotype
        // overlap is rejected reciprocally by BOTH u and v. An isolated false K>=2 call on a single noisy
        // read u cannot unilaterally sever overlaps with its K=1 neighbors or create orphan duplicates!
        int min_mm = std::min(vt.mm_u, vt.mm_v);
        if (min_mm >= 2 && vt.prob_u < 0.45 && vt.prob_v < 0.45 && (vt.j_u + vt.j_v) < -3.0) {
            ov.keep_edge = false;
            sum.n_cross_hap_cut++;
        }
    }

    return sum;
}

} // namespace carina
