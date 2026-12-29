#pragma once

#include <algorithm>
#include <bit>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <string_view>
#include <vector>

namespace carina::v10::detail {

// Levenshtein distance. Furthest-reaching diagonals need O(n + d^2) steps, banded 64-bit rows O(n * band / 64),
// and unbanded columns O(n m / 64) whatever the distance is. Shared prefixes and suffixes do not alter distance.
class EditDistance {
public:
    int operator()(std::string_view a, std::string_view b) {
        trim_ends(a, b);
        if (a.size() > b.size()) std::swap(a, b);
        const int64_t n = (int64_t)a.size(), m = (int64_t)b.size();
        if (n == 0) return (int)m;
        const int64_t columns = (n + 63) / 64 * m;
        const int64_t diff = m - n;
        const int64_t diag_budget = std::min<int64_t>(columns, 65536);
        if (diff * diff <= diag_budget) {
            const int d = by_diagonals(a, b, diag_budget);
            if (d >= 0) return d;
        }
        if ((n + 63) / 64 >= 12) {
            const int d = by_doubling_band(a, b);
            if (d >= 0) return d;
        }
        return by_columns(a, b);
    }

    void prepare(std::string_view a) {
        prep_a_ = a;
        const size_t n = a.size(), W = (n + 63) / 64;
        prep_W_ = W;
        prep_dna_ = true;
        for (const char c : a) {
            if (c != 'A' && c != 'C' && c != 'G' && c != 'T' && c != 'N') { prep_dna_ = false; break; }
        }
        if (n == 0) return;
        const size_t alpha = prep_dna_ ? 6 : 256; // slot 5 = all-zeros for characters outside ACGTN
        prep_same_.assign(alpha * W, 0ULL);
        if (prep_dna_) {
            for (size_t i = 0; i < n; ++i) prep_same_[dna5(a[i]) * W + (i >> 6)] |= 1ULL << (i & 63);
        } else {
            for (size_t i = 0; i < n; ++i) prep_same_[(size_t)(uint8_t)a[i] * W + (i >> 6)] |= 1ULL << (i & 63);
        }
    }

    int against_prepared(std::string_view b) {
        if (prep_a_.empty()) return (int)b.size();
        if (b.empty()) return (int)prep_a_.size();
        // Exact prefix + suffix trim before diagonal / banded checks; keep 64-base word boundary for prep_same_ fallback.
        std::string_view a_sub = prep_a_, b_sub = b;
        const size_t pre = (size_t)slide(a_sub, b_sub, 0, 0);
        const size_t suf = slide_back(a_sub.substr(pre), b_sub.substr(pre));
        std::string_view a_trim = a_sub.substr(pre, a_sub.size() - pre - suf);
        std::string_view b_trim = b_sub.substr(pre, b_sub.size() - pre - suf);
        if (a_trim.empty()) return (int)b_trim.size();
        if (b_trim.empty()) return (int)a_trim.size();

        const int64_t nt = (int64_t)a_trim.size(), mt = (int64_t)b_trim.size();
        const int64_t cols_t = ((std::min(nt, mt) + 63) / 64) * std::max(nt, mt);
        const int64_t diff_t = std::abs(nt - mt);
        const int64_t diag_budget = std::min<int64_t>(cols_t / 2, 65536);
        if (diff_t * diff_t <= diag_budget) {
            const int d = by_diagonals(a_trim, b_trim, diag_budget);
            if (d >= 0) return d;
        }
        // Word-aligned sub-range [w0 .. W_end) reuses prep_same_ directly with zero bit shifts and zero bsame_ rebuild!
        const size_t w0 = pre / 64u;
        const size_t skip = w0 * 64u;
        const size_t a_len = prep_a_.size() - skip - suf;
        const std::string_view b_word = b.substr(skip, b.size() - skip - suf);
        if (a_len == 0) return (int)b_word.size();
        if (b_word.empty()) return (int)a_len;
        const size_t words = (a_len + 63u) / 64u;
        if (prep_dna_ && words >= 3u) {
            const int d = by_doubling_band_prepared(b_word, (int64_t)a_len, prep_same_.data() + w0, prep_W_);
            if (d >= 0) return d;
        }
        return by_columns_with(a_len, words, prep_same_.data() + w0, prep_W_, prep_dna_, b_word);
    }

    // -1 if the distance is not found within `steps` diagonals.
    int by_diagonals(std::string_view a, std::string_view b, int64_t steps) {
        const int n = (int)a.size(), m = (int)b.size();
        reach_.assign((size_t)(n + m + 3), -2);
        int* const at = reach_.data() + n + 1;
        for (int e = 0; ; ++e) {
            const int lo = std::max(-e, -n), hi = std::min(e, m);
            steps -= hi - lo + 1;
            if (steps < 0 && e > 0) return -1;
            int left = -2;
            for (int k = lo; k <= hi; ++k) {
                const int was = at[k];
                int i = e == 0 ? 0 : std::max({left, was + 1, at[k + 1] + 1});
                left = was;
                i = std::min({i, n, m - k});
                if (i < 0 || i + k < 0) { at[k] = -2; continue; }
                i = slide(a, b, i, i + k);
                if (i == n && i + k == m) return e;
                at[k] = i;
            }
        }
    }

    // Bit-vectors of vertical differences (Myers 1999, Hyyro 2003), from end to end.
    int by_columns(std::string_view a, std::string_view b) {
        const size_t n = a.size(), W = (n + 63) / 64;
        if (n == 0) return (int)b.size();
        if (b.empty()) return (int)n;
        bool dna = true;
        for (const char c : a) {
            if (c != 'A' && c != 'C' && c != 'G' && c != 'T' && c != 'N') { dna = false; break; }
        }
        if (dna) {
            same_.assign(5 * W, 0ULL);
            for (size_t i = 0; i < n; ++i) same_[dna5(a[i]) * W + (i >> 6)] |= 1ULL << (i & 63);
        } else {
            same_.assign(256 * W, 0ULL);
            for (size_t i = 0; i < n; ++i) same_[(size_t)(uint8_t)a[i] * W + (i >> 6)] |= 1ULL << (i & 63);
        }
        return by_columns_with(n, W, same_.data(), W, dna, b);
    }

private:
    static inline size_t dna5(char c) noexcept {
        switch (c) {
            case 'A': return 0;
            case 'C': return 1;
            case 'G': return 2;
            case 'T': return 3;
            case 'N': return 4;
            default: return 5;
        }
    }

    static inline size_t slide_back(std::string_view a, std::string_view b) noexcept {
        size_t na = a.size(), nb = b.size(), k = 0;
        const size_t lim = std::min(na, nb);
        while (k + 8 <= lim) {
            uint64_t x, y;
            std::memcpy(&x, a.data() + na - k - 8, 8);
            std::memcpy(&y, b.data() + nb - k - 8, 8);
            if (x != y) {
                if constexpr (std::endian::native == std::endian::little) {
                    return k + (size_t)(std::countl_zero(x ^ y) >> 3);
                } else {
                    return k + (size_t)(std::countr_zero(x ^ y) >> 3);
                }
            }
            k += 8;
        }
        while (k < lim && a[na - 1 - k] == b[nb - 1 - k]) ++k;
        return k;
    }

    static inline void trim_ends(std::string_view& a, std::string_view& b) noexcept {
        const size_t pre = (size_t)slide(a, b, 0, 0);
        a.remove_prefix(pre);
        b.remove_prefix(pre);
        const size_t suf = slide_back(a, b);
        a.remove_suffix(suf);
        b.remove_suffix(suf);
    }

    // Exact Ukkonen doubling-band 64-bit horizontal-difference Myers (n <= m).
    // Returns exact Levenshtein distance when distance <= m/3, else -1 to trigger unbanded by_columns.
    int by_doubling_band(std::string_view a, std::string_view b) {
        const int64_t n = (int64_t)a.size(), m = (int64_t)b.size();
        const int64_t words = (m + 63) / 64;
        bool dna = true;
        for (const char c : b) {
            if (c != 'A' && c != 'C' && c != 'G' && c != 'T' && c != 'N') { dna = false; break; }
        }
        if (dna) {
            bsame_.assign((size_t)(6 * words), 0ULL); // slot 5 = all-zeros for letters outside ACGTN
            for (int64_t j = 0; j < m; ++j) bsame_[dna5(b[(size_t)j]) * (size_t)words + (size_t)(j >> 6)] |= 1ULL << (j & 63);
        } else {
            bsame_.assign((size_t)words, 0ULL);
            bline_.fill(0);
            for (int64_t j = 0; j < m; ++j) {
                auto& ln = bline_[(uint8_t)b[(size_t)j]];
                if (ln == 0) { ln = bsame_.size(); bsame_.resize(bsame_.size() + (size_t)words, 0ULL); }
                bsame_[ln + (size_t)(j >> 6)] |= 1ULL << (j & 63);
            }
        }
        const int64_t diff = m - n; // >= 0 since n <= m
        int64_t spare = std::max<int64_t>(64, std::min<int64_t>(256, n / 16));
        for (; diff + 2 * spare < (n * 2) / 3; spare *= 2) {
            const int64_t E = diff + 2 * spare;
            const int64_t below = -spare, above = diff + spare;
            bh_up_.assign((size_t)words, ~0ULL);
            bh_dn_.assign((size_t)words, 0ULL);
            // Track exact DP value D(i, lo_prev) at the left edge of the active band!
            int64_t lo_prev = 0, d_at_lo = 0;
            for (int64_t i = 1; i <= n; ++i) {
                const int64_t lo = std::max<int64_t>(0, i + below - 1);
                const int64_t hi = std::min<int64_t>(m, i + above);
                // Advance lo_prev -> lo along row (i - 1) using horizontal deltas before overwriting bh_up_/bh_dn_!
                while (lo_prev < lo) {
                    const uint64_t bit = 1ULL << (lo_prev & 63);
                    const size_t wl = (size_t)(lo_prev >> 6);
                    d_at_lo += ((bh_up_[wl] & bit) ? 1 : 0) - ((bh_dn_[wl] & bit) ? 1 : 0);
                    ++lo_prev;
                }
                const uint64_t* const same = dna
                    ? (bsame_.data() + std::min<size_t>(5u, dna5(a[(size_t)i - 1])) * (size_t)words)
                    : (bsame_.data() + bline_[(uint8_t)a[(size_t)i - 1]]);
                uint64_t up_in = 1ULL, down_in = 0ULL;
                const int64_t w_beg = lo / 64;
                for (int64_t w = w_beg; w * 64 < hi; ++w) {
                    const uint64_t in = (w == w_beg ? ~0ULL << (lo % 64) : ~0ULL)
                                      & (hi - w * 64 < 64 ? ~(~0ULL << (hi - w * 64)) : ~0ULL);
                    const uint64_t eq = same[w] & in, hp = bh_up_[(size_t)w] & in, hn = bh_dn_[(size_t)w] & in;
                    const uint64_t g = eq | hn | down_in;
                    const uint64_t z = g | (((g & hp) + hp) ^ hp), vn = z & hp, vp = hn | ~(z | hp);
                    const uint64_t left_n = (vn << 1) | down_in, left_p = (vp << 1) | up_in;
                    if (w == w_beg) {
                        const uint64_t lbit = 1ULL << (lo & 63);
                        d_at_lo += ((left_p & lbit) ? 1 : 0) - ((left_n & lbit) ? 1 : 0);
                    }
                    bh_up_[(size_t)w] = left_n | ~(z | left_p) | ~in;
                    bh_dn_[(size_t)w] = z & left_p & in;
                    up_in = vp >> 63;
                    down_in = vn >> 63;
                }
            }
            // Sum horizontal deltas from lo_prev to m along row n!
            int64_t d = d_at_lo;
            for (int64_t j = lo_prev; j < m; ) {
                if ((j & 63) == 0 && j + 64 <= m) {
                    const size_t w = (size_t)(j >> 6);
                    d += std::popcount(bh_up_[w]) - std::popcount(bh_dn_[w]);
                    j += 64;
                } else {
                    const size_t w = (size_t)(j >> 6);
                    const uint64_t mask = (~0ULL << (j & 63)) & (m - (w * 64) < 64 ? ~(~0ULL << (m - w * 64)) : ~0ULL);
                    d += std::popcount(bh_up_[w] & mask) - std::popcount(bh_dn_[w] & mask);
                    j = std::min<int64_t>(m, (int64_t)(w + 1) * 64);
                }
            }
            if (d <= E) return (int)d;
        }
        return -1;
    }

    // Zero-rebuild Ukkonen doubling-band 64-bit horizontal-difference Myers against precomputed `prep_same_`
    // (handles both m >= n and m < n via exact triangle-inequality band [min(0, m-n)-spare .. max(0, m-n)+spare]).
    int by_doubling_band_prepared(std::string_view a, int64_t m, const uint64_t* tbl, size_t tbl_stride) {
        const int64_t n = (int64_t)a.size();
        const int64_t words = (m + 63) / 64;
        const int64_t sdiff = m - n, adiff = std::abs(sdiff);
        const int64_t min_len = std::min(n, m);
        int64_t spare = std::max<int64_t>(64, std::min<int64_t>(256, min_len / 16));
        for (; adiff + 2 * spare < (min_len * 2) / 3; spare *= 2) {
            const int64_t E = adiff + 2 * spare;
            const int64_t below = std::min<int64_t>(0, sdiff) - spare;
            const int64_t above = std::max<int64_t>(0, sdiff) + spare;
            bh_up_.assign((size_t)words, ~0ULL);
            bh_dn_.assign((size_t)words, 0ULL);
            int64_t lo_prev = 0, d_at_lo = 0;
            for (int64_t i = 1; i <= n; ++i) {
                const int64_t lo = std::max<int64_t>(0, i + below - 1);
                const int64_t hi = std::min<int64_t>(m, i + above);
                while (lo_prev < lo) {
                    const uint64_t bit = 1ULL << (lo_prev & 63);
                    const size_t wl = (size_t)(lo_prev >> 6);
                    d_at_lo += ((bh_up_[wl] & bit) ? 1 : 0) - ((bh_dn_[wl] & bit) ? 1 : 0);
                    ++lo_prev;
                }
                const uint64_t* const same = tbl + std::min<size_t>(5u, dna5(a[(size_t)i - 1])) * tbl_stride;
                uint64_t up_in = 1ULL, down_in = 0ULL;
                const int64_t w_beg = lo / 64;
                for (int64_t w = w_beg; w * 64 < hi; ++w) {
                    const uint64_t in = (w == w_beg ? ~0ULL << (lo % 64) : ~0ULL)
                                      & (hi - w * 64 < 64 ? ~(~0ULL << (hi - w * 64)) : ~0ULL);
                    const uint64_t eq = same[w] & in, hp = bh_up_[(size_t)w] & in, hn = bh_dn_[(size_t)w] & in;
                    const uint64_t g = eq | hn | down_in;
                    const uint64_t z = g | (((g & hp) + hp) ^ hp), vn = z & hp, vp = hn | ~(z | hp);
                    const uint64_t left_n = (vn << 1) | down_in, left_p = (vp << 1) | up_in;
                    if (w == w_beg) {
                        const uint64_t lbit = 1ULL << (lo & 63);
                        d_at_lo += ((left_p & lbit) ? 1 : 0) - ((left_n & lbit) ? 1 : 0);
                    }
                    bh_up_[(size_t)w] = left_n | ~(z | left_p) | ~in;
                    bh_dn_[(size_t)w] = z & left_p & in;
                    up_in = vp >> 63;
                    down_in = vn >> 63;
                }
            }
            int64_t d = d_at_lo;
            for (int64_t j = lo_prev; j < m; ) {
                if ((j & 63) == 0 && j + 64 <= m) {
                    const size_t w = (size_t)(j >> 6);
                    d += std::popcount(bh_up_[w]) - std::popcount(bh_dn_[w]);
                    j += 64;
                } else {
                    const size_t w = (size_t)(j >> 6);
                    const uint64_t mask = (~0ULL << (j & 63)) & (m - (w * 64) < 64 ? ~(~0ULL << (m - w * 64)) : ~0ULL);
                    d += std::popcount(bh_up_[w] & mask) - std::popcount(bh_dn_[w] & mask);
                    j = std::min<int64_t>(m, (int64_t)(w + 1) * 64);
                }
            }
            if (d <= E) return (int)d;
        }
        return -1;
    }

    int by_columns_with(size_t n, size_t W, const uint64_t* tbl, size_t tbl_stride, bool dna, std::string_view b) {
        up_.assign(W, ~0ULL);
        down_.assign(W, 0ULL);
        if (zero_.size() < W) zero_.assign(W, 0ULL);
        const uint64_t last = 1ULL << ((n - 1) & 63);
        const uint64_t last_mask = (n & 63u) ? ((1ULL << (n & 63u)) - 1ULL) : ~0ULL;
        int d = (int)n;
        for (const char c : b) {
            const uint64_t* eq;
            if (dna) {
                const size_t id = dna5(c);
                eq = id < 5 ? tbl + id * tbl_stride : zero_.data();
            } else {
                eq = tbl + (size_t)(uint8_t)c * tbl_stride;
            }
            uint64_t up_in = 1ULL, down_in = 0ULL;
            for (size_t w = 0; w < W; ++w) {
                const uint64_t eq_w = (w + 1 == W) ? (eq[w] & last_mask) : eq[w];
                const uint64_t pv = up_[w], mv = down_[w], e = eq_w | down_in;
                const uint64_t xv = eq_w | mv, xh = (((e & pv) + pv) ^ pv) | e;
                uint64_t ph = mv | ~(xh | pv), mh = pv & xh;
                if (w + 1 == W) d += (ph & last ? 1 : 0) - (mh & last ? 1 : 0);
                const uint64_t up_out = ph >> 63, down_out = mh >> 63;
                ph = (ph << 1) | up_in;
                mh = (mh << 1) | down_in;
                up_[w] = mh | ~(xv | ph);
                down_[w] = ph & xv;
                up_in = up_out;
                down_in = down_out;
            }
        }
        return d;
    }

    std::vector<int> reach_;
    std::vector<uint64_t> same_, prep_same_, up_, down_, zero_, bsame_, bh_up_, bh_dn_;
    std::array<size_t, 256> bline_{};
    std::string_view prep_a_;
    size_t prep_W_ = 0;
    bool prep_dna_ = true;

    static int slide(std::string_view a, std::string_view b, int i, int j) {
        const int n = (int)a.size(), m = (int)b.size();
        while (i + 8 <= n && j + 8 <= m) {
            uint64_t x, y;
            std::memcpy(&x, a.data() + i, 8);
            std::memcpy(&y, b.data() + j, 8);
            if (x != y) {
                if constexpr (std::endian::native == std::endian::little) {
                    return i + (std::countr_zero(x ^ y) >> 3);
                } else {
                    return i + (std::countl_zero(x ^ y) >> 3);
                }
            }
            i += 8; j += 8;
        }
        while (i < n && j < m && a[(size_t)i] == b[(size_t)j]) { ++i; ++j; }
        return i;
    }
};

// The path of the fewest edits from end to end: 64 cells of a row at a time (as in edit_band.hpp), within the band that holds all
// such paths. Of several the one whose gaps lie farthest to the left. Of a large table only every so many rows are kept, from which
// those in between are computed again.
class EditPath {
public:
    enum Step { kBoth, kLost, kGained }; // a base of each, one that only the first sequence has, or only the second

    explicit EditPath(size_t at_once = size_t{1} << 22) : at_once_(at_once) {} // words of a table that is kept whole

    // Calls visit(step) from the ends to the beginnings, for sequences that differ by `apart` edits.
    template <typename Visit>
    void backwards(std::string_view a, std::string_view b, int64_t apart, const Visit& visit) {
        // Identical right-hand suffix emits kBoth first, keeping all gaps strictly to the left (100% bit-exact!).
        size_t suf = 0;
        const size_t min_nm = std::min(a.size(), b.size());
        while (suf + 8u <= min_nm) {
            uint64_t wa, wb;
            std::memcpy(&wa, a.data() + a.size() - suf - 8u, 8);
            std::memcpy(&wb, b.data() + b.size() - suf - 8u, 8);
            if (wa != wb) break;
            suf += 8u;
        }
        while (suf < min_nm && a[a.size() - 1u - suf] == b[b.size() - 1u - suf]) ++suf;
        if (suf > 0) {
            for (size_t k = 0; k < suf; ++k) visit(kBoth);
            a.remove_suffix(suf);
            b.remove_suffix(suf);
        }
        const auto n = (int64_t)a.size(), m = (int64_t)b.size();
        if (n == 0) { for (int64_t j = m; j > 0; --j) visit(kGained); return; }
        if (m == 0) { for (int64_t i = n; i > 0; --i) visit(kLost); return; }
        const int64_t longer = m - n, spare = std::max<int64_t>(0, (apart - std::abs(longer)) / 2); // so many bases can be lost and gained in turn
        a_ = a;
        m_ = m;
        below_ = std::min<int64_t>(0, longer) - spare;
        above_ = std::max<int64_t>(0, longer) + spare;
        words_ = (m + 63) / 64;
        stride_ = std::min(words_, (above_ - below_ + 64) / 64 + 1);
        same_.assign((size_t)words_, 0ULL); // of letters that b lacks
        line_.fill(0);
        for (int64_t j = 0; j < m; ++j) {
            auto& line = line_[(uint8_t)b[(size_t)j]];
            if (line == 0) { line = same_.size(); same_.resize(same_.size() + (size_t)words_, 0ULL); }
            same_[line + (size_t)(j / 64)] |= 1ULL << (j % 64);
        }
        across_.assign((size_t)words_, {~0ULL, 0ULL});
        int64_t every = n;
        if ((uint64_t)(n * stride_) > at_once_) while (every * every > 4 * n) every /= 2;
        kept_.clear();
        for (int64_t i = 0; i + every < n; i += every) {
            kept_.insert(kept_.end(), across_.begin(), across_.end());
            rows(i, i + every, nullptr);
        }
        table_.resize((size_t)(every * stride_));
        int64_t i = n, j = m;
        for (int64_t beg = n == 0 ? 0 : (n - 1) / every * every; i > 0; beg -= every) {
            if (i < n) std::copy_n(kept_.begin() + (std::ptrdiff_t)(beg / every * words_), words_, across_.begin());
            rows(beg, i, table_.data());
            while (i > beg) {
                Step step = kLost;
                if (j > 0) {
                    const auto& way = table_[(size_t)((i - beg - 1) * stride_ + (j - 1) / 64 - first(i) / 64)];
                    const uint64_t bit = 1ULL << ((j - 1) % 64);
                    step = way.up & bit ? kLost : way.down & bit ? kGained : kBoth;
                }
                i -= step != kGained;
                j -= step != kLost;
                visit(step);
            }
        }
        for (; j > 0; --j) visit(kGained);
    }

private:
    struct Signs { uint64_t up, down; }; // differences of +1 and of -1; in the table: come from above, or from the left

    size_t at_once_;
    std::string_view a_;
    int64_t m_ = 0, below_ = 0, above_ = 0, words_ = 0, stride_ = 0;
    std::array<size_t, 256> line_{};
    std::vector<uint64_t> same_;
    std::vector<Signs> across_, kept_, table_; // between neighbours of the present row; of rows kept; the way to every cell

    int64_t first(int64_t i) const { return std::max<int64_t>(0, i + below_ - 1); }

    // Rows (from, to] from the differences along row `from`.
    void rows(int64_t from, int64_t to, Signs* table) {
        for (int64_t i = from + 1; i <= to; ++i) {
            const int64_t lo = first(i), hi = std::min(m_, i + above_);
            const uint64_t* const same = same_.data() + line_[(uint8_t)a_[(size_t)i - 1]];
            uint64_t up_in = 1ULL, down_in = 0ULL; // what lies outside the band cannot be better
            for (int64_t w = lo / 64; w * 64 < hi; ++w) {
                const uint64_t in = (w == lo / 64 ? ~0ULL << (lo % 64) : ~0ULL) & (hi - w * 64 < 64 ? ~(~0ULL << (hi - w * 64)) : ~0ULL);
                const uint64_t eq = same[w] & in, hp = across_[(size_t)w].up & in, hn = across_[(size_t)w].down & in, g = eq | hn | down_in;
                const uint64_t z = g | (((g & hp) + hp) ^ hp), vn = z & hp, vp = hn | ~(z | hp), left_n = (vn << 1) | down_in, left_p = (vp << 1) | up_in;
                if (table) table[w - lo / 64] = {hn & ~eq, left_n & ~(eq | hn)};
                across_[(size_t)w] = {left_n | ~(z | left_p) | ~in, z & left_p & in};
                up_in = vp >> 63;
                down_in = vn >> 63;
            }
            if (table) table += stride_;
        }
    }
};

} // namespace carina::v10::detail
