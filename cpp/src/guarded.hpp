// Guarded numerical edge-case path (0.1.7). Not part of the public API.
//
// Two O(1)-to-check guards decide whether a fit leaves the 0.1.6 path at all:
//   value guard:  an endpoint group is separated from the rest by more than 2^26 times the span
//                 of the rest (raw group endpoints, never centred means);
//   weight guard: weighted input with a zero weight, or positive weights spanning >= 1e6.
// When neither fires, lex1dx.cpp runs the 0.1.6 path unchanged and nothing here is called
// except value_guard_ratio (six loads, at most three divides, no data pass).
//
// exact_local: Fisher-style DP whose interval costs come from a segment tree of Chan-merge
// nodes in local coordinates (origin = raw left value of the interval, offset of the mean from
// that origin, weighted M2), so costs never subtract large prefix sums. Weights are divided by
// the largest positive weight first. It is only ever an extra candidate; the caller keeps the
// 0.1.6 result unless a candidate has a strictly lower stable raw SSE.
#pragma once

#include "lex1dx/lex1dx.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

namespace lex1dx::guarded {

/// Weight statistics recorded while the input weights are validated.
struct WeightStats {
    bool has_zero = false;
    double min_pos = std::numeric_limits<double>::infinity();
    double max_pos = 0;
};

inline bool weight_guard_fires(bool weighted, const WeightStats& s) {
    // multiply, not divide: no overflow when min_pos is tiny
    return weighted && (s.has_zero || (s.max_pos > 0 && s.max_pos >= 1e6 * s.min_pos));
}

/// 2^26: the value guard fires when the endpoint ratio is strictly above this.
constexpr double kValueGuardRatio = 67108864.0;

/// Endpoint-gap ratio over the m groups with element bounds g (g.size() = m + 1) on raw sorted
/// values. If elem_start is not null, g indexes grouped atoms and elem_start maps a group
/// bound to a raw element bound (grouped precision). Returns 0 when m < 3.
inline double value_guard_ratio(const double* sorted, const std::vector<int>& g, const int* elem_start) {
    const std::size_t m = g.size() - 1;
    if (g.size() < 4) return 0.0;
    auto at = [&](std::size_t j) { return elem_start ? elem_start[g[j]] : g[j]; };
    const double lo0 = sorted[at(0)];
    const double hi0 = sorted[at(1) - 1];
    const double lo1 = sorted[at(1)];
    const double him2 = sorted[at(m - 1) - 1];
    const double lom1 = sorted[at(m - 1)];
    const double him1 = sorted[at(m) - 1];

    const double inf = std::numeric_limits<double>::infinity();
    const double d_left = him1 - lo1;
    const double left = (lo1 > hi0) ? (d_left > 0.0 ? (lo1 - hi0) / d_left : inf) : 0.0;
    const double d_right = him2 - lo0;
    const double right = (lom1 > him2) ? (d_right > 0.0 ? (lom1 - him2) / d_right : inf) : 0.0;

    double ratio = std::max(left, right);
    if (m >= 4) {
        const double interior = him2 - lo1;
        if (interior > 0.0) {
            const double both = std::max(lo1 - hi0, lom1 - him2) / interior;
            ratio = std::max(ratio, both);
        }
    }
    return ratio;
}

/// An extra candidate (exact_local) runs only if its back-pointer table, the same size as
/// ckmeans_table_bytes(k, G), fits the 2 GiB cap. Otherwise it is skipped; nothing throws.
inline bool extra_candidate_fits(int k, int G) {
    return ckmeans_table_bytes(k, G) <= ckmeans_fallback_cap_bytes;
}

/// Candidate 1 needs every positive weight divided by the largest weight (group_leaves divides
/// by w_scale = max_pos) to stay a normal binary64 value, not zero or a subnormal value. The
/// smallest quotient is min_pos / max_pos, so this O(1) test on the validation statistics is
/// exact. Unweighted fits always pass.
inline bool weights_normalize(bool weighted, const WeightStats& s) {
    return !weighted || std::isnormal(s.min_pos / s.max_pos);
}

/// Accept rule for a guarded extra candidate: finite, and lower than the current best by more
/// than a relative 1e-12, so rounding-level differences (and exact ties) keep the incumbent:
/// Candidate 0, or Candidate 1 if it has already won.
inline bool strictly_better(double cand, double best) {
    if (!std::isfinite(cand)) return false;
    if (!std::isfinite(best)) return true;
    return cand < best * (1.0 - 1e-12);
}

inline bool value_guard_fires(const double* sorted, const std::vector<int>& g, const int* elem_start) {
    return value_guard_ratio(sorted, g, elem_start) > kValueGuardRatio;
}

/// Interval summary in local coordinates: raw left value `origin`, normalized weight W,
/// mean offset off = mean - origin, and M2 = sum w (x - mean)^2.
struct Node {
    double origin = 0, W = 0, off = 0, M2 = 0;
};

/// Associative (up to rounding) merge of A (left) and B (right).
inline Node chan_merge(const Node& A, const Node& B) {
    if (A.W == 0.0) return B;
    if (B.W == 0.0) return A;
    const double shift = B.origin - A.origin;
    const double delta = (shift + B.off) - A.off;
    Node o;
    o.origin = A.origin;
    o.W = A.W + B.W;
    double w_eff;
    if (A.W >= B.W) {
        const double r = B.W / A.W;
        const double inv = 1.0 / (1.0 + r);
        o.off = A.off + (r * inv) * delta;
        w_eff = B.W * inv;
    } else {
        const double r = A.W / B.W;
        const double inv = 1.0 / (1.0 + r);
        o.off = (shift + B.off) - (r * inv) * delta;
        w_eff = A.W * inv;
    }
    o.M2 = A.M2 + B.M2 + w_eff * delta * delta;
    return o;
}

/// Bottom-up segment tree over leaves; query(l, r) merges leaves l .. r-1 left to right.
class ChanTree {
public:
    explicit ChanTree(const std::vector<Node>& leaves) {
        n_ = leaves.size();
        p_ = 1;
        while (p_ < n_) p_ <<= 1;
        t_.assign(2 * p_, Node{});
        for (std::size_t i = 0; i < n_; ++i) t_[p_ + i] = leaves[i];
        for (std::size_t i = p_ - 1; i >= 1; --i) t_[i] = chan_merge(t_[2 * i], t_[2 * i + 1]);
    }
    Node query(std::size_t l, std::size_t r) const {
        Node L, R;
        l += p_;
        r += p_;
        while (l < r) {
            if (l & 1) L = chan_merge(L, t_[l++]);
            if (r & 1) R = chan_merge(t_[--r], R);
            l >>= 1;
            r >>= 1;
        }
        return chan_merge(L, R);
    }
    const Node& leaf(std::size_t i) const { return t_[p_ + i]; }

private:
    std::size_t n_ = 0, p_ = 1;
    std::vector<Node> t_;
};

/// One leaf per group: the group's elements folded left to right. Weights (null = all 1) are
/// divided by w_scale (> 0); zero weights contribute nothing.
inline std::vector<Node> group_leaves(const double* x, const double* w, double w_scale,
                                      const std::vector<int>& groups) {
    const std::size_t G = groups.size() - 1;
    std::vector<Node> leaves(G);
    for (std::size_t j = 0; j < G; ++j) {
        Node acc;
        for (int e = groups[j]; e < groups[j + 1]; ++e) {
            const double we = w ? w[e] / w_scale : 1.0;
            if (!(we > 0)) continue;
            Node leaf;
            leaf.origin = x[e];
            leaf.W = we;
            acc = chan_merge(acc, leaf);
        }
        leaves[j] = acc;
    }
    return leaves;
}

/// Optimal k-partition of the groups by DP with divide and conquer, costs from the Chan tree.
/// Per mid: one O(log G) query, then O(1) merges stepping the split left (strict <, right to
/// left: among exactly equal costs the largest split wins, as in exact()). Returns element
/// bounds (k + 1 of them). Requires 2 <= k <= G. Back-pointers: (k-1)(G+1) ints, the same
/// size as ckmeans_table_bytes(k, G); the caller checks that budget.
inline std::vector<int> exact_local(const double* x, const double* w, double w_scale,
                                    const std::vector<int>& groups, int k) {
    const int G = static_cast<int>(groups.size()) - 1;
    const std::vector<Node> leaves = group_leaves(x, w, w_scale, groups);
    const ChanTree tree(leaves);
    std::vector<double> prev(static_cast<std::size_t>(G) + 1, 0.0), cur(prev.size(), 0.0);
    {
        Node acc;
        for (int j = 1; j <= G; ++j) {
            acc = chan_merge(acc, leaves[static_cast<std::size_t>(j) - 1]);
            prev[static_cast<std::size_t>(j)] = acc.M2;
        }
    }
    const std::size_t row = static_cast<std::size_t>(G) + 1;
    std::vector<int> from(k > 1 ? static_cast<std::size_t>(k - 1) * row : 0);
    auto fill = [&](auto& self, int lo, int hi, int opt_lo, int opt_hi, int* fr) -> void {
        if (lo > hi) return;
        const int mid = (lo + hi) >> 1;
        const int last = std::min(opt_hi, mid - 1);
        double best = std::numeric_limits<double>::infinity();
        int arg = last;
        if (last >= opt_lo) {
            Node acc = tree.query(static_cast<std::size_t>(last), static_cast<std::size_t>(mid));
            for (int i = last;; --i) {
                const double c = prev[static_cast<std::size_t>(i)] + acc.M2;
                if (c < best) { best = c; arg = i; }
                if (i == opt_lo) break;
                acc = chan_merge(tree.leaf(static_cast<std::size_t>(i) - 1), acc);
            }
        }
        cur[static_cast<std::size_t>(mid)] = best;
        fr[mid] = arg;
        self(self, lo, mid - 1, opt_lo, arg, fr);
        self(self, mid + 1, hi, arg, opt_hi, fr);
    };
    for (int b = 2; b <= k; ++b) {
        fill(fill, b, G, b - 1, G - 1, from.data() + static_cast<std::size_t>(b - 2) * row);
        std::swap(prev, cur);
    }
    std::vector<int> bounds(static_cast<std::size_t>(k) + 1, 0);
    bounds[static_cast<std::size_t>(k)] = groups[static_cast<std::size_t>(G)];
    int end = G;
    for (int b = k; b >= 2; --b) {
        end = from[static_cast<std::size_t>(b - 2) * row + static_cast<std::size_t>(end)];
        bounds[static_cast<std::size_t>(b) - 1] = groups[static_cast<std::size_t>(end)];
    }
    return bounds;
}

/// Mean and SSE of raw elements lo .. hi-1 over positive-weight points only (w null = all 1).
/// Origin is the heaviest positive-weight point (first if several), never a zero-weight value.
/// Two passes: the mean offset, then the residual sum. Values and weights are scaled by the
/// largest offset and the largest weight so the sums stay finite. A positive weight whose
/// scaled value w / wscale is zero or a subnormal value does not use the scaled residual sum:
/// its term is added unscaled as (w * d) * d (that order, so a tiny w with a large d does not
/// overflow d * d).
/// A bin of total weight 0 reports mean = sorted[lo] and sse = 0.
inline void bin_moments_stable(const double* x, const double* w, int lo, int hi,
                               double& mean, double& sse) {
    mean = hi > lo ? x[lo] : 0.0;
    sse = 0;
    if (hi <= lo) return;
    double wscale = 0;
    int heavy = -1;
    for (int e = lo; e < hi; ++e) {
        const double we = w ? w[e] : 1.0;
        if (we > wscale) { wscale = we; heavy = e; }
    }
    if (heavy < 0) return;
    const double origin = x[heavy];
    double xscale = 0;
    for (int e = lo; e < hi; ++e) {
        if (w && !(w[e] > 0)) continue;
        const double ad = std::abs(x[e] - origin);
        if (ad > xscale) xscale = ad;
    }
    mean = origin;
    if (!(xscale > 0) || !std::isfinite(xscale)) return;
    double W = 0, S = 0;
    for (int e = lo; e < hi; ++e) {
        const double we = w ? w[e] : 1.0;
        if (!(we > 0)) continue;
        const double wt = we / wscale;
        W += wt;
        S += wt * ((x[e] - origin) / xscale);
    }
    const double tmu = S / W;
    double Q = 0, sse_direct = 0;
    for (int e = lo; e < hi; ++e) {
        const double we = w ? w[e] : 1.0;
        if (!(we > 0)) continue;
        const double wt = we / wscale;
        if (!std::isnormal(wt)) {
            const double d_raw = (x[e] - origin) - xscale * tmu;
            sse_direct += (we * d_raw) * d_raw;
            continue;
        }
        const double d = (x[e] - origin) / xscale - tmu;
        Q += wt * d * d;
    }
    mean = origin + xscale * tmu;
    sse = wscale * xscale * xscale * Q + sse_direct;
}

/// Total stable raw SSE of bounds b.
inline double stable_sse(const double* x, const double* w, const std::vector<int>& b) {
    double total = 0;
    for (std::size_t i = 0; i + 1 < b.size(); ++i) {
        double m = 0, s = 0;
        bin_moments_stable(x, w, b[i], b[i + 1], m, s);
        total += s;
    }
    return total;
}

} // namespace lex1dx::guarded
