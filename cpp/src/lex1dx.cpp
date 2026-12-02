#if defined(__clang__)
#pragma STDC FP_CONTRACT OFF
#elif defined(__GNUC__) && !defined(__clang__)
#pragma GCC optimize("-ffp-contract=off")
#endif
#include "lex1dx/lex1dx.hpp"

#include "detail.hpp"
#include "guarded.hpp"
#include "siggroup.hpp"
#include "tuned_collapse.hpp"
#include "kmeans.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <memory>
#include <new>
#include <utility>

namespace lex1dx {
namespace {

using lex::detail::Atoms;

[[noreturn]] void fail(const std::string& msg) { throw std::invalid_argument(msg); }

std::string show(double x) {
    if (std::isnan(x)) return "NaN";
    if (std::isinf(x)) return x > 0 ? "Infinity" : "-Infinity";
    return std::to_string(x);
}

void check_finite(const double* xs, std::size_t n) {
    if (n == 0) fail("input is empty");
    for (std::size_t i = 0; i < n; ++i)
        if (!std::isfinite(xs[i]))
            fail("input value at index " + std::to_string(i) + " is " + show(xs[i]) +
                 "; only finite values are allowed");
}

void check_weights(const double* ws, std::size_t n, guarded::WeightStats& st) {
    if (ws == nullptr) fail("weights pointer is null");
    double W = 0;
    for (std::size_t i = 0; i < n; ++i) {
        if (!std::isfinite(ws[i]) || ws[i] < 0)
            fail("weight at index " + std::to_string(i) + " is " + show(ws[i]) +
                 "; weights must be finite and >= 0");
        W += ws[i];
        // weight guard statistics (read only when weights are given)
        if (ws[i] == 0.0) st.has_zero = true;
        else {
            if (ws[i] < st.min_pos) st.min_pos = ws[i];
            if (ws[i] > st.max_pos) st.max_pos = ws[i];
        }
    }
    if (!(W > 0) || !std::isfinite(W))
        fail("weights must sum to a positive finite total, got " + show(W));
}

int resolve_sig(const Options& options) {
    if (options.sig == -1) return options.mode == Mode::Sig5 ? 5 : 0;
    if (options.sig < 0 || options.sig > 9) {
        fail("sig must be an integer in 0..9, got " + std::to_string(options.sig) +
             ". Use sig=0 for full precision");
    }
    return options.sig;
}

int count_distinct(const std::vector<double>& sorted) {
    if (sorted.empty()) return 0;
    int d = 1;
    for (std::size_t i = 1; i < sorted.size(); ++i)
        if (sorted[i] != sorted[i - 1]) ++d;
    return d;
}

void apply_user_weights(siggroup::Groups& g, const std::vector<double>& sorted,
                        const std::vector<double>& wts) {
    const int G = static_cast<int>(g.start.size()) - 1;
    for (int i = 0; i < G; ++i) {
        const int lo = g.start[i], hi = g.start[i + 1];
        double W = 0, S = 0;
        for (int e = lo; e < hi; ++e) {
            W += wts[e];
            S += wts[e] * sorted[e];
        }
        g.w[i] = W;
        g.mean[i] = W > 0 ? S / W : g.mean[i];
    }
}

struct Agg { std::vector<double> w, wx, wx2; };

Agg agg_atoms(const Atoms& a, const std::vector<int>& groups) {
    Agg g;
    const int G = static_cast<int>(groups.size()) - 1;
    g.w.resize(G); g.wx.resize(G); g.wx2.resize(G);
    for (int i = 0; i < G; ++i) {
        const int lo = groups[i], hi = groups[i + 1];
        // Each group enters the DP as a point mass at its mean: wx2 = W * mu^2, not the group's
        // raw sum of squares. Wilber's interval cost is 0 for a single item, so keeping a group's
        // internal SSE in wx2 would count it only when the group shares a bin, which can change
        // the argmin. Dropping it everywhere subtracts the same constant from every partition.
        if (a.weighted) {
            const double W = a.wsum(lo, hi);
            const double mu = a.mean(lo, hi);
            g.w[i] = W; g.wx[i] = W * mu; g.wx2[i] = W * mu * mu;
        } else {
            const double c = hi - lo;
            const double mu = a.mean(lo, hi);
            g.w[i] = c; g.wx[i] = c * mu; g.wx2[i] = c * mu * mu;
        }
    }
    return g;
}

std::vector<int> wilber_to_bounds(const std::vector<int>& groups,
                                  const std::vector<std::size_t>& path) {
    std::vector<std::size_t> p = path;
    std::sort(p.begin(), p.end());
    p.erase(std::unique(p.begin(), p.end()), p.end());
    std::vector<int> b;
    const int G = static_cast<int>(groups.size()) - 1;
    for (std::size_t gi : p)
        if (gi <= static_cast<std::size_t>(G)) b.push_back(groups[static_cast<int>(gi)]);
    if (b.empty() || b.front() != 0) b.insert(b.begin(), 0);
    if (b.back() != groups[G]) b.push_back(groups[G]);
    return b;
}

std::vector<int> ckmeans_on_groups(const Atoms& a, const std::vector<int>& groups, int kk) {
    if (a.weighted) return lex::detail::exact_weighted(a, groups, kk);
    const int G = static_cast<int>(groups.size()) - 1;
    if (G == a.d && groups == a.start) return lex::detail::exact(a, kk);
    std::vector<double> means(static_cast<std::size_t>(G));
    for (int g = 0; g < G; ++g) means[g] = a.mean(groups[g], groups[g + 1]);
    return lex::detail::exact(groups, means, kk);
}

bool valid_k_bounds(const std::vector<int>& b, int kk) {
    if (static_cast<int>(b.size()) != kk + 1) return false;
    for (int i = 0; i < kk; ++i)
        if (!(b[static_cast<std::size_t>(i)] < b[static_cast<std::size_t>(i) + 1]))
            return false;
    return true;
}

std::vector<int> ckmeans_on_groups_guarded(const Atoms& a, const std::vector<int>& groups, int kk) {
    const int G = static_cast<int>(groups.size()) - 1;
    check_ckmeans_fallback_budget(kk, G);
    return ckmeans_on_groups(a, groups, kk);
}

// Try Wilber; on empty-interval / iteration-cap / other runtime_error, a null
// result, or a bound vector that is not a valid k-partition, fall back to
// Ckmeans. The memory cap is checked in the fallback and is not swallowed here.
// *used_fallback is set when Ckmeans actually ran.
std::vector<int> wilber_on_groups(const Atoms& a, const std::vector<int>& groups, int kk,
                                  bool* used_fallback) {
    if (used_fallback) *used_fallback = false;
    auto fallback = [&]() {
        if (used_fallback) *used_fallback = true;
        return ckmeans_on_groups_guarded(a, groups, kk);
    };
    try {
        const Agg agg = agg_atoms(a, groups);
        kmeans_wilber fn(agg.w, agg.wx, agg.wx2);
        fn.set_search_strategy(search_strategy::INTERPOLATION);
        auto res = fn.compute_and_report(static_cast<std::size_t>(kk));
        if (!res) return fallback();
        auto b = wilber_to_bounds(groups, res->path);
        if (!valid_k_bounds(b, kk)) return fallback();
        return b;
    } catch (const std::runtime_error&) {
        return fallback();
    }
}

std::vector<int> map_raw(const std::vector<int>& b, const std::vector<int>& elem_start, bool sig_grouped) {
    if (!sig_grouped) return b;
    std::vector<int> o(b.size());
    for (std::size_t c = 0; c < b.size(); ++c) o[c] = elem_start[b[c]];
    return o;
}

// Mean and SSE of a bin from the raw observations, using the first value as
// origin and scaling by the bin's range so sums stay finite (e.g. DBL_MAX).
void bin_moments_unweighted(const std::vector<double>& sorted, int lo, int hi,
                            double& mean, double& sse_add) {
    const int n = hi - lo;
    mean = 0;
    sse_add = 0;
    if (n <= 0) return;
    const double origin = sorted[lo];
    const double scale = sorted[hi - 1] - origin;
    if (!(scale > 0) || !std::isfinite(scale)) {
        mean = origin;
        return;
    }
    double s = 0, q = 0;
    for (int e = lo; e < hi; ++e) {
        const double t = (sorted[e] - origin) / scale;
        s += t;
        q += t * t;
    }
    mean = origin + scale * (s / n);
    const double u = q - s * s / n;
    sse_add = scale * scale * (u > 0 ? u : 0);
}

void bin_moments_weighted(const std::vector<double>& sorted, const std::vector<double>& w,
                          int lo, int hi, double& mean, double& sse_add) {
    mean = 0;
    sse_add = 0;
    if (hi <= lo) return;
    const double origin = sorted[lo];
    double wscale = 0;
    const double xscale = sorted[hi - 1] - origin;
    for (int e = lo; e < hi; ++e) {
        if (w[e] > wscale) wscale = w[e];
    }
    if (!(wscale > 0) || !std::isfinite(wscale)) {
        mean = origin;
        return;
    }
    if (!(xscale > 0) || !std::isfinite(xscale)) {
        mean = origin;
        return;
    }
    double W = 0, S = 0, Q = 0;
    for (int e = lo; e < hi; ++e) {
        const double wt = w[e] / wscale;
        const double t = (sorted[e] - origin) / xscale;
        W += wt;
        S += wt * t;
        Q += wt * t * t;
    }
    if (!(W > 0)) {
        mean = origin;
        return;
    }
    mean = origin + xscale * (S / W);
    const double u = Q - S * S / W;
    sse_add = wscale * xscale * xscale * (u > 0 ? u : 0);
}

Result summarize_raw(const std::vector<double>& sorted, std::vector<int> b,
                     int D, int Dprime, int sig, lex::detail::RefineStats stats, bool presorted,
                     const std::string& solver_used) {
    const int k = static_cast<int>(b.size()) - 1;
    Result r;
    r.sizes.resize(k);
    r.centers.resize(k);
    r.upper.resize(k);
    double sse = 0;
    for (int i = 0; i < k; ++i) {
        const int lo = b[i], hi = b[i + 1];
        double mean = 0, part = 0;
        bin_moments_unweighted(sorted, lo, hi, mean, part);
        sse += part;
        r.sizes[i] = hi - lo;
        r.centers[i] = mean;
        r.upper[i] = sorted[hi - 1];
    }
    r.bounds = std::move(b);
    r.sse = sse;
    r.D = D;
    r.Dprime = Dprime;
    r.sig = sig;
    r.sweeps = stats.sweeps;
    r.moves = stats.moves;
    r.presorted = presorted;
    r.solver_used = solver_used;
    return r;
}

Result summarize_weighted(const std::vector<double>& sorted, const std::vector<double>& w,
                          std::vector<int> b, int D, int Dprime, int sig,
                          lex::detail::RefineStats stats, bool presorted,
                          const std::string& solver_used) {
    const int k = static_cast<int>(b.size()) - 1;
    Result r;
    r.sizes.resize(k);
    r.centers.resize(k);
    r.upper.resize(k);
    double sse = 0;
    for (int i = 0; i < k; ++i) {
        const int lo = b[i], hi = b[i + 1];
        double mean = 0, part = 0;
        bin_moments_weighted(sorted, w, lo, hi, mean, part);
        sse += part;
        r.sizes[i] = hi - lo;
        r.centers[i] = mean;
        r.upper[i] = sorted[hi - 1];
    }
    r.bounds = std::move(b);
    r.sse = sse;
    r.D = D;
    r.Dprime = Dprime;
    r.sig = sig;
    r.sweeps = stats.sweeps;
    r.moves = stats.moves;
    r.presorted = presorted;
    r.solver_used = solver_used;
    return r;
}

// Weight guard only: means and SSE from guarded::bin_moments_stable (positive weights only,
// origin at a positive-weight point, two passes). Zero-weight rows stay in their bins.
Result summarize_stable(const std::vector<double>& sorted, const std::vector<double>& w,
                        std::vector<int> b, int D, int Dprime, int sig,
                        lex::detail::RefineStats stats, bool presorted,
                        const std::string& solver_used) {
    const int k = static_cast<int>(b.size()) - 1;
    Result r;
    r.sizes.resize(k);
    r.centers.resize(k);
    r.upper.resize(k);
    double sse = 0;
    for (int i = 0; i < k; ++i) {
        const int lo = b[i], hi = b[i + 1];
        double mean = 0, part = 0;
        guarded::bin_moments_stable(sorted.data(), w.data(), lo, hi, mean, part);
        sse += part;
        r.sizes[i] = hi - lo;
        r.centers[i] = mean;
        r.upper[i] = sorted[hi - 1];
    }
    r.bounds = std::move(b);
    r.sse = sse;
    r.D = D;
    r.Dprime = Dprime;
    r.sig = sig;
    r.sweeps = stats.sweeps;
    r.moves = stats.moves;
    r.presorted = presorted;
    r.solver_used = solver_used;
    return r;
}

} // namespace

Result cluster(const double* xs, std::size_t n, int k, const Options& options) {
    return cluster(xs, n, k, nullptr, options);
}

Result cluster(const double* xs, std::size_t n, int k, const double* weights, const Options& options) {
    check_finite(xs, n);
    if (k < 1) fail("k must be at least 1, got " + std::to_string(k));
    if (!(options.tolerance > 0 && options.tolerance < 1))
        fail("tolerance must be in (0, 1), got " + show(options.tolerance));
    int used_sig = resolve_sig(options);
    const bool weighted = (weights != nullptr);
    guarded::WeightStats wstats;
    if (weighted) check_weights(weights, n, wstats);
    const bool weight_guard = guarded::weight_guard_fires(weighted, wstats);

    std::vector<double> sorted(xs, xs + n);
    std::vector<double> wts;
    bool did_sort;
    if (weighted) {
        wts.assign(weights, weights + n);
        did_sort = lex::detail::sort_pairs(sorted, wts);
    } else {
        did_sort = lex::detail::sort_values(sorted);
    }
    const int D = count_distinct(sorted);

    std::vector<int> elem_start;
    std::unique_ptr<Atoms> storage;
    bool map_groups = false;
    if (used_sig > 0) {
        // Raise precision until there are at least k groups, or we reach raw atoms.
        // This is the v0.1.0 k-preserving fallback, starting from the requested sig.
        int sig = used_sig;
        auto g = siggroup::group_fast<false>(sorted, sig);
        if (weighted) apply_user_weights(g, sorted, wts);
        while (static_cast<int>(g.w.size()) < k &&
               static_cast<int>(g.w.size()) < D &&
               sig < 15) {
            ++sig;
            g = siggroup::group_fast<false>(sorted, sig);
            if (weighted) apply_user_weights(g, sorted, wts);
        }
        if (static_cast<int>(g.w.size()) < k && static_cast<int>(g.w.size()) < D) {
            if (weighted) storage = std::make_unique<Atoms>(std::move(sorted), std::move(wts), 0.0);
            else storage = std::make_unique<Atoms>(std::move(sorted), 0.0);
            used_sig = 0;
        } else {
            used_sig = sig;
            elem_start = std::move(g.start);
            lex::detail::sort_pairs(g.mean, g.w);
            storage = std::make_unique<Atoms>(std::move(g.mean), std::move(g.w), 0.0);
            map_groups = true;
        }
    } else if (weighted) {
        storage = std::make_unique<Atoms>(std::move(sorted), std::move(wts), 0.0);
    } else {
        storage = std::make_unique<Atoms>(std::move(sorted), 0.0);
    }
    Atoms& a = *storage;
    a.presorted = !did_sort;
    const int Dprime = a.d;
    int kk = k;
    if (kk > a.d) kk = a.d;

    std::vector<int> groups;
    if (options.mode == Mode::Exact) {
        groups = a.start;
    } else {
        const std::size_t Mreq = options.coarse_groups == 0 ? default_M(k) : options.coarse_groups;
        const int m = static_cast<int>(std::max<std::size_t>(static_cast<std::size_t>(kk),
                                                             std::min<std::size_t>(Mreq, static_cast<std::size_t>(a.d))));
        if (m >= a.d) groups = a.start;
        else groups = tuned_collapse(a, m, nullptr);
    }

    // Value guard: constant-time check on the raw endpoints of the first two and last two
    // groups (grouped precision maps group bounds to raw elements through elem_start).
    const bool value_guard = guarded::value_guard_fires(
        map_groups ? sorted.data() : a.sorted.data(), groups, map_groups ? elem_start.data() : nullptr);

    const std::string requested = (options.solver == Solver::Ckmeans) ? "ckmeans" : "wilber";
    std::string solver_used = requested;
    std::vector<int> b;
    if (kk <= 1) {
        b = {0, a.n};
        solver_used = requested;
    } else if (kk >= static_cast<int>(groups.size()) - 1) {
        b = groups;
        solver_used = requested;
    } else if (options.solver == Solver::Ckmeans) {
        b = ckmeans_on_groups(a, groups, kk);
        solver_used = "ckmeans";
    } else {
        bool used_fallback = false;
        b = wilber_on_groups(a, groups, kk, &used_fallback);
        solver_used = used_fallback ? "ckmeans" : "wilber";
    }

    // Full-precision Exact already solved the original problem on the atoms.
    // Skip Refine so a verified DP optimum cannot be undone by a tie move.
    lex::detail::RefineStats stats;
    const bool preserve_exact = (options.mode == Mode::Exact && used_sig == 0);
    if (!preserve_exact)
        stats = lex::detail::refine(a, b, options.tolerance);

    // Value guard, full precision (sig = 0), DP ran: extra candidates. Candidate 0 (above) is
    // the 0.1.6 result. Candidate 1: exact_local on the groups (then Refine unless Exact).
    // Candidate 2 (not Exact): Collapse to k, then Refine. A candidate replaces the current best
    // only if guarded::strictly_better (finite, and lower by more than a relative 1e-12), so
    // ties and rounding-level differences keep the incumbent (Candidate 0, or Candidate 1 if it
    // has already won). Candidate 1 is skipped, never thrown, if its back-pointer table would
    // exceed the 2 GiB cap or if a positive weight divided by the largest weight would be zero
    // or a subnormal value.
    int candidate = 0;
    const int G = static_cast<int>(groups.size()) - 1;
    if (value_guard && used_sig == 0 && !map_groups && kk > 1 && kk < G) {
        const double* xr = a.sorted.data();
        const double* wr = weighted ? a.elem_weight.data() : nullptr;
        double best = guarded::stable_sse(xr, wr, b);
        try {
            if (guarded::extra_candidate_fits(kk, G) && guarded::weights_normalize(weighted, wstats)) {
                std::vector<int> b1 = guarded::exact_local(xr, wr, weighted ? wstats.max_pos : 1.0, groups, kk);
                lex::detail::RefineStats s1;
                if (!preserve_exact) s1 = lex::detail::refine(a, b1, options.tolerance);
                const double c1 = guarded::stable_sse(xr, wr, b1);
                if (guarded::strictly_better(c1, best)) { best = c1; b = std::move(b1); stats = s1; candidate = 1; }
            }
        } catch (const std::bad_alloc&) {
            // skip Candidate 1
        }
        if (options.mode != Mode::Exact) {
            std::vector<int> b2 = tuned_collapse(a, kk, nullptr);
            const lex::detail::RefineStats s2 = lex::detail::refine(a, b2, options.tolerance);
            const double c2 = guarded::stable_sse(xr, wr, b2);
            if (guarded::strictly_better(c2, best)) { best = c2; b = std::move(b2); stats = s2; candidate = 2; }
        }
    }

    if (map_groups) b = map_raw(b, elem_start, true);
    // Ungrouped fits moved the raw buffers into Atoms. Grouped fits still own
    // their raw buffers here because Atoms owns the group means and weights.
    const auto& raw = map_groups ? sorted : a.sorted;
    Result r;
    if (weighted) {
        const auto& raw_weights = map_groups ? wts : a.elem_weight;
        if (weight_guard)
            r = summarize_stable(raw, raw_weights, std::move(b), D, Dprime, used_sig, stats, !did_sort, solver_used);
        else
            r = summarize_weighted(raw, raw_weights, std::move(b), D, Dprime, used_sig, stats, !did_sort, solver_used);
    } else {
        r = summarize_raw(raw, std::move(b), D, Dprime, used_sig, stats, !did_sort, solver_used);
    }
    r.guarded = value_guard || weight_guard;
    r.candidate = candidate;
    return r;
}

int Result::assign(double x) const {
    if (std::isnan(x)) fail("assign requires a finite value, got NaN");
    const auto it = std::lower_bound(upper.begin(), upper.end(), x);
    return it == upper.end() ? k() - 1 : static_cast<int>(it - upper.begin());
}

} // namespace lex1dx
