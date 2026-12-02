// 0.1.7 guarded numerical edge cases: stress pins against rational references
// (exact Fraction arithmetic on the binary64 inputs, brute force over all partitions),
// the two guards, and exact_local called directly.
#include "lex1dx/lex1dx.hpp"
#include "guarded.hpp"
#include "support.hpp"

#include <string>
#include <vector>

using lex1dx::Mode;
using lex1dx::Options;
using lex1dx::Result;
using lex1dx::Solver;

namespace {

bool rel_close(double got, double want, double rel = 1e-12) {
    return std::abs(got - want) <= rel * std::abs(want);
}

std::string show_b(const std::vector<int>& b) {
    std::string s;
    for (int v : b) s += (s.empty() ? "" : ",") + std::to_string(v);
    return s;
}

Options opt(Mode mode, Solver solver = Solver::Wilber, int sig = -1) {
    Options o;
    o.mode = mode;
    o.solver = solver;
    o.sig = sig;
    return o;
}

const Options kExactW = opt(Mode::Exact, Solver::Wilber);
const Options kExactC = opt(Mode::Exact, Solver::Ckmeans);
const Options kFullW = opt(Mode::Tuned, Solver::Wilber, 0);
const Options kFullC = opt(Mode::Tuned, Solver::Ckmeans, 0);
const Options kGrouped = opt(Mode::Tuned, Solver::Wilber, 5);

Result fit(const std::vector<double>& x, const std::vector<double>& w, int k, const Options& o) {
    return w.empty() ? lex1dx::cluster(x, k, o) : lex1dx::cluster(x, w, k, o);
}

/// Bounds, SSE and the guard flag in one pin. candidate < 0 skips the candidate check.
void pin(const char* what, const std::vector<double>& x, const std::vector<double>& w, int k,
         const Options& o, const std::vector<int>& want_b, double want_sse, bool want_guarded,
         int want_candidate = -1) {
    const Result r = fit(x, w, k, o);
    CHECK_MSG(r.bounds == want_b, std::string(what) + " bounds " + show_b(r.bounds));
    CHECK_MSG(rel_close(r.sse, want_sse), std::string(what) + " sse " + std::to_string(r.sse));
    CHECK_MSG(r.guarded == want_guarded, std::string(what) + " guarded");
    if (want_candidate >= 0)
        CHECK_MSG(r.candidate == want_candidate, std::string(what) + " candidate " + std::to_string(r.candidate));
    CHECK(r.solver_used == "wilber" || r.solver_used == "ckmeans");
}

std::vector<int> iota_bounds(int n) {
    std::vector<int> g(static_cast<std::size_t>(n) + 1);
    for (int i = 0; i <= n; ++i) g[static_cast<std::size_t>(i)] = i;
    return g;
}

std::vector<int> local(const std::vector<double>& x, const std::vector<double>& w, int k) {
    double ws = 1;
    if (!w.empty()) {
        ws = 0;
        for (double v : w) if (v > ws) ws = v;
    }
    return lex1dx::guarded::exact_local(x.data(), w.empty() ? nullptr : w.data(), ws,
                                        iota_bounds(static_cast<int>(x.size())), k);
}

} // namespace

int main() {
    const std::vector<double> none;
    const double e10 = 1e10, e12 = 1e12, e16 = 1e16;

    test("pin 1: [0,1,11,1e20] k=3, value guard, SSE 0.5 (kept from 0.1.6)", [&] {
        const std::vector<double> x = {0, 1, 11, 1e20};
        for (const auto& o : {kExactW, kExactC, kFullW, kFullC})
            pin("p1", x, none, 3, o, {0, 2, 3, 4}, 0.5, true, 0);
    });

    test("pin 2: [0,1,4,1e10] k=3, exact 4.5 -> 0.5 via exact_local; full keeps 0.1.6 0.5", [&] {
        const std::vector<double> x = {0, 1, 4, 1e10};
        pin("p2 exact wilber", x, none, 3, kExactW, {0, 2, 3, 4}, 0.5, true, 1);
        pin("p2 exact ckmeans", x, none, 3, kExactC, {0, 2, 3, 4}, 0.5, true, 1);
        pin("p2 full wilber", x, none, 3, kFullW, {0, 2, 3, 4}, 0.5, true, 0);
        pin("p2 full ckmeans", x, none, 3, kFullC, {0, 2, 3, 4}, 0.5, true, 0);
    });

    test("pin 3: [0,1,4,1e9] k=3", [&] {
        const std::vector<double> x = {0, 1, 4, 1e9};
        pin("p3 exact wilber", x, none, 3, kExactW, {0, 2, 3, 4}, 0.5, true, 1);
        pin("p3 exact ckmeans", x, none, 3, kExactC, {0, 2, 3, 4}, 0.5, true, 0);
        pin("p3 full wilber", x, none, 3, kFullW, {0, 2, 3, 4}, 0.5, true, 0);
        pin("p3 full ckmeans", x, none, 3, kFullC, {0, 2, 3, 4}, 0.5, true, 0);
    });

    test("pin 4: six-point [0,A,A+1,A+4,A+4.5,A+9], A=1e10, k=4: 5/8 not 26/3", [&] {
        const std::vector<double> x = {0, e10, e10 + 1, e10 + 4, e10 + 4.5, e10 + 9};
        pin("p4 exact wilber", x, none, 4, kExactW, {0, 1, 3, 5, 6}, 0.625, true, 1);
        pin("p4 exact ckmeans", x, none, 4, kExactC, {0, 1, 3, 5, 6}, 0.625, true, 1);
        pin("p4 full wilber", x, none, 4, kFullW, {0, 1, 3, 5, 6}, 0.625, true, 0);
        pin("p4 full ckmeans", x, none, 4, kFullC, {0, 1, 3, 5, 6}, 0.625, true, 0);
        // A = 100: no guard, 0.1.6 path
        const std::vector<double> y = {0, 100, 101, 104, 104.5, 109};
        pin("p4 A=100 exact", y, none, 4, kExactW, {0, 1, 3, 5, 6}, 0.625, false, 0);
    });

    test("pin 5: [-1e10,0,1,4,1e10] k=4, two-sided term fires, SSE 0.5 unchanged", [&] {
        const std::vector<double> x = {-1e10, 0, 1, 4, 1e10};
        const auto g = iota_bounds(5);
        CHECK(lex1dx::guarded::value_guard_ratio(x.data(), g, nullptr) > lex1dx::guarded::kValueGuardRatio);
        for (const auto& o : {kExactW, kExactC, kFullW, kFullC})
            pin("p5", x, none, 4, o, {0, 1, 3, 4, 5}, 0.5, true, 0);
    });

    test("pin 6: [0,15,19,22,23,30,43,1e10] full k=3: b=0,5,7,8 SSE 435.3 (DP kept)", [&] {
        const std::vector<double> x = {0, 15, 19, 22, 23, 30, 43, 1e10};
        pin("p6 full wilber", x, none, 3, kFullW, {0, 5, 7, 8}, 435.3, true, 0);
        pin("p6 full ckmeans", x, none, 3, kFullC, {0, 5, 7, 8}, 435.3, true, 0);
        pin("p6 exact", x, none, 3, kExactW, {0, 5, 7, 8}, 435.3, true, 0);
    });

    test("pin 7: [0]+1e12+{4,15,16,22,23,36} k=3: b=0,1,4,7 SSE 632/3", [&] {
        const std::vector<double> x = {0, e12 + 4, e12 + 15, e12 + 16, e12 + 22, e12 + 23, e12 + 36};
        const double want = 632.0 / 3.0;
        // full precision: Candidate 0 (Wilber + Refine) already has it and must keep it
        pin("p7 full wilber", x, none, 3, kFullW, {0, 1, 4, 7}, want, true, 0);
        // exact_local matched the rational optimum on this input (tree check below)
        CHECK(local(x, none, 3) == (std::vector<int>{0, 1, 4, 7}));
        pin("p7 exact wilber", x, none, 3, kExactW, {0, 1, 4, 7}, want, true, 1);
        pin("p7 exact ckmeans", x, none, 3, kExactC, {0, 1, 4, 7}, want, true, 1);
        pin("p7 full ckmeans", x, none, 3, kFullC, {0, 1, 4, 7}, want, true, 1);
    });

    test("pin 8: [0,1,3,1e14] w=[1e4,1e-4,1e-4,1e4] k=3: both guards, b=0,2,3,4", [&] {
        const std::vector<double> x = {0, 1, 3, 1e14}, w = {1e4, 1e-4, 1e-4, 1e4};
        const double want = 9.999999900000001e-05; // 73786976294838210000/7378697703270796941
        pin("p8 exact wilber", x, w, 3, kExactW, {0, 2, 3, 4}, want, true, 1);
        pin("p8 exact ckmeans", x, w, 3, kExactC, {0, 2, 3, 4}, want, true, 0);
        pin("p8 full wilber", x, w, 3, kFullW, {0, 2, 3, 4}, want, true, 0);
        pin("p8 full ckmeans", x, w, 3, kFullC, {0, 2, 3, 4}, want, true, 0);
    });

    test("pin 9: [0,5e7,5e7+1] w=[0,1,1] k=1: weight guard only, SSE 0.5 not 0", [&] {
        const std::vector<double> x = {0, 5e7, 5e7 + 1}, w = {0, 1, 1};
        for (const auto& o : {kExactW, kExactC, kFullW, kFullC, kGrouped})
            pin("p9", x, w, 1, o, {0, 3}, 0.5, true, 0);
        CHECK(!lex1dx::guarded::value_guard_fires(x.data(), iota_bounds(3), nullptr));
    });

    test("pin 10: [0,1e8,1e8+1,2e8,2e8+1] w=[0,1,1,1,1] k=2: SSE 1.0 not 0.5", [&] {
        const std::vector<double> x = {0, 1e8, 1e8 + 1, 2e8, 2e8 + 1}, w = {0, 1, 1, 1, 1};
        CHECK(!lex1dx::guarded::value_guard_fires(x.data(), iota_bounds(5), nullptr));
        for (const auto& o : {kExactW, kExactC, kFullW, kFullC, kGrouped})
            pin("p10", x, w, 2, o, {0, 3, 5}, 1.0, true, 0);
    });

    test("pin 11: [0,5e7,5e7+1] w=[1e-24,1,1]: weight guard only", [&] {
        const std::vector<double> x = {0, 5e7, 5e7 + 1}, w = {1e-24, 1, 1};
        // value ratio 5e7 < 2^26
        CHECK(lex1dx::guarded::value_guard_ratio(x.data(), iota_bounds(3), nullptr) == 5e7);
        CHECK(!lex1dx::guarded::value_guard_fires(x.data(), iota_bounds(3), nullptr));
        // k=1 (DP skipped): rational 0.50000000250000000 (= 0.5 + 2.5e-9 to double precision)
        for (const auto& o : {kExactW, kExactC, kFullW, kFullC, kGrouped})
            pin("p11 k=1", x, w, 1, o, {0, 3}, 0.5000000025000001, true, 0);
        // k=2 (DP runs): optimum {0,5e7}|{5e7+1}, rational 2.4999999999999996e-09
        for (const auto& o : {kExactW, kExactC, kFullW, kFullC})
            pin("p11 k=2", x, w, 2, o, {0, 2, 3}, 2.4999999999999996e-09, true, 0);
    });

    test("pin 12 (deferred as a solver swap): exact_local alone on [0,1,4] w=[1e308,1,1] k=2", [&] {
        const std::vector<double> x = {0, 1, 4}, w = {1e308, 1, 1};
        CHECK(local(x, w, 2) == (std::vector<int>{0, 2, 3}));
        // weight-only fire: the 0.1.6 exact Wilber cut is kept (documented as deferred)
        const Result r = fit(x, w, 2, kExactW);
        CHECK(r.guarded);
        CHECK(r.candidate == 0);
        CHECK(r.bounds == (std::vector<int>{0, 1, 3}));
        CHECK(std::isfinite(r.sse));
    });

    test("pin 13: [1e16,1e16+2,1e16+4,1e16+8]: no guard; exact_local direct", [&] {
        const std::vector<double> x = {e16, e16 + 2, e16 + 4, e16 + 8};
        CHECK(!lex1dx::guarded::value_guard_fires(x.data(), iota_bounds(4), nullptr));
        for (const auto& o : {kExactW, kExactC, kFullW, kFullC})
            pin("p13 k=2", x, none, 2, o, {0, 3, 4}, 8.0, false, 0);
        CHECK(local(x, none, 2) == (std::vector<int>{0, 3, 4}));
        CHECK(local(x, none, 3) == (std::vector<int>{0, 2, 3, 4})); // tie: largest cuts
        CHECK(rel_close(lex1dx::guarded::stable_sse(x.data(), nullptr, {0, 3, 4}), 8.0));
    });

    test("pin 14: [0,1,2] k=2, m=3: value guard does not fire", [&] {
        const std::vector<double> x = {0, 1, 2};
        CHECK(lex1dx::guarded::value_guard_ratio(x.data(), iota_bounds(3), nullptr) == 1.0);
        for (const auto& o : {kExactC, kFullW, kFullC})
            pin("p14", x, none, 2, o, {0, 2, 3}, 0.5, false, 0);
        pin("p14 exact wilber", x, none, 2, kExactW, {0, 1, 3}, 0.5, false, 0); // equal-SSE tie, as 0.1.6
    });

    test("regression A: underflowing scaled weight, exact ckmeans keeps the 0.1.6 optimum", [&] {
        // x=[-1e10,7,15,18] w=[1,1e160,1e-200,1] k=3. Rational unique optimum b=0,1,2,4 with
        // SSE 9e-200 (8.999999999999999e-200 in binary64); b=0,1,3,4 is 6.4e-199.
        const std::vector<double> x = {-1e10, 7, 15, 18}, w = {1, 1e160, 1e-200, 1};
        const Result r = fit(x, w, 3, kExactC);
        CHECK(r.guarded);
        CHECK(r.candidate == 0);
        CHECK(r.bounds == (std::vector<int>{0, 1, 2, 4}));
        CHECK(r.sse != 0);
        CHECK(rel_close(r.sse, 8.999999999999999e-200, 1e-12));
        // long-double SSE of the returned bounds
        long double true_sse = 0;
        for (std::size_t j = 0; j + 1 < r.bounds.size(); ++j) {
            long double W = 0, M = 0;
            for (int i = r.bounds[j]; i < r.bounds[j + 1]; ++i) {
                W += static_cast<long double>(w[static_cast<std::size_t>(i)]);
                M += static_cast<long double>(w[static_cast<std::size_t>(i)]) * x[static_cast<std::size_t>(i)];
            }
            const long double mu = M / W;
            for (int i = r.bounds[j]; i < r.bounds[j + 1]; ++i) {
                const long double d = x[static_cast<std::size_t>(i)] - mu;
                true_sse += static_cast<long double>(w[static_cast<std::size_t>(i)]) * d * d;
            }
        }
        CHECK(rel_close(static_cast<double>(true_sse), 8.999999999999999e-200, 1e-12));
        // the residual keeps an underflowing scaled weight: [7,15] w=[1e160,1e-200] is 6.4e-199
        CHECK(rel_close(lex1dx::guarded::stable_sse(x.data(), w.data(), {0, 1, 3, 4}), 6.4e-199, 1e-12));
        // Candidate 1 is skipped when a positive weight underflows w / max_pos
        lex1dx::guarded::WeightStats s;
        s.min_pos = 1e-200; s.max_pos = 1e160;
        CHECK(!lex1dx::guarded::weights_normalize(true, s));
        CHECK(lex1dx::guarded::weights_normalize(false, s));
        // 0.1.6 cuts kept elsewhere: exact Wilber and full precision return b=0,1,3,4
        for (const auto& o : {kExactW, kFullW, kFullC}) {
            const Result q = fit(x, w, 3, o);
            CHECK(q.candidate == 0);
            CHECK(q.bounds == (std::vector<int>{0, 1, 3, 4}));
            CHECK(rel_close(q.sse, 6.4e-199, 1e-12));
        }
    });

    test("regression B: equal-SSE tie and a 1-ulp weight keep Candidate 0", [&] {
        // x=[-1e14,12,15,16,19] w=[2,1,3,3,1] k=3: b=0,1,2,5 and b=0,1,4,5 both have SSE 12.
        const std::vector<double> x = {-1e14, 12, 15, 16, 19}, w = {2, 1, 3, 3, 1};
        for (const auto& o : {kFullW, kFullC, kExactC}) {
            const Result r = fit(x, w, 3, o);
            CHECK(r.guarded);
            CHECK(r.candidate == 0);
            CHECK(r.bounds == (std::vector<int>{0, 1, 4, 5}));
            CHECK(rel_close(r.sse, 12.0));
        }
        // w[1] one ulp below 1: rational unique optimum b=0,1,4,5, SSE 11.999999999999998
        const std::vector<double> wu = {2, std::nextafter(1.0, 0.0), 3, 3, 1};
        for (const auto& o : {kFullW, kFullC}) {
            const Result r = fit(x, wu, 3, o);
            CHECK(r.candidate == 0);
            CHECK(r.bounds == (std::vector<int>{0, 1, 4, 5}));
            CHECK(rel_close(r.sse, 11.999999999999998));
        }
        using lex1dx::guarded::strictly_better;
        CHECK(!strictly_better(11.999999999999998, 12.0));
        CHECK(strictly_better(11.9, 12.0));
        CHECK(!strictly_better(std::numeric_limits<double>::infinity(), 12.0));
        CHECK(strictly_better(1.0, std::numeric_limits<double>::infinity()));
    });

    test("regression C: subnormal scaled weight, full ckmeans keeps Candidate 0", [&] {
        // x=[-1e10,7,15,22] w=[1,1e100,7e-224,1] k=3. 7e-224 / 1e100 is the smallest subnormal.
        // Rational unique optimum b=0,1,2,4 with SSE 3.43e-222; b=0,1,3,4 is 4.48e-222 (both
        // binary64 values are the rational ones rounded). 665cdd8 scored [7,15] as 3.162e-222.
        const std::vector<double> x = {-1e10, 7, 15, 22}, w = {1, 1e100, 7e-224, 1};
        using lex1dx::guarded::bin_moments_stable;
        double mu = 0, s = 0;
        bin_moments_stable(x.data(), w.data(), 1, 3, mu, s);
        CHECK_MSG(rel_close(s, 4.48e-222), "bin [7,15] " + std::to_string(s / 4.48e-222));
        bin_moments_stable(x.data(), w.data(), 2, 4, mu, s);
        CHECK_MSG(rel_close(s, 3.43e-222), "bin [15,22] " + std::to_string(s / 3.43e-222));
        CHECK(rel_close(lex1dx::guarded::stable_sse(x.data(), w.data(), {0, 1, 2, 4}), 3.43e-222));
        CHECK(rel_close(lex1dx::guarded::stable_sse(x.data(), w.data(), {0, 1, 3, 4}), 4.48e-222));
        for (const auto& o : {kFullC, kExactC}) {
            const Result r = fit(x, w, 3, o);
            CHECK(r.guarded);
            CHECK_MSG(r.candidate == 0, "C candidate " + std::to_string(r.candidate));
            CHECK_MSG(r.bounds == (std::vector<int>{0, 1, 2, 4}), "C bounds " + show_b(r.bounds));
            CHECK_MSG(rel_close(r.sse, 3.43e-222), "C sse " + std::to_string(r.sse / 3.43e-222));
        }
        // Wilber returns the 0.1.6 cuts b=0,1,3,4, now reported at their true SSE
        for (const auto& o : {kExactW, kFullW}) {
            const Result q = fit(x, w, 3, o);
            CHECK(q.candidate == 0);
            CHECK(q.bounds == (std::vector<int>{0, 1, 3, 4}));
            CHECK(rel_close(q.sse, 4.48e-222));
        }
        // Candidate 1 is skipped when min_pos / max_pos is zero or a subnormal value
        lex1dx::guarded::WeightStats st;
        st.min_pos = 7e-224; st.max_pos = 1e100;
        CHECK(!lex1dx::guarded::weights_normalize(true, st));
        CHECK(lex1dx::guarded::weights_normalize(false, st));
        st.min_pos = std::numeric_limits<double>::min(); st.max_pos = 1.0;
        CHECK(lex1dx::guarded::weights_normalize(true, st));
    });

    test("value guard: threshold, two-sided term only for m >= 4 with interior > 0", [&] {
        using lex1dx::guarded::value_guard_ratio;
        const double t = lex1dx::guarded::kValueGuardRatio;
        std::vector<double> x = {0, 1, 1 + t};
        CHECK(value_guard_ratio(x.data(), iota_bounds(3), nullptr) == t); // not > 2^26
        CHECK(!lex1dx::guarded::value_guard_fires(x.data(), iota_bounds(3), nullptr));
        x = {0, 1, 2 + t};
        CHECK(lex1dx::guarded::value_guard_fires(x.data(), iota_bounds(3), nullptr));
        x = {0, 1};
        CHECK(value_guard_ratio(x.data(), iota_bounds(2), nullptr) == 0);
        // m = 4 with interior == 0 cannot happen on distinct sorted atoms; groups of equal values
        x = {0, 5, 5, 10};
        CHECK(value_guard_ratio(x.data(), std::vector<int>{0, 1, 2, 3, 4}, nullptr) == 1.0);
        // grouped precision: bounds map through elem_start before indexing raw values
        const std::vector<double> raw = {0, 1, 1, 4, 1e10, 1e10};
        const std::vector<int> elem_start = {0, 1, 3, 4, 6};
        CHECK(value_guard_ratio(raw.data(), iota_bounds(4), elem_start.data()) > t);
    });

    test("weight guard: zero weight, ratio >= 1e6 by multiply, unweighted never", [&] {
        using lex1dx::guarded::WeightStats;
        using lex1dx::guarded::weight_guard_fires;
        WeightStats s;
        s.min_pos = 1; s.max_pos = 1e6 - 1;
        CHECK(!weight_guard_fires(true, s));
        s.max_pos = 1e6;
        CHECK(weight_guard_fires(true, s));
        CHECK(!weight_guard_fires(false, s));
        s.max_pos = 1; s.has_zero = true;
        CHECK(weight_guard_fires(true, s));
        s.has_zero = false; s.min_pos = 4.9e-324; s.max_pos = 1e-300;
        CHECK(weight_guard_fires(true, s));
        const Result r = lex1dx::cluster(std::vector<double>{0, 1, 2, 3}, std::vector<double>{1, 2, 3, 4}, 2);
        CHECK(!r.guarded);
        CHECK(r.candidate == 0);
    });

    test("bin_moments_stable: zero-weight bin reports 0, origin skips zero weights", [&] {
        const std::vector<double> x = {-1e16, 0, 1, 100}, w = {0, 1, 1, 1};
        double m = 0, s = 0;
        lex1dx::guarded::bin_moments_stable(x.data(), w.data(), 0, 1, m, s);
        CHECK(s == 0);
        lex1dx::guarded::bin_moments_stable(x.data(), w.data(), 0, 3, m, s);
        CHECK(rel_close(s, 0.5));
        CHECK(rel_close(m, 0.5));
    });

    test("value guard with k <= 1 or k >= groups: no extra candidates", [&] {
        const std::vector<double> x = {0, 1, 4, 1e10};
        const Result r1 = lex1dx::cluster(x, 1, kExactW);
        CHECK(r1.guarded && r1.candidate == 0 && r1.bounds == (std::vector<int>{0, 4}));
        const Result r4 = lex1dx::cluster(x, 4, kFullW);
        CHECK(r4.guarded && r4.candidate == 0 && r4.sse == 0);
    });

    test("unguarded data: guarded false, candidate 0", [&] {
        std::vector<double> x;
        for (int i = 0; i < 2000; ++i) x.push_back(std::sin(i * 0.37) * 100 + i * 0.01);
        for (const auto& o : {kExactW, kFullW, kFullC, kGrouped}) {
            const Result r = lex1dx::cluster(x, 16, o);
            CHECK(!r.guarded);
            CHECK(r.candidate == 0);
        }
    });

    test("2 GiB cap: an exact_local candidate over the cap is skipped (helper)", [&] {
        // Candidate 1 runs only if extra_candidate_fits; Candidate 0 keeps the 0.1.6 throw.
        CHECK(lex1dx::guarded::extra_candidate_fits(3, 1000));
        CHECK(!lex1dx::guarded::extra_candidate_fits(1000, 600001));
        CHECK(lex1dx::guarded::extra_candidate_fits(1000, 537000) ==
              (lex1dx::ckmeans_table_bytes(1000, 537000) <= lex1dx::ckmeans_fallback_cap_bytes));
    });

    return finish();
}
