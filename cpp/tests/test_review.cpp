// Regressions for the 0.1.5 serial review findings (#1, #2, #3, #5). Finding #4 is deferred.
#include "support.hpp"
#include "detail.hpp"
#include "siggroup.hpp"
#include "lex1dx/lex1dx.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

using lex1dx::cluster;
using lex1dx::Mode;
using lex1dx::Options;
using lex1dx::Result;
using lex1dx::Solver;
using lex::detail::Atoms;

static Options exact_ck() {
    Options o;
    o.mode = Mode::Exact;
    o.solver = Solver::Ckmeans;
    return o;
}
static Options exact_wilber() {
    Options o;
    o.mode = Mode::Exact;
    o.solver = Solver::Wilber;
    return o;
}

// Independent raw-value oracle: bin-local origin, overflow-safe scaling.
static void oracle_unweighted(const std::vector<double>& x, const std::vector<int>& b,
                              std::vector<double>& means, double& sse) {
    const int k = static_cast<int>(b.size()) - 1;
    means.assign(k, 0);
    sse = 0;
    for (int i = 0; i < k; ++i) {
        const int lo = b[i], hi = b[i + 1], n = hi - lo;
        if (n <= 0) continue;
        const double origin = x[lo];
        double scale = 0;
        for (int e = lo; e < hi; ++e) scale = std::max(scale, std::abs(x[e] - origin));
        if (!(scale > 0) || !std::isfinite(scale)) {
            means[i] = origin;
            continue;
        }
        double s = 0, q = 0;
        for (int e = lo; e < hi; ++e) {
            const double t = (x[e] - origin) / scale;
            s += t;
            q += t * t;
        }
        means[i] = origin + scale * (s / n);
        const double u = q - s * s / n;
        sse += scale * scale * (u > 0 ? u : 0);
    }
}

static void oracle_weighted(const std::vector<double>& x, const std::vector<double>& w,
                            const std::vector<int>& b, std::vector<double>& means, double& sse) {
    const int k = static_cast<int>(b.size()) - 1;
    means.assign(k, 0);
    sse = 0;
    for (int i = 0; i < k; ++i) {
        const int lo = b[i], hi = b[i + 1];
        if (hi <= lo) continue;
        const double origin = x[lo];
        double wscale = 0, xscale = 0;
        for (int e = lo; e < hi; ++e) {
            wscale = std::max(wscale, w[e]);
            xscale = std::max(xscale, std::abs(x[e] - origin));
        }
        if (!(wscale > 0) || !(xscale > 0)) {
            means[i] = origin;
            continue;
        }
        double W = 0, S = 0, Q = 0;
        for (int e = lo; e < hi; ++e) {
            const double wt = w[e] / wscale;
            const double t = (x[e] - origin) / xscale;
            W += wt;
            S += wt * t;
            Q += wt * t * t;
        }
        if (!(W > 0)) {
            means[i] = origin;
            continue;
        }
        means[i] = origin + xscale * (S / W);
        const double u = Q - S * S / W;
        sse += wscale * xscale * xscale * (u > 0 ? u : 0);
    }
}

static bool close(double a, double b, double tol = 1e-12) {
    if (std::isnan(a) || std::isnan(b)) return false;
    return std::abs(a - b) <= tol * std::max(1.0, std::max(std::abs(a), std::abs(b)));
}

int main() {
    const double denorm = std::numeric_limits<double>::denorm_min();
    const double dmax = std::numeric_limits<double>::max();

    test("finding 1: DP optimum on [1,10,11,1e9] k=3 is preserved; affine rescalings", [&] {
        const std::vector<double> x = {1, 10, 11, 1e9};
        const std::vector<int> want = {0, 1, 3, 4};

        Atoms a(x, 0.0);
        auto b_dp = lex::detail::exact(a, 3);
        CHECK(b_dp == want);
        double raw_sse = 0;
        std::vector<double> raw_means;
        oracle_unweighted(x, b_dp, raw_means, raw_sse);
        CHECK(close(raw_sse, 0.5));

        auto b_ref = b_dp;
        const auto stats = lex::detail::refine(a, b_ref, 1e-11);
        CHECK_MSG(b_ref == want, "Refine undid the DP cuts");
        CHECK(stats.moves == 0);
        oracle_unweighted(x, b_ref, raw_means, raw_sse);
        CHECK(close(raw_sse, 0.5));

        for (auto o : {exact_ck(), exact_wilber()}) {
            const Result r = cluster(x, 3, o);
            CHECK(r.bounds == want);
            CHECK(close(r.sse, 0.5));
            CHECK(r.moves == 0);
            CHECK(close(r.centers[0], 1.0));
            CHECK(close(r.centers[1], 10.5));
            CHECK(close(r.centers[2], 1e9));
        }

        // Positive affine rescalings: same cuts, SSE scales by a^2.
        const struct { double a, b; } maps[] = {{2, 3}, {0.5, 0}, {10, -1}, {1e-3, 7}};
        for (auto m : maps) {
            std::vector<double> y = x;
            for (double& v : y) v = m.a * v + m.b;
            Atoms ay(y, 0.0);
            auto by = lex::detail::exact(ay, 3);
            CHECK(by == want);
            auto br = by;
            lex::detail::refine(ay, br, 1e-11);
            CHECK(br == want);
            const Result r = cluster(y, 3, exact_ck());
            CHECK(r.bounds == want);
            CHECK(close(r.sse, 0.5 * m.a * m.a, 1e-10));
        }
    });

    test("finding 2: reported means and SSE match a raw-value oracle", [&] {
        {
            const std::vector<double> x = {1, 2, 1e18};
            const Result r = cluster(x, 2, exact_ck());
            CHECK((r.bounds == std::vector<int>({0, 2, 3})));
            std::vector<double> means;
            double sse = 0;
            oracle_unweighted(x, r.bounds, means, sse);
            CHECK(close(r.centers[0], 1.5));
            CHECK(close(r.centers[1], 1e18));
            CHECK(close(r.sse, 0.5));
            CHECK(close(r.centers[0], means[0]));
            CHECK(close(r.sse, sse));
            CHECK(!std::isnan(r.centers[0]) && r.centers[0] != 0.0);
        }
        {
            const std::vector<double> x = {dmax, dmax};
            const Result r = cluster(x, 1, exact_ck());
            CHECK((r.bounds == std::vector<int>({0, 2})));
            CHECK(r.centers[0] == dmax);
            CHECK(r.sse == 0.0);
            CHECK(!std::isnan(r.centers[0]) && !std::isnan(r.sse));
            std::vector<double> means;
            double sse = 0;
            oracle_unweighted(x, r.bounds, means, sse);
            CHECK(means[0] == dmax);
            CHECK(sse == 0.0);
        }
        {
            const std::vector<double> x = {2, 3};
            const std::vector<double> w = {1e308, 1};
            const Result r = cluster(x, w, 1, exact_ck());
            CHECK((r.bounds == std::vector<int>({0, 2})));
            std::vector<double> means;
            double sse = 0;
            oracle_weighted(x, w, r.bounds, means, sse);
            CHECK(!std::isnan(r.centers[0]) && !std::isnan(r.sse));
            CHECK(close(r.centers[0], means[0]));
            CHECK(close(r.sse, sse));
            CHECK(close(r.centers[0], 2.0, 1e-12));
            CHECK(close(r.sse, 1.0, 1e-9));
        }

        // Atom/DP arithmetic is checked separately from the public summaries.
        {
            const std::vector<double> x = {1, 2, 1e18};
            Atoms a(x, 0.0);
            auto b = lex::detail::exact(a, 2);
            CHECK((b == std::vector<int>({0, 2, 3})));
            // The public result must not inherit a cancelled internal SSE.
            const Result r = cluster(x, 2, exact_ck());
            CHECK(close(r.sse, 0.5));
            std::printf("    atom/DP cuts=[%d,%d,%d] atoms.sse=%.17g (public sse=%.17g)\n",
                        b[0], b[1], b[2], a.sse(b), r.sse);
        }
    });

    test("finding 3: Sig5 zero-quantum grouping advances and uses exact equality", [&] {
        CHECK(siggroup::sig_key(denorm, 5) == denorm);
        const double d2 = std::nextafter(denorm, 1.0);
        const double d3 = std::nextafter(d2, 1.0);

        auto check_groups = [&](const siggroup::Groups& g, const std::vector<int>& starts) {
            CHECK(g.start == starts);
        };

        // Single subnormal, duplicates, distinct neighbours, signed, zero.
        check_groups(siggroup::group_ref({denorm}, 5), {0, 1});
        check_groups(siggroup::group_fast({denorm}, 5), {0, 1});
        check_groups(siggroup::group_ref({denorm, denorm}, 5), {0, 2});
        check_groups(siggroup::group_fast({denorm, denorm}, 5), {0, 2});
        check_groups(siggroup::group_ref({denorm, d2, d3}, 5), {0, 1, 2, 3});
        check_groups(siggroup::group_fast({denorm, d2, d3}, 5), {0, 1, 2, 3});
        CHECK(siggroup::identical(siggroup::group_ref({denorm, d2, d3}, 5),
                                  siggroup::group_fast({denorm, d2, d3}, 5)));

        const std::vector<double> signedv = {-denorm, 0.0, denorm};
        check_groups(siggroup::group_ref(signedv, 5), {0, 1, 2, 3});
        check_groups(siggroup::group_fast(signedv, 5), {0, 1, 2, 3});
        check_groups(siggroup::group_ref({0.0, 0.0}, 5), {0, 2});
        check_groups(siggroup::group_fast({0.0, 0.0}, 5), {0, 2});

        Options o;
        o.mode = Mode::Sig5;
        const Result r1 = cluster(std::vector<double>{denorm}, 1, o);
        CHECK(r1.k() == 1);
        CHECK(r1.centers[0] == denorm);
        const Result r3 = cluster(std::vector<double>{denorm, d2, d3}, 3, o);
        CHECK(r3.k() == 3);
        CHECK((r3.bounds == std::vector<int>({0, 1, 2, 3})));
    });

    test("significant-digit fast path preserves boundary steps and group summaries", [&] {
        const double inf = std::numeric_limits<double>::infinity();
        const double smallest_normal = std::numeric_limits<double>::min();
        for (double hi : {denorm, smallest_normal, 2 * smallest_normal,
                          std::nextafter(1.0, inf), 1.0, dmax, inf}) {
            double expected = hi;
            for (int i = 0; i < 8; ++i) expected = std::nextafter(expected, -inf);
            CHECK(siggroup::inward_upper(hi) == expected);
        }
        const std::vector<double> xs{-1.00005, -1.0, -denorm, 0.0, denorm,
            0.999995, 1.0, 1.0, std::nextafter(1.00005, 0.0), 1.00005,
            std::nextafter(1.00005, inf), 10.0};
        for (int sig : {1, 5, 9}) {
            const auto full = siggroup::group_fast(xs, sig);
            const auto lean = siggroup::group_fast<false>(xs, sig);
            CHECK(lean.start == full.start);
            CHECK(lean.mean == full.mean);
            CHECK(lean.w == full.w);
        }
    });

    test("finding 5: assign(NaN) is rejected; finite queries are unchanged; default_M", [&] {
        const Result r = cluster(std::vector<double>{1, 2, 3, 4}, 2, exact_ck());
        CHECK(r.assign(1) == 0);
        CHECK(r.assign(2) == 0);
        CHECK(r.assign(2.5) == 1);
        CHECK(r.assign(4) == 1);
        CHECK(r.assign(std::numeric_limits<double>::infinity()) == 1);
        CHECK(r.assign(-std::numeric_limits<double>::infinity()) == 0);
        bool threw = false;
        try {
            r.assign(std::numeric_limits<double>::quiet_NaN());
        } catch (const std::invalid_argument& e) {
            threw = std::string(e.what()).find("NaN") != std::string::npos;
        }
        CHECK(threw);
        CHECK(lex1dx::default_M(64) == 4096);
        CHECK(lex1dx::default_M(256) == 8192);
        CHECK(lex1dx::default_M(67108864) == 2147483648ull);
    });

    return finish();
}
