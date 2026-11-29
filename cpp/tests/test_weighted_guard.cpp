// Weighted inputs: A huge weight times a finite value must be rejected with
// std::overflow_error (or the weights error when their sum overflows), never returned as NaN.
// Ordinary weighted inputs must still work, at 1 and 8 threads.
#include "lex1dx/lex1dx.hpp"
#include "par.hpp"
#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <vector>
static int fails = 0;
static void setthr(int t) { auto& c = lex::par::cfg(); c.threads = t; c.par_sort = c.par_collapse = c.par_misc = t > 1; c.auto_rule = false; c.min_par = 1; }
// expect: 0 = must throw (overflow_error or invalid_argument), 1 = must return finite
static void run(const char* name, std::vector<double> x, std::vector<double> w, int expect) {
    for (int thr : {1, 8}) {
        setthr(thr);
        bool threw = false, finite = false;
        try {
            auto r = lex1dx::cluster(x.data(), x.size(), 2, w.data(), lex1dx::Options{});
            finite = std::isfinite(r.sse); for (double c : r.centers) finite = finite && std::isfinite(c);
        } catch (const std::overflow_error&) { threw = true; } catch (const std::exception&) { threw = true; }
        if (expect == 0 && !threw) { std::printf("FAIL %s thr=%d: returned (finite=%d), must throw\n", name, thr, int(finite)); ++fails; }
        if (expect == 1 && !finite) { std::printf("FAIL %s thr=%d: must return finite (threw=%d)\n", name, thr, int(threw)); ++fails; }
    }
}
int main() {
    const double H = 1e308;
    run("weights sum overflows", {2, 3, 10, 11}, {H, H, 1, 1}, 0);
    run("1e308 weight times 2", {2, 3, 10, 11}, {H, 1, 1, 1}, 0);
    run("1e308 weight, zeros", {2, 3, 10, 11}, {H, 0, 0, 1}, 0);
    run("w*x^2 overflow", {1e150, -1e150, 5e149, 7e149, 3, 4}, {1e200, 1e200, 1e200, 1e200, 1e200, 1e200}, 0);
    run("w=1e300, span 3e10", {0, 1e10, 2e10, 3e10}, {1e300, 1, 1, 1}, 0);
    run("w=1e100, x to 3e100", {0, 1e100, 2e100, 3e100}, {1e100, 1e100, 1e100, 1e100}, 1);
    run("ordinary weighted", {1, 2, 3, 4, 5, 6}, {1, 2, 1, 2, 1, 2}, 1);
    std::printf("test_weighted_guard: failures=%d\n", fails);
    return fails != 0;
}
