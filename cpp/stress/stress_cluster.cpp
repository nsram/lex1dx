// cluster()-level identity stress: all parallel switches off (stock code paths) vs on, over data
// shapes, k, Collapse targets (coarse_groups), modes (Tuned / Sig5), weighted input, thread counts.
#include "lex1dx/lex1dx.hpp"
#include "par.hpp"
#include "detail.hpp"
#include <algorithm>
#include <cmath>
#include <cstring>
#include <iostream>
#include <string>
#include <stdexcept>
#include <random>

static std::vector<double> gen(int kind, std::size_t n, std::mt19937_64& rng) {
    std::vector<double> v(n);
    std::normal_distribution<double> nd(0, 1);
    std::uniform_real_distribution<double> ud(0, 1);
    for (std::size_t i = 0; i < n; ++i) {
        switch (kind) {
        case 0: v[i] = nd(rng); break;
        case 1: v[i] = ud(rng); break;
        case 2: v[i] = std::floor(nd(rng) * 3000) / 100.0; break;
        case 3: v[i] = std::exp(2 * nd(rng)); break;
        case 4: v[i] = (i % 3 == 0) ? 0.0 : -0.0 + ud(rng) * 1e-3; break; // zeros of both signs
        default: v[i] = static_cast<double>(i % 977); break;
        }
    }
    if (kind == 4) for (std::size_t i = 0; i < n; i += 5) v[i] = -0.0;
    // unsorted input exercises the sort path
    return v;
}

static bool same(const lex1dx::Result& a, const lex1dx::Result& b) {
    return a.bounds == b.bounds && a.sizes == b.sizes && std::memcmp(&a.sse, &b.sse, 8) == 0 &&
           a.centers.size() == b.centers.size() &&
           std::memcmp(a.centers.data(), b.centers.data(), a.centers.size() * 8) == 0 &&
           std::memcmp(a.upper.data(), b.upper.data(), a.upper.size() * 8) == 0 && a.sweeps == b.sweeps &&
           a.moves == b.moves && a.D == b.D && a.Dprime == b.Dprime && a.solver_used == b.solver_used;
}

template <class V> static bool same_vec(const V& a, const V& b) {
    return a.size() == b.size() && (a.empty() || std::memcmp(a.data(), b.data(), a.size() * sizeof(a[0])) == 0);
}

// Atoms built serially vs in parallel: every member bit for bit.
static long stress_atoms(std::mt19937_64& rng, long& bad) {
    long cases = 0;
    for (int kind = 0; kind <= 5; ++kind)
        for (std::size_t n : {1u, 2u, 3u, 100u, 5000u, 70000u, 300000u}) {
            auto v = gen(kind, n, rng);
            for (double& x : v) x = x + 0.0;
            std::sort(v.begin(), v.end());
            auto& c = lex::par::cfg();
            c.par_misc = false; c.threads = 1; c.min_par = 1u << 15;
            lex::detail::Atoms ref(v, 0.0);
            for (int t : {1, 2, 3, 5, 8, 13})
                for (std::size_t mp : {std::size_t(1), std::size_t(64), std::size_t(5000)}) {
                    c.par_misc = true; c.threads = t; c.min_par = mp;
                    lex::detail::Atoms got(v, 0.0);
                    ++cases;
                    const bool ok = same_vec(ref.sorted, got.sorted) && same_vec(ref.atom_id, got.atom_id) &&
                                    same_vec(ref.start, got.start) && same_vec(ref.value, got.value) &&
                                    same_vec(ref.prefix_hi, got.prefix_hi) && same_vec(ref.prefix_lo, got.prefix_lo) &&
                                    std::memcmp(&ref.center, &got.center, 8) == 0 &&
                                    std::memcmp(&ref.mean_naive, &got.mean_naive, 8) == 0 && ref.d == got.d && ref.n == got.n;
                    if (!ok) { ++bad; std::cout << "ATOMS MISMATCH kind=" << kind << " n=" << n << " t=" << t << " mp=" << mp << "\n"; }
                }
        }
    return cases;
}

int main() {
    std::mt19937_64 rng(777);
    long cases = 0, bad = 0;
    { long ac = stress_atoms(rng, bad); std::cout << "atoms cases=" << ac << "\n"; cases += ac; }
    lex::par::Prof cov;
    for (int kind = 0; kind <= 5; ++kind)
        for (std::size_t n : {3000u, 50000u, 200000u}) {
            const auto v = gen(kind, n, rng);
            std::vector<double> w(n);
            std::uniform_real_distribution<double> ud(0.1, 3);
            for (auto& x : w) x = ud(rng);
            for (int k : {2, 16, 100, 256}) {
                for (std::size_t M : {0u, 64u, 500u, 2000u, 20000u}) {
                    for (int wt = 0; wt < 2; ++wt)
                        for (int mode = 0; mode < 2; ++mode) {
                            lex1dx::Options o;
                            o.coarse_groups = M;
                            o.mode = mode ? lex1dx::Mode::Sig5 : lex1dx::Mode::Tuned;
                            auto& c = lex::par::cfg();
                            c.threads = 1; c.par_sort = false; c.par_collapse = false; c.par_misc = false; c.min_par = 1u << 15;
                            lex::par::prof() = nullptr;
                            const auto ref = wt ? lex1dx::cluster(v.data(), n, k, w.data(), o) : lex1dx::cluster(v.data(), n, k, o);
                            for (int t : {1, 2, 3, 8})
                                for (std::size_t mp : {std::size_t(1), std::size_t(64)}) {
                                    c.threads = t; c.par_sort = true; c.par_collapse = true; c.par_misc = true; c.min_par = mp;
                                    lex::par::prof() = &cov;
                                    const auto got = wt ? lex1dx::cluster(v.data(), n, k, w.data(), o) : lex1dx::cluster(v.data(), n, k, o);
                                    ++cases;
                                    if (!same(ref, got)) {
                                        ++bad;
                                        std::cout << "MISMATCH kind=" << kind << " n=" << n << " k=" << k << " M=" << M
                                                  << " weighted=" << wt << " mode=" << mode << " threads=" << t << " minpar=" << mp << "\n";
                                    }
                                }
                        }
                }
            }
        }
    // error path: the lowest non-finite index is reported, whatever the thread count
    {
        auto& c = lex::par::cfg();
        std::vector<double> v(100000, 1.5);
        for (std::size_t i = 0; i < v.size(); ++i) v[i] = static_cast<double>(i % 977);
        for (std::size_t pos : {std::size_t(0), std::size_t(1), std::size_t(33333), std::size_t(99999)})
            for (double bad_val : {std::nan(""), HUGE_VAL, -HUGE_VAL}) {
                auto w = v; w[pos] = bad_val; w[99999] = std::nan("");
                std::string want;
                c.par_misc = false; c.threads = 1;
                try { lex1dx::cluster(w.data(), w.size(), 8); } catch (const std::invalid_argument& e) { want = e.what(); }
                for (int t : {1, 2, 3, 8})
                    for (std::size_t mp : {std::size_t(1), std::size_t(64)}) {
                        c.par_misc = true; c.threads = t; c.min_par = mp;
                        std::string got;
                        try { lex1dx::cluster(w.data(), w.size(), 8); } catch (const std::invalid_argument& e) { got = e.what(); }
                        ++cases;
                        if (got != want || want.empty()) { ++bad; std::cout << "ERRMSG MISMATCH pos=" << pos << " t=" << t << "\n"; }
                    }
            }
    }
    std::cout << "coverage: truncated_rounds=" << cov.cov_trunc << " flipped_chunks=" << cov.cov_flip
              << " rounds=" << cov.rounds << "\n";
    std::cout << "cases=" << cases << " mismatches=" << bad << "\n";
    return bad != 0;
}
