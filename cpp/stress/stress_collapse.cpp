// Collapse-level identity stress test: tuned_collapse (stock) vs par_tuned_collapse on many shapes,
// thread counts and chunk sizes. Compares bounds and merges-per-pass.
#include "detail.hpp"
#include "par.hpp"
#include "tuned_collapse.hpp"
#include "tuned_collapse_par.hpp"
#include <cmath>
#include <iostream>
#include <random>

using lex::detail::Atoms;

static std::vector<double> gen(int kind, std::size_t n, std::mt19937_64& rng) {
    std::vector<double> v(n);
    std::normal_distribution<double> nd(0, 1);
    std::uniform_real_distribution<double> ud(0, 1);
    std::uniform_int_distribution<int> id(0, 40);
    for (std::size_t i = 0; i < n; ++i) {
        switch (kind) {
        case 0: v[i] = nd(rng); break;
        case 1: v[i] = ud(rng); break;
        case 2: v[i] = static_cast<double>(i); break;               // equal costs everywhere (all ties)
        case 3: v[i] = static_cast<double>(i % 1000) * 0.001 + (i / 1000) * 1e-9; break; // plateau structure
        case 4: v[i] = std::floor(nd(rng) * 2000) / 100.0; break;   // lattice, many duplicates
        case 5: v[i] = (i % 2) ? 1.0 + 1e-6 * ud(rng) : -1.0 + 1e-6 * ud(rng); break; // two clumps
        case 6: v[i] = std::exp(3 * nd(rng)); break;                // heavy tail
        default: v[i] = id(rng) + 0.0; break;                       // 41 distinct
        }
    }
    std::sort(v.begin(), v.end());
    return v;
}

int main() {
    std::mt19937_64 rng(12345);
    long cases = 0, bad = 0;
    lex::par::Prof cov;
    lex::par::prof() = &cov;
    const int thr_list[] = {1, 2, 3, 4, 5, 7, 8, 13};
    const std::size_t minpar_list[] = {1, 7, 64, 1000};
    for (int kind = 0; kind <= 7; ++kind) {
        for (std::size_t n : {2000u, 20000u, 40000u, 100000u, 300000u}) {
            auto v = gen(kind, n, rng);
            // dedupe only for the atom build: Atoms groups equal values itself
            Atoms a(v, 0.0);
            if (a.d < 20) continue;
            for (int target : {1, 2, 17, 500, 4096, 20000, 30000, 99999}) {
                if (target >= a.d) continue;
                CollapseStats s0;
                auto ref = tuned_collapse(a, target, &s0);
                for (int t : thr_list) for (std::size_t mp : minpar_list) {
                    lex::par::cfg().threads = t;
                    lex::par::cfg().min_par = mp;
                    CollapseStats s1;
                    auto got = lex::par::par_tuned_collapse(a, target, &s1);
                    ++cases;
                    if (got != ref || s1.merges_per_pass != s0.merges_per_pass) {
                        ++bad;
                        std::cout << "MISMATCH kind=" << kind << " n=" << n << " d=" << a.d << " target=" << target
                                  << " threads=" << t << " minpar=" << mp << "\n";
                    }
                }
            }
        }
    }
    std::cout << "coverage: truncated_rounds=" << cov.cov_trunc << " flipped_chunks=" << cov.cov_flip << " all_T_chunks=" << cov.cov_allT << " deep_radix_levels=" << cov.cov_deep << "\n";
    std::cout << "cases=" << cases << " mismatches=" << bad << "\n";
    return bad != 0;
}
