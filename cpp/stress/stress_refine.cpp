// Refine with exact active-set skipping vs stock order: identical move trace, bounds, sweeps, moves.
#include "detail.hpp"
#include "par.hpp"
#include <algorithm>
#include <cstdio>
#include <random>
using namespace lex::detail;
int main() {
    long cases = 0, bad = 0, withties = 0;
    for (int seed = 0; seed < 1500; ++seed) {
        std::mt19937_64 g(1000 + seed);
        int dist = seed % 6;
        std::size_t n = 20 + g() % 40000;
        std::vector<double> v(n), w;
        std::normal_distribution<double> nd; std::uniform_real_distribution<double> ud;
        for (auto& x : v) {
            if (dist == 0) x = nd(g);
            else if (dist == 1) x = ud(g);
            else if (dist == 2) x = double(g() % 50);          // heavy duplicates / ties
            else if (dist == 3) x = std::round(nd(g) * 20) / 4;  // discrete normal
            else if (dist == 4) x = std::exp(nd(g) * 2);       // heavy tail
            else x = double(g() % 5) * (g() % 2 ? 1 : 1e-3);   // few atoms
        }
        std::sort(v.begin(), v.end());
        bool weighted = seed % 4 == 3;
        if (weighted) { w.resize(n); for (auto& x : w) x = 0.5 + ud(g) * (seed % 8 == 3 ? 1e6 : 3); }
        Atoms a = weighted ? Atoms(v, w, 0.0) : Atoms(v, 0.0);
        int natoms = 0; { auto d = v; natoms = int(std::unique(d.begin(), d.end()) - d.begin()); }
        int k = 2 + int(g() % 200); if (k > natoms) k = std::max(2, natoms);
        if (natoms < 2) continue;
        std::vector<int> b0 = collapse(a, k);
        double tol = (seed % 3 == 0) ? 1e-9 : 1e-12;
        std::vector<std::vector<int>> t[2]; std::vector<int> bb[2]; RefineStats st[2];
        for (int act = 0; act < 2; ++act) {
            lex::par::cfg().refine_active = act;
            bb[act] = b0;
            st[act] = refine(a, bb[act], tol, [&](const std::vector<int>& x) { t[act].push_back(x); });
        }
        ++cases;
        if (bb[0] != bb[1] || t[0] != t[1] || st[0].moves != st[1].moves || st[0].sweeps != st[1].sweeps) {
            ++bad; std::printf("MISMATCH seed=%d dist=%d n=%zu k=%d weighted=%d\n", seed, dist, n, k, weighted);
        }
        if (dist == 2 || dist == 5) ++withties;
    }
    std::printf("refine stress: %ld cases, %ld mismatches (%ld tie-heavy)\n", cases, bad, withties);
    return bad != 0;
}
