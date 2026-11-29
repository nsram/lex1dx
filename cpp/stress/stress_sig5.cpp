// Sig5 atoms identity stress: serial (all parallel switches off) vs parallel at several thread counts.
//  A. siggroup::group_fast vs group_fast_par (start / w / mean always; sum / sumsq with keep_sums).
//  B. weighted precision-0 Atoms, serial constructor vs parallel constructor, every member.
//  C. cluster() in Sig5 mode (plain and weighted, unsorted input, precision fallback), full Result.
#include "lex1dx/lex1dx.hpp"
#include "par.hpp"
#include "detail.hpp"
#include "siggroup_par.hpp"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <iostream>
#include <limits>
#include <map>
#include <random>
#include <string>

using Vec = std::vector<double>;
static long g_cases = 0, g_bad = 0;
static long g_fb_denormal = 0, g_fb_other = 0; // verification fallbacks, by input kind (kind 8 = denormals)
static void note_fb(int kind, long before) {
    const long d = siggroup::par_fallbacks().load() - before;
    (kind == 8 ? g_fb_denormal : g_fb_other) += d;
}

template <class V> static bool same_vec(const V& a, const V& b) {
    return a.size() == b.size() && (a.empty() || std::memcmp(a.data(), b.data(), a.size() * sizeof(a[0])) == 0);
}
static bool same_ld(const std::vector<long double>& a, const std::vector<long double>& b) {
    if (a.size() != b.size()) return false; // value compare: x87 long double has padding bytes
    for (std::size_t i = 0; i < a.size(); ++i) if (!(a[i] == b[i])) return false;
    return true;
}
static bool same_d(double a, double b) { return std::memcmp(&a, &b, 8) == 0; }

// ---- generators of unsorted input --------------------------------------------------------------
static const int kKinds = 16;
static Vec gen(int kind, std::size_t n, std::mt19937_64& rng) {
    Vec v(n);
    std::normal_distribution<double> nd(0, 1);
    std::uniform_real_distribution<double> ud(0, 1);
    const double dmin = std::numeric_limits<double>::denorm_min();
    for (std::size_t i = 0; i < n; ++i) {
        switch (kind) {
        case 0: v[i] = ud(rng); break;                                   // uniform
        case 1: v[i] = nd(rng); break;                                   // normal, both signs
        case 2: v[i] = std::exp(2 * nd(rng)); break;                     // lognormal, many decades
        case 3: v[i] = std::floor(nd(rng) * 300) / 100.0; break;         // heavy exact ties
        case 4: v[i] = static_cast<double>(i % 977); break;              // integers, ties, zero
        case 5: v[i] = 1.0 + static_cast<double>(i) * 1e-9; break;       // one 5-digit group, needs sig ~ 10+
        case 6: v[i] = 1.0 + static_cast<double>(i) * 2.220446049250313e-16; break; // adjacent doubles
        case 7: v[i] = 12345.0 + std::floor(ud(rng) * 40) * 1e-5 + ud(rng) * 1e-9; break; // long runs per slot
        case 8: v[i] = ((i % 7) == 0 ? -1.0 : 1.0) * (static_cast<double>(i % 50) * dmin); break; // denormals, +-
        case 9: { // powers-of-ten edges: 10^e, 10^e +- a few ulps
            const int e = static_cast<int>(i % 41) - 20;
            double x = std::pow(10.0, e);
            for (std::size_t u = 0; u < (i / 41) % 5; ++u) x = std::nextafter(x, (i & 1) ? 1e300 : 0.0);
            v[i] = x; break; }
        case 10: v[i] = (i % 3 == 0) ? 0.0 : ((i % 3 == 1) ? -0.0 : ud(rng) * 1e-300); break; // +-0, tiny
        case 11: v[i] = (nd(rng) > 0 ? 1 : -1) * std::exp(10 * nd(rng)); break; // +-, huge range
        case 12: v[i] = 5.0; break;                                      // constant
        case 13: v[i] = (i % 2) ? 1.00004 : 1.00005; break;              // two values around a rounding tie
        case 14: v[i] = std::nearbyint(ud(rng) * 1e5) * 1e-5 + ((i % 11) == 0 ? 5e-6 : 0.0); break; // slot ties
        default: v[i] = -std::exp(nd(rng)) ; break;                      // all negative
        }
    }
    return v;
}

// ---- A. group_fast vs group_fast_par -----------------------------------------------------------
static void stress_groups(std::mt19937_64& rng, std::map<std::string, long>& info) {
    auto& c = lex::par::cfg();
    for (int kind = 0; kind < kKinds; ++kind)
        for (std::size_t n : {1u, 2u, 3u, 5u, 17u, 100u, 1000u, 5000u, 70001u}) {
            Vec v = gen(kind, n, rng);
            for (double& x : v) x = x + 0.0;
            std::sort(v.begin(), v.end());
            for (int sig : {1, 3, 5, 6, 9, 12, 15}) {
                const auto ref = siggroup::group_fast(v, sig);
                for (int t : {1, 2, 3, 4, 7, 8, 16})
                    for (std::size_t mp : {std::size_t(1), std::size_t(64), std::size_t(5000)}) {
                        c.threads = t; c.min_par = mp; c.par_misc = true;
                        for (bool keep : {true, false}) {
                            const long fb0 = siggroup::par_fallbacks().load();
                            const auto got = siggroup::group_fast_par(v, sig, keep);
                            note_fb(kind, fb0);
                            ++g_cases;
                            bool ok = same_vec(ref.start, got.start) && same_vec(ref.w, got.w) && same_vec(ref.mean, got.mean);
                            if (keep) ok = ok && same_ld(ref.sum, got.sum) && same_ld(ref.sumsq, got.sumsq);
                            else ok = ok && got.sum.empty() && got.sumsq.empty();
                            if (!ok) {
                                ++g_bad;
                                std::cout << "GROUP MISMATCH kind=" << kind << " n=" << n << " sig=" << sig << " t=" << t
                                          << " mp=" << mp << " keep=" << keep << "\n";
                            }
                        }
                    }
            }
        }
    info["group_par_calls"] = siggroup::par_calls().load();
    info["group_par_fallbacks"] = siggroup::par_fallbacks().load();
    info["group_split_points_moved_off_even_split"] = siggroup::par_shifted().load();
}

// ---- B. weighted precision-0 Atoms -------------------------------------------------------------
static bool same_atoms(const lex::detail::Atoms& a, const lex::detail::Atoms& b) {
    return same_vec(a.sorted, b.sorted) && same_vec(a.elem_weight, b.elem_weight) && same_vec(a.atom_id, b.atom_id) &&
           same_vec(a.start, b.start) && same_vec(a.value, b.value) && same_vec(a.prefix_hi, b.prefix_hi) &&
           same_vec(a.prefix_lo, b.prefix_lo) && same_vec(a.w_hi, b.w_hi) && same_vec(a.w_lo, b.w_lo) &&
           same_vec(a.ws_hi, b.ws_hi) && same_vec(a.ws_lo, b.ws_lo) && same_vec(a.wq_hi, b.wq_hi) &&
           same_vec(a.wq_lo, b.wq_lo) && same_d(a.center, b.center) && same_d(a.mean_naive, b.mean_naive) &&
           a.d == b.d && a.n == b.n && a.weighted == b.weighted;
}
static void stress_atoms(std::mt19937_64& rng) {
    auto& c = lex::par::cfg();
    std::uniform_real_distribution<double> ud(0.0, 3.0);
    for (int kind = 0; kind < kKinds; ++kind)
        for (std::size_t n : {1u, 2u, 3u, 10u, 100u, 5000u, 70001u}) {
            Vec v = gen(kind, n, rng);
            for (double& x : v) x = x + 0.0;
            std::sort(v.begin(), v.end());
            for (int wk = 0; wk < 3; ++wk) {
                Vec w(n);
                for (std::size_t i = 0; i < n; ++i)
                    w[i] = wk == 0 ? ud(rng) : (wk == 1 ? static_cast<double>(1 + i % 9) : ((i % 4) ? 0.0 : 2.5));
                if (wk == 2 && n > 0) w[0] = 1.0;
                c.par_misc = false; c.threads = 1; c.min_par = 1u << 15;
                const lex::detail::Atoms ref(v, w, 0.0);
                for (int t : {2, 3, 4, 7, 8, 16})
                    for (std::size_t mp : {std::size_t(1), std::size_t(64), std::size_t(5000)}) {
                        c.par_misc = true; c.threads = t; c.min_par = mp;
                        const lex::detail::Atoms got(v, w, 0.0);
                        ++g_cases;
                        if (!same_atoms(ref, got)) {
                            ++g_bad;
                            std::cout << "ATOMS MISMATCH kind=" << kind << " n=" << n << " wk=" << wk << " t=" << t << " mp=" << mp << "\n";
                        }
                    }
            }
        }
}

// ---- C. cluster() ------------------------------------------------------------------------------
static bool same_res(const lex1dx::Result& a, const lex1dx::Result& b) {
    return a.bounds == b.bounds && a.sizes == b.sizes && same_d(a.sse, b.sse) && same_vec(a.centers, b.centers) &&
           same_vec(a.upper, b.upper) && a.sweeps == b.sweeps && a.moves == b.moves && a.D == b.D &&
           a.Dprime == b.Dprime && a.solver_used == b.solver_used && a.sig == b.sig && a.presorted == b.presorted;
}
static void set_serial() {
    auto& c = lex::par::cfg();
    c.threads = 1; c.par_sort = false; c.par_collapse = false; c.par_misc = false; c.min_par = 1u << 15;
}
static void set_par(int t, std::size_t mp) {
    auto& c = lex::par::cfg();
    c.threads = t; c.par_sort = true; c.par_collapse = true; c.par_misc = true; c.min_par = mp;
}
static void stress_cluster(std::mt19937_64& rng, std::map<std::string, long>& info) {
    std::uniform_real_distribution<double> wd(0.1, 3);
    for (int kind = 0; kind < kKinds; ++kind)
        for (std::size_t n : {1u, 2u, 3u, 7u, 50u, 300u, 3000u, 40000u, 150000u}) {
            const Vec v = gen(kind, n, rng); // unsorted: exercises the sort path too
            Vec w(n);
            for (auto& x : w) x = wd(rng);
            for (int k : {1, 2, 3, 16, 100, 256, 600}) {
                for (std::size_t M : {0u, 64u, 700u}) {
                    if (n >= 100000 && (k == 600 || M == 64)) continue; // keep the run short
                    for (int wt = 0; wt < 2; ++wt) {
                        lex1dx::Options o;
                        o.coarse_groups = M;
                        o.mode = lex1dx::Mode::Sig5;
                        set_serial();
                        lex1dx::Result ref;
                        try { ref = wt ? lex1dx::cluster(v.data(), n, k, w.data(), o) : lex1dx::cluster(v.data(), n, k, o); }
                        catch (const std::exception& e) { ++g_cases; continue; }
                        info["sig_" + std::to_string(ref.sig)]++;
                        for (int t : {2, 3, 4, 7, 8, 16})
                            for (std::size_t mp : {std::size_t(1), std::size_t(64)}) {
                                set_par(t, mp);
                                const long fb0 = siggroup::par_fallbacks().load();
                                lex1dx::Result got;
                                bool threw = false;
                                try { got = wt ? lex1dx::cluster(v.data(), n, k, w.data(), o) : lex1dx::cluster(v.data(), n, k, o); }
                                catch (const std::exception&) { threw = true; }
                                note_fb(kind, fb0);
                                ++g_cases;
                                if (threw || !same_res(ref, got)) {
                                    ++g_bad;
                                    std::cout << "CLUSTER MISMATCH kind=" << kind << " n=" << n << " k=" << k << " M=" << M << " weighted=" << wt
                                              << " threads=" << t << " minpar=" << mp << (threw ? " (threw)" : "") << "\n";
                                }
                            }
                    }
                }
            }
        }
    info["group_par_calls_total"] = siggroup::par_calls().load();
    info["group_par_fallbacks_total"] = siggroup::par_fallbacks().load();
}

int main(int argc, char** argv) {
    const std::string parts = argc > 1 ? argv[1] : "ABC";
    std::mt19937_64 rng(2026);
    std::map<std::string, long> info;
    std::cout << "A. group_fast vs group_fast_par\n";
    if (parts.find('A') != std::string::npos) stress_groups(rng, info);
    std::cout << "   cases so far " << g_cases << " mismatches " << g_bad << "\n";
    long a_cases = g_cases;
    std::cout << "B. weighted precision-0 Atoms\n";
    if (parts.find('B') != std::string::npos) stress_atoms(rng);
    std::cout << "   cases " << (g_cases - a_cases) << " mismatches " << g_bad << "\n";
    long b_cases = g_cases;
    std::cout << "C. cluster() Sig5\n";
    if (parts.find('C') != std::string::npos) stress_cluster(rng, info);
    std::cout << "   cases " << (g_cases - b_cases) << "\n";
    std::cout << "coverage verification_fallbacks denormal_inputs = " << g_fb_denormal << ", all other inputs = " << g_fb_other << "\n";
    for (auto& kv : info) std::cout << "coverage " << kv.first << " = " << kv.second << "\n";
    std::cout << "cases=" << g_cases << " mismatches=" << g_bad << "\n";
    return g_bad != 0;
}
