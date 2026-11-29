// Thread-parallel 5-significant-digit grouping (internal; needs par.hpp, so it is kept out of
// siggroup.hpp, which stays dependency-free for the R/Scala syncs).
//
// Result is bit-identical to siggroup::group_fast at any thread count. Method:
//  1. Split [0, n) into nt equal parts. For each interior split point lo, find a candidate group
//     start p >= lo by binary search for the first position whose sig_key differs from that of
//     sorted[lo-1]. The search is only a heuristic for where the groups of the serial scan break.
//  2. Every chunk runs the unchanged serial loop (group_fast_run) from its candidate start. Every
//     group is therefore accumulated by one thread, left to right, from its own first element, so
//     its long double sum / sumsq and its mean are the serial values bit for bit. No partial sums
//     are ever combined.
//  3. Verification, which makes the result exact whatever the heuristic did: chunk c ends at
//     candidate c+1 only if the serial scan started at candidate c lands exactly on candidate c+1.
//     By induction from position 0 the serial scan then passes through every candidate, so the
//     concatenated chunks are the serial output. If any chunk overshoots, the whole call falls
//     back to the serial group_fast (never expected: it needs a group that straddles a key change).
#pragma once

#include <algorithm>
#include <atomic>
#include <vector>

#include "par.hpp"
#include "siggroup.hpp"

namespace siggroup {

// Test hooks: how many group_fast_par calls ran in parallel / fell back to the serial scan after a
// failed verification. Relaxed counters; they never influence the result.
inline std::atomic<long>& par_calls() { static std::atomic<long> c{0}; return c; }
inline std::atomic<long>& par_shifted() { static std::atomic<long> c{0}; return c; } // split points moved off the even split
inline std::atomic<long>& par_fallbacks() { static std::atomic<long> c{0}; return c; }

// keep_sums = false leaves out.sum / out.sumsq empty (cluster() never reads them); start, mean and
// w are the same in both cases.
inline Groups group_fast_par(const std::vector<double>& sorted, int sig, bool keep_sums) {
    const std::size_t n = sorted.size();
    auto serial = [&]() -> Groups {
        if (keep_sums) return group_fast(sorted, sig);
        Groups g;
        g.start.reserve(n / 8 + 2);
        g.mean.reserve(n / 8 + 2);
        g.w.reserve(n / 8 + 2);
        group_fast_run<false>(sorted, sig, 0, n, g);
        g.start.push_back(static_cast<int>(n));
        return g;
    };
    const int nt = lex::par::threads_for(n);
    if (nt <= 1 || n < 2) return serial();
    lex::par::Pool& pool = lex::par::shared_pool(lex::par::effective_threads());

    // Chunks. The work per element is very uneven (a 5-digit group costs a log10 and three pow, and
    // sorted data packs most groups near zero), so there are several chunks per thread, handed out
    // dynamically; the result does not depend on which thread takes which chunk.
    const std::size_t floor_len = std::max<std::size_t>(1, lex::par::cfg().min_par / 2);
    const int C = static_cast<int>(std::max<std::size_t>(
        static_cast<std::size_t>(nt),
        std::min<std::size_t>(static_cast<std::size_t>(nt) * 16, n / floor_len)));

    // Candidate chunk starts.
    std::vector<std::size_t> B;
    B.reserve(static_cast<std::size_t>(C) + 1);
    B.push_back(0);
    {
        std::vector<std::size_t> cand(static_cast<std::size_t>(C), 0);
        pool.run(nt, [&](int t) {
            for (int c = 1 + t; c < C; c += nt) {
                std::size_t lo, hi;
                lex::par::part(n, C, c, lo, hi);
                if (lo == 0) continue;
                const double xr = sorted[lo - 1];
                const double kref = sig_key(xr, sig);
                std::size_t a = lo, b = n; // first q in [lo, n] with key(q) != kref, or n
                while (a < b) {
                    const std::size_t mid = a + (b - a) / 2;
                    const double xm = sorted[mid];
                    if (xm == xr || sig_key(xm, sig) == kref) a = mid + 1; else b = mid;
                }
                cand[static_cast<std::size_t>(c)] = a;
            }
        });
        for (int c = 1; c < C; ++c) {
            B.push_back(cand[static_cast<std::size_t>(c)]);
            std::size_t lo, hi;
            lex::par::part(n, C, c, lo, hi);
            if (cand[static_cast<std::size_t>(c)] != lo) par_shifted().fetch_add(1, std::memory_order_relaxed);
        }
        B.push_back(n);
        std::sort(B.begin(), B.end());
        B.erase(std::unique(B.begin(), B.end()), B.end());
    }
    const int m = static_cast<int>(B.size()) - 1;
    if (m <= 1) return serial();

    std::vector<Groups> part(static_cast<std::size_t>(m));
    std::vector<char> ok(static_cast<std::size_t>(m), 0);
    std::atomic<int> next{0};
    pool.run(nt, [&](int) {
        for (;;) {
            const int c = next.fetch_add(1, std::memory_order_relaxed);
            if (c >= m) break;
            const std::size_t lo = B[static_cast<std::size_t>(c)], hi = B[static_cast<std::size_t>(c) + 1];
            Groups& g = part[static_cast<std::size_t>(c)];
            const std::size_t cap = (hi - lo) / 8 + 2;
            g.start.reserve(cap);
            g.mean.reserve(cap);
            g.w.reserve(cap);
            std::size_t end;
            if (keep_sums) {
                g.sum.reserve(cap);
                g.sumsq.reserve(cap);
                end = group_fast_run<true>(sorted, sig, lo, hi, g);
            } else {
                end = group_fast_run<false>(sorted, sig, lo, hi, g);
            }
            ok[static_cast<std::size_t>(c)] = (end == hi);
        }
    });
    for (int c = 0; c < m; ++c)
        if (!ok[static_cast<std::size_t>(c)]) { par_fallbacks().fetch_add(1, std::memory_order_relaxed); return serial(); }
    par_calls().fetch_add(1, std::memory_order_relaxed);

    // Concatenate in chunk order (exact prefix offsets).
    std::vector<std::size_t> off(static_cast<std::size_t>(m) + 1, 0);
    for (int c = 0; c < m; ++c)
        off[static_cast<std::size_t>(c) + 1] = off[static_cast<std::size_t>(c)] + part[static_cast<std::size_t>(c)].w.size();
    const std::size_t G = off[static_cast<std::size_t>(m)];
    Groups out;
    out.start.resize(G + 1);
    out.mean.resize(G);
    out.w.resize(G);
    if (keep_sums) { out.sum.resize(G); out.sumsq.resize(G); }
    next.store(0);
    pool.run(nt, [&](int) {
      for (;;) {
        const int c = next.fetch_add(1, std::memory_order_relaxed);
        if (c >= m) break;
        const std::size_t o = off[static_cast<std::size_t>(c)];
        const Groups& g = part[static_cast<std::size_t>(c)];
        std::copy(g.start.begin(), g.start.end(), out.start.begin() + static_cast<std::ptrdiff_t>(o));
        std::copy(g.mean.begin(), g.mean.end(), out.mean.begin() + static_cast<std::ptrdiff_t>(o));
        std::copy(g.w.begin(), g.w.end(), out.w.begin() + static_cast<std::ptrdiff_t>(o));
        if (keep_sums) {
            std::copy(g.sum.begin(), g.sum.end(), out.sum.begin() + static_cast<std::ptrdiff_t>(o));
            std::copy(g.sumsq.begin(), g.sumsq.end(), out.sumsq.begin() + static_cast<std::ptrdiff_t>(o));
        }
      }
    });
    out.start[G] = static_cast<int>(n);
    return out;
}

} // namespace siggroup
