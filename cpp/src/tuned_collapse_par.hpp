// Thread-parallel tuned batch Collapse. Internal, not part of the public API.
//
// Produces exactly the bounds of tuned_collapse() (tuned_collapse.hpp) for every thread count.
// Why each step is exact:
//  * costs: every cost is a pure function of (atom, left atom, right atom); the active list is kept
//    as sorted element offsets `ids` (the start[] values of the active atoms). Adjacent
//    offsets, with sentinels 0 and a.n, give exactly the stock intervals.
//  * threshold: stock takes std::nth_element's qi-th value, which is the qi-th order statistic and so
//    independent of the algorithm. We find the same order statistic with an exact radix select on the
//    order-preserving bit pattern of the costs.
//  * merge pass: stock walks ids in order, merging ids[i] if cost <= thr and the previous element was
//    not merged. Inside a maximal run of consecutive cost<=thr elements it therefore merges offsets
//    0, 2, 4, ... of the run. That depends only on run offsets, so chunks compute local flags and the
//    leading run of each chunk is flipped when the run entering the chunk has odd length. The stock
//    cap (stop once bins == target) keeps the first `need` merges in index order; we reproduce it by
//    global merge rank. Merged atoms are never adjacent, so their linked-list edits are independent.
//  * heap finish: strictly sequential (each pop changes the keys of its neighbours), so it stays
//    serial. It runs on a compact copy of the active list; node order equals atom-id order, so the
//    (cost, id) tie-break is unchanged.
// A NaN cost (not reachable with finite data) falls back to the stock routine.
#pragma once
#include "detail.hpp"
#include "par.hpp"
#include "tuned_collapse.hpp"

#include <cstdint>
#include <cstring>
#include <stdexcept>
#include <vector>

namespace lex::par {

inline std::uint64_t okey(double x) {
    std::uint64_t u;
    std::memcpy(&u, &x, 8);
    return (u >> 63) ? ~u : (u | (1ull << 63));
}
inline double fromkey(std::uint64_t k) {
    const std::uint64_t u = (k >> 63) ? (k & ~(1ull << 63)) : ~k;
    double x;
    std::memcpy(&x, &u, 8);
    return x;
}

// k-th smallest (0-based) of keys[0..m) where hist0 holds the 16-bit top-digit counts of all keys.
// Exact: narrows to the digit bucket holding rank k, then repeats on the survivors.
inline double radix_select(Pool& pool, const double* c, std::size_t m, std::size_t k,
                           const std::vector<std::uint32_t>& hist0) {
    std::size_t cum = 0;
    unsigned b = 0;
    for (; b < 65536; ++b) {
        if (cum + hist0[b] > k) break;
        cum += hist0[b];
    }
    if (b >= 65536) throw std::logic_error("lex1dx: radix_select bucket overflow");
    std::size_t r = k - cum; // rank inside bucket b
    int shift = 48;
    // filter level 0 from the raw doubles
    std::vector<std::uint64_t> cand;
    {
        const int nt = threads_for(m);
        std::vector<std::vector<std::uint64_t>> loc(static_cast<std::size_t>(nt));
        pool.run(nt, [&](int t) {
            std::size_t lo, hi;
            part(m, nt, t, lo, hi);
            auto& v = loc[static_cast<std::size_t>(t)];
            for (std::size_t i = lo; i < hi; ++i) {
                const std::uint64_t key = okey(c[i]);
                if ((key >> 48) == b) v.push_back(key);
            }
        });
        std::size_t tot = 0;
        for (auto& v : loc) tot += v.size();
        cand.reserve(tot);
        for (auto& v : loc) cand.insert(cand.end(), v.begin(), v.end());
    }
    std::vector<std::uint32_t> h(65536);
    while (cand.size() > 20000 && shift > 0) {
        shift -= 16;
        if (Prof* pf = prof()) pf->cov_deep++;
        const std::size_t n = cand.size();
        const int nt = threads_for(n);
        std::vector<std::vector<std::uint32_t>> lh(static_cast<std::size_t>(nt), std::vector<std::uint32_t>(65536, 0));
        pool.run(nt, [&](int t) {
            std::size_t lo, hi;
            part(n, nt, t, lo, hi);
            auto& hh = lh[static_cast<std::size_t>(t)];
            for (std::size_t i = lo; i < hi; ++i) ++hh[(cand[i] >> shift) & 0xFFFF];
        });
        std::fill(h.begin(), h.end(), 0u);
        for (auto& hh : lh)
            for (std::size_t i = 0; i < 65536; ++i) h[i] += hh[i];
        std::size_t cu = 0;
        unsigned bb = 0;
        for (; bb < 65536; ++bb) {
            if (cu + h[bb] > r) break;
            cu += h[bb];
        }
        r -= cu;
        std::vector<std::vector<std::uint64_t>> loc(static_cast<std::size_t>(nt));
        pool.run(nt, [&](int t) {
            std::size_t lo, hi;
            part(n, nt, t, lo, hi);
            auto& v = loc[static_cast<std::size_t>(t)];
            for (std::size_t i = lo; i < hi; ++i)
                if (((cand[i] >> shift) & 0xFFFF) == bb) v.push_back(cand[i]);
        });
        std::size_t tot = 0;
        for (auto& v : loc) tot += v.size();
        std::vector<std::uint64_t> nc;
        nc.reserve(tot);
        for (auto& v : loc) nc.insert(nc.end(), v.begin(), v.end());
        cand.swap(nc);
    }
    if (cand.empty() || r >= cand.size()) throw std::logic_error("lex1dx: radix_select empty candidate set");
    std::nth_element(cand.begin(), cand.begin() + static_cast<std::ptrdiff_t>(r), cand.end());
    return fromkey(cand[r]);
}

static std::vector<int> par_tuned_collapse(const lex::detail::Atoms& a, int target,
                                           CollapseStats* stats = nullptr) {
    Prof* pf = prof();
    const int d = a.d;
    const int nthreads = effective_threads();
    Pool& pool = shared_pool(nthreads);
    const int cutover = 16384;
    const double q = 0.75;

    const std::size_t m0 = static_cast<std::size_t>(d) - 1;
    Buf<int> ids(m0), ids2(m0);
    Buf<double> costs(m0);
    Buf<std::uint8_t> flags(m0);
    std::size_t m = m0;
    {
        auto t0 = clk::now();
        const int nt = threads_for(m);
        pool.run(nt, [&](int t) {
            std::size_t lo, hi;
            part(m, nt, t, lo, hi);
            for (std::size_t i = lo; i < hi; ++i) ids[i] = a.start[i + 1];
        });
        if (pf) pf->c_cost += secs(t0, clk::now());
    }
    std::vector<std::vector<std::uint32_t>> lh(static_cast<std::size_t>(nthreads), std::vector<std::uint32_t>(65536));
    std::vector<std::uint32_t> hist0(65536);

    int bins = d;
    bool run_heap = false;
    while (bins > target) {
        const int need = bins - target;
        if (need <= cutover) { run_heap = true; break; }
        if (m == 0) break;
        const int nt = threads_for(m);

        // 1. adjacent merge costs + top-digit histogram (fused)
        auto t0 = clk::now();
        std::vector<int> nanflag(static_cast<std::size_t>(nt), 0);
        pool.run(nt, [&](int t) {
            std::size_t lo, hi;
            part(m, nt, t, lo, hi);
            auto& hh = lh[static_cast<std::size_t>(t)];
            std::fill(hh.begin(), hh.end(), 0u);
            int nan = 0;
            // The right interval is the next boundary's left interval. Reuse its
            // mean, retaining the exact operation order of Atoms::merge_cost.
            int left = lo ? ids[lo - 1] : 0;
            int mid = ids[lo];
            double mu = a.weighted ? 0.0 : a.mean(left, mid);
            for (std::size_t i = lo; i < hi; ++i) {
                const int right = i + 1 < m ? ids[i + 1] : a.n;
                double cv;
                if (a.weighted) {
                    cv = a.merge_cost(left, mid, right);
                } else {
                    const double next = a.mean(mid, right);
                    const double na = mid - left, nb = right - mid;
                    const double diff = mu - next;
                    cv = na * nb / (na + nb) * diff * diff;
                    mu = next;
                }
                costs[i] = cv;
                if (cv != cv) nan = 1;
                ++hh[okey(cv) >> 48];
                left = mid;
                mid = right;
            }
            nanflag[static_cast<std::size_t>(t)] = nan;
        });
        for (int f : nanflag)
            if (f) return tuned_collapse(a, target, stats); // not reachable for finite input
        auto t1 = clk::now();

        // 2. threshold: the qi-th order statistic, same value as nth_element
        std::fill(hist0.begin(), hist0.end(), 0u);
        for (int t = 0; t < nt; ++t)
            for (std::size_t i = 0; i < 65536; ++i) hist0[i] += lh[static_cast<std::size_t>(t)][i];
        const std::size_t qi = std::min(m - 1, static_cast<std::size_t>(q * static_cast<double>(m)));
        const double thr = radix_select(pool, costs.data(), m, qi, hist0);
        auto t2 = clk::now();

        // 3. merge flags per chunk (local runs), then fix-up across chunks
        std::vector<std::size_t> lead(static_cast<std::size_t>(nt)), cnt(static_cast<std::size_t>(nt)),
            trail(static_cast<std::size_t>(nt)), clen(static_cast<std::size_t>(nt));
        pool.run(nt, [&](int t) {
            std::size_t lo, hi;
            part(m, nt, t, lo, hi);
            // Within a run the merge bit alternates. An ineligible
            // boundary resets it to zero. Only trailing parity is needed.
            std::size_t first_false = lo;
            while (first_false < hi && costs[first_false] <= thr) ++first_false;
            std::size_t c = 0;
            unsigned merged = 0;
            for (std::size_t i = lo; i < hi; ++i) {
                merged = static_cast<unsigned>(costs[i] <= thr) & (merged ^ 1u);
                flags[i] = static_cast<std::uint8_t>(merged);
                c += merged;
            }
            lead[static_cast<std::size_t>(t)] = first_false - lo;
            cnt[static_cast<std::size_t>(t)] = c;
            trail[static_cast<std::size_t>(t)] = merged;
            clen[static_cast<std::size_t>(t)] = hi - lo;
        });
        std::vector<char> flip(static_cast<std::size_t>(nt), 0);
        std::vector<std::size_t> before(static_cast<std::size_t>(nt) + 1, 0), off(static_cast<std::size_t>(nt) + 1, 0);
        const std::size_t cap = static_cast<std::size_t>(need);
        {
            std::size_t carry = 0, rank = 0, outpos = 0;
            for (int t = 0; t < nt; ++t) {
                const auto ti = static_cast<std::size_t>(t);
                const bool allT = lead[ti] == clen[ti];
                flip[ti] = (carry & 1) ? 1 : 0;
                std::size_t c = cnt[ti];
                if (flip[ti]) c -= (lead[ti] & 1);
                before[ti] = rank;
                const std::size_t removed = std::min(rank + c, cap) - std::min(rank, cap);
                off[ti] = outpos;
                outpos += clen[ti] - removed;
                rank += c;
                if (pf) { pf->cov_flip += flip[ti]; pf->cov_allT += allT; }
                carry = allT ? carry + clen[ti] : trail[ti];
            }
            before[static_cast<std::size_t>(nt)] = rank;
            off[static_cast<std::size_t>(nt)] = outpos;
        }
        const std::size_t total = before[static_cast<std::size_t>(nt)];
        const std::size_t applied = std::min(total, cap);
        if (pf && total > cap) pf->cov_trunc++;
        auto t3 = clk::now();

        // 4. compaction of the active list, in order
        if (applied > 0) {
            pool.run(nt, [&](int t) {
                const auto ti = static_cast<std::size_t>(t);
                std::size_t lo, hi;
                part(m, nt, t, lo, hi);
                std::size_t w = off[ti];
                const std::size_t end = off[ti + 1];
                // Before reaching the cap a dropped item may be overwritten
                // by the next survivor. Never write past this worker's range,
                // including when its very last item is dropped.
                const std::size_t removed = (hi - lo) - (end - w);
                const std::size_t flip_end = lo + (flip[ti] ? lead[ti] : 0);
                if (before[ti + 1] <= cap) {
                    for (std::size_t i = lo; w < end; ++i) {
                        ids2[w] = ids[i];
                        w += 1u - (flags[i] ^ static_cast<unsigned>(i < flip_end));
                    }
                } else {
                    std::size_t remaining = removed;
                    for (std::size_t i = lo; i < hi; ++i) {
                        if (remaining && (flags[i] ^ static_cast<unsigned>(i < flip_end))) {
                            --remaining;
                        } else {
                            ids2[w++] = ids[i];
                        }
                    }
                }
            });
            std::swap(ids, ids2);
            m = off[static_cast<std::size_t>(nt)];
        }
        auto t4 = clk::now();
        if (pf) {
            pf->c_cost += secs(t0, t1);
            pf->c_thresh += secs(t1, t2);
            pf->c_merge += secs(t2, t3);
            pf->c_compact += secs(t3, t4);
        }
        if (applied == 0) { run_heap = true; break; }
        bins -= static_cast<int>(applied);
        if (pf) { pf->rounds++; pf->merges += static_cast<long long>(applied); }
        if (stats) { stats->passes += 1; stats->merges_per_pass.push_back(static_cast<int>(applied)); }
    }

    // heap finish on a compact copy: node 0 starts at 0, node j >= 1 at ids[j-1], node m+1 is the end
    auto h0 = clk::now();
    std::vector<int> S(m + 2);
    for (std::size_t j = 1; j <= m; ++j) S[j] = ids[j - 1];
    S[m + 1] = a.n;
    std::vector<int> prv(m + 2), nxt(m + 2);
    for (std::size_t j = 0; j < m + 2; ++j) { prv[j] = static_cast<int>(j) - 1; nxt[j] = static_cast<int>(j) + 1; }
    const int end = static_cast<int>(m) + 1;
    if (run_heap) {
        auto cost = [&](int x) { return a.merge_cost(S[prv[x]], S[x], S[nxt[x]]); };
        MinHeapDir heap(static_cast<int>(m) + 2, static_cast<int>(m) + 2);
        for (int x = 1; x < end; ++x) heap.append(x, cost(x));
        heap.heapify();
        int merged = 0;
        while (bins > target && heap.size() > 0) {
            const int x = heap.pop();
            if (prv[x] < 0 || nxt[prv[x]] != x) continue;
            const int p = prv[x], qq = nxt[x];
            nxt[p] = qq;
            if (qq < end) prv[qq] = p;
            --bins;
            ++merged;
            if (p > 0 && heap.has(p)) heap.update(p, cost(p));
            if (qq < end && heap.has(qq)) heap.update(qq, cost(qq));
        }
        if (stats) { stats->passes += 1; stats->merges_per_pass.push_back(merged); }
        if (pf) pf->merges += merged;
    }
    auto h1 = clk::now();
    std::vector<int> b(static_cast<std::size_t>(target) + 1);
    int j = 0;
    for (int node = 0; node < end && j < target; node = nxt[node]) b[static_cast<std::size_t>(j++)] = S[node];
    b[static_cast<std::size_t>(target)] = a.n;
    if (pf) { pf->c_heap += secs(h0, h1); pf->c_walk += secs(h1, clk::now()); }
    return b;
}

} // namespace lex::par
