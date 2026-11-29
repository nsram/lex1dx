#if defined(__clang__)
#pragma STDC FP_CONTRACT OFF
#elif defined(__GNUC__) && !defined(__clang__)
#pragma GCC optimize("-ffp-contract=off")
#endif
// Sorting with an O(n) sorted-input check, and canonical ordering so results do not depend on the
// input order or on the standard library's sort (see the tie-break rule in README.md).
#include "detail.hpp"
#include "par.hpp"

#if __has_include(<boost/sort/block_indirect_sort/block_indirect_sort.hpp>)
#include <boost/sort/block_indirect_sort/block_indirect_sort.hpp>
#define LEX_HAVE_BOOST_SORT 1
#endif

#include <algorithm>
#include <atomic>
#include <utility>

namespace lex::detail {

namespace {
// Parallel path: same canonicalisation and sorted-input check, split into chunks, then
// Boost.Sort block_indirect_sort. The result is the unique ascending arrangement of the multiset
// (values are non-NaN and -0 is already canonicalised), so it is bit-identical to std::sort.
bool sort_values_par(std::vector<double>& v) {
    const std::size_t n = v.size();
    const int nt = lex::par::threads_for(n);
    double* p = v.data();
    auto& pool = lex::par::shared_pool(lex::par::effective_threads());
    pool.run(nt, [&](int t) {
        std::size_t lo, hi;
        lex::par::part(n, nt, t, lo, hi);
        for (std::size_t i = lo; i < hi; ++i) p[i] = p[i] + 0.0;
    });
    std::atomic<bool> sorted{true};
    pool.run(nt, [&](int t) {
        std::size_t lo, hi;
        lex::par::part(n, nt, t, lo, hi);
        const std::size_t e = hi < n ? hi + 1 : hi; // include the boundary pair
        if (!std::is_sorted(p + lo, p + e)) sorted.store(false, std::memory_order_relaxed);
    });
    if (sorted.load()) return false;
#ifdef LEX_HAVE_BOOST_SORT
    boost::sort::block_indirect_sort(v.begin(), v.end(), static_cast<std::uint32_t>(lex::par::effective_threads()));
#else
    std::sort(v.begin(), v.end()); // Boost.Sort not found at build time
#endif
    return true;
}
} // namespace

bool sort_values(std::vector<double>& v) {
    if (lex::par::cfg().par_sort) return sort_values_par(v);
    // -0.0 + 0.0 is +0.0 and every other value is unchanged, so -0 and +0 (which compare equal)
    // become the same bits and the sorted array is fully determined by the input multiset.
    for (double& x : v) x = x + 0.0;
    if (std::is_sorted(v.begin(), v.end())) return false;
    std::sort(v.begin(), v.end());
    return true;
}

bool sort_pairs(std::vector<double>& x, std::vector<double>& w) {
    const std::size_t n = x.size();
    for (std::size_t i = 0; i < n; ++i) x[i] = x[i] + 0.0;
    auto less = [](double xa, double wa, double xb, double wb) { return xa < xb || (xa == xb && wa < wb); };
    bool sorted = true;
    for (std::size_t i = 1; i < n && sorted; ++i)
        if (less(x[i], w[i], x[i - 1], w[i - 1])) sorted = false;
    if (sorted) return false;
    std::vector<std::pair<double, double>> z(n);
    for (std::size_t i = 0; i < n; ++i) z[i] = {x[i], w[i]};
    // Lexicographic (value, weight): equal values with different weights get one fixed order, so
    // the double-double prefix sums, and hence every cost, are the same on every platform.
    std::sort(z.begin(), z.end(), [&](const auto& a, const auto& b) { return less(a.first, a.second, b.first, b.second); });
    for (std::size_t i = 0; i < n; ++i) { x[i] = z[i].first; w[i] = z[i].second; }
    return true;
}

} // namespace lex::detail
