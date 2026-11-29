#if defined(__clang__)
#pragma STDC FP_CONTRACT OFF
#elif defined(__GNUC__) && !defined(__clang__)
#pragma GCC optimize("-ffp-contract=off")
#endif
#include "detail.hpp"
#include "par.hpp"

namespace lex::detail {

namespace {
// Parallel build of the unweighted, precision-0 Atoms. Bit-identical to the serial constructor by
// construction: every floating-point reduction keeps the stock left-to-right order.
//  * mean / center: stock's two serial passes, run on thread 0 while the other threads fault in the
//    output arrays and count atom boundaries (integer work).
//  * atom boundaries, start[], value[] (= sorted[first] - center, one subtraction), atom_id[]: pure
//    functions of neighbouring elements, split into chunks with prefix offsets.
//  * prefix_hi / prefix_lo: a running double-double sum whose every step depends on the previous
//    one. It stays one serial pass over the elements in stock order (same instructions), reading
//    atom_id / value that the parallel steps produced.
void atoms_build_par(Atoms& a) {
    using lex::par::clk;
    lex::par::Prof* pf = lex::par::prof();
    const int n = a.n;
    const std::size_t N = static_cast<std::size_t>(n);
    const int nt = lex::par::threads_for(N);
    lex::par::Pool& pool = lex::par::shared_pool(lex::par::effective_threads());
    const double* sv = a.sorted.data();

    a.atom_id.reserve(N);
    a.start.reserve(N + 1);
    a.value.reserve(N);
    a.prefix_hi.reserve(N + 1);
    a.prefix_lo.reserve(N + 1);

    const auto t0 = clk::now();
    // Region 1: thread 0 = centre chains; threads 1.. = page faults + boundary counts.
    // With nt == 1 thread 0 does everything.
    const int nw = std::max(1, nt - 1);
    std::vector<int> cnt(static_cast<std::size_t>(nw), 0);
    double chain_s = 0;
    auto count_part = [&](int w) {
        std::size_t lo, hi;
        lex::par::part(N, nw, w, lo, hi);
        int c = 0;
        for (std::size_t i = lo; i < hi; ++i) c += (i == 0 || sv[i] != sv[i - 1]);
        cnt[static_cast<std::size_t>(w)] = c;
    };
    auto fault_part = [&](int w) {
        auto slice = [&](auto& vec, std::size_t len) {
            using T = typename std::remove_reference_t<decltype(vec)>::value_type;
            std::size_t lo, hi;
            lex::par::part(len, nw, w, lo, hi);
            lex::par::populate_range(vec.data() + lo, (hi - lo) * sizeof(T));
        };
        slice(a.atom_id, N); slice(a.start, N + 1); slice(a.value, N);
        slice(a.prefix_hi, N + 1); slice(a.prefix_lo, N + 1);
    };
    double center = 0, m = 0;
    auto chains = [&] {
        const auto c0 = clk::now();
        double s = 0;
        for (int i = 0; i < n; ++i) s += sv[i];
        m = s / n;
        double c = 0;
        for (int i = 0; i < n; ++i) c += sv[i] - m;
        center = m + c / n;
        chain_s = lex::par::secs(c0, clk::now());
    };
    pool.run(std::max(nt, 1), [&](int t) {
        if (nt <= 1) {
            chains();
            return;
        }
        if (t == 0) { chains(); return; }
        fault_part(t - 1);
        count_part(t - 1);
    });
    if (nt <= 1) { for (int w = 0; w < nw; ++w) count_part(w); }
    a.mean_naive = m;
    a.center = center;
    a.atom_id.resize(N);
    a.start.resize(N + 1);
    a.value.resize(N);
    a.prefix_hi.resize(N + 1);
    a.prefix_lo.resize(N + 1);
    const auto t1 = clk::now();

    std::vector<int> base(static_cast<std::size_t>(nw) + 1, 0);
    for (int w = 0; w < nw; ++w) base[static_cast<std::size_t>(w) + 1] = base[static_cast<std::size_t>(w)] + cnt[static_cast<std::size_t>(w)];
    const int d = base[static_cast<std::size_t>(nw)];
    // Region 2: fill start, value, atom_id by chunk.
    int* start = a.start.data();
    double* value = a.value.data();
    int* atom_id = a.atom_id.data();
    pool.run(nw, [&](int w) {
        std::size_t lo, hi;
        lex::par::part(N, nw, w, lo, hi);
        int g = base[static_cast<std::size_t>(w)];
        for (std::size_t i = lo; i < hi; ++i) {
            if (i == 0 || sv[i] != sv[i - 1]) {
                start[g] = static_cast<int>(i);
                value[g] = sv[i] - center;
                ++g;
            }
            atom_id[i] = g - 1;
        }
    });
    start[d] = n;
    a.d = d;
    a.start.resize(static_cast<std::size_t>(d) + 1);
    a.value.resize(static_cast<std::size_t>(d));
    const auto t2 = clk::now();

    // Region 3 (serial, stock order): running double-double sum.
    double* ph = a.prefix_hi.data();
    double* pl = a.prefix_lo.data();
    ph[0] = 0.0;
    pl[0] = 0.0;
    double hi = 0, lo = 0;
    for (int e = 0; e < n; ++e) {
        const double x = value[atom_id[e]];
        const double t = hi + x; // TwoSum: t + err == hi + x exactly
        const double bv = t - hi;
        lo += (hi - (t - bv)) + (x - bv);
        hi = t;
        ph[e + 1] = hi;
        pl[e + 1] = lo;
    }
    if (pf) {
        const auto t3 = clk::now();
        pf->a_alloc += lex::par::secs(t0, t1);
        pf->a_fill += lex::par::secs(t1, t2);
        pf->a_prefix += lex::par::secs(t2, t3);
        pf->a_center += chain_s;
    }
}

void two_sum(std::vector<double>& hi, std::vector<double>& lo, int j, double x) {
    const double s = hi[j] + x;
    const double bv = s - hi[j];
    hi[j + 1] = s;
    lo[j + 1] = lo[j] + (hi[j] - (s - bv)) + (x - bv);
}

// Parallel build of the weighted, precision-0 Atoms (the Sig5 path hands the group means and
// counts here). Bit-identical to the serial weighted constructor: every floating-point reduction
// keeps its stock left-to-right order.
//  * W, S and the centring chain: stock's serial passes, on thread 0 while the others allocate and
//    zero-fill the nine output arrays (one array per task) and count atom boundaries (integer work).
//  * atom boundaries, start[], value[] (= sorted[first] - center), atom_id[]: functions of
//    neighbouring elements only, split into chunks with prefix offsets.
//  * the three double-double running sums (w, w*z, w*z*z) are independent of each other and each
//    stays one serial pass in stock order; the three passes run on three threads.
void atoms_build_weighted_par(Atoms& a) {
    const int n = a.n;
    const std::size_t N = static_cast<std::size_t>(n);
    const int nt = lex::par::threads_for(N);
    lex::par::Pool& pool = lex::par::shared_pool(lex::par::effective_threads());
    const double* sv = a.sorted.data();
    const double* ew = a.elem_weight.data();

    const int nw = std::max(1, nt - 1);
    std::vector<int> cnt(static_cast<std::size_t>(nw), 0);
    double center = 0;
    auto count_part = [&](int w) {
        std::size_t lo, hi;
        lex::par::part(N, nw, w, lo, hi);
        int c = 0;
        for (std::size_t i = lo; i < hi; ++i) c += (i == 0 || sv[i] != sv[i - 1]);
        cnt[static_cast<std::size_t>(w)] = c;
    };
    // The nine output arrays are allocated and zero-filled by different threads at once (a
    // std::vector zero-fills serially on resize); the arrays are separate objects, so there is no
    // shared state.
    auto alloc_task = [&](int c) {
        switch (c) {
            case 0: a.atom_id.assign(N, 0); break;
            case 1: a.start.assign(N + 1, 0); break;
            case 2: a.value.assign(N, 0.0); break;
            case 3: a.w_hi.assign(N + 1, 0.0); break;
            case 4: a.w_lo.assign(N + 1, 0.0); break;
            case 5: a.ws_hi.assign(N + 1, 0.0); break;
            case 6: a.ws_lo.assign(N + 1, 0.0); break;
            case 7: a.wq_hi.assign(N + 1, 0.0); break;
            default: a.wq_lo.assign(N + 1, 0.0); break;
        }
    };
    auto chains = [&] {
        double W = 0, S = 0;
        for (int i = 0; i < n; ++i) { W += ew[i]; S += ew[i] * sv[i]; }
        const double m = S / W;
        double c = 0;
        for (int i = 0; i < n; ++i) c += ew[i] * (sv[i] - m);
        center = m + c / W;
    };
    pool.run(nt, [&](int t) {
        if (t == 0) { chains(); return; }
        for (int c = t - 1; c < 9; c += nw) alloc_task(c);
        count_part(t - 1);
    });
    a.center = center;

    std::vector<int> base(static_cast<std::size_t>(nw) + 1, 0);
    for (int w = 0; w < nw; ++w) base[static_cast<std::size_t>(w) + 1] = base[static_cast<std::size_t>(w)] + cnt[static_cast<std::size_t>(w)];
    const int d = base[static_cast<std::size_t>(nw)];
    int* start = a.start.data();
    double* value = a.value.data();
    int* atom_id = a.atom_id.data();
    pool.run(nw, [&](int w) {
        std::size_t lo, hi;
        lex::par::part(N, nw, w, lo, hi);
        int g = base[static_cast<std::size_t>(w)];
        for (std::size_t i = lo; i < hi; ++i) {
            if (i == 0 || sv[i] != sv[i - 1]) {
                start[g] = static_cast<int>(i);
                value[g] = sv[i] - center;
                ++g;
            }
            atom_id[i] = g - 1;
        }
    });
    start[d] = n;
    a.d = d;
    a.start.resize(static_cast<std::size_t>(d) + 1);
    a.value.resize(static_cast<std::size_t>(d));

    // Three independent serial running sums; a pool smaller than three runs them in turn.
    const int nth = std::min(3, lex::par::effective_threads());
    pool.run(nth, [&](int t) {
        for (int c = t; c < 3; c += nth) {
            if (c == 0) {
                for (int e = 0; e < n; ++e) two_sum(a.w_hi, a.w_lo, e, ew[e]);
            } else if (c == 1) {
                for (int e = 0; e < n; ++e) two_sum(a.ws_hi, a.ws_lo, e, ew[e] * value[atom_id[e]]);
            } else {
                for (int e = 0; e < n; ++e) {
                    const double z = value[atom_id[e]];
                    two_sum(a.wq_hi, a.wq_lo, e, ew[e] * z * z);
                }
            }
        }
    });
}
} // namespace

Atoms::Atoms(std::vector<double> sorted_values, double precision) : sorted(std::move(sorted_values)) {
    n = static_cast<int>(sorted.size());
    if (precision == 0 && n > 0 && lex::par::cfg().par_misc) { atoms_build_par(*this); return; }
    double s = 0;
    for (int i = 0; i < n; ++i) s += sorted[i];
    const double m = s / n;
    mean_naive = m;
    double c = 0;
    for (int i = 0; i < n; ++i) c += sorted[i] - m;
    center = m + c / n;

    atom_id.resize(n);
    start.resize(n + 1);
    value.resize(n);
    int i = 0;
    while (i < n) {
        const int first = i;
        double sum = sorted[i] - center;
        atom_id[i] = d;
        ++i;
        // Equal values always share an atom (tie rule), whatever the precision test says.
        while (i < n && (sorted[i] == sorted[i - 1] ||
                         (precision > 0 && sorted[i] - center - sum / (i - first) < precision))) {
            sum += sorted[i] - center;
            atom_id[i] = d;
            ++i;
        }
        start[d] = first;
        value[d] = precision == 0 ? sorted[first] - center : sum / (i - first);
        ++d;
    }
    start[d] = n;
    start.resize(d + 1);
    value.resize(d);

    prefix_hi.assign(n + 1, 0.0);
    prefix_lo.assign(n + 1, 0.0);
    double hi = 0, lo = 0;
    for (int e = 0; e < n; ++e) {
        const double x = value[atom_id[e]];
        const double t = hi + x; // TwoSum: t + err == hi + x exactly
        const double bv = t - hi;
        lo += (hi - (t - bv)) + (x - bv);
        hi = t;
        prefix_hi[e + 1] = hi;
        prefix_lo[e + 1] = lo;
    }
}

double Atoms::sse(const std::vector<int>& b) const {
    if (weighted) {
        double total = 0;
        for (std::size_t i = 0; i + 1 < b.size(); ++i) total += range_sse(b[i], b[i + 1]);
        return total;
    }
    double total = 0;
    for (std::size_t i = 0; i + 1 < b.size(); ++i) {
        const double m = mean(b[i], b[i + 1]);
        for (int e = b[i]; e < b[i + 1]; ++e) {
            const double dv = value[atom_id[e]] - m;
            total += dv * dv;
        }
    }
    return total;
}

Atoms::Atoms(std::vector<double> sorted_values, std::vector<double> sorted_weights, double precision)
    : sorted(std::move(sorted_values)), weighted(true), elem_weight(std::move(sorted_weights)) {
    n = static_cast<int>(sorted.size());
    if (precision == 0 && n > 0 && lex::par::cfg().par_misc && lex::par::threads_for(static_cast<std::size_t>(n)) > 1) {
        atoms_build_weighted_par(*this);
        return;
    }
    double W = 0, S = 0;
    for (int i = 0; i < n; ++i) { W += elem_weight[i]; S += elem_weight[i] * sorted[i]; }
    const double m = S / W;
    double c = 0;
    for (int i = 0; i < n; ++i) c += elem_weight[i] * (sorted[i] - m);
    center = m + c / W;

    atom_id.resize(n);
    start.resize(n + 1);
    value.resize(n);
    int i = 0;
    while (i < n) {
        const int first = i;
        double wrun = elem_weight[i], srun = elem_weight[i] * (sorted[i] - center);
        int crun = 1;
        double s_unw = sorted[i] - center;
        atom_id[i] = d;
        ++i;
        while (i < n && (sorted[i] == sorted[i - 1] ||
                         (precision > 0 && (wrun > 0 ? sorted[i] - center - srun / wrun
                                                     : sorted[i] - center - s_unw / crun) < precision))) {
            wrun += elem_weight[i];
            srun += elem_weight[i] * (sorted[i] - center);
            s_unw += sorted[i] - center;
            ++crun;
            atom_id[i] = d;
            ++i;
        }
        start[d] = first;
        if (precision == 0) value[d] = sorted[first] - center;
        else value[d] = wrun > 0 ? srun / wrun : s_unw / crun;
        ++d;
    }
    start[d] = n;
    start.resize(d + 1);
    value.resize(d);

    w_hi.assign(n + 1, 0.0); w_lo.assign(n + 1, 0.0);
    ws_hi.assign(n + 1, 0.0); ws_lo.assign(n + 1, 0.0);
    wq_hi.assign(n + 1, 0.0); wq_lo.assign(n + 1, 0.0);
    for (int e = 0; e < n; ++e) {
        const double w = elem_weight[e];
        const double z = value[atom_id[e]];
        two_sum(w_hi, w_lo, e, w);
        two_sum(ws_hi, ws_lo, e, w * z);
        two_sum(wq_hi, wq_lo, e, w * z * z);
    }
}

} // namespace lex::detail
