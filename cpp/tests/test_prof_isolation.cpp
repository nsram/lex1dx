// Concurrent profiling isolation with the thread_local prof().
// Three threads call cluster() at the same time on different inputs: two with their own Prof, one with none.
// Per call, the integer profile counters (rounds, merges, refine windows/sweeps/moves, coverage) of a call must equal
// those of the same call made alone, so counters of concurrent calls never mix. The thread without a profile must
// not write into the others', and the main thread's prof() must stay null.
#include "lex1dx/lex1dx.hpp"
#include "par.hpp"
#include <atomic>
#include <cmath>
#include <cstdio>
#include <random>
#include <thread>
#include <vector>

struct Counts {
    long long rounds, merges, win, gain, moves, runs, cflip, cdeep;
    bool operator==(const Counts& o) const {
        return rounds == o.rounds && merges == o.merges && win == o.win && gain == o.gain && moves == o.moves &&
               runs == o.runs && cflip == o.cflip && cdeep == o.cdeep;
    }
};
static Counts counts(const lex::par::Prof& p) {
    return {p.rounds, p.merges, p.r_windows, p.r_gain_sweeps, p.r_moves, p.r_runs, p.cov_flip, p.cov_deep};
}
static std::vector<double> make(std::size_t n, unsigned seed, int kind) {
    std::mt19937_64 g(seed); std::vector<double> v(n);
    std::normal_distribution<double> nd(0, 1); std::uniform_real_distribution<double> ud(0, 1);
    for (auto& x : v) x = kind == 0 ? ud(g) : std::exp(nd(g));
    return v;
}
static Counts one(const std::vector<double>& x, int k, lex::par::Prof* into) {
    lex::par::Prof local{}; lex::par::Prof* pf = into ? into : &local;
    *pf = lex::par::Prof{}; lex::par::prof() = pf;
    lex1dx::Options o; o.mode = lex1dx::Mode::Tuned;
    (void)lex1dx::cluster(x, k, o);
    lex::par::prof() = nullptr;
    return counts(*pf);
}
int main() {
    auto& c = lex::par::cfg();
    c.threads = 4; c.par_sort = c.par_collapse = c.par_misc = true; c.auto_rule = false; c.min_par = 1;
    const auto A = make(300000, 1, 0), B = make(180000, 2, 1), C = make(120000, 3, 0);
    const int ka = 64, kb = 200, kc = 32;
    const Counts refA = one(A, ka, nullptr), refB = one(B, kb, nullptr);
    if (refA == refB) { std::printf("test setup: reference counters of the two inputs coincide\n"); return 2; }
    const int R = 25;
    std::atomic<int> go{0}, badA{0}, badB{0}, nonnullMain{0}, ready{0};
    auto worker = [&](const std::vector<double>& x, int k, const Counts& ref, std::atomic<int>& bad) {
        ready.fetch_add(1); while (ready.load() < 3) std::this_thread::yield();
        for (int r = 0; r < R; ++r) { lex::par::Prof pf{}; Counts got = one(x, k, &pf); if (!(got == ref)) bad.fetch_add(1); }
    };
    std::thread ta(worker, std::cref(A), ka, refA, std::ref(badA));
    std::thread tb(worker, std::cref(B), kb, refB, std::ref(badB));
    std::thread tc([&] {   // no profile at all, concurrently
        ready.fetch_add(1); while (ready.load() < 3) std::this_thread::yield();
        lex::par::prof() = nullptr;
        for (int r = 0; r < R; ++r) { lex1dx::Options o; (void)lex1dx::cluster(C, kc, o); if (lex::par::prof() != nullptr) nonnullMain.fetch_add(1); }
    });
    ta.join(); tb.join(); tc.join();
    if (lex::par::prof() != nullptr) nonnullMain.fetch_add(1);
    std::printf("test_prof_isolation: calls=%d mixed_A=%d mixed_B=%d leaked_prof_pointer=%d\n", 2 * R, badA.load(), badB.load(), nonnullMain.load());
    return (badA || badB || nonnullMain) ? 1 : 0;
}
