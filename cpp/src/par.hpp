// Parallel switches and per-phase profiling hooks for lex1dx (internal, not public API).
// Defaults reproduce stock behaviour exactly (serial sort, serial tuned_collapse).
#pragma once
#include <cfenv>
#include <algorithm>
#include <chrono>
#include <condition_variable>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <functional>
#include <memory>
#include <mutex>
#include <thread>
#include <vector>
#include <exception>
#if defined(__linux__)
#include <sys/mman.h>
#include <unistd.h>
#endif

namespace lex::par {

struct Cfg {
    int threads = 1;          // worker count used by the parallel paths
    bool par_sort = false;    // Boost.Sort block_indirect_sort + parallel canonicalise / is_sorted
    bool par_collapse = false;// restructured, thread-parallel tuned collapse
    bool refine_active = true;  // exact active-set skipping in Refine (bit-identical)
    bool par_misc = false;    // parallel prelude (finite check, copy, distinct count), Atoms, summarize
    std::size_t min_par = 1u << 15; // smallest region split across threads (tests lower it)
    // Thread-count rule (used when auto_rule is set; CallScope sets a thread-local count,
    // leaving the process-global `threads` unchanged):
    //   threads = 1 if n < serial_below, else min(max_threads or hardware cores, ceil(n / min_chunk)).
    bool auto_rule = false;
    int max_threads = 0;                   // 0 = std::thread::hardware_concurrency()
    std::size_t min_chunk = 1u << 17;      // elements per thread the rule asks for
    std::size_t serial_below = 1u << 17;   // below this N everything runs on one thread
};
inline Cfg& cfg() {
    static Cfg c = [] {
        Cfg x;
        // Environment switches: LEX1DX_PAR_THREADS=n, LEX1DX_PAR_SORT=1, LEX1DX_PAR_COLLAPSE=1.
        if (const char* e = std::getenv("LEX1DX_PAR_THREADS")) x.threads = std::max(1, std::atoi(e));
        if (const char* e = std::getenv("LEX1DX_PAR_SORT")) x.par_sort = std::atoi(e) != 0;
        if (const char* e = std::getenv("LEX1DX_PAR_MINPAR")) x.min_par = static_cast<std::size_t>(std::max(1, std::atoi(e)));
        if (const char* e = std::getenv("LEX1DX_PAR_COLLAPSE")) x.par_collapse = std::atoi(e) != 0;
        if (const char* e = std::getenv("LEX1DX_REFINE_ACTIVE")) x.refine_active = std::atoi(e) != 0;
        if (const char* e = std::getenv("LEX1DX_PAR_MISC")) x.par_misc = std::atoi(e) != 0;
        if (const char* e = std::getenv("LEX1DX_PAR_AUTO")) x.auto_rule = std::atoi(e) != 0;
        if (const char* e = std::getenv("LEX1DX_PAR_MAXTHREADS")) x.max_threads = std::max(0, std::atoi(e));
        if (const char* e = std::getenv("LEX1DX_PAR_MINCHUNK")) x.min_chunk = static_cast<std::size_t>(std::max(1, std::atoi(e)));
        if (const char* e = std::getenv("LEX1DX_PAR_SERIALBELOW")) x.serial_below = static_cast<std::size_t>(std::max(0, std::atoi(e)));
        return x;
    }();
    return c;
}

// Default thread rule: serial below serial_below, otherwise
// min(cores, ceil(n / min_chunk)).
inline int rule_threads(std::size_t n, const Cfg& c) {
    int hw = c.max_threads > 0 ? c.max_threads : static_cast<int>(std::thread::hardware_concurrency());
    if (hw < 1) hw = 1;
    if (n < c.serial_below) return 1;
    const std::size_t want = (n + c.min_chunk - 1) / c.min_chunk;
    return static_cast<int>(std::max<std::size_t>(1, std::min<std::size_t>(static_cast<std::size_t>(hw), want)));
}
// Per-thread override for the current cluster() call. 0 means "use cfg().threads".
inline int& tls_call_threads() {
    thread_local int t = 0;
    return t;
}
// Threads for this call: the CallScope override if one is active, else cfg().threads.
inline int effective_threads() {
    int t = tls_call_threads();
    if (t < 1) t = cfg().threads;
    if (t < 1) t = 1;
    return t;
}
// Applies the auto_rule (if enabled) for the duration of a cluster() call without
// mutating the process-global cfg().threads.
struct CallScope {
    int prev;
    explicit CallScope(std::size_t n) : prev(tls_call_threads()) {
        const Cfg& c = cfg();
        int t = c.auto_rule ? rule_threads(n, c) : c.threads;
        tls_call_threads() = t < 1 ? 1 : t;
    }
    ~CallScope() { tls_call_threads() = prev; }
    CallScope(const CallScope&) = delete;
    CallScope& operator=(const CallScope&) = delete;
};

// Timings (seconds) of the phases of one cluster() call. Filled only if prof() != nullptr.
struct Prof {
    double prelude = 0, sort = 0, atoms = 0, collapse = 0, dp = 0, refine = 0, candidates = 0, summarize = 0;
    // collapse sub-steps
    double c_cost = 0;      // ids + adjacent merge costs (stock: linked-list walk + cost)
    double c_thresh = 0;    // threshold selection (stock: copy + nth_element)
    double c_merge = 0;     // merge pass (stock: serial pass; par: flag runs + counts)
    double c_compact = 0;   // compaction of the active list (par only)
    double c_heap = 0;      // heap finish (+ build of compact lists in par)
    double c_walk = 0;      // final bounds walk
    int rounds = 0;
    // sub-steps (prelude split, atoms split, summarize)
    double p_finite = 0, p_copy = 0, p_distinct = 0;
    double a_center = 0, a_alloc = 0, a_fill = 0, a_prefix = 0;
    double s_total = 0;
    // Sig5 atoms sub-steps: group scan (+ precision fallbacks), sort_pairs of the group means, Atoms ctor
    double sg_group = 0, sg_pairs = 0, sg_ctor = 0;
    // refine profile
    long long r_windows = 0, r_gain_sweeps = 0, r_tie_sweeps = 0, r_moves = 0, r_runs = 0;
    double r_seen = 0, r_gain = 0, r_tie = 0;
    long long cov_trunc = 0, cov_flip = 0, cov_allT = 0, cov_deep = 0; // test coverage counters
    long long merges = 0;
};
inline Prof*& prof() { thread_local Prof* p = nullptr; return p; }  // per calling thread

using clk = std::chrono::steady_clock;
inline double secs(clk::time_point a, clk::time_point b) { return std::chrono::duration<double>(b - a).count(); }

// Contiguous static partition of [0, n) into nt parts.
inline void part(std::size_t n, int nt, int t, std::size_t& lo, std::size_t& hi) {
    const std::size_t ntt = static_cast<std::size_t>(nt);
    const std::size_t tt = static_cast<std::size_t>(t);
    lo = static_cast<std::size_t>((static_cast<unsigned long long>(n) * tt) / ntt);
    hi = static_cast<std::size_t>((static_cast<unsigned long long>(n) * (tt + 1)) / ntt);
}

// Persistent worker pool: run(nt, f) executes f(t) for t = 0..nt-1 (nt <= size()), f(0) on the
// caller. Avoids paying thread start-up in every parallel region of a Collapse round.
// The workers share the pool state through a shared_ptr, so a worker that outlives its Pool
// (see detach_workers) still touches only live memory.
class Pool {
public:
    explicit Pool(int n) : n_(n < 1 ? 1 : n), s_(std::make_shared<State>()) {
        try {
            for (int t = 1; t < n_; ++t) workers_.emplace_back([s = s_, t] { loop(*s, t); });
        } catch (...) {
            stop();
            for (auto& w : workers_) w.join();
            throw;
        }
    }
    ~Pool() {
        stop();
        for (auto& w : workers_) w.join();
    }
    Pool(const Pool&) = delete;
    Pool& operator=(const Pool&) = delete;
    int size() const { return n_; }
    // Stops the workers without waiting for them. Used from the thread-local owner in
    // shared_pool, because joining a thread from a thread_local destructor deadlocks on
    // Windows: those destructors run under the loader lock, which an exiting thread also needs.
    void detach_workers() {
        stop();
        for (auto& w : workers_) w.detach();
        workers_.clear();
    }
    template <class F>
    void run(int nt, F&& f) {
        if (nt > n_) nt = n_;
        if (nt <= 1) { f(0); return; }
        State& s = *s_;
        {
            std::lock_guard<std::mutex> lk(s.m);
            std::fegetenv(&s.env);  // workers adopt the caller's rounding/underflow state for this job
            s.job = [&f](int t) { f(t); };
            s.ep = nullptr;
            s.active = nt;
            s.pending = nt - 1;
            ++s.gen;
        }
        s.cv.notify_all();
        try {
            f(0);
        } catch (...) {
            std::lock_guard<std::mutex> lk(s.m);
            if (!s.ep) s.ep = std::current_exception();
        }
        std::exception_ptr e;
        {
            std::unique_lock<std::mutex> lk(s.m);
            s.done.wait(lk, [&] { return s.pending == 0; });
            s.job = nullptr;
            e = s.ep;
            s.ep = nullptr;
        }
        if (e) std::rethrow_exception(e);
    }
private:
    struct State {
        std::mutex m;
        std::condition_variable cv, done;
        std::function<void(int)> job;
        std::exception_ptr ep;
        std::uint64_t gen = 0;
        std::fenv_t env{};
        int active = 0, pending = 0;
        bool stop = false;
    };
    void stop() {
        { std::lock_guard<std::mutex> lk(s_->m); s_->stop = true; }
        s_->cv.notify_all();
    }
    static void loop(State& s, int t) {
        std::uint64_t seen = 0;
        for (;;) {
            std::function<void(int)> job;
            bool mine;
            std::fenv_t env;
            {
                std::unique_lock<std::mutex> lk(s.m);
                s.cv.wait(lk, [&] { return s.stop || s.gen != seen; });
                if (s.stop) return;
                seen = s.gen;
                job = s.job;
                mine = t < s.active;
                if (mine) env = s.env;
            }
            if (mine) {
                std::fesetenv(&env);
                try {
                    job(t);
                } catch (...) {
                    std::lock_guard<std::mutex> lk(s.m);
                    if (!s.ep) s.ep = std::current_exception();
                }
                std::lock_guard<std::mutex> lk(s.m);
                if (--s.pending == 0) s.done.notify_one();
            }
        }
    }
    int n_;
    std::shared_ptr<State> s_;
    std::vector<std::thread> workers_;
};

// One pool per calling thread, shared by all parallel phases of a cluster() call.
// Grow-only: a later smaller request reuses the existing workers (Pool::run already
// supports nt <= size()). Thread-local so concurrent cluster() calls from different
// threads do not destroy each other's pool. At thread exit the owner detaches the
// workers instead of joining them (see Pool::detach_workers); they exit on their own.
inline Pool& shared_pool(int nt) {
    if (nt < 1) nt = 1;
    struct Owner {
        std::unique_ptr<Pool> p;
        ~Owner() { if (p) p->detach_workers(); }
    };
    thread_local Owner o;
    if (!o.p || o.p->size() < nt) o.p.reset(new Pool(nt));
    return *o.p;
}

// Asks the kernel to fault in the pages of [p, p+bytes) for writing (Linux 5.14+); a no-op elsewhere.
// Touches no C++ objects, so it can be applied to the spare capacity of a std::vector before resize.
inline void populate_range(void* p, std::size_t bytes) {
#if defined(__linux__) && defined(MADV_POPULATE_WRITE)
    static const std::uintptr_t ps = [] {
        const long v = sysconf(_SC_PAGESIZE);
        return static_cast<std::uintptr_t>(v > 0 ? v : 4096);
    }();
    const std::uintptr_t mask = ps - 1;
    const std::uintptr_t lo = (reinterpret_cast<std::uintptr_t>(p) + mask) & ~mask;
    const std::uintptr_t hi = (reinterpret_cast<std::uintptr_t>(p) + bytes) & ~mask;
    if (hi > lo) (void)madvise(reinterpret_cast<void*>(lo), hi - lo, MADV_POPULATE_WRITE);
#else
    (void)p; (void)bytes;
#endif
}

// Uninitialised array (std::vector value-initialises, which is a serial memset of the whole array).
template <class T>
struct Buf {
    std::unique_ptr<T[]> p;
    std::size_t n = 0;
    Buf() = default;
    explicit Buf(std::size_t m) : p(new T[m]), n(m) {}
    T* data() { return p.get(); }
    const T* data() const { return p.get(); }
    T& operator[](std::size_t i) { return p[i]; }
    const T& operator[](std::size_t i) const { return p[i]; }
};

// Below this many elements a parallel region is not worth its thread start-up cost.
inline int threads_for(std::size_t n) {
    const std::size_t mp = cfg().min_par;
    int nt = effective_threads();
    if (n < mp) return 1;
    while (nt > 1 && n / static_cast<std::size_t>(nt) < std::max<std::size_t>(1, mp / 2)) --nt;
    return nt;
}

} // namespace lex::par
