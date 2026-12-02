// Pool constructor cleanup when worker creation fails partway.
// pthread_create is interposed so that the K-th creation inside Pool(n) fails with EAGAIN (std::thread then
// throws std::system_error). Checks, for every n in 2..8 and every K in 1..n-1:
//  * Pool(n) throws std::system_error and returns control (no hang, no terminate);
//  * exactly K-1 workers were started and exactly K-1 were joined before the exception left the constructor;
//  * the process thread count (/proc/self/task) is back to its baseline;
//  * a normal Pool works afterwards (nothing global was poisoned).
// Run it under ASan/LSan and TSan for leaks and races. A hang is caught by the caller's timeout.
#include "par.hpp"
#include <atomic>
#include <cerrno>
#include <cstdio>
#include <dirent.h>
#include <unistd.h>
#include <dlfcn.h>
#include <pthread.h>
#include <system_error>

static std::atomic<int> g_countdown{0};   // >0: fail when it reaches 0
static std::atomic<int> g_created{0}, g_joined{0};
static std::atomic<bool> g_count{false};

extern "C" int pthread_create(pthread_t* t, const pthread_attr_t* a, void* (*f)(void*), void* arg) {
    using fn = int (*)(pthread_t*, const pthread_attr_t*, void* (*)(void*), void*);
    static fn real = reinterpret_cast<fn>(dlsym(RTLD_NEXT, "pthread_create"));
    if (g_countdown.load() > 0 && g_countdown.fetch_sub(1) == 1) return EAGAIN;
    int rc = real(t, a, f, arg);
    if (rc == 0 && g_count.load()) g_created.fetch_add(1);
    return rc;
}
extern "C" int pthread_join(pthread_t t, void** r) {
    using fn = int (*)(pthread_t, void**);
    static fn real = reinterpret_cast<fn>(dlsym(RTLD_NEXT, "pthread_join"));
    int rc = real(t, r);
    if (rc == 0 && g_count.load()) g_joined.fetch_add(1);
    return rc;
}
static int nthreads() {
    int n = 0;
    if (DIR* d = opendir("/proc/self/task")) { while (dirent* e = readdir(d)) if (e->d_name[0] != '.') ++n; closedir(d); }
    return n;
}
static int fails = 0;
static void expect(bool ok, const char* msg, int n, int k) {
    if (!ok) { std::printf("FAIL n=%d k=%d: %s\n", n, k, msg); ++fails; }
}
int main() {
    int cases = 0;
    // Warm-up: TSan starts its own background thread lazily at the first user thread and keeps it for the life of
    // the process, so take the baselines only after one ordinary pool has come and gone.
    { lex::par::Pool warm(2); }
    // Also run one failing construction before measuring: a sanitizer runtime can start a helper thread on the first
    // failed thread creation or exception, which would otherwise be counted against the first case.
    g_count = true; g_countdown = 1;
    try { lex::par::Pool p(2); } catch (const std::system_error&) {}
    g_count = false; g_countdown = 0;
    for (int n = 2; n <= 8; ++n) {
        for (int k = 1; k <= n - 1; ++k) {
            const int base = nthreads();
            g_created = 0; g_joined = 0; g_count = true; g_countdown = k;
            bool threw = false;
            try { lex::par::Pool p(n); } catch (const std::system_error&) { threw = true; }
            g_count = false; g_countdown = 0;
            expect(threw, "constructor did not throw system_error", n, k);
            expect(g_created.load() == k - 1, "wrong number of started workers", n, k);
            expect(g_joined.load() == k - 1, "started workers not all joined", n, k);
            // A joined thread's /proc task entry can linger briefly after pthread_join returns (seen under TSan),
            // so allow up to 2 s; a leaked, never-joined worker would still be there.
            int waited = 0; while (nthreads() != base && waited < 2000) { usleep(1000); ++waited; }
            expect(nthreads() == base, "thread count not back to baseline", n, k);
            ++cases;
        }
    }
    {   // a pool still works after all the failures
        lex::par::Pool p(4); std::atomic<int> s{0};
        p.run(4, [&](int t) { s.fetch_add(t + 1); });
        expect(s.load() == 10, "normal pool after failures", 4, 0);
    }
    std::printf("test_pool_ctor_fail: cases=%d failures=%d\n", cases, fails);
    return fails != 0;
}
