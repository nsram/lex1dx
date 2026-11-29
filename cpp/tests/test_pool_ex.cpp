// Exception-safety and concurrent-cluster smoke for the thread pool.
#include "par.hpp"
#include "lex1dx/lex1dx.hpp"
#include <atomic>
#include <cstdio>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

static int fails = 0;
static void expect(bool ok, const char* msg) {
    if (!ok) { std::printf("FAIL: %s\n", msg); ++fails; }
}

int main() {
    using lex::par::Pool;

    // 1. Caller throw: workers must finish, exception rethrown, next run works.
    {
        Pool p(4);
        bool threw = false;
        try {
            p.run(4, [](int t) {
                if (t == 0) throw std::runtime_error("caller");
            });
        } catch (const std::runtime_error& e) {
            threw = (std::string(e.what()) == "caller");
        }
        expect(threw, "caller exception rethrown");
        std::atomic<int> sum{0};
        p.run(4, [&](int t) { sum.fetch_add(t + 1); });
        expect(sum.load() == 10, "run after caller throw (1+2+3+4)");
    }

    // 2. Worker throw: must not terminate; exception rethrown; next run works.
    {
        Pool p(4);
        bool threw = false;
        try {
            p.run(4, [](int t) {
                if (t == 2) throw std::runtime_error("worker");
            });
        } catch (const std::runtime_error& e) {
            threw = (std::string(e.what()) == "worker");
        }
        expect(threw, "worker exception rethrown (no terminate)");
        std::atomic<int> sum{0};
        p.run(4, [&](int t) { sum.fetch_add(t + 1); });
        expect(sum.load() == 10, "run after worker throw");
    }

    // 3. part() matches the historical n*t/nt partition on this host (64-bit).
    {
        for (std::size_t n : {0ull, 1ull, 10ull, 17ull, 1000ull, 1ull << 20, (1ull << 31) - 1}) {
            for (int nt : {1, 2, 3, 7, 8, 16}) {
                if (nt < 1) continue;
                for (int t = 0; t < nt; ++t) {
                    std::size_t lo, hi;
                    lex::par::part(n, nt, t, lo, hi);
                    const std::size_t lo0 = n * static_cast<std::size_t>(t) / static_cast<std::size_t>(nt);
                    const std::size_t hi0 = n * static_cast<std::size_t>(t + 1) / static_cast<std::size_t>(nt);
                    if (lo != lo0 || hi != hi0) {
                        std::printf("FAIL: part n=%zu nt=%d t=%d got [%zu,%zu) want [%zu,%zu)\n",
                                    n, nt, t, lo, hi, lo0, hi0);
                        ++fails;
                    }
                }
            }
        }
    }

    // 4. Concurrent cluster() from two threads (thread-local pools + no global threads write).
    {
        auto& c = lex::par::cfg();
        c.threads = 4; c.par_sort = true; c.par_collapse = true; c.par_misc = true; c.auto_rule = true;
        std::vector<double> a(200000), b(200000);
        for (std::size_t i = 0; i < a.size(); ++i) { a[i] = static_cast<double>(i % 997); b[i] = static_cast<double>((i * 3) % 991); }
        std::atomic<int> ok{0};
        std::thread t1([&] {
            auto r = lex1dx::cluster(a, 16);
            if (r.k() == 16 && r.bounds.size() == 17) ok.fetch_add(1);
        });
        std::thread t2([&] {
            auto r = lex1dx::cluster(b, 32);
            if (r.k() == 32 && r.bounds.size() == 33) ok.fetch_add(1);
        });
        t1.join(); t2.join();
        expect(ok.load() == 2, "concurrent cluster() from two threads");
        // cfg().threads must be unchanged by auto_rule
        expect(c.threads == 4, "auto_rule must not mutate cfg().threads");
    }

    if (fails == 0) std::printf("test_pool_ex: ok\n");
    else std::printf("test_pool_ex: %d failures\n", fails);
    return fails != 0;
}
