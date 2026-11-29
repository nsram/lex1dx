// C++ side of the C++/Scala agreement: dumps cluster results for a fixed set
// next to the test binary as agree_cpp.txt (and per-case files).
#include <filesystem>
#include "support.hpp"
#include "lex1dx/lex1dx.hpp"

#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <iomanip>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#ifdef _WIN32
#include <direct.h>
#else
#include <unistd.h>
#endif

using lex1dx::cluster;
using lex1dx::Mode;
using lex1dx::Options;

static std::vector<double> load_f64(const std::string& path) {
    FILE* fp = std::fopen(path.c_str(), "rb");
    if (!fp) return {};
    std::fseek(fp, 0, SEEK_END);
    const long bytes = std::ftell(fp);
    std::fseek(fp, 0, SEEK_SET);
    if (bytes <= 0 || bytes % 8 != 0) { std::fclose(fp); return {}; }
    const std::size_t n = static_cast<std::size_t>(bytes) / 8;
    std::vector<double> x(n);
    if (std::fread(x.data(), 8, n, fp) != n) { std::fclose(fp); return {}; }
    std::fclose(fp);
    return x;
}

static std::string format_result(const std::string& name, const std::string& mode, int kreq,
                                 const lex1dx::Result& r) {
    std::ostringstream o;
    o << "case=" << name << " mode=" << mode << " k=" << kreq
      << " k_eff=" << r.k() << " D=" << r.D << " Dprime=" << r.Dprime
      << " sig=" << r.sig << " solver_used=" << r.solver_used
      << " sse=" << std::setprecision(17) << r.sse << "\nbounds=";
    for (std::size_t i = 0; i < r.bounds.size(); ++i) o << (i ? "," : "") << r.bounds[i];
    o << "\ncenters=";
    for (std::size_t i = 0; i < r.centers.size(); ++i) {
        o << (i ? "," : "");
        char buf[64];
        std::snprintf(buf, sizeof buf, "%.17g", r.centers[i]);
        o << buf;
    }
    o << "\n";
    return o.str();
}

// A small built-in set that CI always has (no external files).
static std::vector<double> builtin() {
    std::vector<double> xs;
    for (int i = 0; i < 800; ++i)
        xs.push_back(std::sin(0.31 * i) + 0.05 * (i % 17) + ((i % 5) - 2) * 0.2);
    return xs;
}

int main() {
    const char* outdir = std::getenv("LEX1DX_AGREE_DIR");
    const std::string dir = outdir ? outdir : ".";
    std::filesystem::create_directories(dir);
    std::ofstream all(dir + "/agree_cpp.txt");
    CHECK(all.good());

    auto mode_name = [](const Options& o) -> std::string {
        if (o.mode == Mode::Exact) return "exact";
        if (o.mode == Mode::Sig5 || o.sig == 5) return "sig5";
        return "tuned";
    };
    auto run = [&](const std::string& name, const std::vector<double>& xs, int k, Options o,
                   const std::vector<double>* weights = nullptr) {
        const auto r = weights ? cluster(xs, *weights, k, o) : cluster(xs, k, o);
        const std::string block = format_result(name, mode_name(o), k, r);
        all << block << "---\n";
        return r;
    };
    auto run_mode = [&](const std::string& name, const std::vector<double>& xs, int k, Mode mode) {
        Options o; o.mode = mode;
        return run(name, xs, k, o, nullptr);
    };


    test("builtin tuned/sig5 dumps", [&] {
        const auto xs = builtin();
        for (int k : {4, 8, 16, 64}) {
            const auto t = run_mode("builtin", xs, k, Mode::Tuned);
            const auto s = run_mode("builtin", xs, k, Mode::Sig5);
            CHECK(t.k() == k);
            CHECK(s.k() == k);
        }
    });


    // Always-on CI fixtures that exercise Collapse (M < D), equal-cost plateaus,
    // weighted duplicates, Sig5 precision escalation, and a Wilber fallback.
    // Cuts and metadata are compared exactly against Scala; SSE/centers use a tolerance.
    test("collapse, plateau, weighted, sig5 escalation, wilber fallback dumps", [&] {
        // Heap-only Collapse: D - M = 968 <= 16384 remaining-merges cutover.
        {
            std::vector<double> xs(1000);
            for (int i = 0; i < 1000; ++i) xs[i] = i * 0.01 + ((i * 17) % 9) * 0.001;
            Options o;
            o.mode = Mode::Tuned;
            o.coarse_groups = 32;
            const auto r = run("heap_collapse", xs, 8, o);
            CHECK(r.k() == 8);
            CHECK(r.D == 1000);
            CHECK(r.Dprime == 1000);
        }
        // Batch Collapse: D - M = 19968 > 16384, so a batch pass runs before the heap finish.
        {
            std::vector<double> xs(20000);
            for (int i = 0; i < 20000; ++i) xs[i] = i * 0.01 + ((i * 17) % 9) * 0.001;
            Options o;
            o.mode = Mode::Tuned;
            o.coarse_groups = 32;
            const auto r = run("batch_collapse", xs, 8, o);
            CHECK(r.k() == 8);
            CHECK(r.D == 20000);
        }
        // Equal-cost plateau: an arithmetic sequence, M < D, so Collapse must break ties.
        {
            std::vector<double> xs(200);
            for (int i = 0; i < 200; ++i) xs[i] = static_cast<double>(i);
            Options o;
            o.mode = Mode::Tuned;
            o.coarse_groups = 16;
            const auto r = run("equal_cost_plateau", xs, 4, o);
            CHECK(r.k() == 4);
            CHECK(r.D == 200);
        }
        // Weighted duplicate values.
        {
            const std::vector<double> xs = {1, 1, 1, 2, 2, 3, 5, 5, 5, 5, 8, 9};
            const std::vector<double> w  = {3, 1, 2, 4, 1, 2, 1, 1, 1, 5, 2, 1};
            Options o;
            o.mode = Mode::Exact;
            const auto r = run("weighted_duplicates", xs, 3, o, &w);
            CHECK(r.k() == 3);
            CHECK(r.D == 6);
        }
        // Sig5 precision escalation: four tight groups need more than 5 digits for k=4.
        {
            std::vector<double> xs;
            xs.reserve(200);
            for (int i = 0; i < 50; ++i) xs.push_back(0.0);
            for (int i = 0; i < 50; ++i) xs.push_back(1.000012 + 1e-10 * (i - 25));
            for (int i = 0; i < 50; ++i) xs.push_back(1.000017 + 1e-10 * (i - 25));
            for (int i = 0; i < 50; ++i) xs.push_back(2.0);
            Options o;
            o.mode = Mode::Sig5;
            const auto r = run("sig5_escalation", xs, 4, o);
            CHECK(r.k() == 4);
            CHECK(r.sig == 6);
            CHECK(r.Dprime == 4);
        }
        // Forced Wilber fallback: collinear SSE*(k) on {0,1,2,3}, k=3.
        {
            const std::vector<double> xs = {0, 1, 2, 3};
            Options o;
            o.mode = Mode::Exact;
            o.solver = lex1dx::Solver::Wilber;
            const auto r = run("wilber_fallback", xs, 3, o);
            CHECK(r.k() == 3);
            CHECK(r.solver_used == "ckmeans");
        }
    });


    // Optional: synthetic 2^16 from gen_synth, and an audio slice, if the files exist.
    const char* data = std::getenv("LEX1DX_DATA");
    const std::string data_root = data ? data : "";
    if (!data_root.empty()) {
        test("optional synth 2^16 and audio slice, if present", [&] {
            int found = 0;
            for (const char* fam : {"uniform", "normal", "lognormal"}) {
                const auto xs = load_f64(data_root + "/synth/" + std::string(fam) + "_n65536.f64");
                if (xs.size() != 65536) continue;
                ++found;
                for (int k : {64, 256, 512})
                    for (auto mode : {Mode::Tuned, Mode::Sig5})
                        run_mode(std::string(fam) + "_n65536", xs, k, mode);
            }
            auto audio = load_f64(data_root + "/audio_s0.raw.f64");
            if (audio.size() >= 65536) {
                ++found;
                audio.resize(65536);
                for (int k : {64, 256, 512})
                    for (auto mode : {Mode::Tuned, Mode::Sig5})
                        run_mode("audio_slice65536", audio, k, mode);
            }
            CHECK_MSG(found > 0, "LEX1DX_DATA set but no files found");
        });
    }

    all.close();
    return finish();
}
