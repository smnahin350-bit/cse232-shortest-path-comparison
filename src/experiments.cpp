// Experiment runner.
//
// Usage (from the project root):
//     ./bin/experiments                      # full run (several minutes)
//     ./bin/experiments --quick              # tiny smoke test
//     ./bin/experiments --sizes 256 512 1024 --reps 3 --out results/test.csv
//
// For every (family, size, repetition) a fresh graph is generated from a
// deterministic seed, a random source/target pair is drawn, and every
// applicable algorithm answers the same query.  Distances are cross-checked
// on the fly.  Output: results/raw_results.csv
//
// Memory: the global operator new/delete are replaced by counting versions;
// the peak number of bytes allocated *by the algorithm itself* (graph storage
// excluded) is recorded for repetition 0 of each size.  Timing runs happen
// with counting switched off.
// GCC cannot see through the 16-byte header of the counting allocator below and
// reports a false-positive array-bounds warning; the arithmetic is correct.
#pragma GCC diagnostic ignored "-Warray-bounds"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <functional>
#include <map>
#include <new>
#include <set>
#include <string>
#include <vector>

#include "algorithms.hpp"
#include "graph.hpp"

// ------------------------------------------------------- counting allocator
static bool g_track = false;
static long long g_cur = 0, g_peak = 0;
static constexpr std::size_t HDR = 16;       // keeps 16-byte alignment

void* operator new(std::size_t n) {
    void* p = std::malloc(n + HDR);
    if (!p) throw std::bad_alloc();
    *static_cast<std::size_t*>(p) = n;
    if (g_track) {
        g_cur += (long long)n;
        if (g_cur > g_peak) g_peak = g_cur;
    }
    return static_cast<char*>(p) + HDR;
}
void operator delete(void* p) noexcept {
    if (!p) return;
    char* base = static_cast<char*>(p) - HDR;
    if (g_track) g_cur -= (long long)*reinterpret_cast<std::size_t*>(base);
    std::free(base);
}
void operator delete(void* p, std::size_t) noexcept { operator delete(p); }
void* operator new[](std::size_t n) { return operator new(n); }
void operator delete[](void* p) noexcept { operator delete(p); }
void operator delete[](void* p, std::size_t) noexcept { operator delete(p); }

// ------------------------------------------------------------ configuration
using Gen = std::function<Graph(int, std::uint64_t)>;

struct Family {
    std::string name;
    Gen gen;
    std::vector<std::string> algos;           // A* needs coordinates -> only road_grid
};

static std::vector<Family> families() {
    return {
        {"random_sparse", [](int n, std::uint64_t s) { return random_sparse(n, s); },
         {"dijkstra", "bellman_ford", "bidirectional"}},
        {"road_grid", [](int n, std::uint64_t s) { return road_grid(n, s); },
         {"dijkstra", "bellman_ford", "astar", "bidirectional"}},
        {"adversarial_chain", [](int n, std::uint64_t s) { return adversarial_chain(n, s); },
         {"dijkstra", "bellman_ford", "bidirectional"}},
    };
}

static Algo find_algo(const std::string& name) {
    for (const NamedAlgo& a : all_algorithms())
        if (name == a.name) return a.fn;
    std::fprintf(stderr, "unknown algorithm %s\n", name.c_str());
    std::exit(2);
}

static std::pair<int, int> pick_query(const std::string& family, const Graph& g, Rng& rng) {
    if (family == "adversarial_chain") return {g.n - 1, 0};     // forces the n passes behaviour
    int s = (int)rng.below((std::uint64_t)g.n);
    int t = (int)rng.below((std::uint64_t)g.n);
    while (t == s) t = (int)rng.below((std::uint64_t)g.n);
    return {s, t};
}

int main(int argc, char** argv) {
    std::vector<int> sizes;
    for (int e = 8; e <= 20; ++e) sizes.push_back(1 << e);       // 2^8 .. 2^20
    int reps = 7;
    double time_cap = 10.0;
    std::string out = "results/raw_results.csv";
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--sizes") {
            sizes.clear();
            while (i + 1 < argc && argv[i + 1][0] != '-') sizes.push_back(std::atoi(argv[++i]));
        } else if (a == "--reps" && i + 1 < argc) reps = std::atoi(argv[++i]);
        else if (a == "--time-cap" && i + 1 < argc) time_cap = std::atof(argv[++i]);
        else if (a == "--out" && i + 1 < argc) out = argv[++i];
        else if (a == "--quick") { sizes = {128, 256}; reps = 2; }
        else { std::fprintf(stderr, "unknown option %s\n", a.c_str()); return 2; }
    }

    std::ofstream f(out);
    if (!f) { std::fprintf(stderr, "cannot write %s (create the folder first)\n", out.c_str()); return 1; }
    f << "family,n,m,rep,algorithm,time_ms,settled,relaxations,pushes,passes,peak_kb,distance\n";
    f.precision(10);

    auto fams = families();
    for (std::size_t fi = 0; fi < fams.size(); ++fi) {
        const Family& fam = fams[fi];
        std::map<std::string, double> last_mean;                 // algorithm -> mean seconds at previous size
        for (int n : sizes) {
            std::set<std::string> skip;
            for (const auto& a : fam.algos)
                if (last_mean.count(a) && last_mean[a] * 4 > time_cap) skip.insert(a);
            std::map<std::string, std::vector<double>> times;
            for (int rep = 0; rep < reps; ++rep) {
                std::uint64_t seed = 1000ull * fi + 17ull * (std::uint64_t)n + (std::uint64_t)rep;
                Graph g = fam.gen(n, seed);
                Rng qrng(seed ^ 0x9E3779B97F4A7C15ull);
                auto [s, t] = pick_query(fam.name, g, qrng);
                double ref = -1;
                for (const std::string& name : fam.algos) {
                    if (skip.count(name)) continue;
                    Algo fn = find_algo(name);
                    auto t0 = std::chrono::steady_clock::now();
                    Result r = fn(g, s, t);
                    auto t1 = std::chrono::steady_clock::now();
                    double sec = std::chrono::duration<double>(t1 - t0).count();
                    if (ref < 0) ref = r.dist;
                    if (std::fabs(r.dist - ref) > 1e-9 * std::max(1.0, std::fabs(ref))) {
                        std::fprintf(stderr, "MISMATCH %s on %s n=%d rep=%d\n", name.c_str(), fam.name.c_str(), n, rep);
                        return 1;
                    }
                    std::string peak;
                    if (rep == 0) {                               // memory run (separate from timing)
                        g_cur = g_peak = 0;
                        g_track = true;
                        Result rm = fn(g, s, t);
                        g_track = false;
                        peak = std::to_string(g_peak / 1024.0);
                        (void)rm;
                    }
                    times[name].push_back(sec);
                    f << fam.name << ',' << g.n << ',' << g.m << ',' << rep << ',' << name << ','
                      << sec * 1000 << ',' << r.st.settled << ',' << r.st.relaxations << ',' << r.st.pushes << ','
                      << (name == "bellman_ford" ? std::to_string(r.st.passes) : std::string()) << ','
                      << peak << ',' << r.dist << '\n';
                }
                f.flush();
            }
            std::string msg;
            for (auto& [a, ts] : times) {
                if (ts.empty()) continue;
                double mean = 0;
                for (double x : ts) mean += x;
                mean /= (double)ts.size();
                last_mean[a] = mean;
                skip.erase(a);
                char buf[96];
                std::snprintf(buf, sizeof buf, "%s=%.3fms  ", a.c_str(), mean * 1000);
                msg += buf;
            }
            std::string skipped;
            for (const auto& a : skip) skipped += a + " ";
            std::printf("%-18s n=%8d  %s%s\n", fam.name.c_str(), n, msg.c_str(),
                        skipped.empty() ? "" : ("[skipped: " + skipped + "]").c_str());
            std::fflush(stdout);
        }
    }
    std::printf("wrote %s\n", out.c_str());
    return 0;
}