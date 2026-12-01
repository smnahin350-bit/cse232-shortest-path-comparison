// Correctness validation against a brute-force baseline (Floyd-Warshall).
//
//   make validate        (or: g++ -O2 -std=c++17 src/validate.cpp -o bin/validate && ./bin/validate)
//
// Exits with a non-zero status if any check fails.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <string>
#include <vector>

#include "algorithms.hpp"
#include "graph.hpp"
#include "heap.hpp"

static long long checks = 0;

static void check(bool cond, const std::string& msg) {
    ++checks;
    if (!cond) {
        std::printf("FAIL: %s\n", msg.c_str());
        std::exit(1);
    }
}

static bool same(double a, double b) {
    if (a == INF || b == INF) return a == b;
    return std::fabs(a - b) <= 1e-9 * std::max(1.0, std::fabs(b));
}

static void check_result(const Graph& g, const std::string& name, int s, int t,
                         const Result& r, double expected) {
    std::string tag = name + ": " + std::to_string(s) + "->" + std::to_string(t);
    check(same(r.dist, expected), tag + " wrong distance");
    if (expected == INF) {
        check(!r.reachable && r.path.empty(), tag + " must be unreachable");
    } else {
        check(r.reachable, tag + " must be reachable");
        check(!r.path.empty() && r.path.front() == s && r.path.back() == t, tag + " path endpoints");
        check(same(path_length(g, r.path), expected), tag + " path length != dist");
    }
}

static void test_heap() {
    Rng rng(1);
    for (int rep = 0; rep < 200; ++rep) {
        MinHeap<int> h;
        std::vector<int> keys(rng.below(60));
        for (int& k : keys) { k = rng.randint(0, 50); h.push(k, k); }
        std::vector<int> out;
        while (!h.empty()) out.push_back((int)h.pop().first);
        std::sort(keys.begin(), keys.end());
        check(out == keys, "heap order");
    }
}

// All (s,t) pairs on many random small graphs, directed and undirected.
static void test_small_random_all_pairs() {
    const double ps[] = {0.05, 0.15, 0.3, 0.6};
    for (int seed = 0; seed < 150; ++seed) {
        Rng rng((std::uint64_t)seed);
        int n = rng.randint(2, 18);
        double p = ps[rng.below(4)];
        Graph g = random_small(n, p, (std::uint64_t)seed, seed % 2 == 1);
        auto fw = floyd_warshall(g);
        for (int s = 0; s < n; ++s)
            for (int t = 0; t < n; ++t)
                for (const NamedAlgo& a : all_algorithms())
                    check_result(g, a.name, s, t, a.fn(g, s, t), fw[s][t]);
    }
}

// A* with the Euclidean heuristic on road-like grids (also checks admissibility).
static void test_geometric_instances() {
    for (int seed = 0; seed < 5; ++seed) {
        Graph g = road_grid(144, (std::uint64_t)seed);
        Rng rng((std::uint64_t)seed);
        for (int i = 0; i < 25; ++i) {
            int s = (int)rng.below(g.n), t = (int)rng.below(g.n);
            double expected = dijkstra(g, s, t).dist;
            check_result(g, "astar", s, t, astar(g, s, t), expected);
            check_result(g, "bellman_ford", s, t, bellman_ford(g, s, t), expected);
            check_result(g, "bidirectional", s, t, bidirectional_dijkstra(g, s, t), expected);
        }
        int t = (int)rng.below(g.n);
        for (int v = 0; v < g.n; ++v) {
            double hv = std::hypot(g.coords[v].first - g.coords[t].first,
                                   g.coords[v].second - g.coords[t].second);
            check(hv <= dijkstra(g, v, t).dist + 1e-9, "heuristic admissible");
        }
    }
}

// Larger graphs: all four algorithms must agree with each other.
static void test_medium_cross_check() {
    using Gen = std::function<Graph(int, std::uint64_t)>;
    std::vector<std::pair<std::string, Gen>> gens = {
        {"random_sparse", [](int n, std::uint64_t s) { return random_sparse(n, s); }},
        {"road_grid", [](int n, std::uint64_t s) { return road_grid(n, s); }},
        {"adversarial_chain", [](int n, std::uint64_t s) { return adversarial_chain(n, s); }},
    };
    for (auto& [fam, gen] : gens)
        for (int seed = 0; seed < 3; ++seed) {
            Graph g = gen(400, (std::uint64_t)seed);
            Rng rng((std::uint64_t)seed);
            for (int i = 0; i < 10; ++i) {
                int s = (int)rng.below(g.n), t = (int)rng.below(g.n);
                double ref = dijkstra(g, s, t).dist;
                for (const NamedAlgo& a : all_algorithms())
                    check(same(a.fn(g, s, t).dist, ref), fam + "/" + a.name + " disagrees");
            }
        }
}

// Bellman-Ford handles negative edges (DAG) and detects negative cycles.
static void test_negative_weights() {
    for (int seed = 0; seed < 40; ++seed) {
        Rng rng((std::uint64_t)seed);
        int n = rng.randint(2, 12);
        Graph g(n);
        for (int u = 0; u < n; ++u)
            for (int v = u + 1; v < n; ++v)
                if (rng.unit() < 0.4) g.add_edge(u, v, rng.randint(-5, 9));   // DAG => no cycle
        auto fw = floyd_warshall(g);
        for (int s = 0; s < n; ++s)
            for (int t = 0; t < n; ++t)
                check_result(g, "bellman_ford", s, t, bellman_ford(g, s, t), fw[s][t]);
    }
    Graph g(3);
    g.add_edge(0, 1, 1);
    g.add_edge(1, 2, -3);
    g.add_edge(2, 1, 1);                                                      // cycle of weight -2
    bool thrown = false;
    try { bellman_ford(g, 0, 2); } catch (const std::runtime_error&) { thrown = true; }
    check(thrown, "negative cycle not detected");
}

static void test_worst_case_passes() {
    int n = 200;
    Graph g = adversarial_chain(n, 0);
    Result r = bellman_ford(g, n - 1, 0);
    check(r.dist == n - 1, "chain distance");
    check(r.st.passes >= n - 1, "adversarial chain must force ~n passes");
}

static void test_edge_cases() {
    Graph one(1);
    for (const NamedAlgo& a : all_algorithms()) check(a.fn(one, 0, 0).dist == 0, std::string(a.name) + ": s == t");
    Graph two(2);                                                             // no edges
    for (const NamedAlgo& a : all_algorithms()) check(a.fn(two, 0, 1).dist == INF, std::string(a.name) + ": unreachable");
}

int main() {
    struct { const char* name; void (*fn)(); } tests[] = {
        {"test_heap", test_heap},
        {"test_small_random_all_pairs", test_small_random_all_pairs},
        {"test_geometric_instances", test_geometric_instances},
        {"test_medium_cross_check", test_medium_cross_check},
        {"test_negative_weights", test_negative_weights},
        {"test_worst_case_passes", test_worst_case_passes},
        {"test_edge_cases", test_edge_cases},
    };
    for (auto& t : tests) {
        t.fn();
        std::printf("[ok] %s\n", t.name);
    }
    std::printf("All %lld checks passed.\n", checks);
    return 0;
}