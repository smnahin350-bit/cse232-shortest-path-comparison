// Graph data structure and the input generators used in the experiments.
//
// adj[u] holds (v, w) for edges u->v; radj[v] holds (u, w) (needed by
// bidirectional search).  Undirected edges are stored as two directed edges.
// Optional coords (x, y) per vertex enable the Euclidean heuristic of A*.
// All generators are deterministic functions of (n, seed).
#pragma once
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <random>
#include <unordered_set>
#include <utility>
#include <vector>

struct Edge {
    int to;
    double w;
};

struct Graph {
    int n = 0;
    long long m = 0;                                   // number of directed edges
    std::vector<std::vector<Edge>> adj, radj;
    std::vector<std::pair<double, double>> coords;     // empty if no coordinates

    explicit Graph(int n_ = 0) : n(n_), adj(n_), radj(n_) {}

    void add_edge(int u, int v, double w) {
        adj[u].push_back({v, w});
        radj[v].push_back({u, w});
        ++m;
    }
    void add_undirected(int u, int v, double w) {
        add_edge(u, v, w);
        add_edge(v, u, w);
    }
    bool has_coords() const { return !coords.empty(); }
};

// Small deterministic RNG wrapper (same numbers on every platform).
struct Rng {
    std::mt19937_64 eng;
    explicit Rng(std::uint64_t seed) : eng(seed) {}
    std::uint64_t below(std::uint64_t k) { return eng() % k; }            // [0, k)
    int randint(int lo, int hi) { return lo + (int)below((std::uint64_t)(hi - lo + 1)); }
    double unit() { return (eng() >> 11) * (1.0 / 9007199254740992.0); }  // [0, 1)
    double uniform(double a, double b) { return a + (b - a) * unit(); }
};

// ---------------------------------------------------------------------------
// Input family 1: random sparse graph (undirected, integer weights 1..100)
// ---------------------------------------------------------------------------
inline Graph random_sparse(int n, std::uint64_t seed, int avg_degree = 4) {
    Rng rng(seed);
    Graph g(n);
    std::unordered_set<std::uint64_t> seen;
    const std::size_t target = (std::size_t)n * avg_degree / 2;   // undirected edges
    seen.reserve(target * 2);
    auto key = [n](int u, int v) { return (std::uint64_t)u * (std::uint64_t)n + (std::uint64_t)v; };
    for (int v = 1; v < n; ++v) {                      // random tree => connected
        int u = (int)rng.below((std::uint64_t)v);
        g.add_undirected(u, v, rng.randint(1, 100));
        seen.insert(key(u, v));
    }
    while (seen.size() < target) {
        int u = (int)rng.below((std::uint64_t)n), v = (int)rng.below((std::uint64_t)n);
        if (u == v) continue;
        if (u > v) std::swap(u, v);
        if (!seen.insert(key(u, v)).second) continue;
        g.add_undirected(u, v, rng.randint(1, 100));
    }
    return g;
}

// ---------------------------------------------------------------------------
// Input family 2: road-like grid with jittered coordinates (undirected)
// weight = Euclidean length * U(1, 1.5)  =>  Euclidean heuristic is admissible
// and consistent.
// ---------------------------------------------------------------------------
inline Graph road_grid(int n, std::uint64_t seed) {
    Rng rng(seed);
    int k = std::max(2, (int)std::lround(std::sqrt((double)n)));
    Graph g(k * k);
    g.coords.reserve((std::size_t)k * k);
    for (int i = 0; i < k; ++i)
        for (int j = 0; j < k; ++j)
            g.coords.emplace_back(i * 10 + rng.uniform(-3, 3), j * 10 + rng.uniform(-3, 3));
    auto link = [&](int a, int b) {
        double d = std::hypot(g.coords[a].first - g.coords[b].first,
                              g.coords[a].second - g.coords[b].second);
        g.add_undirected(a, b, d * rng.uniform(1.0, 1.5));
    };
    for (int i = 0; i < k; ++i)
        for (int j = 0; j < k; ++j) {
            int a = i * k + j;
            if (j + 1 < k) link(a, a + 1);
            if (i + 1 < k) link(a, a + k);
            if (i + 1 < k && j + 1 < k && rng.unit() < 0.2) link(a, a + k + 1);  // diagonal
        }
    return g;
}

// ---------------------------------------------------------------------------
// Input family 3: adversarial chain for Bellman-Ford (directed)
// Chain n-1 -> n-2 -> ... -> 0 (weight 1) while vertices are scanned in
// *increasing* order, so every pass of Bellman-Ford fixes exactly one new
// vertex => n passes.  Heavy chords (weight > n) never help but must still be
// scanned in every pass.
// ---------------------------------------------------------------------------
inline Graph adversarial_chain(int n, std::uint64_t seed, int chords_per_vertex = 3) {
    Rng rng(seed);
    Graph g(n);
    for (int v = n - 1; v > 0; --v) g.add_edge(v, v - 1, 1);
    for (int u = 0; u < n; ++u)
        for (int c = 0; c < chords_per_vertex; ++c) {
            int v = (int)rng.below((std::uint64_t)n);
            if (v != u) g.add_edge(u, v, (double)(n + 1) + (double)rng.below((std::uint64_t)n));
        }
    return g;
}

// ---------------------------------------------------------------------------
// Small random graphs for correctness testing (may be disconnected/directed,
// zero-weight edges allowed).
// ---------------------------------------------------------------------------
inline Graph random_small(int n, double p, std::uint64_t seed, bool directed = true, int max_w = 10) {
    Rng rng(seed);
    Graph g(n);
    for (int u = 0; u < n; ++u)
        for (int v = 0; v < n; ++v) {
            if (u == v || (!directed && u > v)) continue;
            if (rng.unit() < p) {
                double w = rng.randint(0, max_w);
                if (directed) g.add_edge(u, v, w);
                else g.add_undirected(u, v, w);
            }
        }
    return g;
}