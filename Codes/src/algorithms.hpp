// Shortest-path algorithms compared in this project (Track A).
//
// All point-to-point functions share one signature
//
//     Result algo(const Graph& g, int s, int t)
//
// Result.reachable == false (and dist == INF, path empty) when t is
// unreachable from s.  Result.st counts machine-independent work:
//     settled      vertices permanently finalised / expanded
//     relaxations  edge scans (candidate improvements examined)
//     pushes       heap insertions (0 for Bellman-Ford)
//     passes       full sweeps over the edge set (Bellman-Ford only)
//
// Implemented from scratch (heap in heap.hpp):
//     dijkstra, bellman_ford, astar, bidirectional_dijkstra
// Baseline used for correctness testing only:
//     floyd_warshall  (O(n^3), brute-force all-pairs)
#pragma once
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

#include "graph.hpp"
#include "heap.hpp"

constexpr double INF = std::numeric_limits<double>::infinity();

struct Stats {
    long long settled = 0, relaxations = 0, pushes = 0, passes = 0;
};

struct Result {
    double dist = INF;
    bool reachable = false;
    std::vector<int> path;           // s .. t
    Stats st;
};

namespace detail {
inline std::vector<int> build_path(const std::vector<int>& parent, int s, int t) {
    std::vector<int> path{t};
    while (path.back() != s) path.push_back(parent[path.back()]);
    std::reverse(path.begin(), path.end());
    return path;
}
}  // namespace detail

// ---------------------------------------------------------------------------
// 1. Dijkstra (binary heap, lazy deletion, early exit at the target)
//    Requires non-negative weights.   Time O((n + m) log n), space O(n + m)
// ---------------------------------------------------------------------------
inline Result dijkstra(const Graph& g, int s, int t) {
    Result r;
    std::vector<double> dist(g.n, INF);
    std::vector<int> parent(g.n, -1);
    dist[s] = 0;
    MinHeap<int> heap;
    heap.push(0, s);
    r.st.pushes = 1;
    while (!heap.empty()) {
        auto [d, u] = heap.pop();
        if (d > dist[u]) continue;                       // stale heap entry
        ++r.st.settled;
        if (u == t) {
            r.dist = d;
            r.reachable = true;
            r.path = detail::build_path(parent, s, t);
            return r;
        }
        for (const Edge& e : g.adj[u]) {
            ++r.st.relaxations;
            double nd = d + e.w;
            if (nd < dist[e.to]) {
                dist[e.to] = nd;
                parent[e.to] = u;
                heap.push(nd, e.to);
                ++r.st.pushes;
            }
        }
    }
    return r;
}

// ---------------------------------------------------------------------------
// 2. Bellman-Ford (early termination when a pass changes nothing)
//    Supports negative edge weights; throws on a reachable negative cycle.
//    Time O(n m) worst case, O(m) best case; space O(n).  Computes distances
//    to *all* vertices, so it cannot stop early at t.
// ---------------------------------------------------------------------------
inline Result bellman_ford(const Graph& g, int s, int t) {
    Result r;
    const int n = g.n;
    std::vector<double> dist(n, INF);
    std::vector<int> parent(n, -1);
    dist[s] = 0;
    for (int p = 1; p <= n; ++p) {
        bool changed = false;
        r.st.passes = p;
        for (int u = 0; u < n; ++u) {
            double du = dist[u];
            if (du == INF) continue;
            for (const Edge& e : g.adj[u]) {
                ++r.st.relaxations;
                double nd = du + e.w;
                if (nd < dist[e.to]) {
                    dist[e.to] = nd;
                    parent[e.to] = u;
                    changed = true;
                }
            }
        }
        if (!changed) break;
        if (p == n) throw std::runtime_error("negative-weight cycle reachable from source");
    }
    r.st.settled = n;
    if (dist[t] != INF) {
        r.dist = dist[t];
        r.reachable = true;
        r.path = detail::build_path(parent, s, t);
    }
    return r;
}

// ---------------------------------------------------------------------------
// 3. A*  with the Euclidean heuristic (needs g.coords; otherwise h == 0 and
//    A* degenerates to Dijkstra).  With a consistent h each vertex is expanded
//    at most once; with an admissible-only h vertices may be re-opened, which
//    this code allows.  Worst case equals Dijkstra: O((n + m) log n).
// ---------------------------------------------------------------------------
inline Result astar(const Graph& g, int s, int t) {
    Result r;
    const bool geo = g.has_coords();
    const double tx = geo ? g.coords[t].first : 0.0, ty = geo ? g.coords[t].second : 0.0;
    auto h = [&](int v) {
        return geo ? std::hypot(g.coords[v].first - tx, g.coords[v].second - ty) : 0.0;
    };
    std::vector<double> gs(g.n, INF);
    std::vector<int> parent(g.n, -1);
    gs[s] = 0;
    MinHeap<std::pair<int, double>> heap;               // item = (vertex, g-value at push time)
    heap.push(h(s), {s, 0.0});
    r.st.pushes = 1;
    while (!heap.empty()) {
        auto [f, item] = heap.pop();
        (void)f;
        auto [u, gu] = item;
        if (gu > gs[u]) continue;                        // stale
        ++r.st.settled;
        if (u == t) {
            r.dist = gu;
            r.reachable = true;
            r.path = detail::build_path(parent, s, t);
            return r;
        }
        for (const Edge& e : g.adj[u]) {
            ++r.st.relaxations;
            double ng = gu + e.w;
            if (ng < gs[e.to]) {
                gs[e.to] = ng;
                parent[e.to] = u;
                heap.push(ng + h(e.to), {e.to, ng});
                ++r.st.pushes;
            }
        }
    }
    return r;
}

// ---------------------------------------------------------------------------
// 4. Bidirectional Dijkstra (forward from s on adj, backward from t on radj)
//    Stop when top_f + top_b >= mu (best s-t length found so far).
//    Same worst case as Dijkstra, but typically explores far fewer vertices
//    on graphs whose search ball grows quickly with the radius.
// ---------------------------------------------------------------------------
inline Result bidirectional_dijkstra(const Graph& g, int s, int t) {
    Result r;
    if (s == t) {
        r.dist = 0;
        r.reachable = true;
        r.path = {s};
        return r;
    }
    const int n = g.n;
    std::vector<double> df(n, INF), db(n, INF);
    std::vector<int> pf(n, -1), pb(n, -1);
    df[s] = 0;
    db[t] = 0;
    MinHeap<int> hf, hb;
    hf.push(0, s);
    hb.push(0, t);
    r.st.pushes = 2;
    double mu = INF;
    int meet = -1;
    while (!hf.empty() && !hb.empty()) {
        if (hf.top().first + hb.top().first >= mu) break;
        if (hf.top().first <= hb.top().first) {          // expand the side with the smaller key
            auto [d, u] = hf.pop();
            if (d > df[u]) continue;
            ++r.st.settled;
            for (const Edge& e : g.adj[u]) {
                ++r.st.relaxations;
                double nd = d + e.w;
                if (nd < df[e.to]) {
                    df[e.to] = nd;
                    pf[e.to] = u;
                    hf.push(nd, e.to);
                    ++r.st.pushes;
                }
                if (db[e.to] != INF && nd + db[e.to] < mu) { mu = nd + db[e.to]; meet = e.to; }
            }
        } else {
            auto [d, u] = hb.pop();
            if (d > db[u]) continue;
            ++r.st.settled;
            for (const Edge& e : g.radj[u]) {
                ++r.st.relaxations;
                double nd = d + e.w;
                if (nd < db[e.to]) {
                    db[e.to] = nd;
                    pb[e.to] = u;
                    hb.push(nd, e.to);
                    ++r.st.pushes;
                }
                if (df[e.to] != INF && nd + df[e.to] < mu) { mu = nd + df[e.to]; meet = e.to; }
            }
        }
    }
    if (mu == INF) return r;
    r.dist = mu;
    r.reachable = true;
    r.path = detail::build_path(pf, s, meet);            // s .. meet
    for (int v = meet; v != t;) {                        // meet .. t
        v = pb[v];
        r.path.push_back(v);
    }
    return r;
}

// ---------------------------------------------------------------------------
// Brute-force baseline: Floyd-Warshall all-pairs, O(n^3) time, O(n^2) space.
// Used only to validate the four algorithms above on small graphs.
// ---------------------------------------------------------------------------
inline std::vector<std::vector<double>> floyd_warshall(const Graph& g) {
    const int n = g.n;
    std::vector<std::vector<double>> d(n, std::vector<double>(n, INF));
    for (int i = 0; i < n; ++i) d[i][i] = 0;
    for (int u = 0; u < n; ++u)
        for (const Edge& e : g.adj[u]) d[u][e.to] = std::min(d[u][e.to], e.w);
    for (int k = 0; k < n; ++k)
        for (int i = 0; i < n; ++i) {
            if (d[i][k] == INF) continue;
            for (int j = 0; j < n; ++j)
                if (d[i][k] + d[k][j] < d[i][j]) d[i][j] = d[i][k] + d[k][j];
        }
    return d;
}

using Algo = Result (*)(const Graph&, int, int);
struct NamedAlgo {
    const char* name;
    Algo fn;
};

inline const std::vector<NamedAlgo>& all_algorithms() {
    static const std::vector<NamedAlgo> algos = {
        {"dijkstra", dijkstra},
        {"bellman_ford", bellman_ford},
        {"astar", astar},
        {"bidirectional", bidirectional_dijkstra},
    };
    return algos;
}

// Sum of the cheapest edge weights along `path` (for validation).
inline double path_length(const Graph& g, const std::vector<int>& path) {
    double total = 0;
    for (std::size_t i = 0; i + 1 < path.size(); ++i) {
        double best = INF;
        for (const Edge& e : g.adj[path[i]])
            if (e.to == path[i + 1]) best = std::min(best, e.w);
        total += best;
    }
    return total;
}