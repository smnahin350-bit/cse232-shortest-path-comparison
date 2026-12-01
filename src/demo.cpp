// Small demonstration for the presentation / live demo.
//
//     make demo      (or ./bin/demo)
//
// Runs all applicable algorithms on one road-like grid and one random graph
// and prints distance, hop count and work counters side by side.
#include <chrono>
#include <cstdio>
#include <string>

#include "algorithms.hpp"
#include "graph.hpp"

static void run(const char* title, const Graph& g, int s, int t) {
    std::printf("\n%s: n=%d, directed edges m=%lld, query %d -> %d\n", title, g.n, g.m, s, t);
    std::printf("%-15s %10s %5s %9s %10s %9s\n", "algorithm", "distance", "hops", "settled", "relax", "us");
    for (const NamedAlgo& a : all_algorithms()) {
        if (std::string(a.name) == "astar" && !g.has_coords()) continue;
        auto t0 = std::chrono::steady_clock::now();
        Result r = a.fn(g, s, t);
        auto t1 = std::chrono::steady_clock::now();
        double us = std::chrono::duration<double, std::micro>(t1 - t0).count();
        std::printf("%-15s %10.2f %5d %9lld %10lld %9.1f\n", a.name, r.dist, (int)r.path.size() - 1,
                    r.st.settled, r.st.relaxations, us);
    }
}

int main() {
    Graph grid = road_grid(2500, 7);
    run("Road-like grid", grid, 0, grid.n - 1);
    Graph rnd = random_sparse(5000, 7);
    run("Random sparse graph", rnd, 0, 4999);
    return 0;
}