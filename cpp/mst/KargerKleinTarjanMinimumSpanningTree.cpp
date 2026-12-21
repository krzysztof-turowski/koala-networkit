#include <cstddef>
#include <utility>
#include <vector>

#include <networkit/auxiliary/Random.hpp>

#include "mst/MinimumSpanningTree.hpp"

namespace Koala {

// Karger, Klein and Tarjan §3. Only the two contraction rounds and the
// right child contribute to the answer. Marks are reset only on local IDs.
std::vector<NetworKit::edgeid> KargerKleinTarjanMinimumSpanningTree::solve(
    const std::vector<Edge> &original, const std::vector<NetworKit::node> &vertices) {
    std::vector<bool> mark(original.size());
    auto remove_heavy_edges = [&](
        NetworKit::count n, std::vector<Edge> &edges,
        const std::vector<NetworKit::edgeid> &provisional) {
        // Rebind to the parent, including vertices absent from the sample.
        std::vector<Edge> forest;
        for (const auto& e : edges) mark[e.id] = false;
        for (auto id : provisional) mark[id] = true;
        for (const auto& e : edges) {
            if (mark[e.id]) forest.push_back(e);
        }
        auto maxima = path_maxima(n, forest, edges);
        std::size_t kept = 0;
        for (std::size_t i = 0; i < edges.size(); ++i) {
            const auto& e = edges[i];
            if (maxima[i] == NetworKit::none || !(original[maxima[i]] < e)) {
                edges[kept++] = e;
            }
        }
        edges.resize(kept);
    };

    auto sample_msf = [&](
        auto &recurse, NetworKit::count n, std::vector<Edge> edges,
        std::vector<NetworKit::edgeid> &answer) -> void {
        iterate(n, edges, answer, 2);
        if (edges.empty()) return;

        std::vector<Edge> sample;
        for (const auto& e : edges) {
            if (Aux::Random::integer(1)) sample.push_back(e);
        }
        auto sample_n = n;
        drop_isolates(sample_n, sample);
        std::vector<NetworKit::edgeid> provisional;
        recurse(recurse, sample_n, std::move(sample), provisional);
        remove_heavy_edges(n, edges, provisional);
        recurse(recurse, n, std::move(edges), answer);
    };

    NetworKit::count n = vertices.size();
    auto edges = original;
    simplify(n, edges);
    drop_isolates(n, edges);
    std::vector<NetworKit::edgeid> answer;
    sample_msf(sample_msf, n, std::move(edges), answer);
    return answer;
}

void KargerKleinTarjanMinimumSpanningTree::run() {
    run_exact(solve);
}

}  // namespace Koala
