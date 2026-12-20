#include <cstddef>
#include <utility>
#include <vector>

#include <networkit/auxiliary/Random.hpp>

#include "mst/MinimumSpanningTree.hpp"

namespace Koala {

// Karger, Klein and Tarjan §3. Only the two contraction rounds and the
// right child contribute to the answer. Marks are reset only on local IDs.
std::vector<NetworKit::edgeid> MinimumSpanningTree::Minor::kkt() const {
    std::vector<bool> mark(edges.size());
    auto remove_heavy_edges = [&](Minor &G, const std::vector<NetworKit::edgeid> &provisional) {
        // Rebind to the parent, including vertices absent from the sample.
        Minor forest{G.n, {}};
        for (const auto& e : G.edges) mark[e.id] = false;
        for (auto id : provisional) mark[id] = true;
        for (const auto& e : G.edges) {
            if (mark[e.id]) forest.edges.push_back(e);
        }
        auto maxima = forest.path_maxima(G.edges);
        std::size_t kept = 0;
        for (std::size_t i = 0; i < G.edges.size(); ++i) {
            const auto& e = G.edges[i];
            if (maxima[i] == NetworKit::none || !(edges[maxima[i]] < e)) {
                G.edges[kept++] = e;
            }
        }
        G.edges.resize(kept);
    };

    auto sample_msf = [&](
        auto &recurse, Minor G, std::vector<NetworKit::edgeid> &answer) -> void {
        for (int step = 0; step < 2 && !G.edges.empty(); ++step) G.boruvka(answer);
        if (G.edges.empty()) return;

        Minor sample{G.n, {}};
        for (const auto& e : G.edges) {
            if (Aux::Random::integer(1)) sample.edges.push_back(e);
        }
        sample.drop_isolates();
        std::vector<NetworKit::edgeid> provisional;
        recurse(recurse, std::move(sample), provisional);
        remove_heavy_edges(G, provisional);
        recurse(recurse, std::move(G), answer);
    };

    auto G = *this;
    G.simplify();
    G.drop_isolates();
    std::vector<NetworKit::edgeid> answer;
    sample_msf(sample_msf, std::move(G), answer);
    return answer;
}

void KargerKleinTarjanMinimumSpanningTree::run() {
    run_exact([](const Minor &G) { return G.kkt(); });
}

}  // namespace Koala
