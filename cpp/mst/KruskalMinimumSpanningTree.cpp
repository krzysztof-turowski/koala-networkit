#include <algorithm>
#include <vector>

#include <networkit/structures/UnionFind.hpp>

#include "mst/MinimumSpanningTree.hpp"

namespace Koala {

void KruskalMinimumSpanningTree::run() {
    run_exact([](const Minor &G) {
        auto edges = G.edges;
        std::sort(edges.begin(), edges.end());
        NetworKit::UnionFind components(G.n);
        std::vector<NetworKit::edgeid> forest;
        for (const auto& e : edges) {
            if (components.find(e.u) == components.find(e.v)) continue;
            components.merge(e.u, e.v);
            forest.push_back(e.id);
        }
        return forest;
    });
}

}  // namespace Koala
