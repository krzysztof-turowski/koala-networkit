#include <vector>

#include "mst/MinimumSpanningTree.hpp"

namespace Koala {

void BoruvkaMinimumSpanningTree::iterate(
    NetworKit::count &n, std::vector<Edge> &edges, std::vector<NetworKit::edgeid> &forest,
    NetworKit::count steps) {
    for (NetworKit::count i = 0; i < steps && !edges.empty(); ++i) step(n, edges, forest);
}

void BoruvkaMinimumSpanningTree::run() {
    run_exact([](const auto &original, const auto &vertices) {
        NetworKit::count n = vertices.size();
        auto edges = original;
        std::vector<NetworKit::edgeid> forest;
        iterate(n, edges, forest);
        return forest;
    });
}

}  // namespace Koala
