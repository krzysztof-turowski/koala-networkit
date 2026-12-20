#include <vector>

#include "mst/MinimumSpanningTree.hpp"

namespace Koala {

void BoruvkaMinimumSpanningTree::iterate(
    Minor &G, std::vector<NetworKit::edgeid> &forest, NetworKit::count steps) {
    for (NetworKit::count i = 0; i < steps && !G.edges.empty(); ++i) step(G, forest);
}

void BoruvkaMinimumSpanningTree::run() {
    run_exact([](const Minor &original) {
        auto G = original;
        std::vector<NetworKit::edgeid> forest;
        iterate(G, forest);
        return forest;
    });
}

}  // namespace Koala
