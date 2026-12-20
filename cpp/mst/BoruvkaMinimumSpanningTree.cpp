#include <vector>

#include "mst/MinimumSpanningTree.hpp"

namespace Koala {

void BoruvkaMinimumSpanningTree::run() {
    run_exact([](const Minor &original) {
        auto G = original;
        std::vector<NetworKit::edgeid> forest;
        while (!G.edges.empty()) G.boruvka(forest);
        return forest;
    });
}

}  // namespace Koala
