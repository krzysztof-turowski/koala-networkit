#include "clique/Clique.hpp"

#include <cassert>
#include <vector>

#include "graph/GraphTools.hpp"

namespace Koala {

MaxClique::MaxClique(const NetworKit::Graph &graph) : graph(graph) {}

std::vector<NetworKit::node>& MaxClique::getMaxClique() {
    assureFinished();
    return max_clique;
}

void MaxClique::check() const {
    assureFinished();
    for (auto x : max_clique) {
        for (auto y : max_clique) {
            assert(x == y || graph.hasEdge(x, y));
        }
    }
}

} /* namespace Koala */
