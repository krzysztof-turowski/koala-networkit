#pragma once

#include <functional>

#include <networkit/graph/AdjListGraph.hpp>

namespace Koala {

// One trial from Fig. 1 with an injectable coin for exact expectation tests.
long double mst_local_beta(
    const NetworKit::Graph &G, NetworKit::node root, unsigned int threshold,
    NetworKit::count cap, NetworKit::count cutoff, const std::function<bool()> &heads);

}  // namespace Koala
