/*
 * VertexColoring.cpp
 *
 *  Created on: 30.03.2023
 *      Author: Krzysztof Turowski (krzysztof.szymon.turowski@gmail.com)
 */

#include "coloring/VertexColoring.hpp"

#include <algorithm>
#include <cassert>
#include <map>
#include <stdexcept>
#include <vector>

namespace Koala {

VertexColoring::VertexColoring(const NetworKit::Graph &graph) : graph(graph) {
    if (graph.isDirected() || graph.numberOfSelfLoops() != 0) {
        throw std::invalid_argument("Vertex coloring requires a loopless undirected graph");
    }
}

void VertexColoring::finish(const std::vector<NetworKit::count> &colors) {
    coloring.clear();
    maximum = 0;
    // nodeRange visits live IDs in increasing order, so every hint is exact.
    for (auto u : graph.nodeRange()) {
        coloring.emplace_hint(coloring.end(), u, colors[u]);
        maximum = std::max(maximum, colors[u]);
    }
    hasRun = true;
}

const std::map<NetworKit::node, NetworKit::count>& VertexColoring::getColoring() const {
    assureFinished();
    return coloring;
}

NetworKit::count VertexColoring::getMaximumColor() const {
    assureFinished();
    return maximum;
}

void VertexColoring::check() const {
    assureFinished();
    assert(coloring.size() == graph.numberOfNodes());
    std::vector<NetworKit::count> colors(graph.upperNodeIdBound());
    assert(maximum <= graph.numberOfNodes());
    std::vector<bool> used(maximum + 1);
    for (const auto& [u, color] : coloring) {
        assert(graph.hasNode(u));
        assert(color > 0 && color <= maximum);
        used[color] = true;
        colors[u] = color;
    }
    assert(std::all_of(used.begin() + 1, used.end(), [](bool present) { return present; }));
    for (auto [u, v] : graph.edgeRange()) {
        assert(colors[u] != colors[v]);
    }
}

} /* namespace Koala */
