/*
 * VertexColoring.hpp
 *
 *  Created on: 30.03.2023
 *      Author: Krzysztof Turowski (krzysztof.szymon.turowski@gmail.com)
 */

#pragma once

#include <map>

#include <networkit/base/Algorithm.hpp>
#include <networkit/graph/AdjListGraph.hpp>

namespace Koala {

/**
 * @ingroup coloring
 * Base class for vertex coloring algorithms.
 *
 * A proper coloring assigns distinct colors to adjacent vertices. The algorithm borrows
 * the graph and exposes the assignment after run(). Color numbering depends on the algorithm.
 */
class VertexColoring : public NetworKit::Algorithm {
 public:
    /**
     * Construct a vertex-coloring instance.
     *
     * @param graph Input graph, which must outlive the algorithm.
     */
    explicit VertexColoring(const NetworKit::Graph &graph);

    explicit VertexColoring(const NetworKit::Graph&&) = delete;

    /**
     * @return The computed map from vertex IDs to color labels.
     */
    const std::map<NetworKit::node, NetworKit::count>& getColoring() const;

    /**
     * @return The largest assigned color label, or zero for an empty assignment.
     */
    NetworKit::count getMaximumColor() const;

    /**
     * Assert that the endpoints of every edge have different colors.
     */
    void check() const;

 protected:
    const NetworKit::Graph& graph;
    std::map<NetworKit::node, NetworKit::count> colors;
};

} /* namespace Koala */
