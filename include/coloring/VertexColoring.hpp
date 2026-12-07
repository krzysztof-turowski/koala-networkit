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
 * The base class for the vertex coloring algorithms.
 *
 */
class VertexColoring : public NetworKit::Algorithm {
 public:
    /**
     * Given an input graph, set up the vertex coloring procedure.
     *
     * @param graph Input graph, which must outlive the algorithm.
     */
    explicit VertexColoring(const NetworKit::Graph &graph);

    /** Prevent borrowing a temporary graph. */
    explicit VertexColoring(const NetworKit::Graph&&) = delete;

    /**
     * Return the coloring found by the algorithm.
     *
     * @return a map from nodes to colors.
     */
    const std::map<NetworKit::node, NetworKit::count>& getColoring() const;

    /**
     * Return the coloring found by the algorithm.
     *
     * @return a maximum color.
     */
    NetworKit::count getMaximumColor() const;

    /**
     * Verify the coloring found by the algorithm.
     */
    void check() const;

 protected:
    const NetworKit::Graph& graph;
    std::map<NetworKit::node, NetworKit::count> colors;
};

} /* namespace Koala */
