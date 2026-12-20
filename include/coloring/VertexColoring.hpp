/*
 * VertexColoring.hpp
 *
 *  Created on: 30.03.2023
 *      Author: Krzysztof Turowski (krzysztof.szymon.turowski@gmail.com)
 */

#pragma once

#include <map>
#include <vector>

#include <networkit/base/Algorithm.hpp>
#include <networkit/graph/AdjListGraph.hpp>

namespace Koala {

/**
 * @ingroup coloring
 * Proper vertex coloring of a simple undirected graph. Edge weights and IDs are ignored.
 * The algorithm borrows the graph. Each run replaces the previous assignment.
 */
class VertexColoring : public NetworKit::Algorithm {
 public:
    /** Borrow a graph that must outlive the algorithm. */
    explicit VertexColoring(const NetworKit::Graph &graph);

    /** Prevent borrowing a temporary graph. */
    explicit VertexColoring(const NetworKit::Graph&&) = delete;

    /** @return The assignment of live vertices to consecutive colors 1 through k after run(). */
    const std::map<NetworKit::node, NetworKit::count>& getColoring() const;

    /**
     * @return The number of colors used, equal to the largest label or zero for an empty graph.
     */
    NetworKit::count getMaximumColor() const;

    /** Assert that the assignment covers the graph, uses colors 1 through k and is proper. */
    virtual void check() const;

 protected:
    const NetworKit::Graph& graph;
    void finish(const std::vector<NetworKit::count> &colors);

 private:
    std::map<NetworKit::node, NetworKit::count> coloring;
    NetworKit::count maximum = 0;
};

} /* namespace Koala */
