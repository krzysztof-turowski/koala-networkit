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
 * Base class for vertex coloring algorithms on simple undirected graphs.
 *
 * A proper coloring assigns different colors to adjacent vertices. The algorithms borrow
 * the graph without modifying it and ignore edge weights and edge IDs. Each successful
 * run() replaces the previous result. Accessors and check() require a completed run.
 *
 * Time and space bounds for this family assume adjacency lists and compact vertex IDs,
 * with \f$n\f$ vertices and \f$m\f$ edges. The coloring also supports gaps in vertex IDs.
 */
class VertexColoring : public NetworKit::Algorithm {
 public:
    /**
     * Construct a vertex coloring instance.
     *
     * @param graph Simple undirected graph that must outlive the algorithm.
     * @throws std::invalid_argument If the graph is directed or contains a self-loop.
     */
    explicit VertexColoring(const NetworKit::Graph &graph);

    /**
     * Prevent borrowing a temporary graph.
     */
    explicit VertexColoring(const NetworKit::Graph&&) = delete;

    /**
     * @return The map from live vertex IDs to consecutive colors starting at one.
     */
    const std::map<NetworKit::node, NetworKit::count>& getColoring() const;

    /**
     * @return The number of colors used, equal to the largest label or zero for an empty graph.
     */
    NetworKit::count getMaximumColor() const;

    /**
     * Assert that every vertex has a color, all labels through the maximum are used,
     * and adjacent vertices have different colors.
     */
    virtual void check() const;

 protected:
    const NetworKit::Graph& graph;

    /**
     * Store the coloring, record its largest label and mark the run as complete.
     *
     * @param colors Labels indexed by vertex ID, using consecutive colors starting at one.
     */
    void finish(const std::vector<NetworKit::count> &colors);

 private:
    std::map<NetworKit::node, NetworKit::count> coloring;
    NetworKit::count maximum = 0;
};

} /* namespace Koala */
