/*
 * DominatingSet.hpp
 *
 *  Created on: 01.07.2023
 *      Author: Piotr Kubaty
 */

#pragma once

#include <set>

#include <networkit/base/Algorithm.hpp>
#include <networkit/graph/AdjListGraph.hpp>

namespace Koala {

/**
 * @ingroup dominating_set
 * Base class for dominating set algorithms.
 *
 * Every vertex must belong to the returned set or have a neighbor in it.
 * The algorithm owns its input graph and exposes the selected vertices after run().
 */
class DominatingSet : public NetworKit::Algorithm {
 public:
    /**
     * Copy the graph for the dominating-set algorithm.
     *
     * @param graph The input graph.
     */
    explicit DominatingSet(NetworKit::Graph &graph);

    /**
     * @return The computed dominating set.
     */
    const std::set<NetworKit::node>& getDominatingSet() const;

    /**
     * Assert that the set dominates every vertex.
     */
    void check() const;

 protected:
    NetworKit::Graph graph;
    std::set<NetworKit::node> dominating_set;
};

}  /* namespace Koala */
