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
 * The graph must outlive the algorithm. Keep it unchanged between run() and check().
 */
class DominatingSet : public NetworKit::Algorithm {
 public:
    /**
     * Bind the graph for the dominating-set algorithm.
     *
     * @param graph Input graph, which must outlive the algorithm.
     */
    explicit DominatingSet(const NetworKit::Graph &graph);
    explicit DominatingSet(const NetworKit::Graph&&) = delete;

    /**
     * @return The computed dominating set.
     */
    const std::set<NetworKit::node>& getDominatingSet() const;

    /**
     * Assert that the set dominates every vertex.
     */
    void check() const;

 protected:
    const NetworKit::Graph& graph;
    std::set<NetworKit::node> dominating_set;
};

}  /* namespace Koala */
