#pragma once

#include <vector>

#include <networkit/base/Algorithm.hpp>
#include <networkit/graph/AdjListGraph.hpp>

namespace Koala {

/**
 * @ingroup clique
 * Base class for finding a clique of maximum cardinality.
 *
 * The algorithm borrows the graph and reports the vertices of one maximum clique after run().
 */
class MaxClique : public NetworKit::Algorithm {
 public:
    /**
     * Construct a maximum-clique instance.
     *
     * @param graph Input graph, which must outlive the algorithm.
     */
    explicit MaxClique(const NetworKit::Graph &graph);

    explicit MaxClique(const NetworKit::Graph&&) = delete;

    /**
     * Compute a maximum clique of the input graph.
     */
    virtual void run() = 0;

    /**
     * @return The vertices of a maximum clique found by run().
     */
    std::vector<NetworKit::node>& getMaxClique();

    /**
     * Assert that every pair of distinct result vertices is adjacent.
     */
    void check() const;

 protected:
    std::vector<NetworKit::node> max_clique;
    const NetworKit::Graph& graph;
};

} /* namespace Koala */
