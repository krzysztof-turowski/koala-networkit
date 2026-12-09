#pragma once

#include <networkit/base/Algorithm.hpp>
#include <networkit/graph/AdjListGraph.hpp>

namespace Koala {

/**
 * Base class for computing the minimum width of a path decomposition.
 *
 * The width of a nonempty decomposition is its largest bag size minus one. The algorithm
 * borrows the input graph and exposes the computed width after run().
 */
class Pathwidth : public NetworKit::Algorithm {
 public:
    /**
     * Construct a pathwidth instance.
     *
     * @param graph Input graph, which must outlive the algorithm.
     */
    explicit Pathwidth(const NetworKit::Graph &graph);

    explicit Pathwidth(const NetworKit::Graph&&) = delete;

    /**
     * Compute the pathwidth of the input graph.
     */
    virtual void run() = 0;

    /**
     * @return The pathwidth computed by run().
     */
    NetworKit::count getPathwidthSize();

 protected:
    NetworKit::count width = 0;
    const NetworKit::Graph& graph;
};

} /* namespace Koala */
