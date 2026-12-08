#pragma once

#include <set>

#include <networkit/base/Algorithm.hpp>
#include <networkit/graph/AdjListGraph.hpp>

namespace Koala {

/**
 * Base class for vertex cover algorithms.
 *
 * Every edge must have at least one endpoint in the returned set.
 * The graph must outlive the algorithm. Keep it unchanged between run() and check().
 */
class VertexCover : public NetworKit::Algorithm {
 public:
    /**
     * Construct a vertex-cover instance.
     *
     * @param graph Input graph, which must outlive the algorithm.
     */
    explicit VertexCover(const NetworKit::Graph &graph);
    explicit VertexCover(const NetworKit::Graph&&) = delete;

    /**
     * @return The computed vertex cover.
     */
    const std::set<NetworKit::node> &getVertexCover() const;

    /**
     * Execute the vertex-cover algorithm.
     */
    virtual void run() = 0;

    /**
     * Assert that every edge meets the cover.
     */
    void check() const;

 protected:
    const NetworKit::Graph& graph;
    std::set<NetworKit::node> vertex_cover;
};

}  // namespace Koala
