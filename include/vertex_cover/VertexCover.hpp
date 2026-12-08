#pragma once

#include <set>

#include <networkit/base/Algorithm.hpp>
#include <networkit/graph/AdjListGraph.hpp>

namespace Koala {

/**
 * Base class for vertex cover algorithms.
 *
 * Every edge must have at least one endpoint in the returned set.
 * The algorithm owns its input graph and exposes the selected vertices after run().
 */
class VertexCover : public NetworKit::Algorithm {
 public:
    /**
     * Construct a vertex-cover instance.
     *
     * @param graph Input graph (copied).
     */
    explicit VertexCover(const NetworKit::Graph &graph);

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
    NetworKit::Graph graph;
    std::set<NetworKit::node> vertex_cover;
};

}  // namespace Koala
