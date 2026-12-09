#pragma once

#include "decomposition/TreeDecomposition.hpp"
#include "vertex_cover/VertexCover.hpp"

namespace Koala {

/**
 * Exact minimum vertex cover on a supplied tree decomposition.
 *
 * A binary vertex label records membership. Each edge requires a selected endpoint.
 *
 * @see H. L. Bodlaender, "Dynamic Programming on Graphs with Bounded Treewidth", ICALP, 1988.
 *      https://doi.org/10.1007/3-540-19488-6_110
 */
class BodlaenderFixedTreewidthVertexCover final : public VertexCover {
 public:
    /**
     * Prepare the exact vertex cover solver.
     *
     * @param graph Undirected graph, which must outlive the algorithm.
     * @param decomposition Valid tree decomposition of graph, which must outlive the algorithm.
     */
    BodlaenderFixedTreewidthVertexCover(
        const NetworKit::Graph &graph, const TreeDecomposition &decomposition)
        : VertexCover(graph), decomposition(decomposition) {}
    BodlaenderFixedTreewidthVertexCover(
        const NetworKit::Graph&&, const TreeDecomposition&) = delete;
    BodlaenderFixedTreewidthVertexCover(
        const NetworKit::Graph&, const TreeDecomposition&&) = delete;

    /** Compute a minimum vertex cover. */
    void run() override;

 private:
    const TreeDecomposition& decomposition;
};
}  // namespace Koala
