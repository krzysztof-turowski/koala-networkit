#pragma once

#include <cstddef>
#include <stdexcept>
#include <vector>

#include <networkit/graph/AdjListGraph.hpp>

namespace Koala {
namespace Traversal {

/**
 * Return all live vertices in lexicographic breadth-first visitation order.
 * Among vertices with the same label, visit the earliest in @p ties first.
 * If @p complement is true, use nonadjacency in G to refine labels.
 * With a previous LexBFS order as ties, this is Bretscher et al.'s LexBFS-minus.
 *
 * G must be simple and undirected (reciprocal arcs are also accepted). Weights
 * and edge IDs are ignored. The tie order must list every live vertex exactly once.
 * Both modes take O(G.upperNodeIdBound() + m) time and space.
 * @throws std::invalid_argument if the graph or tie order violates these requirements.
 */
std::vector<NetworKit::node> LexBFS(
    const NetworKit::Graph &G, const std::vector<NetworKit::node> &ties, bool complement = false);

/** A LexBFS order and the nonneighbor cells of each pivot's slice in the searched graph. */
struct LexBFSSliceOrder {
    /** Original vertex IDs in visitation order. */
    std::vector<NetworKit::node> vertices;

    /** Zero-based visitation rank indexed by live vertex ID. */
    std::vector<std::size_t> rank;

    /** For pivot rank i, the first rank of each nonneighbor cell, in order, frozen
     * immediately after the adjacent vertices of that pivot's slice have been visited. */
    std::vector<std::vector<std::size_t>> nonneighbor_cells;
};

/** Run LexBFS with the same inputs and bounds, also recording ranks and slice boundaries. */
LexBFSSliceOrder LexBFSWithSlices(
    const NetworKit::Graph &G, const std::vector<NetworKit::node> &ties, bool complement = false);

}  // namespace Traversal
}  // namespace Koala
