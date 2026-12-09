#pragma once

#include <cstddef>
#include <stdexcept>
#include <vector>

#include <networkit/graph/AdjListGraph.hpp>

namespace Koala {
namespace Traversal {

/**
 * Visit vertices by lexicographic breadth-first search, breaking equal labels by tie order.
 *
 * With an earlier sweep as the tie order, complement mode implements the LexBFS-minus
 * sweep of Bretscher et al. Both modes use \f$O(n + m)\f$ time and space in the standard
 * adjacency-list model for \f$n\f$ vertices and \f$m\f$ edges or arcs.
 *
 * @param G          A loopless graph with distinct neighbors. Directed storage is accepted
 *                   if every arc is reciprocated. Weights and edge IDs are ignored.
 * @param ties       All live vertices in order of decreasing tie priority.
 * @param complement Search the complement implicitly when true.
 * @return The original vertex IDs in visitation order.
 * @throws std::invalid_argument if the adjacency or tie order violates these requirements.
 *
 * @see A. Bretscher, D. Corneil, M. Habib, and C. Paul,
 *      "A Simple Linear Time LexBFS Cograph Recognition Algorithm", WG 2003.
 *      https://doi.org/10.1007/978-3-540-39890-5_11
 */
std::vector<NetworKit::node> LexBFS(
    const NetworKit::Graph &G, const std::vector<NetworKit::node> &ties, bool complement = false);

/**
 * LexBFS visitation order and the nonneighbor cells of each pivot's slice.
 */
struct LexBFSSliceOrder {
    /**
     * Original vertex IDs in visitation order.
     */
    std::vector<NetworKit::node> vertices;

    /**
     * Zero-based visitation rank indexed by live vertex ID.
     */
    std::vector<std::size_t> rank;

    /**
     * For each pivot rank, the starting ranks of its nonneighbor cells in the searched graph.
     * Cell boundaries are recorded just after visiting the adjacent portion of the slice.
     */
    std::vector<std::vector<std::size_t>> nonneighbor_cells;
};

/**
 * Record slice boundaries during the same stable refinement as LexBFS().
 *
 * @param G          Input graph satisfying the adjacency requirements of LexBFS().
 * @param ties       All live vertices in order of decreasing tie priority.
 * @param complement Search the complement implicitly when true.
 * @return The visitation order, inverse ranks, and nonneighbor cell boundaries.
 * @throws std::invalid_argument for invalid adjacency or an invalid tie order.
 */
LexBFSSliceOrder LexBFSWithSlices(
    const NetworKit::Graph &G, const std::vector<NetworKit::node> &ties, bool complement = false);

}  // namespace Traversal
}  // namespace Koala
