#pragma once

#include "coloring/VertexColoring.hpp"
#include "structures/Cotree.hpp"

namespace Koala {

/**
 * @ingroup coloring
 * Minimum vertex coloring of a cograph from its cotree.
 *
 * The recurrence of Corneil, Lerchs and Stewart Burlingham takes the maximum of the
 * children's chromatic numbers at a union and their sum at a join. A second traversal
 * constructs the coloring, reusing each subtree's stored width for its palette offset.
 *
 * @see D. G. Corneil, H. Lerchs, and L. Stewart Burlingham,
 *      "Complement reducible graphs", 1981, Table 1, row 3.
 *      https://doi.org/10.1016/0166-218X(81)90013-5
 */
class CographVertexColoring final : public VertexColoring {
 public:
    /**
     * Borrow the graph and cotree. Both must outlive the algorithm.
     *
     * @param graph  The cograph to color.
     * @param cotree A cotree whose selected root represents the entire graph. Its leaves
     *               carry the corresponding vertex IDs. Detached nodes are ignored.
     */
    CographVertexColoring(const NetworKit::Graph &graph, const Cotree &cotree);

    /**
     * Prevent borrowing a temporary graph.
     */
    CographVertexColoring(const NetworKit::Graph&&, const Cotree&) = delete;

    /**
     * Prevent borrowing a temporary cotree.
     */
    CographVertexColoring(const NetworKit::Graph&, const Cotree&&) = delete;

    /**
     * Assign shared palettes at unions and disjoint palettes at joins.
     */
    void run() override;

 private:
    const Cotree& cotree;
};

} /* namespace Koala */
