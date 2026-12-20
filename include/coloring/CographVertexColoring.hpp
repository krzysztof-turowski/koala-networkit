#pragma once

#include "coloring/VertexColoring.hpp"
#include "structures/Cotree.hpp"

namespace Koala {

/**
 * @ingroup coloring
 * Minimum coloring of a cograph given its cotree.
 * @see D. G. Corneil, H. Lerchs and L. Stewart Burlingham, Complement reducible graphs,
 *      Table 1, row 3 (1981). https://doi.org/10.1016/0166-218X(81)90013-5
 */
class CographVertexColoring final : public VertexColoring {
 public:
    /**
     * Borrow a graph and a cotree whose selected root represents exactly that graph.
     * Both must outlive the algorithm.
     */
    CographVertexColoring(const NetworKit::Graph &graph, const Cotree &cotree);

    /** Prevent borrowing a temporary graph. */
    CographVertexColoring(const NetworKit::Graph&&, const Cotree&) = delete;

    /** Prevent borrowing a temporary cotree. */
    CographVertexColoring(const NetworKit::Graph&, const Cotree&&) = delete;

    /** Assign shared palettes at unions and disjoint palettes at joins. */
    void run() override;

 private:
    const Cotree& cotree;
};

} /* namespace Koala */
