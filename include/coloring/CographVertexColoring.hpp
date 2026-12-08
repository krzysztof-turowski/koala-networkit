#pragma once

#include <stack>
#include <vector>

#include "coloring/VertexColoring.hpp"
#include "structures/Cotree.hpp"

namespace Koala {

/**
 * @ingroup coloring
 * Minimum vertex coloring of a cograph given its cotree.
 *
 * Children of a union can share colors. Children of a join receive disjoint color
 * ranges. Offsets propagated from the root assign each leaf its zero-based color.
 *
 * @see D. G. Corneil, H. Lerchs, and L. Stewart Burlingham,
 *      "Complement reducible graphs", 1981.
 *      https://doi.org/10.1016/0166-218X(81)90013-5
 */
class CographVertexColoring final : public VertexColoring {
 public:
    /**
     * Borrow the graph and its cotree. Both must outlive the algorithm.
     *
     * @param graph  Input cograph.
     * @param cotree Cotree whose selected root represents exactly the input graph.
     */
    CographVertexColoring(const NetworKit::Graph &graph, const Cotree &cotree)
        : VertexColoring(graph), cotree(cotree) {}

    CographVertexColoring(const NetworKit::Graph&&, const Cotree&) = delete;

    /**
     * Prevent borrowing a temporary cotree.
     */
    CographVertexColoring(const NetworKit::Graph&, const Cotree&&) = delete;

    /**
     * Compute a minimum coloring from the cotree.
     */
    void run() override;

 private:
    void subtree_colors();
    void end_of_coloring();

    std::vector<NetworKit::count> color, number_of_colors;

    const Cotree& cotree;

    std::stack<NetworKit::node> st;

    std::vector<bool> used;
};

} /* namespace Koala */
