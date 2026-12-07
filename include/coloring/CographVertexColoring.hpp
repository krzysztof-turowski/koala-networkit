#pragma once

#include <stack>
#include <vector>

#include "coloring/VertexColoring.hpp"
#include "structures/Cotree.hpp"

namespace Koala {

/** Compute a minimum coloring of a cograph from its cotree. */
class CographVertexColoring final : public VertexColoring {
 public:
    /**
     * Use the supplied cotree representing the graph.
     * @param graph Input graph, which must outlive the algorithm.
     * @param cotree Cotree that must outlive the algorithm.
     */
    CographVertexColoring(const NetworKit::Graph &graph, const Cotree &cotree)
        : VertexColoring(graph), cotree(cotree) {}

    /** Prevent borrowing a temporary graph. */
    CographVertexColoring(const NetworKit::Graph&&, const Cotree&) = delete;

    /** Prevent borrowing a temporary cotree. */
    CographVertexColoring(const NetworKit::Graph&, const Cotree&&) = delete;

    /** Compute a minimum coloring from the cotree. */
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
