#pragma once

#include "decomposition/Pathwidth.hpp"
#include "structures/Cotree.hpp"

namespace Koala {

/**
 * Bodlaender–Möhring pathwidth algorithm for cographs.
 *
 * Evaluate the binary union and join recurrences over the children of each operation.
 * The result is the width alone. The empty graph has width zero by convention.
 *
 * @see H. L. Bodlaender and R. H. Möhring,
 *      "The Pathwidth and Treewidth of Cographs", 1993.
 *      https://doi.org/10.1137/0406014
 */
class CographPathwidth final : public Pathwidth {
 public:
    /**
     * Borrowed decomposition used by run().
     */
    const Cotree& cotree;

    /**
     * Borrow the graph and its cotree. Both must outlive the algorithm.
     *
     * @param graph  Input cograph.
     * @param cotree Cotree whose selected root represents exactly the input graph.
     */
    CographPathwidth(const NetworKit::Graph &graph, const Cotree &cotree)
        : Pathwidth(graph), cotree(cotree) {}

    CographPathwidth(const NetworKit::Graph&&, const Cotree&) = delete;

    /**
     * Prevent borrowing a temporary cotree.
     */
    CographPathwidth(const NetworKit::Graph&, const Cotree&&) = delete;

    /**
     * Compute pathwidth bottom-up from subtree widths and vertex counts.
     */
    void run() override;
};

} /* namespace Koala */
