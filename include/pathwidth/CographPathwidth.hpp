#pragma once

#include "pathwidth/Pathwidth.hpp"
#include "structures/Cotree.hpp"

namespace Koala {

/** Compute the exact pathwidth of a cograph from its cotree (Bodlaender and Möhring). */
class CographPathwidth final : public Pathwidth {
 public:
    const Cotree& cotree;

    /**
     * Use the supplied cotree representing the graph.
     * @param graph Input graph, which must outlive the algorithm.
     * @param cotree Cotree that must outlive the algorithm.
     */
    CographPathwidth(const NetworKit::Graph &graph, const Cotree &cotree)
        : Pathwidth(graph), cotree(cotree) {}

    /** Prevent borrowing a temporary graph. */
    CographPathwidth(const NetworKit::Graph&&, const Cotree&) = delete;

    /** Prevent borrowing a temporary cotree. */
    CographPathwidth(const NetworKit::Graph&, const Cotree&&) = delete;

    /** Evaluate subtree sizes and widths bottom-up. The empty graph has width zero. */
    void run() override;
};

} /* namespace Koala */
