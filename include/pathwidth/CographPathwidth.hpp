#pragma once

#include "pathwidth/Pathwidth.hpp"
#include "structures/Cotree.hpp"

namespace Koala {

/** Compute the exact pathwidth of a cograph from its cotree (Bodlaender and Möhring). */
class CographPathwidth : public Pathwidth {
 public:
    Koala::Cotree &cotree;

    /** Use the supplied cotree representing the graph. */
    CographPathwidth(NetworKit::Graph &Graph, Koala::Cotree &cotree_ref)
        : Pathwidth(Graph), cotree(cotree_ref) { }

    /** Evaluate subtree sizes and widths bottom-up. The empty graph has width zero. */
    void run() override;
};

} /* namespace Koala */
