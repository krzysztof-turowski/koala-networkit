#pragma once

#include "decomposition/TreeDecomposition.hpp"
#include "dominating_set/DominatingSet.hpp"

namespace Koala {
/** Exact DominatingSet via Bodlaender ECC on a caller-supplied tree decomposition. */
class BodlaenderFixedTreewidthDominatingSet final : public DominatingSet {
 public:
    /** Prepare to compute a minimum dominating set on the supplied tree decomposition. */
    BodlaenderFixedTreewidthDominatingSet(
        NetworKit::Graph &graph, const TreeDecomposition &decomposition)
        : DominatingSet(graph), decomposition(decomposition) {}
    /** Compute a minimum dominating set. */
    void run() override;

 private:
    TreeDecomposition decomposition;
};
}  // namespace Koala
