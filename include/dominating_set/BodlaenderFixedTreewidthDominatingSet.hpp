#pragma once

#include "dominating_set/DominatingSet.hpp"
#include "decomposition/TreewidthDecomposition.hpp"

namespace Koala {
/** Exact DominatingSet via Bodlaender ECC on a caller-supplied tree decomposition. */
class BodlaenderFixedTreewidthDominatingSet final : public DominatingSet {
 public:
    BodlaenderFixedTreewidthDominatingSet(
        NetworKit::Graph &graph, const TreewidthDecomposition &decomposition)
        : DominatingSet(graph), decomposition(decomposition) {}
    void run() override;

 private:
    TreewidthDecomposition decomposition;
};
}  // namespace Koala
