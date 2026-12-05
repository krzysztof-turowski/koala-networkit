#pragma once

#include "dominating_set/DominatingSet.hpp"
#include "decomposition/TreeDecomposition.hpp"

namespace Koala {
/** Exact DominatingSet via Bodlaender ECC on a caller-supplied tree decomposition. */
class BodlaenderFixedTreewidthDominatingSet final : public DominatingSet {
 public:
    BodlaenderFixedTreewidthDominatingSet(
        NetworKit::Graph &graph, const TreeDecomposition &decomposition)
        : DominatingSet(graph), decomposition(decomposition) {}
    void run() override;

 private:
    TreeDecomposition decomposition;
};
}  // namespace Koala
