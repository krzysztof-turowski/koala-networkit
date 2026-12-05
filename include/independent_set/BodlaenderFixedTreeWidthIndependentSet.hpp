#pragma once

#include "independent_set/IndependentSet.hpp"
#include "decomposition/TreewidthDecomposition.hpp"

namespace Koala {
/** Exact IndependentSet via Bodlaender ECC on a caller-supplied tree decomposition. */
class BodlaenderFixedTreeWidthIndependentSet final : public IndependentSet {
 public:
    BodlaenderFixedTreeWidthIndependentSet(
        const NetworKit::Graph &graph, const TreewidthDecomposition &decomposition)
        : IndependentSet(graph), decomposition(decomposition) {}
    void run() override;

 private:
    TreewidthDecomposition decomposition;
};
}  // namespace Koala
