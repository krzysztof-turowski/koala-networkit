#pragma once

#include "independent_set/IndependentSet.hpp"
#include "decomposition/TreewidthDecomposition.hpp"

namespace Koala {
/** Exact IndependentSet via Bodlaender ECC on a caller-supplied tree decomposition. */
class BodlaenderFixedTreewidthIndependentSet final : public IndependentSet {
 public:
    BodlaenderFixedTreewidthIndependentSet(
        const NetworKit::Graph &graph, const TreewidthDecomposition &decomposition)
        : IndependentSet(graph), decomposition(decomposition) {}
    void run() override;

 private:
    TreewidthDecomposition decomposition;
};
}  // namespace Koala
