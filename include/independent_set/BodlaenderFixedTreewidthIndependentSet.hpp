#pragma once

#include "independent_set/IndependentSet.hpp"
#include "decomposition/TreeDecomposition.hpp"

namespace Koala {
/** Exact IndependentSet via Bodlaender ECC on a caller-supplied tree decomposition. */
class BodlaenderFixedTreewidthIndependentSet final : public IndependentSet {
 public:
    BodlaenderFixedTreewidthIndependentSet(
        const NetworKit::Graph &graph, const TreeDecomposition &decomposition)
        : IndependentSet(graph), decomposition(decomposition) {}
    void run() override;

 private:
    TreeDecomposition decomposition;
};
}  // namespace Koala
