#pragma once

#include "decomposition/TreeDecomposition.hpp"
#include "independent_set/IndependentSet.hpp"

namespace Koala {
/** Exact IndependentSet via Bodlaender ECC on a caller-supplied tree decomposition. */
class BodlaenderFixedTreewidthIndependentSet final : public IndependentSet {
 public:
    /** Prepare to compute a maximum independent set on the supplied tree decomposition. */
    BodlaenderFixedTreewidthIndependentSet(
        const NetworKit::Graph &graph, const TreeDecomposition &decomposition)
        : IndependentSet(graph), decomposition(decomposition) {}
    /** Compute a maximum independent set. */
    void run() override;

 private:
    TreeDecomposition decomposition;
};
}  // namespace Koala
