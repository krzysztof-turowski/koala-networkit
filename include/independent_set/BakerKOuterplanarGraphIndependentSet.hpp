#pragma once

#include <networkit/graph/AdjListGraph.hpp>

#include "independent_set/BakerIndependentSet.hpp"
#include "independent_set/IndependentSet.hpp"
#include "techniques/BakerKOuterplanarGraphScheme.hpp"

namespace Koala {

/**
 * Exact maximum independent set algorithm for k-outerplanar graphs.
 *
 * The planar embedding, levels, fake triangulation edges, Baker forest, and
 * boundary-state dynamic program are constructed when run() is called.
 */
class BakerKOuterplanarGraphIndependentSet final
    : public IndependentSet,
      public BakerKOuterplanarGraphScheme<BakerIndependentSet> {
 public:
    /** Borrow the input graph for the exact independent-set computation. */
    explicit BakerKOuterplanarGraphIndependentSet(const NetworKit::Graph &graph)
        : IndependentSet(graph), BakerKOuterplanarGraphScheme<BakerIndependentSet>() {}

    /** Prevent borrowing a temporary graph. */
    BakerKOuterplanarGraphIndependentSet(const NetworKit::Graph&&) = delete;

    /**
     * Compute a maximum independent set.
     */
    void run() override;
};

}  // namespace Koala
