#pragma once

#include <networkit/graph/AdjListGraph.hpp>

#include "independent_set/BakerIndependentSet.hpp"
#include "independent_set/IndependentSet.hpp"
#include "techniques/BakerKOuterplanarGraphScheme.hpp"
#include "techniques/BakerPlanarApproximationScheme.hpp"

namespace Koala {

/**
 * Baker PTAS for maximum independent set on planar graphs.
 */
class BakerPlanarGraphIndependentSet final
    : public IndependentSet,
      public BakerPlanarApproximationScheme<BakerKOuterplanarGraphScheme, BakerIndependentSet> {
 public:
    /** Borrow the input graph and set the approximation tolerance epsilon. */
    BakerPlanarGraphIndependentSet(const NetworKit::Graph &graph, double epsilon)
        : IndependentSet(graph),
          BakerPlanarApproximationScheme<BakerKOuterplanarGraphScheme, BakerIndependentSet>(
              graph, epsilon) {}

    /** Prevent borrowing a temporary graph. */
    BakerPlanarGraphIndependentSet(const NetworKit::Graph&&, double) = delete;

    /**
     * Compute a Baker planar approximation.
     */
    void run() override;
};

}  // namespace Koala
