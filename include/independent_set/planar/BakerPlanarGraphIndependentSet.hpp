#pragma once

#include <networkit/graph/AdjListGraph.hpp>

#include "independent_set/PlanarIndependentSet.hpp"
#include "independent_set/planar/BakerIndependentSet.hpp"
#include "techniques/baker/BakerKOuterplanarGraphScheme.hpp"
#include "techniques/baker/BakerPlanarApproximationScheme.hpp"

namespace Koala {

/**
 * Baker PTAS for maximum independent set on planar graphs.
 */
class BakerPlanarGraphIndependentSet final
    : public PlanarIndependentSet,
      public BakerPlanarApproximationScheme<
          BakerKOuterplanarGraphScheme, BakerIndependentSet> {
 public:
    /** Prepare the planar independent set approximation for positive finite epsilon. */
    BakerPlanarGraphIndependentSet(
        const NetworKit::Graph &graph, double epsilon)
        : PlanarIndependentSet(graph),
          BakerPlanarApproximationScheme<
              BakerKOuterplanarGraphScheme, BakerIndependentSet>(
                  graph, epsilon) {}

    /**
     * Compute a Baker planar approximation.
     */
    void run() override;
};

}  // namespace Koala
