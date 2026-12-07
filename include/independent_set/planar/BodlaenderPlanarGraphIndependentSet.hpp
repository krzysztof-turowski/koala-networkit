#pragma once

#include "independent_set/PlanarIndependentSet.hpp"
#include "independent_set/planar/BodlaenderIndependentSet.hpp"
#include "techniques/baker/BakerPlanarApproximationScheme.hpp"
#include "techniques/bodlaender/BodlaenderFixedTreewidthScheme.hpp"

namespace Koala {
/** Baker shifting with Bodlaender ECC solving each band on its tree decomposition. */
class BodlaenderPlanarGraphIndependentSet final
    : public PlanarIndependentSet,
      public BakerPlanarApproximationScheme<
          BodlaenderFixedTreewidthScheme, BodlaenderIndependentSet> {
 public:
    /** Prepare the planar independent set approximation for positive finite epsilon. */
    BodlaenderPlanarGraphIndependentSet(const NetworKit::Graph &graph, double epsilon)
        : PlanarIndependentSet(graph), BakerPlanarApproximationScheme(this->graph, epsilon) {}
    /** Compute an approximate independent set. */
    void run() override;
};
}  // namespace Koala
