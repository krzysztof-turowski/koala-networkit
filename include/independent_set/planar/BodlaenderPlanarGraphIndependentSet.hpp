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
    BodlaenderPlanarGraphIndependentSet(const NetworKit::Graph &graph, double epsilon)
        : PlanarIndependentSet(graph), BakerPlanarApproximationScheme(graph, epsilon) {}
    void run() override;
};
}  // namespace Koala
