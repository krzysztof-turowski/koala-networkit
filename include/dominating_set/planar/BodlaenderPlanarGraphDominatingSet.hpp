#pragma once

#include "dominating_set/PlanarDominatingSet.hpp"
#include "dominating_set/planar/BodlaenderDominatingSet.hpp"
#include "techniques/baker/BakerPlanarApproximationScheme.hpp"
#include "techniques/bodlaender/BodlaenderFixedTreewidthScheme.hpp"

namespace Koala {
/** Baker shifting with Bodlaender ECC solving each band on its tree decomposition. */
class BodlaenderPlanarGraphDominatingSet final
    : public PlanarDominatingSet,
      public BakerPlanarApproximationScheme<
          BodlaenderFixedTreewidthScheme, BodlaenderDominatingSet> {
 public:
    BodlaenderPlanarGraphDominatingSet(NetworKit::Graph &graph, double epsilon)
        : PlanarDominatingSet(graph), BakerPlanarApproximationScheme(graph, epsilon) {}
    void run() override;
};
}  // namespace Koala
