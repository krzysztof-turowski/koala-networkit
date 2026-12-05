#pragma once

#include "dominating_set/BodlaenderDominatingSet.hpp"
#include "dominating_set/DominatingSet.hpp"
#include "techniques/BakerPlanarApproximationScheme.hpp"
#include "techniques/BodlaenderFixedTreewidthScheme.hpp"

namespace Koala {
/** Baker shifting with Katsikarelis decomposition and Bodlaender ECC exact band solves. */
class BodlaenderPlanarGraphDominatingSet final
    : public DominatingSet,
      public BakerPlanarApproximationScheme<
          BodlaenderFixedTreewidthScheme, BodlaenderDominatingSet> {
 public:
    BodlaenderPlanarGraphDominatingSet(NetworKit::Graph &graph, double epsilon)
        : DominatingSet(graph), BakerPlanarApproximationScheme(graph, epsilon) {}
    void run() override;
};
}  // namespace Koala
