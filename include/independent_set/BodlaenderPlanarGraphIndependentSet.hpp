#pragma once

#include "independent_set/BodlaenderIndependentSet.hpp"
#include "independent_set/IndependentSet.hpp"
#include "techniques/BakerPlanarApproximationScheme.hpp"
#include "techniques/BodlaenderFixedTreewidthScheme.hpp"

namespace Koala {
/** Baker shifting with Katsikarelis decomposition and Bodlaender ECC exact band solves. */
class BodlaenderPlanarGraphIndependentSet final
    : public IndependentSet,
      public BakerPlanarApproximationScheme<
          BodlaenderFixedTreewidthScheme, BodlaenderIndependentSet> {
 public:
    BodlaenderPlanarGraphIndependentSet(const NetworKit::Graph &graph, double epsilon)
        : IndependentSet(graph), BakerPlanarApproximationScheme(graph, epsilon) {}
    void run() override;
};
}  // namespace Koala
