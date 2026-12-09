#include "independent_set/PlanarIndependentSet.hpp"

namespace Koala {

BakerPlanarIndependentSet::BakerPlanarIndependentSet(const NetworKit::Graph &graph, double epsilon)
    : PlanarIndependentSet(graph),
      BakerPlanarApproximationScheme(this->graph, epsilon) {}

void BakerPlanarIndependentSet::run() {
    hasRun = false;
    independentSet = solve();
    hasRun = true;
}

BodlaenderPlanarIndependentSet::BodlaenderPlanarIndependentSet(
    const NetworKit::Graph &graph, double epsilon)
    : PlanarIndependentSet(graph),
      BakerPlanarApproximationScheme(this->graph, epsilon) {}

void BodlaenderPlanarIndependentSet::run() {
    hasRun = false;
    independentSet = solve();
    hasRun = true;
}

}  // namespace Koala
