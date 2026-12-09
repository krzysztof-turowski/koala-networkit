#include "dominating_set/PlanarDominatingSet.hpp"

namespace Koala {

BakerPlanarDominatingSet::BakerPlanarDominatingSet(const NetworKit::Graph &graph, double epsilon)
    : PlanarDominatingSet(graph),
      BakerPlanarApproximationScheme(this->graph, epsilon) {}

void BakerPlanarDominatingSet::run() {
    hasRun = false;
    dominating_set = solve();
    hasRun = true;
}

BodlaenderPlanarDominatingSet::BodlaenderPlanarDominatingSet(
    const NetworKit::Graph &graph, double epsilon)
    : PlanarDominatingSet(graph),
      BakerPlanarApproximationScheme(this->graph, epsilon) {}

void BodlaenderPlanarDominatingSet::run() {
    hasRun = false;
    dominating_set = solve();
    hasRun = true;
}

}  // namespace Koala
