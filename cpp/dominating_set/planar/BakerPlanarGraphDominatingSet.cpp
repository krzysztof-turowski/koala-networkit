#include "dominating_set/planar/BakerPlanarGraphDominatingSet.hpp"

#include "dominating_set/planar/BodlaenderPlanarGraphDominatingSet.hpp"

namespace Koala {

static BakerLayerLayout getLayerLayout(double epsilon, NetworKit::count n) {
    const auto k = BakerLayerLayout::parameter(epsilon, n, 2);
    return {k, k, 1, 1, k % 2 == 0 ? 2u : 1u};
}

void BakerPlanarGraphDominatingSet::run() {
    dominating_set = solve(getLayerLayout(getEpsilon(), G.numberOfNodes()));
    hasRun = true;
}

void BodlaenderPlanarGraphDominatingSet::run() {
    hasRun = false;
    dominating_set = solve(getLayerLayout(getEpsilon(), G.numberOfNodes()));
    hasRun = true;
}

}  // namespace Koala
