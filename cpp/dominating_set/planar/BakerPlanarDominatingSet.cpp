#include "dominating_set/PlanarDominatingSet.hpp"

namespace Koala {

static BakerLayerLayout getLayerLayout(double epsilon, NetworKit::count n) {
    const auto k = BakerLayerLayout::parameter(epsilon, n, 2);
    return {k, k, 1, 1, k % 2 == 0 ? 2u : 1u};
}

void BakerPlanarDominatingSet::run() {
    dominating_set = solve(getLayerLayout(getEpsilon(), G.numberOfNodes()));
    hasRun = true;
}

void BodlaenderPlanarDominatingSet::run() {
    hasRun = false;
    dominating_set = solve(getLayerLayout(getEpsilon(), G.numberOfNodes()));
    hasRun = true;
}

}  // namespace Koala
