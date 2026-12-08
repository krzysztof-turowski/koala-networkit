#include "independent_set/PlanarIndependentSet.hpp"

namespace Koala {

static BakerLayerLayout getLayerLayout(double epsilon, NetworKit::count n) {
    const auto k = BakerLayerLayout::parameter(epsilon, n, 1);
    return {k + 1, k, 0, 0, 1};
}

void BakerPlanarIndependentSet::run() {
    independentSet = solve(getLayerLayout(getEpsilon(), G.numberOfNodes()));
    hasRun = true;
}

void BodlaenderPlanarIndependentSet::run() {
    hasRun = false;
    independentSet = solve(getLayerLayout(getEpsilon(), G.numberOfNodes()));
    hasRun = true;
}

}  // namespace Koala
