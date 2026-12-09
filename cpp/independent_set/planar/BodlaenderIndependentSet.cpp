#include "independent_set/FixedTreewidthIndependentSet.hpp"

#include "independent_set/planar/BodlaenderIndependentSet.hpp"
#include "techniques/bodlaender/BodlaenderFixedTreewidthScheme.hpp"

namespace Koala {

BakerLayerLayout BodlaenderIndependentSet::getLayerLayout(double epsilon, NetworKit::count n) {
    const auto k = BakerLayerLayout::parameter(epsilon, n, 1);
    return {k + 1, k, 0, 0, 1};
}

void BodlaenderFixedTreewidthIndependentSet::run() {
    hasRun = false;
    BodlaenderFixedTreewidthScheme<BodlaenderIndependentSet> solver;
    independentSet = solver.solve(graph, decomposition);
    hasRun = true;
}

}  // namespace Koala
