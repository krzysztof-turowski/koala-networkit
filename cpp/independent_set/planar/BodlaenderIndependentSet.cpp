#include "independent_set/planar/BodlaenderIndependentSet.hpp"

#include "independent_set/planar/BodlaenderFixedTreewidthIndependentSet.hpp"
#include "independent_set/planar/BodlaenderPlanarGraphIndependentSet.hpp"

namespace Koala {

void BodlaenderFixedTreewidthIndependentSet::run() {
    hasRun = false;
    BodlaenderFixedTreewidthScheme<BodlaenderIndependentSet> solver;
    independentSet = solver.solve(*graph, decomposition);
    hasRun = true;
}

void BodlaenderPlanarGraphIndependentSet::run() {
    hasRun = false;
    independentSet = solve();
    hasRun = true;
}
}  // namespace Koala
