#include "independent_set/BodlaenderIndependentSet.hpp"

#include "independent_set/BodlaenderFixedTreeWidthIndependentSet.hpp"
#include "independent_set/BodlaenderPlanarGraphIndependentSet.hpp"

namespace Koala {

void BodlaenderFixedTreeWidthIndependentSet::run() {
    hasRun = false;
    BodlaenderFixedTreeWidthScheme<BodlaenderIndependentSet> solver;
    independentSet = solver.solve(*graph, decomposition);
    hasRun = true;
}

void BodlaenderPlanarGraphIndependentSet::run() {
    hasRun = false;
    independentSet = solve();
    hasRun = true;
}
}  // namespace Koala
