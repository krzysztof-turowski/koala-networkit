#include "independent_set/planar/BodlaenderIndependentSet.hpp"

#include "independent_set/planar/BodlaenderFixedTreewidthIndependentSet.hpp"
#include "techniques/bodlaender/BodlaenderFixedTreewidthScheme.hpp"

namespace Koala {

void BodlaenderFixedTreewidthIndependentSet::run() {
    hasRun = false;
    BodlaenderFixedTreewidthScheme<BodlaenderIndependentSet> solver;
    independentSet = solver.solve(*graph, decomposition);
    hasRun = true;
}

}  // namespace Koala
