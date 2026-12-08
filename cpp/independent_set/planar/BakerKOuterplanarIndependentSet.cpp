#include "independent_set/KOuterplanarIndependentSet.hpp"

namespace Koala {

void BakerKOuterplanarIndependentSet::run() {
    hasRun = false;
    independentSet = BakerKOuterplanarScheme<BakerIndependentSet>::solve(graph);
    hasRun = true;
}

}  // namespace Koala
