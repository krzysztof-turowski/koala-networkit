#include "independent_set/KOuterplanarIndependentSet.hpp"

namespace Koala {

void BakerKOuterplanarIndependentSet::run() {
    independentSet =
        BakerKOuterplanarScheme<BakerIndependentSet>::solve(graph);
    hasRun = true;
}

}  // namespace Koala
