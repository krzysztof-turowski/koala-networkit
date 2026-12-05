#include "independent_set/planar/BakerKOuterplanarGraphIndependentSet.hpp"

namespace Koala {

void BakerKOuterplanarGraphIndependentSet::run() {
    independentSet =
        BakerKOuterplanarGraphScheme<BakerIndependentSet>::solve(*graph);
    hasRun = true;
}

}  // namespace Koala
