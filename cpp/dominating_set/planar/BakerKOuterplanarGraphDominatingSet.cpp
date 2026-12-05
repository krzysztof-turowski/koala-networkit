#include "dominating_set/planar/BakerKOuterplanarGraphDominatingSet.hpp"

namespace Koala {

void BakerKOuterplanarGraphDominatingSet::run() {
    dominating_set =
        BakerKOuterplanarGraphScheme<BakerDominatingSet>::solve(*graph);
    hasRun = true;
}

}  // namespace Koala
