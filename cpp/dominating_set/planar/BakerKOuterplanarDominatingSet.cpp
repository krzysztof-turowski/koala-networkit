#include "dominating_set/KOuterplanarDominatingSet.hpp"

namespace Koala {

void BakerKOuterplanarDominatingSet::run() {
    hasRun = false;
    dominating_set =
        BakerKOuterplanarScheme<BakerDominatingSet>::solve(graph);
    hasRun = true;
}

}  // namespace Koala
