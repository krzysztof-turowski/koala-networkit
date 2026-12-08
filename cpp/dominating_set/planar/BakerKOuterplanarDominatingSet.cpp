#include "dominating_set/KOuterplanarDominatingSet.hpp"

namespace Koala {

void BakerKOuterplanarDominatingSet::run() {
    dominating_set =
        BakerKOuterplanarScheme<BakerDominatingSet>::solve(graph);
    hasRun = true;
}

}  // namespace Koala
