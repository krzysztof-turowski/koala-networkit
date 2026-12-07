#pragma once

#include "dominating_set/DominatingSet.hpp"

namespace Koala {

/** Base class for dominating set algorithms that require a planar graph. */
class PlanarDominatingSet : public DominatingSet {
 public:
    /** Construct the algorithm for the supplied undirected planar graph. */
    using DominatingSet::DominatingSet;
};

}  // namespace Koala
