#pragma once

#include "dominating_set/DominatingSet.hpp"

namespace Koala {

/** Base class for dominating set algorithms that require a planar graph. */
class PlanarDominatingSet : public DominatingSet {
 public:
    using DominatingSet::DominatingSet;
};

}  // namespace Koala
