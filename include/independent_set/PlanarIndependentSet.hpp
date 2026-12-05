#pragma once

#include "independent_set/IndependentSet.hpp"

namespace Koala {

/** Base class for independent set algorithms that require a planar graph. */
class PlanarIndependentSet : public IndependentSet {
 public:
    using IndependentSet::IndependentSet;
};

}  // namespace Koala
