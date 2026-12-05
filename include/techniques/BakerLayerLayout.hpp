#pragma once

#include <cmath>

#include <networkit/Globals.hpp>

namespace Koala {

/** Periodic cores of retained levels and the extra levels included in each band. */
struct BakerLayerLayout {
    NetworKit::count period, coreWidth, leftHalo, rightHalo, shiftStride = 1;

    static NetworKit::count parameter(double epsilon, NetworKit::count n, unsigned excess) {
        const auto numerator = static_cast<long double>(excess);
        const auto rounded = std::ceil(numerator / epsilon);
        auto k = rounded >= n ? n : static_cast<NetworKit::count>(rounded);
        // A reciprocal just above an integer may round down to it.
        if (k < n && std::fma(static_cast<long double>(k), epsilon, -numerator) < 0) ++k;
        return k;
    }

    static BakerLayerLayout dominatingSet(double epsilon, NetworKit::count n) {
        const auto k = parameter(epsilon, n, 2);
        return {k, k, 1, 1, k % 2 == 0 ? 2u : 1u};
    }

    static BakerLayerLayout independentSet(double epsilon, NetworKit::count n) {
        const auto k = parameter(epsilon, n, 1);
        return {k + 1, k, 0, 0, 1};
    }

    static BakerLayerLayout vertexCover(double epsilon, NetworKit::count n) {
        const auto k = parameter(epsilon, n, 1);
        return {k, k, 0, 1, 1};
    }
};

}  // namespace Koala
