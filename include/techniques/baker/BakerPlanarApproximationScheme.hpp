#pragma once

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>
#include <vector>

#include <networkit/Globals.hpp>

#include "graph/PlanarGraphTools.hpp"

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

/**
 * Baker's shifted level partitions for unit-cost vertex-set problems (Section 2 and A.1).
 * Each problem supplies its periodic core and halo widths. Strip solves inherit
 * the input rotation and an oriented exterior incidence in each connected component.
 */
template <template <class> class ExactScheme, class Problem>
class BakerPlanarApproximationScheme {
 public:
    using Solution = typename Problem::Solution;
    double getEpsilon() const { return epsilon; }

 protected:
    BakerPlanarApproximationScheme(const NetworKit::Graph &graph, double epsilon)
        : G(graph), epsilon(epsilon) {
        if (!std::isfinite(epsilon) || epsilon <= 0)
            throw std::invalid_argument("Baker epsilon must be positive and finite");
    }

    Solution solve() {
        auto layers = PlanarGraphTools::computeLayers(G);
        auto depth = layers.outerplanarity();
        if (!depth) return {};
        const auto layout = Problem::getLayerLayout(epsilon, G.numberOfNodes());
        std::vector<std::vector<NetworKit::node>> rows(depth + 1);
        for (auto u : G.nodeRange()) rows[layers.levels[u]].push_back(u);
        std::vector<NetworKit::node> local(G.upperNodeIdBound(), NetworKit::none);
        const bool maximize = Problem{}.isMaximization();
        Solution best;
        for (NetworKit::count offset = 0; offset < layout.period; offset += layout.shiftStride) {
            auto candidate = solveShift(offset, layout, layers, rows, local);
            if (offset == 0 || (maximize ? candidate.size() > best.size()
                                         : candidate.size() < best.size()))
                best = std::move(candidate);
            // At the vertex-count cap the first core contains the entire graph.
            if (layout.coreWidth == G.numberOfNodes()) break;
        }
        return best;
    }

 private:
    struct Band {
        NetworKit::count coreFirst, coreLast, low, high;
    };

    const NetworKit::Graph &G;
    double epsilon;

    static std::vector<Band> computeLayerBands(
        NetworKit::count offset, const BakerLayerLayout &layout, NetworKit::count depth) {
        std::vector<Band> bands;
        auto append = [&](NetworKit::count first, NetworKit::count last) {
            bands.push_back(
                {first, last, first - std::min(first - 1, layout.leftHalo),
                 last + std::min(depth - last, layout.rightHalo)});
        };
        // In zero-based levels cores start at offset + j * period. The last part
        // of the j = -1 core can reach level 1 in the forest's one-based numbering.
        const auto gap = layout.period - layout.coreWidth;
        if (offset > gap) append(1, std::min(depth, offset - gap));
        for (NetworKit::count first = 1 + offset; first <= depth; first += layout.period) {
            append(first, first + std::min(depth - first, layout.coreWidth - 1));
            if (depth - first < layout.period) break;
        }
        return bands;
    }

    Solution solveShift(
        NetworKit::count offset, const BakerLayerLayout &layout,
        const PlanarGraphTools::PlanarLayers &layers,
        const std::vector<std::vector<NetworKit::node>> &rows,
        std::vector<NetworKit::node> &local) {
        std::vector<bool> selected(G.upperNodeIdBound());
        for (const auto &band : computeLayerBands(offset, layout, layers.outerplanarity())) {
            auto component = decompose(band, layers, rows, local);
            auto solution = solveComponent(component, band, layers);
            mergeSolutions(solution, component.global, selected);
        }
        Solution candidate;
        for (auto u : G.nodeRange())
            if (selected[u]) candidate.insert(candidate.end(), u);
        return candidate;
    }

    PlanarGraphTools::EmbeddedSubgraph decompose(
        const Band &band, const PlanarGraphTools::PlanarLayers &layers,
        const std::vector<std::vector<NetworKit::node>> &rows,
        std::vector<NetworKit::node> &local) const {
        std::vector<NetworKit::node> global;
        for (auto i = band.low; i <= band.high; ++i) {
            for (auto u : rows[i]) {
                global.push_back(u);
            }
        }
        return PlanarGraphTools::restrictEmbedding(G, layers, std::move(global), local);
    }

    // The exact scheme handles all connected components in this embedded band.
    auto solveComponent(
        PlanarGraphTools::EmbeddedSubgraph &component, const Band &band,
        const PlanarGraphTools::PlanarLayers &layers) {
        auto exact = [&] {
            if constexpr (requires(Problem p) { p.setRequiredVertices(std::vector<bool>{}); }) {
                std::vector<bool> required;
                required.reserve(component.global.size());
                for (auto u : component.global)
                    required.push_back(
                        band.coreFirst <= layers.levels[u] && layers.levels[u] <= band.coreLast);
                Problem problem;
                problem.setRequiredVertices(std::move(required));
                return ExactScheme<Problem>(std::move(problem));
            } else {
                return ExactScheme<Problem>();
            }
        }();
        auto solution = exact.solve(component.graph, component.embedding);
        if (exact.getOuterplanarity() > band.high - band.low + 1)
            throw std::logic_error("Baker strip exceeds its promised depth");
        return solution;
    }

    static void mergeSolutions(
        const auto &solution, const std::vector<NetworKit::node> &global,
        std::vector<bool> &selected) {
        for (auto a : solution) selected[global[a]] = true;
    }
};

}  // namespace Koala
