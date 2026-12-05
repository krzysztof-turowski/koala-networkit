#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <utility>
#include <vector>

#include "graph/PlanarGraphTools.hpp"
#include "techniques/BakerLayerLayout.hpp"

namespace Koala {

struct BakerPlanarApproximationStatistics {
    NetworKit::count parameter = 0, promisedOuterplanarity = 0;
    NetworKit::count maximumSubproblemOuterplanarity = 0;
    std::size_t residueCandidates = 0, exactSubproblems = 0;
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
    const BakerPlanarApproximationStatistics &getBakerApproximationStatistics() const {
        return statistics;
    }
    double getEpsilon() const { return epsilon; }

 protected:
    BakerPlanarApproximationScheme(const NetworKit::Graph &graph, double epsilon)
        : G(graph), epsilon(epsilon) {
        if (!std::isfinite(epsilon) || epsilon <= 0)
            throw std::invalid_argument("Baker epsilon must be positive and finite");
    }

    Solution solve() {
        statistics = {};
        auto layers = PlanarGraphTools::computeLayers(G);
        auto depth = layers.outerplanarity();
        if (!depth) return {};
        const auto layout = Problem::getLayerLayout(epsilon, G.numberOfNodes());
        statistics.parameter = layout.coreWidth;
        statistics.promisedOuterplanarity = layout.coreWidth + layout.leftHalo + layout.rightHalo;
        Rows rows(depth + 1);
        for (auto u : G.nodeRange()) rows[layers.levels[u]].push_back(u);
        std::vector<node> local(G.upperNodeIdBound(), NetworKit::none);
        const bool maximize = Problem{}.isMaximization();
        Solution best;
        for (count offset = 0; offset < layout.period; offset += layout.shiftStride) {
            auto candidate = solveShift(offset, layout, layers, rows, local);
            if (offset == 0 || (maximize ? candidate.size() > best.size()
                                         : candidate.size() < best.size()))
                best = std::move(candidate);
            ++statistics.residueCandidates;
            // At the vertex-count cap the first core contains the entire graph.
            if (layout.coreWidth == G.numberOfNodes()) break;
        }
        return best;
    }

 private:
    using node = NetworKit::node;
    using count = NetworKit::count;
    using Rows = std::vector<std::vector<node>>;
    struct Band {
        count coreFirst, coreLast, low, high;
    };
    using EmbeddedBand = PlanarGraphTools::EmbeddedSubgraph;

    const NetworKit::Graph &G;
    double epsilon;
    BakerPlanarApproximationStatistics statistics;

    static std::vector<Band> computeLayerBands(
        count offset, const BakerLayerLayout &layout, count depth) {
        std::vector<Band> bands;
        auto append = [&](count first, count last) {
            bands.push_back(
                {first, last, first - std::min(first - 1, layout.leftHalo),
                 last + std::min(depth - last, layout.rightHalo)});
        };
        // In zero-based levels cores start at offset + j * period. The last part
        // of the j = -1 core can reach level 1 in the forest's one-based numbering.
        const auto gap = layout.period - layout.coreWidth;
        if (offset > gap) append(1, std::min(depth, offset - gap));
        for (count first = 1 + offset; first <= depth; first += layout.period) {
            append(first, first + std::min(depth - first, layout.coreWidth - 1));
            if (depth - first < layout.period) break;
        }
        return bands;
    }

    Solution solveShift(
        count offset, const BakerLayerLayout &layout, const PlanarGraphTools::PlanarLayers &layers,
        const Rows &rows, std::vector<node> &local) {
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

    EmbeddedBand decompose(
        const Band &band, const PlanarGraphTools::PlanarLayers &layers, const Rows &rows,
        std::vector<node> &local) const {
        std::vector<node> global;
        for (auto i = band.low; i <= band.high; ++i) {
            for (auto u : rows[i]) {
                global.push_back(u);
            }
        }
        return PlanarGraphTools::restrictEmbedding(G, layers, std::move(global), local);
    }

    // The exact scheme handles all connected components in this embedded band.
    auto solveComponent(
        EmbeddedBand &component, const Band &band, const PlanarGraphTools::PlanarLayers &layers) {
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
        auto w = exact.getOuterplanarity();
        if (w > statistics.promisedOuterplanarity)
            throw std::logic_error("Baker strip exceeds its promised depth");
        statistics.maximumSubproblemOuterplanarity =
            std::max(statistics.maximumSubproblemOuterplanarity, w);
        ++statistics.exactSubproblems;
        return solution;
    }

    static void mergeSolutions(
        const auto &solution, const std::vector<node> &global, std::vector<bool> &selected) {
        for (auto a : solution) selected[global[a]] = true;
    }
};

}  // namespace Koala
