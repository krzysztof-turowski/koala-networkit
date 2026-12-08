#pragma once

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>
#include <vector>

#include <networkit/Globals.hpp>

#include "graph/PlanarGraphTools.hpp"

namespace Koala {

/**
 * Periodic bands of consecutive peeling levels for one shifting scheme.
 *
 * A core of coreWidth levels starts every period levels. A band includes up to leftHalo
 * preceding and rightHalo following levels. Shift offsets start at zero and advance by
 * shiftStride (one by default). At either end of the embedding the band is clipped.
 */
struct BakerLayerLayout {
    NetworKit::count period, coreWidth, leftHalo, rightHalo, shiftStride = 1;

    /**
     * Choose the number of core levels from the approximation tolerance.
     *
     * @param epsilon Positive, finite tolerance.
     * @param n Number of input vertices.
     * @param excess Overlap allowance in the shift average.
     * @return \f$\min(n,\lceil\mathrm{excess}/\varepsilon\rceil)\f$.
     */
    static NetworKit::count parameter(double epsilon, NetworKit::count n, NetworKit::count excess) {
        const auto numerator = static_cast<long double>(excess);
        const auto rounded = std::ceil(numerator / epsilon);
        auto k = rounded >= n ? n : static_cast<NetworKit::count>(rounded);
        // A reciprocal just above an integer may round down to it.
        if (k < n && std::fma(static_cast<long double>(k), epsilon, -numerator) < 0) ++k;
        return k;
    }
};

/**
 * Baker's planar shifting scheme for unit-cost vertex-set problems (Section 2 and Appendix A1).
 *
 * For each shift, solve the induced bands with their inherited rotations and exterior faces.
 * Merge the selected original vertices and keep the best cardinality across shifts. A core
 * covering every level makes the first shift exact. The scheme borrows the caller's graph
 * and has a fixed address.
 *
 * @tparam ExactScheme Exact solver template accepting a problem adapter and an embedded band.
 * @tparam Problem Supplies static getLayerLayout(epsilon, n), the solution type, optimization
 *        direction, and any core obligations.
 *
 * @see B. S. Baker, "Approximation Algorithms for NP-Complete Problems on Planar Graphs",
 *      Journal of the ACM, 1994.
 *      https://doi.org/10.1145/174644.174650
 */
template <template <class> class ExactScheme, class Problem>
class BakerPlanarApproximationScheme {
 public:
    /**
     * @return The approximation tolerance.
     */
    double getEpsilon() const { return epsilon; }

 protected:
    const NetworKit::Graph& G;

    /** Bind the graph and set the approximation tolerance. */
    BakerPlanarApproximationScheme(const NetworKit::Graph &graph, double epsilon)
        : G(graph), epsilon(epsilon) {
        if (!std::isfinite(epsilon) || epsilon <= 0)
            throw std::invalid_argument("Epsilon must be positive and finite");
    }
    BakerPlanarApproximationScheme(const NetworKit::Graph&&, double) = delete;

    /**
     * Solve the shifted bands.
     *
     * @return The best union of band solutions, in original vertex IDs.
     */
    typename Problem::Solution solve() {
        auto layers = PlanarGraphTools::computeLayers(G);
        auto depth = layers.outerplanarity();
        if (!depth) return {};
        const auto layout = Problem::getLayerLayout(epsilon, G.numberOfNodes());
        std::vector<std::vector<NetworKit::node>> rows(depth + 1);
        for (auto u : G.nodeRange()) rows[layers.levels[u]].push_back(u);
        std::vector<NetworKit::node> local(G.upperNodeIdBound(), NetworKit::none);
        const bool maximize = Problem{}.isMaximization();
        typename Problem::Solution best;
        for (NetworKit::count offset = 0; offset < layout.period; offset += layout.shiftStride) {
            auto candidate = solve_shift(offset, layout, layers, rows, local);
            if (offset == 0 || (maximize ? candidate.size() > best.size()
                                         : candidate.size() < best.size()))
                best = std::move(candidate);
            // Shift zero is exact when every layer belongs to its first core.
            if (layout.coreWidth >= depth) break;
        }
        return best;
    }

 private:
    BakerPlanarApproximationScheme(const BakerPlanarApproximationScheme&) = delete;
    BakerPlanarApproximationScheme(BakerPlanarApproximationScheme&&) = delete;
    BakerPlanarApproximationScheme& operator=(const BakerPlanarApproximationScheme&) = delete;
    BakerPlanarApproximationScheme& operator=(BakerPlanarApproximationScheme&&) = delete;

    struct Band {
        NetworKit::count core_first, core_last, low, high;
    };

    double epsilon;

    typename Problem::Solution solve_shift(
        NetworKit::count offset, const BakerLayerLayout &layout,
        const PlanarGraphTools::PlanarLayers &layers,
        const std::vector<std::vector<NetworKit::node>> &rows,
        std::vector<NetworKit::node> &local) {
        std::vector<bool> selected(G.upperNodeIdBound());
        for (const auto& band : compute_layer_bands(offset, layout, layers.outerplanarity())) {
            auto component = decompose(band, layers, rows, local);
            auto solution = solve_component(component, band, layers);
            merge_solutions(solution, component.global, selected);
        }
        typename Problem::Solution candidate;
        for (auto u : G.nodeRange())
            if (selected[u]) candidate.insert(candidate.end(), u);
        return candidate;
    }

    static std::vector<Band> compute_layer_bands(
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
    auto solve_component(
        PlanarGraphTools::EmbeddedSubgraph &component, const Band &band,
        const PlanarGraphTools::PlanarLayers &layers) {
        auto exact = [&] {
            if constexpr (requires(Problem p) { p.setRequiredVertices(std::vector<bool>{}); }) {
                std::vector<bool> required;
                required.reserve(component.global.size());
                for (auto u : component.global)
                    required.push_back(
                        band.core_first <= layers.levels[u] && layers.levels[u] <= band.core_last);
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

    static void merge_solutions(
        const auto &solution, const std::vector<NetworKit::node> &global,
        std::vector<bool> &selected) {
        for (auto a : solution) selected[global[a]] = true;
    }
};

}  // namespace Koala
