#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <utility>
#include <vector>

#include "techniques/BakerKOuterplanarGraphScheme.hpp"

namespace Koala {

struct BakerPlanarApproximationStatistics {
    NetworKit::count parameter = 0, promisedOuterplanarity = 0;
    NetworKit::count maximumSubproblemOuterplanarity = 0;
    std::size_t residueCandidates = 0, exactSubproblems = 0;
};

/**
 * Baker's shifted level partitions for unit-cost vertex-set problems (Section 2 and A.1).
 * Maximization deletes a residue. Minimum vertex cover duplicates the cut level.
 * A minimization adapter providing setRequiredVertices(mask) solves a core with
 * one neighboring level on either side, as required for distance-one domination.
 * All strip solves inherit the input rotation and their outer-face vertex sets.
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
        auto layers = BakerDetail::layer(G);
        auto depth = layers.outerplanarity();
        if (!depth) return {};
        constexpr long double excess = has_core_obligations ? 2 : 1;
        const auto n = G.numberOfNodes();
        const auto rounded = std::ceil(excess / epsilon);
        NetworKit::count k = rounded >= n ? n : static_cast<NetworKit::count>(rounded);
        // A reciprocal just above an integer may round down to it. Check the
        // direction with a single rounding of k * epsilon - excess.
        if (k < n && std::fma(static_cast<long double>(k), epsilon, -excess) < 0) ++k;
        const bool maximize = Problem{}.isMaximization();
        const auto shifts = maximize ? k + 1 : k;
        statistics.parameter = k;
        statistics.promisedOuterplanarity = has_core_obligations ? k + 2 : (maximize ? k : k + 1);
        std::vector<std::vector<NetworKit::node>> rows(depth + 1);
        for (auto u : G.nodeRange()) rows[layers.levels[u]].push_back(u);
        std::vector<NetworKit::node> local(G.upperNodeIdBound(), NetworKit::none);
        Solution best;
        for (NetworKit::count offset = 0; offset < shifts; ++offset) {
            std::vector<bool> selected(G.upperNodeIdBound());
            NetworKit::count start = 1;
            if constexpr (has_core_obligations) {
                // Partition the obligations into disjoint cores. An optimum
                // restricted to a core and its two neighboring levels serves
                // that core. Across k shifts each optimum vertex occurs in
                // at most k cores and two extra strips, giving 1 + 2/k.
                auto last = std::min(offset + 1, depth);
                while (start <= depth) {
                    strip(start, last, layers, rows, local, selected);
                    start = last + 1;
                    last = std::min(last + k, depth);
                }
            } else {
                // Delete cut levels for maximization. For vertex cover each cut
                // belongs to both adjacent strips, accounting for the 1/k excess.
                for (auto cut = offset + 1; cut <= depth; cut += shifts) {
                    auto end = maximize ? cut - 1 : cut;
                    if (start <= end && (maximize || start < end))
                        strip(start, end, layers, rows, local, selected);
                    start = maximize ? cut + 1 : cut;
                }
                if (start < depth || (start == depth && (maximize || depth == 1)))
                    strip(start, depth, layers, rows, local, selected);
            }
            Solution candidate;
            for (auto u : G.nodeRange()) {
                if (selected[u]) candidate.insert(candidate.end(), u);
            }
            if (offset == 0 || (maximize ? candidate.size() > best.size()
                                         : candidate.size() < best.size()))
                best = std::move(candidate);
            ++statistics.residueCandidates;
        }
        return best;
    }

 private:
    static constexpr bool has_core_obligations =
        (requires(Problem p) { p.setRequiredVertices(std::vector<bool>{}); });
    const NetworKit::Graph &G;
    double epsilon;
    BakerPlanarApproximationStatistics statistics;

    void strip(
        NetworKit::count first, NetworKit::count last, const BakerForest &layers,
        const std::vector<std::vector<NetworKit::node>> &rows,
        std::vector<NetworKit::node> &local, std::vector<bool> &selected) {
        using NetworKit::node;
        std::vector<node> global;
        auto low = first, high = last;
        if constexpr (has_core_obligations) {
            if (low > 1) --low;
            if (high + 1 < rows.size()) ++high;
        }
        for (auto i = low; i <= high; ++i) {
            for (auto u : rows[i]) {
                local[u] = global.size();
                global.push_back(u);
            }
        }
        NetworKit::Graph sub(global.size());
        BakerPlaneEmbedding embedding;
        embedding.rotation.resize(global.size());
        for (auto u : global) {
            auto a = local[u];
            for (auto v : layers.embedding.rotation[u]) {
                auto b = local[v];
                if (b == NetworKit::none) continue;
                embedding.rotation[a].push_back(b);
                if (a < b) sub.addEdge(a, b);
            }
            G.forNeighborsOf(
                u, [&](node v) {
                    if (u == v) sub.addEdge(a, a);
                });
        }
        // The global list is ordered by layer. The first unvisited vertex in
        // each induced component lies on its inherited outermost level.
        std::vector<bool> visited(global.size());
        std::vector<node> outer;
        for (auto a : sub.nodeRange()) {
            if (visited[a]) continue;
            auto level = layers.levels[global[a]];
            std::vector<node> work{a};
            visited[a] = true;
            while (!work.empty()) {
                auto x = work.back();
                work.pop_back();
                if (layers.levels[global[x]] == level) outer.push_back(x);
                for (auto y : embedding.rotation[x]) {
                    if (visited[y]) continue;
                    visited[y] = true;
                    work.push_back(y);
                }
            }
        }
        auto exact = [&] {
            if constexpr (has_core_obligations) {
                std::vector<bool> required;
                required.reserve(global.size());
                for (auto u : global)
                    required.push_back(first <= layers.levels[u] && layers.levels[u] <= last);
                Problem problem;
                problem.setRequiredVertices(std::move(required));
                return ExactScheme<Problem>(std::move(problem));
            } else {
                return ExactScheme<Problem>();
            }
        }();
        for (auto a : exact.solve(sub, embedding, outer)) selected[global[a]] = true;
        auto w = exact.getBakerForest().outerplanarity();
        if (w > statistics.promisedOuterplanarity)
            throw std::logic_error("Baker strip exceeds its promised depth");
        statistics.maximumSubproblemOuterplanarity =
            std::max(statistics.maximumSubproblemOuterplanarity, w);
        ++statistics.exactSubproblems;
        for (auto u : global) local[u] = NetworKit::none;
    }
};

}  // namespace Koala
