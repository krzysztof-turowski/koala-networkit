#include <gtest/gtest.h>

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <type_traits>
#include <vector>

#include "dominating_set/planar/BakerDominatingSet.hpp"
#include "independent_set/planar/BakerIndependentSet.hpp"
#include "vertex_cover/planar/BakerVertexCover.hpp"

namespace Koala {

enum class Objective { independent, cover, dominating };

static std::size_t power(std::size_t base, std::size_t exponent) {
    std::size_t total = 1;
    while (exponent--) total *= base;
    return total;
}

// Construct a whole table from the definition of a solution on an explicit
// slice. Repeated positions refer to the same vertex in this graph. Before
// adjust identifies x and y, we represent the two occurrences as separate nodes.
static BakerSliceTable<std::int64_t> enumerate(
    const NetworKit::Graph &g, const BakerSliceBoundary &boundary, Objective objective,
    const std::vector<bool> &required, std::int64_t infeasible) {
    const bool domination = objective == Objective::dominating;
    const auto radix = domination ? 3u : 2u;
    BakerSliceTable<std::int64_t> table(
        boundary, power(radix, boundary.left.size()), infeasible, 0, 0);
    std::vector<bool> on_boundary(g.upperNodeIdBound());
    for (std::size_t i = 0; i < boundary.size(); ++i) on_boundary[boundary[i]] = true;
    std::vector<std::size_t> state(g.upperNodeIdBound());
    const auto assignments = power(radix, g.numberOfNodes());
    for (std::size_t code = 0; code < assignments; ++code) {
        auto digits = code;
        std::int64_t value = 0;
        for (auto u : g.nodeRange()) {
            state[u] = digits % radix;
            digits /= radix;
            value += state[u] == (domination ? 0u : 1u);
        }
        bool valid = true;
        if (domination) {
            for (auto u : g.nodeRange()) {
                // Pending makes no promise on the boundary. Interior vertices
                // have to be dominated when required, whatever their label.
                if (state[u] == 0 || (!required.empty() && !required[u])
                    || (on_boundary[u] && state[u] == 2)) continue;
                bool witnessed = false;
                for (auto v : g.neighborRange(u)) witnessed |= state[v] == 0;
                if (!witnessed) valid = false;
            }
        } else {
            auto forbidden = objective == Objective::independent ? 1u : 0u;
            for (auto [u, v] : g.edgeRange())
                if (state[u] == forbidden && state[v] == forbidden) valid = false;
        }
        if (!valid) continue;
        std::size_t key = 0;
        for (std::size_t i = 0; i < boundary.size(); ++i) key = radix * key + state[boundary[i]];
        auto& best = table.entries[key].value;
        best = objective == Objective::independent ? std::max(best, value) : std::min(best, value);
    }
    return table;
}

static void expect_values(
    const BakerSliceTable<std::int64_t> &actual, const BakerSliceTable<std::int64_t> &expected) {
    ASSERT_EQ(actual.entries.size(), expected.entries.size());
    for (std::size_t i = 0; i < actual.entries.size(); ++i)
        ASSERT_EQ(actual.entries[i].value, expected.entries[i].value) << "entry " << i;
}

template <class Problem>
static void check_operations(
    const Problem &problem, Objective objective,
    const std::vector<bool> &required = {}) {
    const auto& ops = bakerSliceOperations(problem);
    const auto undef = problem.infeasibleValue();
    const auto radix = problem.stateCount();
    for (bool same : {false, true}) {
        NetworKit::node y = same ? 0 : 1;
        for (unsigned pattern = 0; pattern < 16; ++pattern) {
            SCOPED_TRACE(testing::Message() << "same heads " << same << ", edges " << pattern);
            NetworKit::Graph cut(5);
            cut.removeNode(3);
            if (same) cut.removeNode(1);
            if (pattern & 1) cut.addEdge(0, y);
            if (pattern & 2) cut.addEdge(0, 2);
            if (!same && (pattern & 4)) cut.addEdge(y, 2);
            if (pattern & 8) cut.addEdge(2, 4);
            cut.addEdge(4, 4);
            BakerSliceBoundary boundary{{0, 2, 4}, {y, 2, 4}};
            BakerSliceTable<std::int64_t> created(boundary, power(radix, 3), undef, 0, 0);
            ops.create(PlanarGraphTools::PlanarEdgeIndex(cut), created);
            expect_values(created, enumerate(cut, boundary, objective, required, undef));

            NetworKit::Graph child(5);
            child.addEdge(0, 2);
            child.addEdge(1, 3);
            child.addEdge(2, 4);
            child.addEdge(3, 4);
            // Vertex 4 is interior. The child's two top occurrences are still distinct.
            auto input = enumerate(child, {{0, 2}, {1, 3}}, objective, required, undef);
            NetworKit::Graph adjusted_graph(5);
            if (same) adjusted_graph.removeNode(1);
            for (auto [u, v] : child.edgeRange())
                adjusted_graph.addEdge(u == 1 ? y : u, v == 1 ? y : v);
            if (pattern & 1) adjusted_graph.addEdge(0, y);
            BakerSliceBoundary adjusted_boundary{{0, 2}, {y, 3}};
            // The input entries distinguish occurrences, but their labels name
            // vertices of the original graph, including x == y.
            input.boundary = adjusted_boundary;
            BakerSliceTable<std::int64_t> adjusted(adjusted_boundary, input.side, undef, 0, 0);
            ops.adjust(PlanarGraphTools::PlanarEdgeIndex(adjusted_graph), input, adjusted);
            expect_values(
                adjusted, enumerate(
                    adjusted_graph, adjusted_boundary, objective, required, undef));
            for (std::size_t key = 0; key < adjusted.entries.size(); ++key) {
                const auto& entry = adjusted.entries[key];
                if (entry.value == undef) continue;
                auto top = (key / adjusted.side) / (adjusted.side / radix);
                ASSERT_LT(entry.first, input.entries.size());
                EXPECT_EQ(
                    input.entries[entry.first].value,
                    entry.value + (same && problem.isSelectedState(top)));
            }

            // Extend a slice whose boundary occurrences are still distinct.
            // A spoke to a repeated label reaches both occurrences. Each can
            // independently carry a domination certificate on the lower cut.
            auto z = adjusted_graph.addNode();
            if (pattern & 2) adjusted_graph.addEdge(z, 0);
            if ((pattern & 4) && !adjusted_graph.hasEdge(z, y)) adjusted_graph.addEdge(z, y);
            if (pattern & 8) adjusted_graph.addEdge(z, z);
            NetworKit::Graph extended_graph = child;
            extended_graph.addNode();
            if (adjusted_graph.hasEdge(z, 0)) extended_graph.addEdge(z, 0);
            if (adjusted_graph.hasEdge(z, y)) extended_graph.addEdge(z, 1);
            if (pattern & 8) extended_graph.addEdge(z, z);
            BakerSliceTable<std::int64_t> extended(
                {{z, 0, 2}, {z, y, 3}}, radix * input.side, undef, 0, 0);
            ops.extend(PlanarGraphTools::PlanarEdgeIndex(adjusted_graph), input, extended);
            expect_values(
                extended, enumerate(
                    extended_graph, {{z, 0, 2}, {z, 1, 3}}, objective, required, undef));
            for (std::size_t key = 0; key < extended.entries.size(); ++key) {
                const auto& entry = extended.entries[key];
                if (entry.value == undef) continue;
                auto top = (key / extended.side) / input.side;
                ASSERT_LT(entry.first, input.entries.size());
                EXPECT_EQ(
                    input.entries[entry.first].value,
                    entry.value - problem.isSelectedState(top));
            }
        }
    }
}

TEST(BakerExactSchemeTest, ConstructorOwnsSnapshotAcrossExplicitSolves) {
    NetworKit::Graph graph(2);
    graph.addEdge(0, 1);
    BakerKOuterplanarGraphScheme<BakerVertexCover> solver(graph);
    static_assert(!std::is_copy_constructible_v<decltype(solver)>);
    static_assert(!std::is_move_constructible_v<decltype(solver)>);
    static_assert(!std::is_copy_assignable_v<decltype(solver)>);
    static_assert(!std::is_move_assignable_v<decltype(solver)>);

    graph.removeEdge(0, 1);
    EXPECT_EQ(solver.solve().size(), 1u);
    EXPECT_TRUE(solver.solve(graph).empty());
    EXPECT_EQ(solver.solve().size(), 1u);

    BakerKOuterplanarGraphScheme<BakerIndependentSet> from_temporary(
        NetworKit::Graph(2), BakerIndependentSet{});
    EXPECT_EQ(from_temporary.solve().size(), 2u);
}

TEST(BakerSliceTablesTest, BinaryMembership) {
    check_operations(BakerIndependentSet{}, Objective::independent);
    check_operations(BakerVertexCover{}, Objective::cover);
}

TEST(BakerSliceTablesTest, DominationCertificates) {
    BakerDominatingSet problem;
    check_operations(problem, Objective::dominating);
    std::vector<bool> required{false, false, true, true, true, false};
    problem.setRequiredVertices(required);
    check_operations(problem, Objective::dominating, required);
}

TEST(BakerSliceTablesTest, ExtensionCanCertifyEitherOccurrenceOfAnOldHead) {
    NetworKit::Graph graph(2);
    graph.addEdge(0, 1);
    PlanarGraphTools::PlanarEdgeIndex original_edges(graph);
    BakerDominatingSet problem;
    const auto& ops = bakerSliceOperations(problem);
    BakerSliceTable<std::int64_t> child({{0}, {0}}, 3, problem.infeasibleValue(), 0, 0);
    ops.create(original_edges, child);
    BakerSliceTable<std::int64_t> extended({{1, 0}, {1, 0}}, 9, child.infeasible, 0, 0);
    ops.extend(original_edges, child, extended);

    // Selecting 1 supplies a witness for either occurrence of 0. Both
    // occurrences were pending in the child, where 0 had no neighbor.
    for (auto left : {problem.CERTIFIED, problem.PENDING}) {
        for (auto right : {problem.CERTIFIED, problem.PENDING}) {
            const auto& entry = extended.entries[left * extended.side + right];
            EXPECT_EQ(entry.value, 1);
            EXPECT_EQ(entry.first, problem.PENDING *child.side + problem.PENDING);
        }
    }
}

// A separately defined adapter still receives the full boundary at each operation.
TEST(BakerSliceTablesTest, CustomFullBoundaryAdapter) {
    struct CustomProblem : BakerIndependentSet {
        mutable NetworKit::count evaluations = 0;
        std::optional<Value> directValue(
            const PlanarGraphTools::PlanarEdgeIndex &original_edges,
            const BakerSliceBoundary &boundary,
            const std::vector<std::size_t> &states) const {
            ++evaluations;
            return BakerIndependentSet::directValue(original_edges, boundary, states);
        }
    };
    CustomProblem problem;
    check_operations(problem, Objective::independent);
    EXPECT_GT(problem.evaluations, 0u);
}
}  // namespace Koala
