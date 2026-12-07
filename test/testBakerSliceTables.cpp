#include <gtest/gtest.h>

#include <algorithm>
#include <cstddef>
#include <cstdint>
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
        if (best == infeasible
            || (objective == Objective::independent ? value > best : value < best))
            best = value;
    }
    return table;
}

static void expect_values(
    const BakerSliceTable<std::int64_t> &actual, const BakerSliceTable<std::int64_t> &expected) {
    ASSERT_EQ(actual.entries.size(), expected.entries.size());
    for (std::size_t i = 0; i < actual.entries.size(); ++i)
        ASSERT_EQ(actual.entries[i].value, expected.entries[i].value) << "entry " << i;
}

static void check_operations(
    const auto &problem, const auto &ops, Objective objective,
    const std::vector<bool> &required = {}) {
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

TEST(BakerBoundaryPathTest, PrependingPreservesTheSharedSuffix) {
    for (const auto& root : {BakerBoundaryPath{}, BakerBoundaryPath::sharedRoot()}) {
        const auto suffix = root.prepend(3);
        const auto it = suffix.begin();
        const auto left = suffix.prepend(1);
        const auto right = suffix.prepend(2);

        EXPECT_TRUE(root.empty());
        EXPECT_TRUE(suffix.hasTail(root));
        EXPECT_TRUE(left.hasTail(suffix));
        EXPECT_TRUE(right.hasTail(suffix));
        EXPECT_EQ(*it, 3u);
        EXPECT_EQ(left.nodes(), (std::vector<NetworKit::node>{1, 3}));
        EXPECT_EQ(right.nodes(), (std::vector<NetworKit::node>{2, 3}));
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
    const BakerIndependentSet independent_set;
    const BakerVertexCover cover;
    check_operations(independent_set, independent_set, Objective::independent);
    check_operations(cover, cover, Objective::cover);
}

// Exercise the generic full-boundary operations with the binary problem transitions.
template <class Problem>
struct FullBoundaryProblem {
    using Value = typename Problem::Value;
    using Solution = typename Problem::Solution;

    NetworKit::count& evaluations;
    Problem problem{};

    NetworKit::count stateCount() const { return problem.stateCount(); }
    Value infeasibleValue() const { return -1; }
    bool isInfeasible(Value value) const { return value == infeasibleValue(); }
    bool better(Value candidate, Value current) const {
        EXPECT_FALSE(isInfeasible(candidate));
        EXPECT_FALSE(isInfeasible(current));
        return problem.better(candidate, current);
    }
    bool isSelectedState(std::size_t state) const { return problem.isSelectedState(state); }
    auto directValue(
        const auto &edges, const BakerSliceBoundary &boundary, const auto &states) const {
        ++evaluations;
        return problem.directValue(edges, boundary, states);
    }
    NetworKit::count adjustmentCount() const { return problem.adjustmentCount(); }
    bool adjustInputStates(
        const auto &edges, const BakerSliceBoundary &boundary, NetworKit::node x, NetworKit::node y,
        const auto &states, std::size_t transition, auto &source) const {
        return problem.adjustInputStates(edges, boundary, x, y, states, transition, source);
    }
    auto adjustValue(
        Value value, NetworKit::node x, NetworKit::node y, const auto &states) const {
        return problem.adjustValue(value, x, y, states);
    }
    bool extendInputStates(
        const auto &edges, NetworKit::node z, const BakerSliceBoundary &boundary,
        const auto &states, auto &source) const {
        return problem.extendInputStates(edges, z, boundary, states, source);
    }
    auto extendValue(Value value, NetworKit::node z, std::size_t state) const {
        return problem.extendValue(value, z, state);
    }
    bool canContract(NetworKit::node v, std::size_t state) const {
        return problem.canContract(v, state);
    }
    bool mergeInputStates(
        NetworKit::node x, NetworKit::node y, NetworKit::node z, std::size_t left,
        std::size_t middle, std::size_t right, std::size_t &ll, std::size_t &lm,
        std::size_t &rm, std::size_t &rr) const {
        return problem.mergeInputStates(x, y, z, left, middle, right, ll, lm, rm, rr);
    }
    bool canonicalMergeOutputStates(
        NetworKit::node x, NetworKit::node y, std::size_t l, std::size_t r,
        std::size_t &left, std::size_t &right) const {
        return problem.canonicalMergeOutputStates(x, y, l, r, left, right);
    }
    auto mergeValue(
        Value left, Value right, const auto &middle, const auto &states) const {
        return problem.mergeValue(left, right, middle, states);
    }
    bool isFinalAssignment(const BakerSliceBoundary &boundary, const auto &states) const {
        return problem.isFinalAssignment(boundary, states);
    }
};

TEST(BakerSliceTablesTest, MinimizationWithNegativeInfeasibleValue) {
    NetworKit::count evaluations = 0;
    FullBoundaryProblem<BakerVertexCover> problem{evaluations};
    check_operations(problem, BakerSliceOperations(problem), Objective::cover);

    NetworKit::Graph triangle(3);
    triangle.addEdge(0, 1);
    triangle.addEdge(1, 2);
    triangle.addEdge(2, 0);
    evaluations = 0;
    BakerKOuterplanarGraphScheme<decltype(problem)> solver(problem);
    const auto solution = solver.solve(triangle);
    EXPECT_EQ(solution.size(), 2u);
    EXPECT_GT(evaluations, 0u);
}

TEST(BakerSliceTablesTest, CustomFullBoundaryAdapter) {
    NetworKit::count evaluations = 0;
    FullBoundaryProblem<BakerIndependentSet> problem{evaluations};
    check_operations(problem, BakerSliceOperations(problem), Objective::independent);
    EXPECT_GT(evaluations, 0u);
}

TEST(BakerSliceTablesTest, DominationCertificates) {
    BakerDominatingSet problem;
    check_operations(problem, problem, Objective::dominating);
    std::vector<bool> required{false, false, true, true, true, false};
    problem.setRequiredVertices(required);
    check_operations(problem, problem, Objective::dominating, required);
}

TEST(BakerSliceTablesTest, ExtensionCanCertifyEitherOccurrenceOfAnOldHead) {
    NetworKit::Graph graph(2);
    graph.addEdge(0, 1);
    PlanarGraphTools::PlanarEdgeIndex original_edges(graph);
    BakerDominatingSet problem;
    BakerSliceTable<std::int64_t> child({{0}, {0}}, 3, problem.infeasibleValue(), 0, 0);
    problem.create(original_edges, child);
    BakerSliceTable<std::int64_t> extended({{1, 0}, {1, 0}}, 9, child.infeasible, 0, 0);
    problem.extend(original_edges, child, extended);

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

}  // namespace Koala
