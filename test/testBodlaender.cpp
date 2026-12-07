#include <gtest/gtest.h>

#include <bit>

#include <array>
#include <tuple>
#include <type_traits>
#include <utility>
#include <vector>

#include "dominating_set/planar/BakerPlanarGraphDominatingSet.hpp"
#include "dominating_set/planar/BodlaenderFixedTreewidthDominatingSet.hpp"
#include "dominating_set/planar/BodlaenderPlanarGraphDominatingSet.hpp"
#include "independent_set/planar/BakerPlanarGraphIndependentSet.hpp"
#include "independent_set/planar/BodlaenderFixedTreewidthIndependentSet.hpp"
#include "independent_set/planar/BodlaenderPlanarGraphIndependentSet.hpp"
#include "vertex_cover/planar/BakerPlanarGraphVertexCover.hpp"
#include "vertex_cover/planar/BodlaenderFixedTreewidthVertexCover.hpp"
#include "vertex_cover/planar/BodlaenderPlanarGraphVertexCover.hpp"

namespace Koala {

struct Parity {
    using Value = bool;
    bool identity() const { return false; }
    bool combine(bool a, bool b) const { return a != b; }
};

struct ColoredEdges {
    using VertexLabel = int;
    using EdgeLabel = int;
    using ConstraintMonoids = std::tuple<BooleanAndMonoid, Parity>;
    using ConstraintValues = std::tuple<bool, bool>;
    using ObjectiveMonoid = CardinalityMonoid<true>;
    using Solution = std::vector<NetworKit::node>;

    void prepare(const NetworKit::Graph&) {}
    std::array<int, 2> vertexLabels(NetworKit::node) const { return {0, 1}; }
    std::array<int, 2> edgeLabels(NetworKit::node, NetworKit::node) const { return {0, 1}; }
    ConstraintValues evaluateConstraints(
        NetworKit::node, NetworKit::node, int x, int y, int z) const {
        return {x != y || !z, z};
    }
    NetworKit::count evaluateObjective(
        NetworKit::node u, NetworKit::node v, int, int, int z) const {
        return z * (1 + u + v);
    }
    bool accepts(const ConstraintValues &c) const { return c == ConstraintValues{true, true}; }
};

struct NoConstraints : ColoredEdges {
    using ConstraintMonoids = std::tuple<>;
    using ConstraintValues = std::tuple<>;
    ConstraintValues evaluateConstraints(
        NetworKit::node, NetworKit::node, int, int, int) const { return {}; }
    bool accepts(ConstraintValues) const { return true; }
};

TEST(Bodlaender, ImmutableEdgeLabelsAndMultipleConstraintValues) {
    NetworKit::Graph graph(5);
    graph.addEdge(0, 1);
    graph.addEdge(0, 2);
    graph.addEdge(1, 2);
    graph.addEdge(0, 3);
    graph.addEdge(1, 3);
    graph.addEdge(0, 4);
    graph.addEdge(0, 0);
    TreeDecomposition td({{0, 1}, {0, 1, 2}, {0, 1, 3}, {0, 1, 4}}, {0, 0, 0, 0});
    BodlaenderFixedTreewidthScheme<ColoredEdges> solver;
    auto result = solver.solveECC(graph, td);
    NetworKit::count best = 0;
    for (unsigned vertices = 0; vertices < 32; ++vertices) {
        for (unsigned edges = 0; edges < (1u << result.edges.size()); ++edges) {
            if (!(std::popcount(edges) % 2)) continue;
            NetworKit::count sum = 0;
            bool valid = true;
            for (NetworKit::edgeid e = 0; e < result.edges.size(); ++e) {
                if (!(edges & (1u << e))) continue;
                auto [u, v] = result.edges[e];
                valid &= ((vertices >> u) ^ (vertices >> v)) & 1;
                sum += 1 + u + v;
            }
            if (valid) best = std::max(best, sum);
        }
    }
    // Re-number the star of bags to change both the root and the child order.
    for (auto order : {std::array{3, 0, 2, 1}, std::array{1, 2, 3, 0}}) {
        std::vector<TreeDecomposition::Bag> bags;
        std::array<TreeDecomposition::BagId, 4> new_id{};
        for (auto old : order) {
            new_id[old] = bags.size();
            bags.push_back(td.getBag(old));
        }
        auto root = new_id[1];
        std::vector<TreeDecomposition::BagId> parents(bags.size(), new_id[0]);
        parents[new_id[0]] = parents[root] = root;
        TreeDecomposition rerooted(std::move(bags), std::move(parents));
        auto other = solver.solveECC(graph, rerooted);
        EXPECT_EQ(other.objective, best);
        EXPECT_EQ(other.constraints, result.constraints);
    }
    EXPECT_EQ(result.objective, best);
    EXPECT_EQ(result.constraints, (ColoredEdges::ConstraintValues{true, true}));
    NetworKit::count sum = 0, count = 0;
    for (NetworKit::edgeid e = 0; e < result.edges.size(); ++e) {
        if (!*result.edgeLabels[e]) continue;
        auto [u, v] = result.edges[e];
        EXPECT_NE(result.vertexLabels[u], result.vertexLabels[v]);
        sum += 1 + u + v;
        ++count;
    }
    EXPECT_EQ(sum, best);
    EXPECT_EQ(count % 2, 1u);
    EXPECT_THROW(solver.getOuterplanarity(), std::runtime_error);
    NetworKit::Graph empty;
    TreeDecomposition empty_td;
    EXPECT_THROW(solver.solveECC(empty, empty_td), std::runtime_error);
    EXPECT_THROW(solver.getTreeDecomposition(), std::runtime_error);
    BodlaenderFixedTreewidthScheme<NoConstraints> unconstrained;
    EXPECT_EQ(unconstrained.solveECC(empty, empty_td).objective, 0u);
    auto all = unconstrained.solveECC(graph, td);
    for (auto z : all.edgeLabels) EXPECT_EQ(z, 1);
    EXPECT_THROW(
        checkedECCProduct(std::numeric_limits<std::size_t>::max(), 2), std::length_error);
}

struct Optima { NetworKit::count independent, cover, dominating; };

static Optima brute_force(const NetworKit::Graph &graph, const std::vector<bool> &required = {}) {
    Optima optimum{0, graph.numberOfNodes(), graph.numberOfNodes()};
    for (unsigned mask = 0; mask < (1u << graph.upperNodeIdBound()); ++mask) {
        NetworKit::count size = 0;
        bool independent = true, cover = true, dominating = true;
        auto selected = [&](NetworKit::node v) { return (mask >> v) & 1; };
        for (auto v : graph.nodeRange()) {
            size += selected(v);
            bool dominated = selected(v);
            for (auto u : graph.neighborRange(v)) dominated |= selected(u);
            dominating &= dominated || (!required.empty() && !required[v]);
        }
        for (auto [u, v] : graph.edgeRange()) {
            independent &= !(selected(u) && selected(v));
            cover &= selected(u) || selected(v);
        }
        if (independent) optimum.independent = std::max(optimum.independent, size);
        if (cover) optimum.cover = std::min(optimum.cover, size);
        if (dominating) optimum.dominating = std::min(optimum.dominating, size);
    }
    return optimum;
}

TEST(Bodlaender, ExactPublicAlgorithmsAgainstEveryFourVertexSimpleGraph) {
    TreeDecomposition td({{0, 1, 2, 3}}, {0});
    for (unsigned edges = 0; edges < 64; ++edges) {
        NetworKit::Graph graph(4);
        unsigned i = 0;
        for (NetworKit::node u = 0; u < 4; ++u)
            for (NetworKit::node v = u + 1; v < 4; ++v)
                if (edges & (1u << i++)) graph.addEdge(u, v);
        if (edges & 1) graph.addEdge(2, 2);
        auto opt = brute_force(graph);
        BodlaenderFixedTreewidthIndependentSet independent(graph, td);
        BodlaenderFixedTreewidthVertexCover cover(graph, td);
        BodlaenderFixedTreewidthDominatingSet dom(graph, td);
        independent.run();
        cover.run();
        dom.run();
        independent.check();
        cover.check();
        dom.check();
        EXPECT_EQ(independent.getIndependentSet().size(), opt.independent);
        EXPECT_EQ(cover.getVertexCover().size(), opt.cover);
        EXPECT_EQ(dom.getDominatingSet().size(), opt.dominating);
        EXPECT_EQ(opt.cover + opt.independent, 4u);
    }
}

TEST(Bodlaender, RequiredCoresIsolatesAndHighDegreeCertificates) {
    NetworKit::Graph graph(32);
    std::vector<TreeDecomposition::Bag> bags{{0}};
    for (NetworKit::node v = 1; v < 30; ++v) {
        graph.addEdge(0, v);
        bags.push_back({0, v});
    }
    graph.removeNode(30);
    bags.push_back({31});
    std::vector<TreeDecomposition::BagId> parents(bags.size(), 0);
    TreeDecomposition td(std::move(bags), std::move(parents));
    std::vector<bool> required(32, true);
    required[0] = false;
    BodlaenderDominatingSet policy;
    policy.setRequiredVertices(required);
    BodlaenderFixedTreewidthScheme<BodlaenderDominatingSet> solver(policy);
    EXPECT_EQ(solver.solve(graph, td), (std::set<NetworKit::node>{0, 31}));
    auto result = solver.solveECC(graph, solver.getTreeDecomposition());
    EXPECT_EQ(result.objective, 1u);
    for (NetworKit::node u = 0; u < 30; ++u) EXPECT_EQ(result.vertexLabels[u], 0u);
    required.assign(32, false);
    policy.setRequiredVertices(required);
    EXPECT_TRUE(BodlaenderFixedTreewidthScheme(policy).solve(graph, td).empty());
    policy.setRequiredVertices({true});
    EXPECT_THROW(BodlaenderFixedTreewidthScheme(policy).solve(graph, td), std::invalid_argument);
}

TEST(Bodlaender, EveryCoreMaskOnSparseGraphWithLoops) {
    NetworKit::Graph graph(7);
    graph.removeNode(3);
    graph.addEdge(0, 1);
    graph.addEdge(1, 2);
    graph.addEdge(1, 4);
    graph.addEdge(4, 4);
    graph.addEdge(5, 5);
    TreeDecomposition td({{1}, {1, 0}, {1, 2}, {1, 4}, {5, 6}}, {0, 0, 0, 0, 0});
    for (unsigned mask = 0; mask < 128; ++mask) {
        std::vector<bool> required(7);
        for (auto u : graph.nodeRange()) required[u] = (mask >> u) & 1;
        BodlaenderDominatingSet problem;
        problem.setRequiredVertices(required);
        BodlaenderFixedTreewidthScheme solver(problem);
        auto result = solver.solveECC(graph, td);
        NetworKit::count size = 0;
        for (auto u : graph.nodeRange()) {
            auto x = *result.vertexLabels[u];
            if (x == u) {
                ++size;
            } else if (x == NetworKit::none) {
                EXPECT_FALSE(required[u]);
            } else {
                EXPECT_TRUE(graph.hasEdge(u, x));
                EXPECT_EQ(result.vertexLabels[x], x);
            }
        }
        EXPECT_EQ(size, result.objective + required[6]);
        EXPECT_EQ(size, brute_force(graph, required).dominating);
    }
}

struct EmptyDomain : NoConstraints {
    std::vector<int> vertexLabels(NetworKit::node) const { return {}; }
};

TEST(Bodlaender, EmptyDomainsAndIndexOverflow) {
    NetworKit::Graph graph(1);
    TreeDecomposition td({{0}}, {0});
    BodlaenderFixedTreewidthScheme<EmptyDomain> infeasible;
    EXPECT_THROW(infeasible.solveECC(graph, td), std::runtime_error);
    NetworKit::Graph large(std::numeric_limits<std::size_t>::digits);
    std::vector<NetworKit::node> all;
    for (auto v : large.nodeRange()) all.push_back(v);
    TreeDecomposition wide({all}, {0});
    BodlaenderFixedTreewidthScheme<NoConstraints> solver;
    EXPECT_THROW(solver.solveECC(large, wide), std::length_error);
    EXPECT_THROW(solver.getTreeDecomposition(), std::runtime_error);
}

TEST(Bodlaender, NonplanarInputAndDeepTree) {
    NetworKit::Graph graph(6);
    for (NetworKit::node u = 0; u < 3; ++u)
        for (NetworKit::node v = 3; v < 6; ++v) graph.addEdge(u, v);
    std::vector<TreeDecomposition::Bag> bags{{0, 1, 2, 3}, {0, 1, 2, 4}, {0, 1, 2, 5}};
    std::vector<TreeDecomposition::BagId> parents{0, 0, 0};
    for (TreeDecomposition::BagId i = 2; i < 2048; ++i) {
        parents.push_back(i);
        bags.emplace_back();
    }
    TreeDecomposition td(std::move(bags), std::move(parents));
    BodlaenderFixedTreewidthIndependentSet exact(graph, td);
    exact.run();
    EXPECT_EQ(exact.getIndependentSet().size(), 3u);
    BodlaenderPlanarGraphIndependentSet planar(graph, 1.0);
    EXPECT_THROW(planar.run(), std::invalid_argument);
}

template <class Algorithm, class Getter>
static void check_planar_graph_snapshot(Getter get_solution) {
    static_assert(!std::is_copy_constructible_v<Algorithm>);
    static_assert(!std::is_move_constructible_v<Algorithm>);
    static_assert(!std::is_copy_assignable_v<Algorithm>);
    static_assert(!std::is_move_assignable_v<Algorithm>);

    NetworKit::Graph graph(2);
    graph.addEdge(0, 1);
    Algorithm algorithm(graph, 1.0);
    graph.removeEdge(0, 1);
    algorithm.run();
    ASSERT_EQ((algorithm.*get_solution)().size(), 1u);
    algorithm.check();
}

TEST(PlanarApproximation, SolveAndCheckUseTheConstructorSnapshot) {
    check_planar_graph_snapshot<BakerPlanarGraphIndependentSet>(&IndependentSet::getIndependentSet);
    check_planar_graph_snapshot<BodlaenderPlanarGraphIndependentSet>(
        &IndependentSet::getIndependentSet);
    check_planar_graph_snapshot<BakerPlanarGraphDominatingSet>(&DominatingSet::getDominatingSet);
    check_planar_graph_snapshot<BodlaenderPlanarGraphDominatingSet>(
        &DominatingSet::getDominatingSet);
    check_planar_graph_snapshot<BakerPlanarGraphVertexCover>(&VertexCover::getVertexCover);
    check_planar_graph_snapshot<BodlaenderPlanarGraphVertexCover>(&VertexCover::getVertexCover);

    BodlaenderPlanarGraphIndependentSet from_temporary(NetworKit::Graph(2), 1.0);
    from_temporary.run();
    EXPECT_EQ(from_temporary.getIndependentSet().size(), 2u);
    from_temporary.check();
}

TEST(Bodlaender, PlanarApproximationGuarantees) {
    NetworKit::Graph graph(11);
    for (NetworKit::node v = 1; v <= 6; ++v) {
        graph.addEdge(0, v);
        graph.addEdge(v, 1 + v % 6);
    }
    graph.addEdge(8, 8);
    graph.removeNode(7);
    auto opt = brute_force(graph);
    for (double epsilon : {0.01, 0.8, 1.0, 1.5, 2.0}) {
        BodlaenderPlanarGraphIndependentSet independent(graph, epsilon);
        BodlaenderPlanarGraphVertexCover cover(graph, epsilon);
        BodlaenderPlanarGraphDominatingSet dom(graph, epsilon);
        independent.run();
        independent.check();
        cover.run();
        cover.check();
        dom.run();
        dom.check();
        auto k = BakerLayerLayout::parameter(epsilon, graph.numberOfNodes(), 1);
        EXPECT_GE((k + 1) * independent.getIndependentSet().size(), k * opt.independent);
        EXPECT_LE(cover.getVertexCover().size(), (1 + epsilon) * opt.cover);
        EXPECT_LE(dom.getDominatingSet().size(), (1 + epsilon) * opt.dominating);
    }
    EXPECT_THROW(BodlaenderPlanarGraphVertexCover(graph, 0), std::invalid_argument);
}
}  // namespace Koala
