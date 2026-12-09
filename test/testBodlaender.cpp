#include <gtest/gtest.h>

#include <algorithm>
#include <limits>
#include <set>
#include <utility>
#include <vector>

#include "dominating_set/FixedTreewidthDominatingSet.hpp"
#include "dominating_set/PlanarDominatingSet.hpp"
#include "independent_set/FixedTreewidthIndependentSet.hpp"
#include "independent_set/PlanarIndependentSet.hpp"
#include "vertex_cover/FixedTreewidthVertexCover.hpp"
#include "vertex_cover/PlanarVertexCover.hpp"

namespace Koala {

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
    EXPECT_THROW(solver.getOuterplanarity(), std::runtime_error);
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
        const auto selected = solver.solve(graph, td);
        for (auto u : graph.nodeRange()) {
            if (!required[u] || selected.contains(u)) continue;
            bool dominated = false;
            for (auto v : graph.neighborRange(u)) dominated |= selected.contains(v);
            EXPECT_TRUE(dominated);
        }
        EXPECT_EQ(selected.size(), brute_force(graph, required).dominating);
    }
}

struct EmptyDomain : BodlaenderIndependentSet {
    std::vector<VertexLabel> vertexLabels(NetworKit::node) const { return {}; }
};

TEST(Bodlaender, EmptyDomainsAndIndexOverflow) {
    NetworKit::Graph graph(1);
    TreeDecomposition td({{0}}, {0});
    BodlaenderFixedTreewidthScheme<EmptyDomain> infeasible;
    EXPECT_THROW(infeasible.solve(graph, td), std::runtime_error);
    NetworKit::Graph large(std::numeric_limits<std::size_t>::digits);
    std::vector<NetworKit::node> all;
    for (auto v : large.nodeRange()) {
        all.push_back(v);
        if (v > 0) large.addEdge(v - 1, v);
    }
    TreeDecomposition wide({all}, {0});
    BodlaenderFixedTreewidthScheme<BodlaenderIndependentSet> solver;
    EXPECT_THROW(solver.solve(large, wide), std::length_error);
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
    BodlaenderPlanarIndependentSet planar(graph, 1.0);
    EXPECT_THROW(planar.run(), std::invalid_argument);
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
        BodlaenderPlanarIndependentSet independent(graph, epsilon);
        BodlaenderPlanarVertexCover cover(graph, epsilon);
        BodlaenderPlanarDominatingSet dom(graph, epsilon);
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
    EXPECT_THROW(BodlaenderPlanarVertexCover(graph, 0), std::invalid_argument);
}
}  // namespace Koala
