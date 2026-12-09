#include "decomposition/KatsikarelisPlanarTreeDecomposition.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <utility>

#include "techniques/baker/BakerPlanarApproximationScheme.hpp"

namespace Koala {

// Exercise the planar template contract in a translation unit with neither exact solver.
struct SelectAll {
    using Solution = std::vector<NetworKit::node>;
    inline static NetworKit::count layout_calls = 0;
    bool isMaximization() const { return true; }
    static BakerLayerLayout getLayerLayout(double epsilon, NetworKit::count n) {
        ++layout_calls;
        EXPECT_EQ(epsilon, 1.0);
        EXPECT_EQ(n, 32u);
        return {2, 1, 0, 0};
    }
};
struct SelectAllOverlapping : SelectAll {
    static BakerLayerLayout getLayerLayout(double epsilon, NetworKit::count n) {
        const auto width = BakerLayerLayout::parameter(epsilon, n, 1);
        return {width, width, 0, 1};
    }
};
template <class Problem>
struct SelectAllExact {
    inline static NetworKit::count calls = 0;
    typename Problem::Solution solve(
        const NetworKit::Graph &graph, const PlanarGraphTools::PlaneEmbedding &embedding) {
        ++calls;
        auto layers = PlanarGraphTools::computeLayers(graph, embedding);
        h = layers.depth;
        typename Problem::Solution result;
        for (auto v : graph.nodeRange()) result.push_back(v);
        return result;
    }
    NetworKit::count getOuterplanarity() const { return h; }
    NetworKit::count h = 0;
};
template <class Problem>
class SelectAllApproximation : public BakerPlanarApproximationScheme<SelectAllExact, Problem> {
 public:
    SelectAllApproximation(const NetworKit::Graph &graph, double epsilon)
        : BakerPlanarApproximationScheme<SelectAllExact, Problem>(graph, epsilon) {}
    auto run() { return this->solve(); }
};

TEST(Treewidth, IndependentPlanarSolverContract) {
    NetworKit::Graph graph(33);
    graph.removeNode(7);
    SelectAll::layout_calls = 0;
    SelectAllApproximation<SelectAll> algorithm(graph, 1.0);
    EXPECT_EQ(SelectAll::layout_calls, 0u);
    auto result = algorithm.run();
    EXPECT_EQ(algorithm.run(), result);
    EXPECT_EQ(SelectAll::layout_calls, 2u);
    ASSERT_EQ(result.size(), 32u);
    EXPECT_EQ(result.back(), 32u);
    EXPECT_EQ(std::count(result.begin(), result.end(), 7u), 0);
}

TEST(Treewidth, FirstCoreSpanningAllLayersNeedsOneExactSolve) {
    NetworKit::Graph octahedron(6);
    for (NetworKit::node u = 0; u < 6; ++u)
        for (NetworKit::node v = u + 1; v < 6; ++v)
            if (u / 2 != v / 2) octahedron.addEdge(u, v);
    ASSERT_EQ(PlanarGraphTools::computeLayers(octahedron).depth, 2u);
    for (double epsilon : {0.5, 0.25}) {
        SelectAllApproximation<SelectAllOverlapping> algorithm(octahedron, epsilon);
        SelectAllExact<SelectAllOverlapping>::calls = 0;
        EXPECT_EQ(algorithm.run().size(), octahedron.numberOfNodes());
        EXPECT_EQ(SelectAllExact<SelectAllOverlapping>::calls, 1u);
    }
}

TEST(Treewidth, RestrictedEmbeddingPreservesWeightsAndLoops) {
    NetworKit::Graph graph(5, true);
    graph.removeNode(1);
    graph.addEdge(0, 2, 7.5);
    graph.addEdge(2, 3, 4);
    graph.addEdge(2, 2, -1.25);
    auto layers = PlanarGraphTools::computeLayers(graph);
    std::vector<NetworKit::node> local(graph.upperNodeIdBound(), NetworKit::none);
    auto band = PlanarGraphTools::restrictEmbedding(graph, layers, {2, 0, 4}, local);

    ASSERT_TRUE(band.graph.isWeighted());
    ASSERT_EQ(band.graph.numberOfEdges(), 2u);
    EXPECT_EQ(band.graph.weight(0, 1), 7.5);
    EXPECT_EQ(band.graph.weight(0, 0), -1.25);
    EXPECT_EQ(band.graph.degree(2), 0u);
    EXPECT_EQ(band.embedding.rotation[0], (std::vector<NetworKit::node>{1}));
    EXPECT_EQ(band.embedding.rotation[1], (std::vector<NetworKit::node>{0}));
}

TEST(Treewidth, ValidationAndOwnership) {
    NetworKit::Graph graph(4);
    graph.addEdge(0, 1);
    graph.addEdge(1, 2);
    graph.addEdge(2, 2);
    const std::vector<TreeDecomposition::Bag> bags{{1, 0, 1}, {2, 1}, {3}};
    EXPECT_FALSE(TreeDecomposition().isValid(graph));
    for (TreeDecomposition::BagId root = 0; root < bags.size(); ++root) {
        std::vector<TreeDecomposition::BagId> parents{root, 0, 0};
        parents[root] = root;
        TreeDecomposition td(bags, parents);
        EXPECT_EQ(td.getRoot(), root);
        EXPECT_EQ(td.width(), 1);
        EXPECT_EQ(td.getBag(0), (TreeDecomposition::Bag{0, 1}));
        ASSERT_TRUE(td.isValid(graph));
        const auto owners = td.vertexOwners(graph);
        std::vector<NetworKit::count> depth(bags.size(), bags.size());
        depth[root] = 0;
        for (auto i : td.getTopDownOrder()) {
            ASSERT_LT(depth[i], bags.size());
            for (auto child : td.getChildren(i)) {
                EXPECT_EQ(td.getParent(child), i);
                depth[child] = depth[i] + 1;
            }
        }
        for (auto [u, v] : graph.edgeRange()) {
            auto owner = td.edgeOwner(owners[u], owners[v]);
            const auto& bag = td.getBag(owner);
            EXPECT_TRUE(std::binary_search(bag.begin(), bag.end(), u));
            EXPECT_TRUE(std::binary_search(bag.begin(), bag.end(), v));
            if (owner != root) {
                const auto& parent = td.getBag(td.getParent(owner));
                EXPECT_FALSE(
                    std::binary_search(parent.begin(), parent.end(), u)
                    && std::binary_search(parent.begin(), parent.end(), v));
            }
        }
    }
    EXPECT_THROW(TreeDecomposition({}, {}), std::invalid_argument);
    EXPECT_THROW(TreeDecomposition(bags, {0, 0}), std::invalid_argument);
    EXPECT_THROW(TreeDecomposition(bags, {0, 1, 0}), std::invalid_argument);
    EXPECT_THROW(TreeDecomposition(bags, {1, 2, 0}), std::invalid_argument);
    EXPECT_THROW(TreeDecomposition(bags, {0, 2, 1}), std::invalid_argument);
    EXPECT_THROW(TreeDecomposition(bags, {0, 0, 3}), std::invalid_argument);
    EXPECT_FALSE(TreeDecomposition({{0, 1}, {1, 2}, {3}, {1}}, {0, 0, 0, 2}).isValid(graph));
    EXPECT_FALSE(TreeDecomposition({{0, 1}, {1, 2}, {3, 100}}, {0, 0, 0}).isValid(graph));
    graph.addEdge(0, 2);
    EXPECT_FALSE(TreeDecomposition(bags, {0, 0, 0}).isValid(graph));
}

TEST(Treewidth, EmptyAndLifecycle) {
    NetworKit::Graph graph;
    const auto embedding = PlanarGraphTools::computeEmbedding(graph);
    KatsikarelisPlanarTreeDecomposition algorithm(graph, embedding);
    Treewidth& base = algorithm;
    EXPECT_THROW(algorithm.getOuterplanarity(), std::runtime_error);
    EXPECT_THROW(base.getTreewidthSize(), std::runtime_error);
    base.run();
    base.check();
    EXPECT_EQ(algorithm.getOuterplanarity(), 0u);
    EXPECT_EQ(base.getTreewidthSize(), -1);
    auto decomposition = std::move(base).getTreeDecomposition();
    EXPECT_EQ(decomposition.numberOfBags(), 1u);
    EXPECT_THROW(base.getTreeDecomposition(), std::runtime_error);
    base.run();
    base.check();

    NetworKit::Graph nonplanar(6);
    for (NetworKit::node u = 0; u < 3; ++u)
        for (NetworKit::node v = 3; v < 6; ++v) nonplanar.addEdge(u, v);
    PlanarGraphTools::PlaneEmbedding rotation;
    for (auto u : nonplanar.nodeRange()) {
        auto neighbors = nonplanar.neighborRange(u);
        rotation.rotation.emplace_back(neighbors.begin(), neighbors.end());
    }
    KatsikarelisPlanarTreeDecomposition invalid(nonplanar, rotation);
    EXPECT_THROW(invalid.run(), std::invalid_argument);
    EXPECT_THROW(invalid.getTreeDecomposition(), std::runtime_error);
    EXPECT_THROW(invalid.getOuterplanarity(), std::runtime_error);
}

// Vertex bags come first in the expanded graph's numbering. Each forest edge has a
// subdivision bag between its endpoints, even after the expanded vertices are contracted.
static void check_stripping_forest(
    const NetworKit::Graph &graph, const PlanarGraphTools::PlaneEmbedding &embedding,
    const TreeDecomposition &td, NetworKit::count k) {
    const auto n = graph.numberOfNodes();
    std::vector<std::vector<NetworKit::node>> forest(n);
    NetworKit::count forest_edges = 0;
    for (TreeDecomposition::BagId i = n; i < td.numberOfBags(); ++i) {
        if (i == td.getRoot()) continue;  // Empty connector for disconnected graphs.
        ++forest_edges;
        auto a = td.getParent(i);
        ASSERT_EQ(td.getChildren(i).size(), 1u);
        auto b = td.getChildren(i).front();
        ASSERT_LT(a, n);
        ASSERT_LT(b, n);
        forest[a].push_back(b);
        forest[b].push_back(a);
    }
    PlanarGraphTools::PlaneMap map(graph, embedding);
    PlanarGraphTools::Faces faces(map.next);
    auto distances = PlanarGraphTools::computeFaceStrippingNumbers(map);
    std::vector<std::vector<NetworKit::count>> removal(n, std::vector<NetworKit::count>(n));
    for (PlanarGraphTools::Dart d = 0; d < map.next.size(); ++d)
        removal[map.tail[d]][map.tail[d ^ 1]] =
            1 + std::min(distances[faces.face[d]], distances[faces.face[d ^ 1]]);
    NetworKit::count visits = 0, er = 0, vr = 0;
    std::vector<std::vector<NetworKit::count>> cycles(n, std::vector<NetworKit::count>(n));
    std::vector<NetworKit::count> at_vertex(n);
    for (auto [u, v] : graph.edgeRange()) {
        auto round = removal[u][v];
        std::vector<NetworKit::node> parent(n, NetworKit::none), queue{u};
        parent[u] = u;
        for (std::size_t i = 0; i < queue.size(); ++i)
            for (auto y : forest[queue[i]]) {
                if (parent[y] != NetworKit::none || removal[queue[i]][y] < round) continue;
                queue.push_back(y);
                parent[y] = queue[i];
            }
        // Every newly restored edge has a path in that round's forest.
        ASSERT_NE(parent[v], NetworKit::none);
        if (parent[v] == u) continue;
        for (auto x = v; x != u; x = parent[x]) {
            ++visits;
            vr = std::max(vr, ++at_vertex[x]);
            er = std::max(er, ++cycles[std::min(x, parent[x])][std::max(x, parent[x])]);
        }
        vr = std::max(vr, ++at_vertex[u]);
    }
    EXPECT_LE(visits, 2 * k * forest_edges);
    EXPECT_LE(vr, 3 * k - 1);
    EXPECT_LE(er, 2 * k);
}

TEST(Treewidth, WheelsGridsAndPathExpansion) {
    for (NetworKit::count size = 3; size <= 9; ++size) {
        NetworKit::Graph graph(size * size + 2);
        for (NetworKit::node u = 0; u < size * size; ++u) {
            if (u % size) graph.addEdge(u, u - 1);
            if (u >= size) graph.addEdge(u, u - size);
        }
        graph.removeNode(size * size);
        graph.addEdge(0, 0);
        auto layers = PlanarGraphTools::computeLayers(graph);
        auto expanded = PlanarGraphTools::convertToMaxDegree3ByPaths(graph, layers.embedding);
        auto depth = PlanarGraphTools::computeLayers(expanded.graph, expanded.embedding).depth;
        EXPECT_LE(depth, layers.depth);
        for (auto x : expanded.graph.nodeRange()) EXPECT_LE(expanded.graph.degree(x), 3u);
        NetworKit::count fiber_edges = 0;
        for (auto [x, y] : expanded.graph.edgeRange()) {
            auto u = expanded.originalOf[x], v = expanded.originalOf[y];
            if (u == v) {
                ++fiber_edges;
                EXPECT_EQ(std::max(x, y) - std::min(x, y), 1u);
            } else {
                EXPECT_TRUE(graph.hasEdge(u, v));
            }
        }
        EXPECT_EQ(fiber_edges, expanded.graph.numberOfNodes() - graph.numberOfNodes());
        EXPECT_EQ(expanded.graph.numberOfEdges() - fiber_edges, graph.numberOfEdges() - 1);
        KatsikarelisPlanarTreeDecomposition constructor(graph, layers.embedding);
        constructor.run();
        constructor.check();
        const auto& td = constructor.getTreeDecomposition();
        EXPECT_EQ(constructor.getOuterplanarity(), layers.depth);
        EXPECT_LE(td.width(), 3 * static_cast<std::ptrdiff_t>(layers.depth) - 1);
        EXPECT_LE(td.numberOfBags(), 2 * expanded.graph.numberOfNodes() + 1);
        if (layers.depth > 1)
            check_stripping_forest(expanded.graph, expanded.embedding, td, layers.depth);
    }
}

TEST(Treewidth, OuterplaneEliminationAndExplicitExterior) {
    NetworKit::Graph fan(83);
    for (NetworKit::node i = 1; i < 80; ++i) {
        fan.addEdge(0, i);
        if (i > 1) fan.addEdge(i - 1, i);
    }
    fan.addEdge(79, 80);
    fan.addEdge(80, 81);
    auto layers = PlanarGraphTools::computeLayers(fan);
    ASSERT_EQ(layers.depth, 1u);
    KatsikarelisPlanarTreeDecomposition solver(fan, layers.embedding);
    solver.run();
    solver.check();
    EXPECT_EQ(solver.getTreewidthSize(), 2);
    // The triangular exterior changes the levels of this same rotation system.
    PlanarGraphTools::PlaneMap map(fan, layers.embedding);
    PlanarGraphTools::Faces faces(map.next);
    auto outside = layers.embedding;
    for (auto& walk : faces.walks) {
        if (walk.size() != 3) continue;
        auto d = walk.front();
        outside.exterior = {{map.tail[d], map.tail[d ^ 1]}, {82, 82}};
        break;
    }
    auto inner = PlanarGraphTools::computeLayers(fan, outside);
    EXPECT_GT(inner.depth, 1u);
    auto expanded = PlanarGraphTools::convertToMaxDegree3ByPaths(fan, outside);
    EXPECT_LE(
        PlanarGraphTools::computeLayers(expanded.graph, expanded.embedding).depth, inner.depth);
    KatsikarelisPlanarTreeDecomposition other(fan, outside);
    other.run();
    other.check();
    EXPECT_EQ(other.getOuterplanarity(), inner.depth);
    outside.rotation[0].pop_back();
    EXPECT_THROW(PlanarGraphTools::computeLayers(fan, outside), std::invalid_argument);
}

TEST(Treewidth, FaceDistanceAndStrippingDifferAtHighDegree) {
    NetworKit::Graph fan(10);
    for (NetworKit::node v = 1; v < 10; ++v) {
        fan.addEdge(0, v);
        if (v > 1) fan.addEdge(v - 1, v);
    }
    auto e = PlanarGraphTools::computeEmbedding(fan);
    PlanarGraphTools::PlaneMap map(fan, e);
    PlanarGraphTools::Faces faces(map.next);
    for (auto& w : faces.walks)
        if (w.size() == 3) {
            e.exterior = {{map.tail[w[0]], map.tail[w[0] ^ 1]}};
            break;
        }
    PlanarGraphTools::PlaneMap specified(fan, e);
    auto vertex = PlanarGraphTools::computeFaceLayers(specified);
    auto dual = PlanarGraphTools::computeFaceStrippingNumbers(specified);
    EXPECT_NE(vertex, dual);
    // Independent synchronous deletion: absorb a face once a current boundary edge touches it.
    std::vector<bool> reached(dual.size());
    for (PlanarGraphTools::Dart d = 0; d < specified.next.size(); ++d)
        if (specified.exterior[d]) reached[faces.face[d]] = true;
    for (NetworKit::count round = 0; round < dual.size(); ++round) {
        auto next = reached;
        for (NetworKit::index f = 0; f < reached.size(); ++f) {
            ASSERT_EQ(reached[f], dual[f] <= round);
            if (reached[f])
                for (auto d : faces.walks[f]) next[faces.face[d ^ 1]] = true;
        }
        reached.swap(next);
    }
}

TEST(Treewidth, EachStrippingRoundIsMaximalAndRememberNumbersAreBounded) {
    // Concentric square rings with alternating spokes. All degrees are at most three,
    // so bag IDs of the subdivided forest can be read on the original geometry.
    NetworKit::Graph graph(32);
    for (NetworKit::count level = 0; level < 8; ++level) {
        for (NetworKit::index j = 0; j < 4; ++j) {
            graph.addEdge(4 * level + j, 4 * level + (j + 1) % 4);
            if (level && (level + j) % 2 == 0)
                graph.addEdge(4 * level + j, 4 * (level - 1) + j);
        }
    }
    auto embedding = PlanarGraphTools::computeEmbedding(graph);
    PlanarGraphTools::PlaneMap initial(graph, embedding);
    PlanarGraphTools::Faces faces(initial.next);
    for (auto& w : faces.walks) {
        if (w.size() != 4) continue;
        embedding.exterior = {{initial.tail[w[0]], initial.tail[w[0] ^ 1]}};
        break;
    }
    KatsikarelisPlanarTreeDecomposition solver(graph, embedding);
    solver.run();
    solver.check();
    ASSERT_GE(solver.getOuterplanarity(), 2u);
    check_stripping_forest(
        graph, embedding, solver.getTreeDecomposition(), solver.getOuterplanarity());
}

TEST(Treewidth, DegreeReductionContractsAndCycleExteriorAmbiguity) {
    NetworKit::Graph star(17, true, false);
    star.removeNode(1);
    for (NetworKit::node v = 2; v < 17; ++v) star.addEdge(0, v, v + 1);
    auto cycles = PlanarGraphTools::convertToMaxDegree3ByCycles(star);
    EXPECT_FALSE(cycles.hasNode(1));
    NetworKit::count synthetic = 0;
    for (const auto& edge : cycles.edgeWeightRange()) {
        if (!edge.weight) {
            ++synthetic;
        } else {
            auto leaf = edge.v > 0 && edge.v < 17 ? edge.v : edge.u;
            EXPECT_EQ(edge.weight, leaf + 1);
        }
    }
    EXPECT_EQ(synthetic, 15u);
    EXPECT_EQ(star.numberOfEdges(), 15u);
    auto paths = PlanarGraphTools::convertToMaxDegree3ByPaths(star);
    EXPECT_EQ(paths.graph.numberOfEdges(), paths.graph.numberOfNodes() - 1);
    EXPECT_EQ(paths.graph.numberOfNodes(), 15u + 13u);

    NetworKit::Graph triangle(3);
    triangle.addEdge(0, 1);
    triangle.addEdge(1, 2);
    triangle.addEdge(2, 0);
    auto embedding = PlanarGraphTools::computeEmbedding(triangle);
    embedding.exterior = {{0, 1}};
    PlanarGraphTools::PlaneMap left(triangle, embedding);
    embedding.exterior = {{1, 0}};
    PlanarGraphTools::PlaneMap right(triangle, embedding);
    for (PlanarGraphTools::Dart i = 0; i < left.next.size(); ++i)
        EXPECT_NE(left.exterior[i], right.exterior[i]);
    EXPECT_EQ(PlanarGraphTools::computeLayers(triangle, embedding, {0, 1, 2}).depth, 1u);
    EXPECT_THROW(
        PlanarGraphTools::computeLayers(triangle, embedding, {0, 1}), std::invalid_argument);
    NetworKit::Graph directed(2, false, true);
    EXPECT_THROW(PlanarGraphTools::computeLayers(directed), std::invalid_argument);
    NetworKit::Graph parallel(2);
    parallel.addEdge(0, 1);
    parallel.addEdge(0, 1);
    EXPECT_THROW(PlanarGraphTools::computeLayers(parallel), std::invalid_argument);
}
}  // namespace Koala
