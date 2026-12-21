#include <bit>
#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cstdint>
#include <list>
#include <set>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

#include <networkit/auxiliary/Random.hpp>

#include "coloring/ChordalVertexColoring.hpp"
#include "coloring/CographVertexColoring.hpp"
#include "coloring/ExactVertexColoring.hpp"
#include "coloring/GreedyVertexColoring.hpp"
#include "coloring/PerfectGraphVertexColoring.hpp"
#include "cpp/coloring/details/ColoringOrder.hpp"
#include "recognition/ChordalGraphRecognition.hpp"
#include "recognition/CographRecognition.hpp"
#include "test/helpers.hpp"

struct VertexColoringParameters {
    int N;
    std::list<std::pair<int, int>> E;
    int colors;
};

class RandomSequentialVertexColoringTest : public testing::TestWithParam<VertexColoringParameters> {
};

class LargestFirstVertexColoringTest : public testing::TestWithParam<VertexColoringParameters> {};

class SmallestLastVertexColoringTest : public testing::TestWithParam<VertexColoringParameters> {};

class SaturatedLargestFirstVertexColoringTest
    : public testing::TestWithParam<VertexColoringParameters> {};

class GreedyIndependentSetVertexColoringTest
    : public testing::TestWithParam<VertexColoringParameters> {};

class BrownEnumerationVertexColoringTest : public testing::TestWithParam<VertexColoringParameters> {
};

class ChristofidesEnumerationVertexColoringTest
    : public testing::TestWithParam<VertexColoringParameters> {};

class BrelazEnumerationVertexColoringTest
    : public testing::TestWithParam<VertexColoringParameters> {};

class KormanEnumerationVertexColoringTest
    : public testing::TestWithParam<VertexColoringParameters> {};

class CographVertexColoringTest : public testing::TestWithParam<VertexColoringParameters> {};

class PerfectGraphVertexColoringTest : public testing::TestWithParam<VertexColoringParameters> {};

auto test_set_exact = testing::Values(
    VertexColoringParameters{4, {{0, 1}, {0, 2}, {1, 3}, {2, 3}}, 2},
    VertexColoringParameters{6, {{0, 1}, {0, 2}, {1, 2}, {0, 3}, {3, 4}, {1, 5}, {4, 5}}, 3},
    VertexColoringParameters{
        10,
        {{0, 2}, {0, 3}, {0, 4}, {0, 5}, {1, 2}, {1, 3}, {1, 4}, {1, 5}, {2, 6}, {2, 8}, {3, 4},
         {3, 6}, {4, 6}, {5, 6}, {5, 7}, {5, 9}, {7, 8}, {7, 9}, {8, 9}},
        3},
    VertexColoringParameters{
        8,
        {{0, 1}, {0, 2}, {0, 4}, {0, 6}, {1, 2}, {1, 3}, {1, 7}, {2, 3}, {2, 4}, {3, 5}, {3, 7},
         {4, 5}, {4, 6}, {5, 6}, {5, 7}, {6, 7}},
        4},
    VertexColoringParameters{
        8,
        {{0, 1}, {0, 2}, {0, 4}, {0, 6}, {1, 3}, {1, 5}, {1, 7}, {2, 3}, {2, 4}, {2, 5}, {2, 6},
         {3, 4}, {3, 5}, {3, 7}, {4, 6}, {4, 7}, {5, 6}, {5, 7}, {6, 7}},
        4},
    VertexColoringParameters{
        10,
        {{0, 1}, {0, 2}, {0, 3}, {0, 5}, {0, 6}, {0, 7}, {1, 2}, {1, 3}, {1, 4}, {1, 6}, {1, 7},
         {2, 3}, {2, 4}, {2, 5}, {2, 7}, {3, 4}, {3, 5}, {3, 6}, {4, 5}, {4, 7}, {4, 8}, {4, 9},
         {5, 6}, {5, 8}, {5, 9}, {6, 7}, {6, 8}, {6, 9}, {7, 8}, {7, 9}, {8, 9}},
        5},
    VertexColoringParameters{4, {{0, 2}, {1, 3}, {2, 3}}, 2},
    VertexColoringParameters{
        9,
        {{0, 4}, {0, 5}, {0, 6}, {0, 8}, {1, 5}, {1, 6}, {1, 7}, {1, 8}, {2, 6}, {3, 7}, {3, 8},
         {4, 5}, {4, 7}, {4, 8}, {5, 7}, {5, 8}, {6, 7}, {7, 8}},
        4});

static void verify_coloring(
    const NetworKit::Graph &G, const Koala::VertexColoring &algorithm,
    NetworKit::count expected) {
    const auto& colors = algorithm.getColoring();
    ASSERT_EQ(colors.size(), G.numberOfNodes());
    std::set<NetworKit::count> labels;
    for (auto u : G.nodeRange()) {
        ASSERT_TRUE(colors.contains(u));
        EXPECT_GE(colors.at(u), 1u);
        EXPECT_LE(colors.at(u), expected);
        labels.insert(colors.at(u));
    }
    for (auto [u, v] : G.edgeRange()) {
        EXPECT_NE(colors.at(u), colors.at(v));
    }
    EXPECT_EQ(labels.size(), expected);
    EXPECT_EQ(algorithm.getMaximumColor(), labels.size());
    algorithm.check();
}

TEST_P(RandomSequentialVertexColoringTest, test) {
    VertexColoringParameters const& parameters = GetParam();
    NetworKit::Graph G = build_graph(parameters.N, parameters.E, false);
    auto algorithm = Koala::RandomSequentialVertexColoring(G);
    algorithm.run();
    verify_coloring(G, algorithm, parameters.colors);
}

INSTANTIATE_TEST_SUITE_P(
    test_example, RandomSequentialVertexColoringTest,
    testing::Values(VertexColoringParameters{4, {{0, 1}, {0, 2}, {1, 3}, {2, 3}}, 2}));

TEST_P(LargestFirstVertexColoringTest, test) {
    VertexColoringParameters const& parameters = GetParam();
    NetworKit::Graph G = build_graph(parameters.N, parameters.E, false);
    auto algorithm = Koala::LargestFirstVertexColoring(G);
    algorithm.run();
    verify_coloring(G, algorithm, parameters.colors);
}

INSTANTIATE_TEST_SUITE_P(
    test_example, LargestFirstVertexColoringTest,
    testing::Values(
        VertexColoringParameters{
            7,
            {{0, 2}, {0, 3}, {0, 5}, {0, 6}, {1, 2}, {1, 4}, {1, 5}, {1, 6}, {2, 3}, {2, 4},
             {3, 4}},
            4},
        VertexColoringParameters{
            8,
            {{0, 1}, {0, 2}, {0, 4}, {0, 6}, {0, 7}, {1, 2}, {1, 3}, {1, 7}, {2, 3}, {2, 4}, {3, 5},
             {3, 7}, {4, 5}, {4, 6}, {5, 6}, {5, 7}, {6, 7}},
            5},
        VertexColoringParameters{
            10,
            {{0, 2}, {0, 3}, {0, 4}, {0, 5}, {1, 2}, {1, 3}, {1, 4}, {1, 5}, {2, 6}, {2, 8}, {3, 4},
             {3, 6}, {4, 6}, {5, 6}, {5, 7}, {5, 9}, {7, 8}, {7, 9}, {8, 9}},
            4},
        VertexColoringParameters{
            10,
            {{0, 1}, {0, 2}, {0, 3}, {0, 5}, {0, 6}, {0, 7}, {1, 2}, {1, 3}, {1, 4}, {1, 6}, {1, 7},
             {2, 3}, {2, 4}, {2, 5}, {2, 7}, {3, 4}, {3, 5}, {3, 6}, {4, 5}, {4, 7}, {4, 8}, {4, 9},
             {5, 6}, {5, 8}, {5, 9}, {6, 7}, {6, 8}, {6, 9}, {7, 8}, {7, 9}, {8, 9}},
            6},
        VertexColoringParameters{
            10,
            {{0, 1}, {0, 4}, {0, 5}, {0, 6}, {0, 8}, {1, 2}, {1, 4}, {1, 5}, {1, 7}, {1, 8}, {2, 3},
             {2, 4}, {2, 6}, {2, 7}, {2, 9}, {3, 5}, {3, 6}, {3, 7}, {3, 8}, {4, 8}, {5, 6}, {5, 7},
             {5, 8}, {5, 9}, {6, 9}, {7, 9}, {8, 9}},
            5}));

TEST_P(SmallestLastVertexColoringTest, test) {
    VertexColoringParameters const& parameters = GetParam();
    NetworKit::Graph G = build_graph(parameters.N, parameters.E, false);
    auto algorithm = Koala::SmallestLastVertexColoring(G);
    algorithm.run();
    verify_coloring(G, algorithm, parameters.colors);
}

INSTANTIATE_TEST_SUITE_P(
    test_example, SmallestLastVertexColoringTest,
    testing::Values(
        VertexColoringParameters{
            8,
            {{0, 1}, {0, 2}, {0, 4}, {0, 6}, {1, 2}, {1, 3}, {1, 7}, {2, 3}, {2, 4}, {3, 5}, {3, 7},
             {4, 5}, {4, 6}, {5, 6}, {5, 7}, {6, 7}},
            5},
        VertexColoringParameters{
            8,
            {{0, 1}, {0, 2}, {0, 4}, {0, 6}, {1, 3}, {1, 5}, {1, 7}, {2, 3}, {2, 4}, {2, 5}, {2, 6},
             {3, 4}, {3, 5}, {3, 7}, {4, 6}, {4, 7}, {5, 6}, {5, 7}, {6, 7}},
            5},
        VertexColoringParameters{
            10,
            {{0, 2}, {0, 3}, {0, 4}, {0, 5}, {1, 2}, {1, 3}, {1, 4}, {1, 5}, {2, 6}, {2, 8}, {3, 4},
             {3, 6}, {4, 6}, {5, 6}, {5, 7}, {5, 9}, {7, 8}, {7, 9}, {8, 9}},
            4},
        VertexColoringParameters{
            10,
            {{0, 1}, {0, 2}, {0, 3}, {0, 5}, {0, 6}, {0, 7}, {1, 2}, {1, 3}, {1, 4}, {1, 6}, {1, 7},
             {2, 3}, {2, 4}, {2, 5}, {2, 7}, {3, 4}, {3, 5}, {3, 6}, {4, 5}, {4, 7}, {4, 8}, {4, 9},
             {5, 6}, {5, 8}, {5, 9}, {6, 7}, {6, 8}, {6, 9}, {7, 8}, {7, 9}, {8, 9}},
            6},
        VertexColoringParameters{
            10,
            {{0, 1}, {0, 2}, {0, 3}, {0, 5}, {0, 6}, {0, 7}, {1, 2}, {1, 3}, {1, 4}, {1, 6}, {1, 7},
             {2, 3}, {2, 4}, {2, 5}, {2, 7}, {3, 4}, {3, 5}, {3, 6}, {4, 5}, {4, 7}, {4, 8}, {4, 9},
             {5, 6}, {5, 8}, {5, 9}, {6, 7}, {6, 8}, {6, 9}, {7, 8}, {7, 9}, {8, 9}},
            6},
        VertexColoringParameters{
            10,
            {{0, 1}, {0, 4}, {0, 5}, {0, 6}, {0, 8}, {1, 2}, {1, 4}, {1, 5}, {1, 7}, {1, 8}, {2, 3},
             {2, 4}, {2, 6}, {2, 7}, {2, 9}, {3, 5}, {3, 6}, {3, 7}, {3, 8}, {4, 8}, {5, 6}, {5, 7},
             {5, 8}, {5, 9}, {6, 9}, {7, 9}, {8, 9}},
            5}));

TEST_P(SaturatedLargestFirstVertexColoringTest, test) {
    VertexColoringParameters const& parameters = GetParam();
    NetworKit::Graph G = build_graph(parameters.N, parameters.E, false);
    auto algorithm = Koala::SaturatedLargestFirstVertexColoring(G);
    algorithm.run();
    verify_coloring(G, algorithm, parameters.colors);
}

INSTANTIATE_TEST_SUITE_P(
    test_example, SaturatedLargestFirstVertexColoringTest,
    testing::Values(
        VertexColoringParameters{
            8,
            {{0, 1}, {0, 2}, {0, 3}, {0, 4}, {1, 2}, {1, 3}, {1, 5}, {4, 6}, {4, 7}, {5, 6}, {5, 7},
             {6, 7}},
            4},
        VertexColoringParameters{
            10,
            {{0, 2}, {0, 3}, {0, 4}, {0, 5}, {1, 2}, {1, 3}, {1, 4}, {1, 5}, {2, 6}, {2, 8}, {3, 4},
             {3, 6}, {4, 6}, {5, 6}, {5, 7}, {5, 9}, {7, 8}, {7, 9}, {8, 9}},
            3},
        VertexColoringParameters{
            10,
            {{0, 1}, {0, 2}, {0, 3}, {0, 5}, {0, 6}, {0, 7}, {1, 2}, {1, 3}, {1, 4}, {1, 6}, {1, 7},
             {2, 3}, {2, 4}, {2, 5}, {2, 7}, {3, 4}, {3, 5}, {3, 6}, {4, 5}, {4, 7}, {4, 8}, {4, 9},
             {5, 6}, {5, 8}, {5, 9}, {6, 7}, {6, 8}, {6, 9}, {7, 8}, {7, 9}, {8, 9}},
            5},
        VertexColoringParameters{
            10,
            {{0, 1}, {0, 4}, {0, 5}, {0, 6}, {0, 8}, {1, 2}, {1, 4}, {1, 5}, {1, 7}, {1, 8}, {2, 3},
             {2, 4}, {2, 6}, {2, 7}, {2, 9}, {3, 5}, {3, 6}, {3, 7}, {3, 8}, {4, 8}, {5, 6}, {5, 7},
             {5, 8}, {5, 9}, {6, 9}, {7, 9}, {8, 9}},
            5}));

TEST_P(GreedyIndependentSetVertexColoringTest, test) {
    VertexColoringParameters const& parameters = GetParam();
    NetworKit::Graph G = build_graph(parameters.N, parameters.E, false);
    auto algorithm = Koala::GreedyIndependentSetVertexColoring(G);
    algorithm.run();
    verify_coloring(G, algorithm, parameters.colors);
}

INSTANTIATE_TEST_SUITE_P(
    test_example, GreedyIndependentSetVertexColoringTest,
    testing::Values(
        VertexColoringParameters{6, {{0, 4}, {1, 4}, {2, 5}, {3, 5}, {4, 5}}, 3},
        VertexColoringParameters{
            10,
            {{0, 1}, {0, 4}, {0, 5}, {0, 6}, {0, 8}, {1, 2}, {1, 4}, {1, 5}, {1, 7}, {1, 8}, {2, 3},
             {2, 4}, {2, 6}, {2, 7}, {2, 9}, {3, 5}, {3, 6}, {3, 7}, {3, 8}, {4, 8}, {5, 6}, {5, 7},
             {5, 8}, {5, 9}, {6, 9}, {7, 9}, {8, 9}},
            5}));

TEST_P(BrownEnumerationVertexColoringTest, test) {
    VertexColoringParameters const& parameters = GetParam();
    NetworKit::Graph G = build_graph(parameters.N, parameters.E, false);
    auto algorithm = Koala::BrownEnumerationVertexColoring(G);
    algorithm.run();
    verify_coloring(G, algorithm, parameters.colors);
}

INSTANTIATE_TEST_SUITE_P(test_example, BrownEnumerationVertexColoringTest, test_set_exact);

TEST_P(ChristofidesEnumerationVertexColoringTest, test) {
    VertexColoringParameters const& parameters = GetParam();
    NetworKit::Graph G = build_graph(parameters.N, parameters.E, false);
    auto algorithm = Koala::ChristofidesEnumerationVertexColoring(G);
    algorithm.run();
    verify_coloring(G, algorithm, parameters.colors);
}

INSTANTIATE_TEST_SUITE_P(test_example, ChristofidesEnumerationVertexColoringTest, test_set_exact);

TEST_P(BrelazEnumerationVertexColoringTest, test) {
    VertexColoringParameters const& parameters = GetParam();
    NetworKit::Graph G = build_graph(parameters.N, parameters.E, false);
    auto algorithm = Koala::BrelazEnumerationVertexColoring(G);
    algorithm.run();
    verify_coloring(G, algorithm, parameters.colors);
}

INSTANTIATE_TEST_SUITE_P(test_example, BrelazEnumerationVertexColoringTest, test_set_exact);

TEST_P(KormanEnumerationVertexColoringTest, test) {
    VertexColoringParameters const& parameters = GetParam();
    NetworKit::Graph G = build_graph(parameters.N, parameters.E, false);
    auto algorithm = Koala::KormanEnumerationVertexColoring(G);
    algorithm.run();
    verify_coloring(G, algorithm, parameters.colors);
}

INSTANTIATE_TEST_SUITE_P(test_example, KormanEnumerationVertexColoringTest, test_set_exact);

TEST_P(PerfectGraphVertexColoringTest, test) {
    VertexColoringParameters const& parameters = GetParam();
    NetworKit::Graph G = build_graph(parameters.N, parameters.E, false);
    auto algorithm = Koala::PerfectGraphVertexColoring(G);
    for (int i = 0; i < 2; ++i) {
        algorithm.run();
        EXPECT_EQ(G.numberOfNodes(), parameters.N);
        EXPECT_EQ(G.numberOfEdges(), parameters.E.size());
        verify_coloring(G, algorithm, parameters.colors);
    }
}

INSTANTIATE_TEST_SUITE_P(
    test_example, PerfectGraphVertexColoringTest,
    testing::Values(
        VertexColoringParameters{6, {{0, 1}, {0, 2}, {1, 2}, {0, 3}, {1, 4}, {2, 5}}, 3},
        VertexColoringParameters{
            6, {{0, 1}, {0, 2}, {1, 2}, {0, 3}, {1, 4}, {2, 5}, {3, 4}, {3, 5}, {4, 5}}, 3}));

TEST_P(CographVertexColoringTest, test) {
    VertexColoringParameters const& parameters = GetParam();
    NetworKit::Graph G = build_graph(parameters.N, parameters.E, false);
    auto recognition = Koala::HabibPaulCographRecognition(G);
    recognition.run();
    EXPECT_TRUE(recognition.isCograph());
    auto algorithm = Koala::CographVertexColoring(G, recognition.getCotree());
    algorithm.run();
    verify_coloring(G, algorithm, parameters.colors);
}

TEST(CographVertexColoring, colors_only_leaves_under_the_selected_root) {
    NetworKit::Graph G(4);
    G.removeNode(0);
    G.removeNode(2);
    G.addEdge(1, 3);
    Koala::Cotree tree;
    auto root = tree.addOperation(NetworKit::none, Koala::NodeType::UNION_NODE);
    tree.addLeaf(root, 4);
    auto join = tree.addOperation(root, Koala::NodeType::JOIN_NODE);
    tree.addLeaf(join, 1);
    tree.addLeaf(join, 3);
    tree.setRoot(join);

    Koala::CographVertexColoring algorithm(G, tree);
    algorithm.run();
    const auto& colors = algorithm.getColoring();
    verify_coloring(G, algorithm, 2);
    EXPECT_NE(colors.at(1), colors.at(3));
    EXPECT_FALSE(colors.contains(4));
}

INSTANTIATE_TEST_SUITE_P(
    test_example, CographVertexColoringTest,
    testing::Values(
        VertexColoringParameters{0, {}, 0}, VertexColoringParameters{1, {}, 1},
        VertexColoringParameters{3, {}, 1},
        VertexColoringParameters{3, {{0, 1}, {0, 2}, {1, 2}}, 3},
        VertexColoringParameters{
            6, {{0, 2}, {0, 3}, {0, 4}, {0, 1}, {5, 1}, {5, 2}, {5, 3}, {5, 4}}, 2}));

class ChordalVertexColoringTest : public testing::TestWithParam<VertexColoringParameters> {};

TEST_P(ChordalVertexColoringTest, test) {
    VertexColoringParameters const& parameters = GetParam();
    NetworKit::Graph G = build_graph(parameters.N, parameters.E, false);
    auto recognition = Koala::MaximumCardinalitySearchChordalGraphRecognition(G);
    recognition.run();
    EXPECT_TRUE(recognition.isChordal());
    auto algorithm = Koala::ChordalVertexColoring(G, recognition.getPEO());
    algorithm.run();
    verify_coloring(G, algorithm, parameters.colors);
}

INSTANTIATE_TEST_SUITE_P(
    test_example, ChordalVertexColoringTest,
    testing::Values(
        VertexColoringParameters{0, {}, 0}, VertexColoringParameters{1, {}, 1},
        VertexColoringParameters{4, {{0, 1}, {0, 2}, {0, 3}}, 2},
        VertexColoringParameters{4, {{0, 1}, {1, 2}, {2, 3}, {3, 0}, {0, 2}}, 3},
        VertexColoringParameters{
            5, {{0, 1}, {0, 2}, {0, 3}, {0, 4}, {1, 2}, {1, 3}, {1, 4}, {2, 3}, {2, 4}, {3, 4}}, 5},
        VertexColoringParameters{5, {{0, 1}, {1, 2}, {2, 0}, {3, 4}}, 3},
        VertexColoringParameters{
            6, {{0, 1}, {1, 2}, {2, 3}, {3, 4}, {4, 5}, {5, 0}, {1, 4}, {1, 5}, {2, 4}}, 3}));

TEST(ChordalVertexColoring, requires_and_copies_the_supplied_order) {
    static_assert(!std::is_constructible_v<Koala::ChordalVertexColoring, const NetworKit::Graph&>);
    static_assert(!std::is_constructible_v<Koala::CographVertexColoring, const NetworKit::Graph&>);

    NetworKit::Graph G(5, true, false, true);
    G.removeNode(1);
    G.removeNode(3);
    G.addEdge(0, 2, 3.5);
    G.addEdge(2, 4, 2.5);
    Koala::PerfectEliminationOrdering peo(G.numberOfNodes(), G.upperNodeIdBound());
    peo.set(0, 1);
    peo.set(4, 2);
    peo.set(2, 3);
    Koala::ChordalVertexColoring algorithm(G, peo);
    EXPECT_THROW(algorithm.getColoring(), std::runtime_error);
    EXPECT_THROW(algorithm.getMaximumColor(), std::runtime_error);
    EXPECT_THROW(algorithm.check(), std::runtime_error);

    // Reversing the supplied order starts at 2. A later change must have no effect.
    peo.set(2, 2);
    peo.set(4, 3);
    for (int i = 0; i < 2; ++i) {
        algorithm.run();
        verify_coloring(G, algorithm, 2);
        EXPECT_EQ(algorithm.getColoring().at(2), 1);
    }
}

TEST(VertexColoring, empty_then_sparse_indexed_graph) {
    NetworKit::Graph G(2, true, false, true);
    G.removeNode(0);
    G.removeNode(1);
    Koala::Cotree tree;
    Koala::RandomSequentialVertexColoring random(G);
    Koala::LargestFirstVertexColoring largest(G);
    Koala::SmallestLastVertexColoring smallest(G);
    Koala::SaturatedLargestFirstVertexColoring saturation(G);
    Koala::GreedyIndependentSetVertexColoring independent(G);
    Koala::BrownEnumerationVertexColoring brown(G);
    Koala::ChristofidesEnumerationVertexColoring christofides(G);
    Koala::BrelazEnumerationVertexColoring brelaz(G);
    Koala::KormanEnumerationVertexColoring korman(G);
    Koala::CographVertexColoring cograph(G, tree);
    Koala::PerfectGraphVertexColoring perfect(G);
    std::array<Koala::VertexColoring*, 11> algorithms{
        &random, &largest, &smallest, &saturation, &independent, &brown,
        &christofides, &brelaz, &korman, &cograph, &perfect};
    EXPECT_THROW(christofides.getTransitiveClosure(), std::runtime_error);
    for (auto algorithm : algorithms) {
        EXPECT_THROW(algorithm->getColoring(), std::runtime_error);
        EXPECT_THROW(algorithm->getMaximumColor(), std::runtime_error);
        EXPECT_THROW(algorithm->check(), std::runtime_error);
        algorithm->run();
        verify_coloring(G, *algorithm, 0);
    }
    EXPECT_TRUE(christofides.getTransitiveClosure().empty());

    G.addNodes(5);
    G.removeNode(3);
    G.addEdge(2, 4, 3.5);
    G.addEdge(4, 6, 2.5);
    const auto root = tree.addOperation(NetworKit::none, Koala::NodeType::UNION_NODE);
    tree.addLeaf(root, 5);
    const auto join = tree.addOperation(root, Koala::NodeType::JOIN_NODE);
    tree.addLeaf(join, 4);
    const auto leaves = tree.addOperation(join, Koala::NodeType::UNION_NODE);
    tree.addLeaf(leaves, 2);
    tree.addLeaf(leaves, 6);
    for (auto algorithm : algorithms) {
        algorithm->run();
        verify_coloring(G, *algorithm, 2);
    }
    EXPECT_EQ(G.weight(2, 4), 3.5);
    EXPECT_EQ(G.numberOfEdges(), 2);
    const auto& paths = christofides.getTransitiveClosure();
    ASSERT_EQ(paths.size(), 4);
    EXPECT_TRUE(paths[0][3]);
    EXPECT_FALSE(paths[3][0]);
    EXPECT_FALSE(paths[0][2]);
    EXPECT_FALSE(paths[0][0]);
}

TEST(VertexColoring, dsatur_counts_distinct_colors_and_uses_uncolored_degree) {
    auto G = build_graph(
        7, {{0, 3}, {0, 5}, {0, 6}, {1, 3}, {1, 5}, {1, 6}, {2, 3}, {2, 4}, {2, 5},
            {4, 6}}, false);
    Koala::SaturatedLargestFirstVertexColoring algorithm(G);
    algorithm.run();
    // After 0,3,1,2 all remaining saturations are one. Vertex 5 has degree
    // three but no uncolored neighbors. Of 4 and 6, the smaller ID wins.
    const std::array<NetworKit::count, 7> expected{1, 1, 1, 2, 2, 2, 3};
    for (auto u : G.nodeRange()) {
        EXPECT_EQ(algorithm.getColoring().at(u), expected[u]);
    }
}

TEST(VertexColoring, johnson_d2_uses_the_available_subgraph) {
    auto G = build_graph(6, {{0, 1}, {1, 2}, {2, 3}, {3, 4}, {4, 5}}, false);
    Koala::GreedyIndependentSetVertexColoring algorithm(G);
    // Choosing 5 excludes 4. In POSS, vertex 3 now ties 0 at degree one and
    // wins by latest insertion. Counting all uncolored neighbors would pick 0.
    for (int i = 0; i < 2; ++i) {
        algorithm.run();
        verify_coloring(G, algorithm, 2);
        for (auto u : G.nodeRange()) {
            EXPECT_EQ(algorithm.getColoring().at(u), u % 2 ? 1u : 2u);
        }
    }
}

TEST(VertexColoring, random_sequential_respects_seed) {
    auto G = build_graph(5, {{0, 1}, {1, 2}, {2, 3}, {3, 4}}, false);
    Koala::RandomSequentialVertexColoring algorithm(G);
    std::vector<NetworKit::node> order;
    Aux::Random::setSeed(1234, false);
    G.forNodesInRandomOrder([&](auto u) { order.push_back(u); });
    const auto expected = Koala::first_fit(G, order);
    Aux::Random::setSeed(1234, false);
    algorithm.run();
    const auto first = algorithm.getColoring();
    for (auto u : G.nodeRange()) {
        EXPECT_EQ(first.at(u), expected[u]);
    }
    Aux::Random::setSeed(1234, false);
    algorithm.run();
    EXPECT_EQ(first, algorithm.getColoring());
}

TEST(VertexColoring, feasible_colors_after_rewind) {
    // Exercise the common steps with a prescribed order, including a failed
    // forward pass and two successive resumptions at different depths.
    class Steps : public Koala::BrownEnumerationVertexColoring {
     public:
        using BrownEnumerationVertexColoring::BrownEnumerationVertexColoring;

        /** Check the live prefix and the next alternative at each transition. */
        void verify() {
            order = {0, 1, 2, 3, 4};
            initialize(order.size());
            for (size_t i = 0; i < order.size(); ++i) {
                ASSERT_TRUE(assign(1));
            }
            EXPECT_EQ(colors, (std::vector<NetworKit::count>{1, 1, 1, 2, 3}));
            ASSERT_TRUE(advance(1));
            EXPECT_EQ(depth, 3u);
            EXPECT_EQ(colors, (std::vector<NetworKit::count>{1, 1, 2, 0, 0}));
            ASSERT_FALSE(assign(1));
            ASSERT_TRUE(advance(1));
            EXPECT_EQ(depth, 2u);
            EXPECT_EQ(colors, (std::vector<NetworKit::count>{1, 2, 0, 0, 0}));
            for (size_t i = depth; i < order.size(); ++i) {
                ASSERT_TRUE(assign(1));
            }
            EXPECT_FALSE(advance(1));
            EXPECT_EQ(rewinds, (std::vector<NetworKit::index>{4, 3, 1}));
        }

     private:
        std::vector<NetworKit::index> rewinds;

        bool backwards() override {
            rewinds.push_back(depth);
            for (size_t i = 0; i < order.size(); ++i) {
                EXPECT_EQ(colors[order[i]] != 0, i < depth);
            }
            return EnumerationVertexColoring::backwards();
        }
    };

    auto G = build_graph(5, {{0, 3}, {1, 4}, {2, 3}, {3, 4}}, false);
    Steps steps(G);
    steps.verify();
    verify_coloring(G, steps, 2);
}

TEST(VertexColoring, brelaz_continues_dsatur_from_the_selected_clique) {
    class CheckedBrelaz : public Koala::BrelazEnumerationVertexColoring {
     public:
        using BrelazEnumerationVertexColoring::BrelazEnumerationVertexColoring;

        /** Check the completed order and whether its bounds require enumeration. */
        void verify(
            const std::vector<NetworKit::node> &expected_order,
            NetworKit::count optimum, bool search) {
            run();
            EXPECT_EQ(order, expected_order);
            // On a fresh instance, only initialize() allocates the search colors.
            EXPECT_EQ(!colors.empty(), search);
            verify_coloring(graph, *this, optimum);
        }
    };

    // Smallest-last wins with 0,1,4. Vertices 3,5,6 tie on saturation, but 5
    // has three uncolored neighbors. Choosing it next reduces four colors to three.
    auto G = build_graph(
        7, {{0, 1}, {2, 3}, {0, 4}, {1, 4}, {3, 4}, {1, 5}, {2, 5}, {3, 5},
            {0, 6}, {2, 6}, {5, 6}}, false);
    CheckedBrelaz(G).verify({0, 1, 4, 5, 3, 2, 6}, 3, false);

    // The four-vertex clique survives, but continuing DSATUR needs five colors.
    G = build_graph(
        8, {{0, 1}, {0, 2}, {0, 4}, {0, 6}, {0, 7}, {1, 3}, {1, 6}, {1, 7},
            {2, 4}, {2, 5}, {2, 6}, {3, 4}, {3, 5}, {3, 6}, {3, 7}, {4, 5},
            {4, 7}, {5, 7}, {6, 7}}, false);
    CheckedBrelaz(G).verify({0, 1, 6, 7, 3, 2, 4, 5}, 4, true);

    // Equal clique sizes favor the four-color smallest-last trial. DSATUR
    // extends its clique 0,1,8 with 6, certifying the optimum immediately.
    G = build_graph(
        10, {{0, 1}, {0, 2}, {0, 4}, {0, 6}, {0, 7}, {0, 8}, {1, 5}, {1, 6},
             {1, 8}, {1, 9}, {2, 3}, {2, 4}, {2, 6}, {2, 8}, {2, 9}, {3, 4},
             {3, 6}, {4, 5}, {4, 7}, {4, 9}, {5, 7}, {5, 8}, {5, 9}, {6, 7},
             {6, 8}, {7, 9}, {8, 9}}, false);
    CheckedBrelaz(G).verify({0, 1, 8, 6, 2, 4, 7, 3, 5, 9}, 4, false);
}

TEST(VertexColoring, brelaz_seed_can_leave_saturated_vertices_with_no_uncolored_neighbors) {
    auto G = build_graph(7, {{1, 2}, {1, 3}, {2, 3}, {1, 4}, {4, 5}}, false);
    G.removeNode(0);
    const std::array<NetworKit::node, 2> seed{1, 2};
    std::vector<NetworKit::node> order;
    const auto colors = Koala::dsatur(G, order, seed);
    EXPECT_EQ(order, (std::vector<NetworKit::node>{1, 2, 3, 4, 5, 6}));
    EXPECT_EQ(colors[3], 3u);
}

TEST(VertexColoring, christofides_preserves_unused_predecessors) {
    auto G = build_graph(5, {{0, 3}, {1, 4}, {2, 3}, {3, 4}}, false);
    Koala::ChristofidesEnumerationVertexColoring algorithm(G);
    algorithm.run();
    // First fit gives 11123. Changing vertex 2 to color 2 blocks vertex 3.
    // Vertex 1 remains in CP from P(4), even though it is absent from P(3).
    const auto& paths = algorithm.getTransitiveClosure();
    EXPECT_TRUE(paths[1][4]);
    EXPECT_FALSE(paths[1][3]);
    verify_coloring(G, algorithm, 2);
    const std::array<NetworKit::count, 5> expected{1, 2, 1, 2, 1};
    for (auto u : G.nodeRange()) {
        EXPECT_EQ(algorithm.getColoring().at(u), expected[u]);
    }
}

TEST(VertexColoring, enumeration_restarts_after_backtracking) {
    // All four orders initially use four colors. Recoloring reduces this to three.
    auto G = build_graph(
        8, {{0, 3}, {0, 4}, {0, 5}, {0, 6}, {1, 2}, {1, 3}, {1, 4}, {1, 7},
            {2, 3}, {2, 6}, {2, 7}, {4, 5}, {4, 6}, {5, 7}}, false);
    Koala::BrownEnumerationVertexColoring brown(G);
    Koala::ChristofidesEnumerationVertexColoring christofides(G);
    Koala::BrelazEnumerationVertexColoring brelaz(G);
    class CheckedKorman : public Koala::KormanEnumerationVertexColoring {
     public:
        using KormanEnumerationVertexColoring::KormanEnumerationVertexColoring;

        /** Restart the independent check at the first selection of each run. */
        void run() override {
            start = 0;
            KormanEnumerationVertexColoring::run();
        }

     private:
        size_t start = 0;

        bool backwards() override {
            // Every candidate has the same palette. Count distinct prohibited
            // colors from the prefix independently of the ordering buckets.
            for (size_t i = start; i <= depth; ++i) {
                auto prohibited = [&](auto u) {
                    std::set<NetworKit::count> used;
                    for (size_t j = 0; j < i; ++j) {
                        if (graph.hasEdge(u, order[j])) {
                            used.insert(colors[order[j]]);
                        }
                    }
                    return used.size();
                };
                const auto selected = prohibited(order[i]);
                for (size_t j = i + 1; j < order.size(); ++j) {
                    EXPECT_GE(selected, prohibited(order[j]));
                }
            }
            const auto result = EnumerationVertexColoring::backwards();
            // The resumed vertex must consume its next color before reordering.
            start = depth + 1;
            return result;
        }
    };
    CheckedKorman korman(G);
    std::array<Koala::VertexColoring*, 4> algorithms{&brown, &christofides, &brelaz, &korman};
    auto check_all = [&](NetworKit::count expected) {
        for (auto algorithm : algorithms) {
            algorithm->run();
            verify_coloring(G, *algorithm, expected);
        }
    };
    check_all(3);
    EXPECT_FALSE(christofides.getTransitiveClosure()[5][6]);

    // The first proper three-coloring in each search order, indexed by vertex ID.
    // Brown uses 04561237, Brélaz 04561273, Christofides 01234567. Korman's
    // order when the optimum is found is 06457213, after a suffix change.
    const std::array<NetworKit::count, 8> first_glf{1, 3, 1, 2, 2, 3, 3, 2};
    const std::array<NetworKit::count, 8> first_id{1, 2, 1, 3, 3, 2, 2, 3};
    for (auto u : G.nodeRange()) {
        EXPECT_EQ(brown.getColoring().at(u), first_glf[u]);
        EXPECT_EQ(brelaz.getColoring().at(u), first_glf[u]);
        EXPECT_EQ(christofides.getColoring().at(u), first_id[u]);
        EXPECT_EQ(korman.getColoring().at(u), first_id[u]);
    }

    G.addEdge(5, 6);  // Complete the clique on 0, 4, 5, 6.
    check_all(4);
    EXPECT_TRUE(christofides.getTransitiveClosure()[5][6]);

    G.removeEdge(5, 6);
    check_all(3);
    EXPECT_FALSE(christofides.getTransitiveClosure()[5][6]);
}

TEST(VertexColoring, exact_on_all_graphs_through_six_vertices) {
    for (uint32_t n = 0; n <= 6; ++n) {
        const auto limit = 1u << ((n * n - n) / 2);
        for (uint32_t mask = 0; mask < limit; ++mask) {
            SCOPED_TRACE(testing::Message() << "n=" << n << " mask=" << mask);
            NetworKit::Graph G(n);
            std::array<uint32_t, 6> neighbors{};
            uint32_t bit = 1;
            for (uint32_t u = 0; u < n; ++u) {
                for (uint32_t v = 0; v < u; ++v, bit <<= 1) {
                    if (mask & bit) {
                        G.addEdge(u, v);
                        neighbors[u] |= 1u << v;
                        neighbors[v] |= 1u << u;
                    }
                }
            }

            // Partition each subset into independent sets, independently of vertex order.
            std::array<uint32_t, 64> optimum{};
            for (uint32_t s = 1; s < (1u << n); ++s) {
                optimum[s] = n;
                for (auto t = s; t; t = (t - 1) & s) {
                    bool stable = true;
                    for (uint32_t u = 0; u < n; ++u) {
                        if ((t & (1u << u)) && (neighbors[u] & t)) {
                            stable = false;
                            break;
                        }
                    }
                    if (stable) {
                        optimum[s] = std::min(optimum[s], 1 + optimum[s ^ t]);
                    }
                }
            }
            auto check_exact = [&](auto algorithm) {
                algorithm.run();
                verify_coloring(G, algorithm, optimum[(1u << n) - 1]);
            };
            // GLF counts all earlier neighbors, then breaks ties by original degree.
            uint32_t placed = 0;
            for (auto u : Koala::greedy_largest_first(G)) {
                const auto priority = [&](auto v) {
                    return std::pair(
                        std::popcount(neighbors[v] & placed), std::popcount(neighbors[v]));
                };
                for (uint32_t v = 0; v < n; ++v) {
                    if (!(placed & (1u << v))) {
                        EXPECT_GE(priority(u), priority(v));
                    }
                }
                placed |= 1u << u;
            }
            check_exact(Koala::BrownEnumerationVertexColoring(G));
            Koala::ChristofidesEnumerationVertexColoring christofides(G);
            christofides.run();
            verify_coloring(G, christofides, optimum[(1u << n) - 1]);
            const auto& closure = christofides.getTransitiveClosure();
            for (uint32_t u = 0; u < n; ++u) {
                // Propagate from the source along increasing edges.
                uint32_t reached = 1u << u;
                for (uint32_t v = u; v < n; ++v) {
                    if (reached & (1u << v)) {
                        reached |= neighbors[v] & ~((2u << v) - 1);
                    }
                }
                for (uint32_t v = 0; v < n; ++v) {
                    EXPECT_EQ(closure[u][v], u != v && (reached & (1u << v)));
                }
            }
            check_exact(Koala::BrelazEnumerationVertexColoring(G));
            check_exact(Koala::KormanEnumerationVertexColoring(G));
        }
    }
}

TEST(PerfectGraphVertexColoring, normalizes_overlapping_dual_facets) {
    // Every maximal stable set contains the isolate. The dual for the triangle
    // has three unit clique rows and multiplier 2 for the isolate's -x_u <= 0.
    // Normalization removes its first two occurrences before selecting C_1.
    auto G = build_graph(4, {{0, 1}, {0, 2}, {1, 2}}, false);
    Koala::PerfectGraphVertexColoring algorithm(G);
    algorithm.run();
    verify_coloring(G, algorithm, 3);
    EXPECT_EQ(algorithm.getColoring().at(3), 3u);
}

TEST(PerfectGraphVertexColoring, successive_maximum_cliques) {
    // All four edges of the cycle are maximum cliques. The first class must
    // meet all four even if the first witness contains only vertices 0 and 1.
    auto G = build_graph(4, {{0, 1}, {1, 2}, {2, 3}, {3, 0}}, false);
    Koala::PerfectGraphVertexColoring algorithm(G);
    algorithm.run();
    verify_coloring(G, algorithm, 2);
    EXPECT_EQ(algorithm.getColoring().at(0), algorithm.getColoring().at(2));
    EXPECT_EQ(algorithm.getColoring().at(1), algorithm.getColoring().at(3));
}
