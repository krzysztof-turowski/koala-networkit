#include <algorithm>
#include <array>
#include <bit>
#include <list>
#include <numeric>
#include <random>
#include <stdexcept>
#include <type_traits>
#include <typeinfo>
#include <utility>
#include <vector>

#include <gtest/gtest.h>

#include "clique/CographClique.hpp"
#include "coloring/CographVertexColoring.hpp"
#include "independent_set/CographIndependentSet.hpp"
#include "pathwidth/CographPathwidth.hpp"
#include "recognition/ChordalGraphRecognition.hpp"
#include "recognition/CographRecognition.hpp"
#include "recognition/PerfectGraphRecognition.hpp"
#include "test/helpers.hpp"

struct GraphRecognitionParameters {
    int N;
    std::list<std::pair<int, int>> E;
    bool is_recognized;
};

auto perfect_graphs = testing::Values(
    GraphRecognitionParameters{0, {}, true}, GraphRecognitionParameters{1, {}, true},
    GraphRecognitionParameters{4, {}, true},
    GraphRecognitionParameters{4, {{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}}, true},
    GraphRecognitionParameters{4, {{0, 1}, {0, 2}, {1, 3}, {2, 3}}, true},
    GraphRecognitionParameters{5, {{0, 1}, {1, 2}, {2, 3}, {3, 4}, {4, 0}}, false},
    GraphRecognitionParameters{6, {{0, 1}, {1, 2}, {3, 4}, {4, 5}}, true},
    GraphRecognitionParameters{6, {{0, 1}, {1, 2}, {2, 3}, {3, 4}, {4, 0}}, false},
    GraphRecognitionParameters{5, {{0, 1}, {0, 2}, {0, 3}, {3, 1}, {4, 3}}, true},
    GraphRecognitionParameters{
        7, {{0, 1}, {1, 2}, {2, 4}, {4, 5}, {5, 6}, {2, 6}, {2, 3}, {3, 4}, {0, 2}, {1, 4}}, true});

class PerfectGraphRecognitionTest : public testing::TestWithParam<GraphRecognitionParameters> {};

TEST_P(PerfectGraphRecognitionTest, test_perfect_graphs) {
    auto parameters = GetParam();
    NetworKit::Graph G = build_graph(parameters.N, parameters.E, false);
    auto algorithm = Koala::PerfectGraphRecognition(G);
    algorithm.run();

    auto is_perfect = algorithm.isPerfect();
    EXPECT_EQ(is_perfect, parameters.is_recognized);
}

INSTANTIATE_TEST_SUITE_P(test_perfect_graphs_example, PerfectGraphRecognitionTest, perfect_graphs);

auto cographs = testing::Values(
    GraphRecognitionParameters{0, {}, true}, GraphRecognitionParameters{1, {}, true},
    GraphRecognitionParameters{4, {}, true},
    GraphRecognitionParameters{4, {{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}}, true},
    GraphRecognitionParameters{4, {{0, 2}, {0, 3}, {1, 3}, {2, 3}}, true},
    GraphRecognitionParameters{4, {{0, 1}, {1, 2}, {2, 3}}, false},
    GraphRecognitionParameters{5, {{0, 3}, {0, 4}, {3, 4}, {1, 3}, {2, 4}}, false},
    GraphRecognitionParameters{3, {{0, 1}, {0, 2}}, true},
    GraphRecognitionParameters{5, {{0, 1}, {1, 2}, {2, 3}, {3, 4}, {2, 4}}, false},
    GraphRecognitionParameters{5, {{0, 1}, {1, 2}, {3, 4}}, true},
    GraphRecognitionParameters{5, {{0, 1}, {0, 2}, {0, 3}, {1, 3}, {3, 4}}, false},
    GraphRecognitionParameters{5, {{0, 1}, {1, 2}, {2, 3}, {1, 4}, {2, 4}}, false},
    GraphRecognitionParameters{
        7, {{0, 1}, {1, 2}, {0, 2}, {1, 4}, {2, 4}, {3, 2}, {3, 4}, {4, 5}, {5, 6}, {2, 6}}, false},
    GraphRecognitionParameters{
        7, {{0, 1}, {1, 2}, {0, 2}, {1, 4}, {2, 4}, {3, 2}, {3, 4}, {4, 5}, {5, 6}}, false});

template <typename Algorithm>
void verify_cograph_recognition(GraphRecognitionParameters parameters) {
    NetworKit::Graph G = build_graph(parameters.N, parameters.E, false);
    auto algorithm = Algorithm(G);
    algorithm.run();

    auto is_cograph = algorithm.isCograph();
    EXPECT_EQ(is_cograph, parameters.is_recognized);
}

class CographBCHPRecognitionTest : public testing::TestWithParam<GraphRecognitionParameters> {};
class CographCPSRecognitionTest : public testing::TestWithParam<GraphRecognitionParameters> {};
class CographDahlhausRecognitionTest : public testing::TestWithParam<GraphRecognitionParameters> {};
class CographHabibPaulRecognitionTest : public testing::TestWithParam<GraphRecognitionParameters> {
};

TEST_P(CographBCHPRecognitionTest, test_cographs) {
    verify_cograph_recognition<Koala::BretscherCorneilHabibPaulCographRecognition>(GetParam());
}

TEST_P(CographCPSRecognitionTest, test_cographs) {
    verify_cograph_recognition<Koala::CorneilPerlStewartCographRecognition>(GetParam());
}

TEST_P(CographDahlhausRecognitionTest, test_cographs) {
    verify_cograph_recognition<Koala::DahlhausCographRecognition>(GetParam());
}

TEST_P(CographHabibPaulRecognitionTest, test_cographs) {
    verify_cograph_recognition<Koala::HabibPaulCographRecognition>(GetParam());
}

INSTANTIATE_TEST_SUITE_P(test_cographs_bchp_example, CographBCHPRecognitionTest, cographs);
INSTANTIATE_TEST_SUITE_P(test_cographs_cps_example, CographCPSRecognitionTest, cographs);
INSTANTIATE_TEST_SUITE_P(test_cographs_dahlhaus_example, CographDahlhausRecognitionTest, cographs);
INSTANTIATE_TEST_SUITE_P(
    test_cographs_habib_paul_example, CographHabibPaulRecognitionTest, cographs);

// A simple graph on four vertices is a path iff its degrees are 1, 1, 2, 2.
static bool contains_induced_path(const NetworKit::Graph &G) {
    for (auto a : G.nodeRange()) {
        for (auto b : G.nodeRange()) {
            if (a >= b) {
                continue;
            }
            for (auto c : G.nodeRange()) {
                if (b >= c) {
                    continue;
                }
                for (auto d : G.nodeRange()) {
                    if (c >= d) {
                        continue;
                    }
                    std::array<int, 4> degrees{};
                    std::array vertices{a, b, c, d};
                    for (size_t i = 0; i < 4; ++i) {
                        for (size_t j = 0; j < i; ++j) {
                            if (G.hasEdge(vertices[i], vertices[j])) {
                                ++degrees[i];
                                ++degrees[j];
                            }
                        }
                    }
                    std::sort(degrees.begin(), degrees.end());
                    if (degrees == std::array{1, 1, 2, 2}) {
                        return true;
                    }
                }
            }
        }
    }
    return false;
}

static void verify_cograph_cotree(const NetworKit::Graph &G, const Koala::Cotree &tree) {
    if (!G.numberOfNodes()) {
        EXPECT_EQ(tree.getRoot(), NetworKit::none);
        EXPECT_EQ(tree.upperNodeIdBound(), 0);
        return;
    }
    ASSERT_LT(tree.getRoot(), tree.upperNodeIdBound());
    std::vector<NetworKit::node> leaves(G.upperNodeIdBound(), NetworKit::none);
    std::vector<bool> linked(tree.upperNodeIdBound());
    for (NetworKit::node i = 0; i < tree.upperNodeIdBound(); ++i) {
        const auto& node = tree.getNode(i);
        NetworKit::count degree = 0;
        auto previous = NetworKit::none;
        for (auto c = node.first_child; c != NetworKit::none; c = tree.getNode(c).next_sibling) {
            ASSERT_LT(c, tree.upperNodeIdBound());
            ASSERT_FALSE(linked[c]);
            linked[c] = true;
            ASSERT_EQ(tree.getNode(c).parent, i);
            ASSERT_EQ(tree.getNode(c).previous_sibling, previous);
            previous = c;
            ++degree;
        }
        ASSERT_EQ(degree, node.size);
        if (node.type == Koala::NodeType::LEAF) {
            ASSERT_EQ(degree, 0);
            ASSERT_TRUE(G.hasNode(node.number));
            ASSERT_EQ(leaves[node.number], NetworKit::none);
            leaves[node.number] = i;
        } else {
            ASSERT_TRUE(
                node.type == Koala::NodeType::UNION_NODE ||
                node.type == Koala::NodeType::COMPLEMENT_NODE);
            ASSERT_GE(node.size, 2);
        }
        if (i == tree.getRoot()) {
            EXPECT_EQ(node.parent, NetworKit::none);
        } else {
            ASSERT_LT(node.parent, tree.upperNodeIdBound());
            ASSERT_NE(tree.getNode(node.parent).type, node.type);
        }
    }
    ASSERT_FALSE(linked[tree.getRoot()]);
    ASSERT_EQ(std::count(linked.begin(), linked.end(), false), 1);
    for (auto u : G.nodeRange()) {
        ASSERT_NE(leaves[u], NetworKit::none);
        std::vector<bool> ancestors(tree.upperNodeIdBound());
        for (auto p = leaves[u]; p != NetworKit::none; p = tree.getNode(p).parent) {
            ASSERT_FALSE(ancestors[p]);
            ancestors[p] = true;
        }
        for (auto v : G.nodeRange()) {
            if (v >= u) {
                continue;
            }
            auto p = leaves[v];
            while (p != NetworKit::none && !ancestors[p]) {
                p = tree.getNode(p).parent;
            }
            ASSERT_NE(p, NetworKit::none);
            ASSERT_EQ(tree.getNode(p).type == Koala::NodeType::COMPLEMENT_NODE, G.hasEdge(u, v));
        }
    }
}

static void verify_path(const NetworKit::Graph &G, const std::array<NetworKit::node, 4> &path) {
    for (size_t j = 0; j < path.size(); ++j) {
        ASSERT_TRUE(G.hasNode(path[j]));
        for (size_t i = 0; i < j; ++i) {
            ASSERT_NE(path[i], path[j]);
            ASSERT_EQ(G.hasEdge(path[i], path[j]), j == i + 1);
        }
    }
}

// Enumerate modules by the definition in section 2 of Habib-Paul. A strong
// module overlaps no other module and must be an interval of a factorizing order.
static void verify_factorizing_order(
    const NetworKit::Graph &G, const std::vector<NetworKit::node> &order) {
    std::vector<unsigned> neighbors(order.size());
    for (size_t i = 0; i < order.size(); ++i) {
        for (size_t j = 0; j < order.size(); ++j) {
            if (G.hasEdge(order[i], order[j])) {
                neighbors[i] |= 1u << j;
            }
        }
    }
    std::vector<unsigned> modules;
    for (unsigned set = 1; set < (1u << order.size()); ++set) {
        bool module = true;
        for (size_t i = 0; i < order.size(); ++i) {
            auto inside = neighbors[i] & set;
            if (!(set & (1u << i)) && inside && inside != set) {
                module = false;
                break;
            }
        }
        if (module) {
            modules.push_back(set);
        }
    }
    for (auto set : modules) {
        bool strong = std::none_of(
            modules.begin(), modules.end(), [set](unsigned other) {
                return (set & other) && (set & ~other) && (other & ~set);
            });
        if (strong) {
            ASSERT_EQ(
                std::bit_width(set) - std::countr_zero(set),
                static_cast<unsigned>(std::popcount(set)));
        }
    }
}

static void verify_recognizers(const NetworKit::Graph &G, bool expected, bool repeat = false) {
    Koala::BretscherCorneilHabibPaulCographRecognition bchp(G);
    Koala::CorneilPerlStewartCographRecognition cps(G);
    Koala::DahlhausCographRecognition dahlhaus(G);
    Koala::HabibPaulCographRecognition hp(G);
    std::array<Koala::CographRecognition*, 4> recognizers{&bchp, &cps, &dahlhaus, &hp};
    if (repeat) {
        EXPECT_THROW(hp.getPermutation(), std::runtime_error);
        EXPECT_THROW(hp.getResidualVertices(), std::runtime_error);
    }
    for (auto algorithm : recognizers) {
        if (repeat) {
            EXPECT_THROW(algorithm->isCograph(), std::runtime_error);
            EXPECT_THROW(algorithm->getState(), std::runtime_error);
            EXPECT_THROW(algorithm->check(), std::runtime_error);
            EXPECT_THROW(algorithm->getCotree(), std::runtime_error);
            algorithm->run();
            EXPECT_EQ(algorithm->isCograph(), expected);
        }
        algorithm->run();
        ASSERT_EQ(algorithm->isCograph(), expected) << typeid(*algorithm).name();
        if (repeat) {
            EXPECT_NO_THROW(algorithm->check());
        }
    }
    const auto& order = hp.getPermutation();
    auto ids = order;
    std::sort(ids.begin(), ids.end());
    auto range = G.nodeRange();
    ASSERT_TRUE(std::equal(ids.begin(), ids.end(), range.begin(), range.end()));
    if (expected) {
        for (auto algorithm : recognizers) {
            verify_cograph_cotree(G, algorithm->getCotree());
        }
        if (ids.size() <= 6) {
            verify_factorizing_order(G, order);
        }
        if (repeat) {
            EXPECT_THROW(hp.getResidualVertices(), std::logic_error);
        }
    } else {
        auto& residual = hp.getResidualVertices();
        NetworKit::Graph obstruction(residual.size());
        for (size_t j = 0; j < residual.size(); ++j) {
            ASSERT_TRUE(G.hasNode(residual[j]));
            for (size_t i = 0; i < j; ++i) {
                ASSERT_NE(residual[i], residual[j]);
                if (G.hasEdge(residual[i], residual[j])) {
                    obstruction.addEdge(i, j);
                }
            }
        }
        EXPECT_TRUE(contains_induced_path(obstruction));
        for (size_t j = 1; j < residual.size(); ++j) {
            bool distinguished = false;
            for (size_t k = 0; k < residual.size(); ++k) {
                if (k != j && k != j - 1 &&
                    obstruction.hasEdge(k, j) != obstruction.hasEdge(k, j - 1)) {
                    distinguished = true;
                    break;
                }
            }
            ASSERT_TRUE(distinguished);
        }
        if (repeat) {
            for (auto algorithm : recognizers) {
                EXPECT_THROW(algorithm->getCotree(), std::logic_error);
            }
        }
        EXPECT_EQ(hp.cotree.upperNodeIdBound(), 0);
        EXPECT_EQ(hp.cotree.getRoot(), NetworKit::none);
    }
}

TEST(CographRecognition, all_labeled_graphs_through_six_vertices) {
    for (unsigned n = 0; n <= 6; ++n) {
        unsigned edges = n * (n - 1) / 2;
        for (unsigned mask = 0; mask < (1u << edges); ++mask) {
            NetworKit::Graph G(n);
            unsigned bit = 0;
            for (unsigned v = 1; v < n; ++v) {
                for (unsigned u = 0; u < v; ++u, ++bit) {
                    if (mask & (1u << bit)) {
                        G.addEdge(v, u);
                    }
                }
            }
            SCOPED_TRACE(testing::Message() << "n=" << n << " mask=" << mask);
            ASSERT_NO_FATAL_FAILURE(verify_recognizers(G, !contains_induced_path(G)));
        }
    }
}

// The leaf sets of the known construction tree are strong modules when adjacent
// operation types alternate and each internal node has at least two children.
static void join_or_union(
    const std::vector<NetworKit::node> &vertices, NetworKit::index begin, NetworKit::index end,
    bool join, std::mt19937 &rng, std::vector<std::pair<NetworKit::node, NetworKit::node>> &edges,
    std::vector<std::pair<NetworKit::index, NetworKit::index>> &modules) {
    if (end - begin < 2) {
        return;
    }
    modules.emplace_back(begin, end);
    auto mid = std::uniform_int_distribution<NetworKit::index>(begin + 1, end - 1)(rng);
    if (join) {
        for (auto i = begin; i < mid; ++i) {
            for (auto j = mid; j < end; ++j) {
                edges.emplace_back(vertices[i], vertices[j]);
            }
        }
    }
    join_or_union(vertices, begin, mid, !join, rng, edges, modules);
    join_or_union(vertices, mid, end, !join, rng, edges, modules);
}

TEST(CographRecognition, generated_graphs_with_shuffled_adjacency) {
    std::mt19937 rng(1985);
    constexpr NetworKit::count n = 32;
    std::vector<NetworKit::node> vertices(n);
    std::iota(vertices.begin(), vertices.end(), NetworKit::node{0});
    for (int trial = 0; trial < 12; ++trial) {
        SCOPED_TRACE(trial);
        std::shuffle(vertices.begin(), vertices.end(), rng);
        std::vector<std::pair<NetworKit::node, NetworKit::node>> edges;
        std::vector<std::pair<NetworKit::index, NetworKit::index>> modules;
        if (trial % 3 == 0) {
            for (auto v : vertices) {
                for (auto u : vertices) {
                    if (u < v && std::bernoulli_distribution(0.35)(rng)) {
                        edges.emplace_back(u, v);
                    }
                }
            }
        } else {
            join_or_union(vertices, 0, n, trial % 2, rng, edges, modules);
        }
        for (int pass = 0; pass < 2; ++pass) {
            std::shuffle(edges.begin(), edges.end(), rng);
            NetworKit::Graph G(n);
            for (auto [u, v] : edges) {
                G.addEdge(u, v);
            }
            bool accepted = !contains_induced_path(G);
            ASSERT_NO_FATAL_FAILURE(verify_recognizers(G, accepted));
            if (!modules.empty()) {
                ASSERT_TRUE(accepted);
                Koala::HabibPaulCographRecognition hp(G);
                hp.run();
                const auto& order = hp.getPermutation();
                std::vector<NetworKit::index> rank(n);
                for (NetworKit::index i = 0; i < n; ++i) {
                    rank[order[i]] = i;
                }
                for (auto [begin, end] : modules) {
                    auto low = rank[vertices[begin]], high = low;
                    for (auto i = begin + 1; i < end; ++i) {
                        low = std::min(low, rank[vertices[i]]);
                        high = std::max(high, rank[vertices[i]]);
                    }
                    EXPECT_EQ(high - low + 1, end - begin);
                }
            }
        }
    }
}

TEST(CographRecognition, weighted_indexed_edges_and_sparse_vertex_ids) {
    NetworKit::Graph G(21, true, false, true);
    for (auto v : {0, 1, 4, 7, 9, 10, 12, 14, 17, 18, 19, 20}) {
        G.removeNode(v);
    }
    G.addEdge(2, 3, 3.5);
    G.addEdge(3, 5, -1.0);
    verify_recognizers(G, true, true);
    G.addEdge(5, 6, 3.5);
    verify_recognizers(G, false, true);
}

TEST(CographRecognition, frozen_nonneighbor_cell_split_by_a_later_pivot) {
    // At pivot 0 in the order 0,2,1,3,4 the cell {3,4} is frozen together.
    NetworKit::Graph G = build_graph(5, {{0, 2}, {2, 1}, {1, 3}}, false);
    verify_recognizers(G, false);
    NetworKit::Graph complement(5);
    for (unsigned j = 1; j < 5; ++j) {
        for (unsigned i = 0; i < j; ++i) {
            if (!G.hasEdge(i, j)) {
                complement.addEdge(i, j);
            }
        }
    }
    verify_recognizers(complement, false);
}

TEST(CographRecognition, incremental_insertion_figures_one_to_three) {
    // Corneil-Perl-Stewart figures 1-3, a,...,f,x,z in insertion order.
    auto G = build_graph(
        6, {{0, 1}, {0, 3}, {0, 4}, {0, 5}, {1, 3}, {1, 4}, {1, 5}, {2, 3}, {2, 4}, {2, 5}}, false);
    verify_recognizers(G, true);
    auto x = G.addNode();
    for (auto v : {0, 3, 4, 5}) {
        G.addEdge(v, x);
    }
    verify_recognizers(G, true);
    auto z = G.addNode();
    for (auto v : {0, 2, 3, 4, 5}) {
        G.addEdge(v, z);
    }
    verify_path(G, {1, 0, z, 2});
    verify_recognizers(G, false);
}

TEST(CographRecognition, habib_paul_appendix_figure_seven) {
    // Reconstruct the graph from the series nodes in the published cotree.
    auto G = build_graph(13, {{6, 10}, {1, 4}, {7, 9}, {5, 12}}, false);
    for (auto v : {3, 1, 4, 8, 7, 9}) {
        G.addEdge(0, v);
    }
    for (auto u : {3, 1, 4}) {
        for (auto v : {8, 7, 9}) {
            G.addEdge(u, v);
        }
    }
    for (auto u : {6, 10, 0, 3, 1, 4, 8, 7, 9}) {
        for (auto v : {11, 5, 12}) {
            G.addEdge(u, v);
        }
    }
    Koala::HabibPaulCographRecognition hp(G);
    hp.run();
    ASSERT_TRUE(hp.isCograph());
    verify_factorizing_order(G, hp.getPermutation());
    verify_cograph_cotree(G, hp.getCotree());
}

TEST(CographRecognition, residual_may_contain_nonconsecutive_twins) {
    auto G = build_graph(5, {{0, 2}, {1, 2}, {2, 3}, {1, 4}}, false);
    Koala::HabibPaulCographRecognition hp(G);
    hp.run();
    ASSERT_FALSE(hp.isCograph());
    const auto& residual = hp.getResidualVertices();
    ASSERT_EQ(residual.size(), 5);
    auto a = std::find(residual.begin(), residual.end(), 0);
    auto b = std::find(residual.begin(), residual.end(), 3);
    ASSERT_NE(a, residual.end());
    ASSERT_NE(b, residual.end());
    EXPECT_GT(std::max(a, b) - std::min(a, b), 1);
}

TEST(CographRecognition, dahlhaus_verifies_adjacency_after_the_edge_count_matches) {
    auto G = build_graph(5, {{1, 2}, {0, 3}, {1, 3}, {2, 3}, {0, 4}, {2, 4}}, false);
    Koala::DahlhausCographRecognition rejected(G);
    rejected.run();
    EXPECT_FALSE(rejected.isCograph());

    // The candidate cotree for G represents this six-edge cograph.
    NetworKit::Graph candidate(G);
    candidate.removeEdge(2, 4);
    candidate.addEdge(3, 4);
    ASSERT_EQ(candidate.numberOfEdges(), G.numberOfEdges());
    Koala::DahlhausCographRecognition accepted(candidate);
    accepted.run();
    ASSERT_TRUE(accepted.isCograph());
    verify_cograph_cotree(candidate, accepted.getCotree());
}

TEST(CographRecognition, empty_cotree_consumers) {
    static_assert(!std::is_constructible_v<
                  Koala::CographMaxClique, const NetworKit::Graph&, Koala::Cotree&&>);
    static_assert(!std::is_constructible_v<
                  Koala::CographIndependentSet, const NetworKit::Graph&, Koala::Cotree&&>);
    static_assert(!std::is_constructible_v<
                  Koala::CographVertexColoring, const NetworKit::Graph&, Koala::Cotree&&>);
    static_assert(!std::is_constructible_v<
                  Koala::CographPathwidth, const NetworKit::Graph&, Koala::Cotree&&>);
    static_assert(!std::is_constructible_v<
                  Koala::CographPathwidth, NetworKit::Graph&&, const Koala::Cotree&>);
    static_assert(!std::is_constructible_v<
                  Koala::CographMaxClique, NetworKit::Graph&&, const Koala::Cotree&>);
    static_assert(!std::is_constructible_v<
                  Koala::CographIndependentSet, NetworKit::Graph&&, const Koala::Cotree&>);
    static_assert(!std::is_constructible_v<
                  Koala::CographVertexColoring, NetworKit::Graph&&, const Koala::Cotree&>);
    static_assert(!std::is_constructible_v<
                  Koala::BretscherCorneilHabibPaulCographRecognition, NetworKit::Graph&&>);
    static_assert(
        !std::is_constructible_v<Koala::CorneilPerlStewartCographRecognition, NetworKit::Graph&&>);
    static_assert(!std::is_constructible_v<Koala::DahlhausCographRecognition, NetworKit::Graph&&>);
    static_assert(!std::is_constructible_v<Koala::HabibPaulCographRecognition, NetworKit::Graph&&>);
    const NetworKit::Graph G;
    Koala::HabibPaulCographRecognition hp(G);
    hp.run();
    ASSERT_TRUE(hp.isCograph());
    Koala::CographMaxClique clique(G, hp.getCotree());
    Koala::CographVertexColoring coloring(G, hp.getCotree());
    Koala::CographIndependentSet independent(G, hp.getCotree());
    Koala::CographPathwidth pathwidth(G, hp.getCotree());
    clique.run();
    coloring.run();
    independent.run();
    pathwidth.run();
    EXPECT_TRUE(clique.getMaxClique().empty());
    EXPECT_TRUE(coloring.getColoring().empty());
    EXPECT_TRUE(independent.getIndependentSet().empty());
    EXPECT_EQ(pathwidth.getPathwidthSize(), 0);
}

TEST(CographRecognition, recognizers_and_cotree_consumers_borrow_their_inputs) {
    NetworKit::Graph G;
    Koala::BretscherCorneilHabibPaulCographRecognition bchp(G);
    Koala::CorneilPerlStewartCographRecognition cps(G);
    Koala::DahlhausCographRecognition dahlhaus(G);
    Koala::HabibPaulCographRecognition hp(G);
    std::array<Koala::CographRecognition*, 4> recognizers{&bchp, &cps, &dahlhaus, &hp};
    hp.run();
    const auto& tree = hp.getCotree();
    Koala::CographMaxClique clique(G, tree);
    Koala::CographIndependentSet independent(G, tree);
    Koala::CographVertexColoring coloring(G, tree);
    Koala::CographPathwidth pathwidth(G, tree);

    G.addNodes(4);
    G.addEdge(0, 1);
    G.addEdge(2, 3);
    for (auto recognizer : recognizers) {
        recognizer->run();
        ASSERT_TRUE(recognizer->isCograph());
        verify_cograph_cotree(G, recognizer->getCotree());
    }
    clique.run();
    independent.run();
    coloring.run();
    pathwidth.run();
    EXPECT_EQ(clique.getMaxClique().size(), 2);
    EXPECT_EQ(independent.getIndependentSet().size(), 2);
    EXPECT_EQ(coloring.getColoring().size(), 4);
    EXPECT_EQ(pathwidth.getPathwidthSize(), 1);
    coloring.check();

    G.addEdge(1, 2);
    for (auto recognizer : recognizers) {
        recognizer->run();
        EXPECT_FALSE(recognizer->isCograph());
    }
}

TEST(CographRecognition, constructor_requires_simple_undirected_storage) {
    auto verify_invalid_input = [](const NetworKit::Graph &G) {
        EXPECT_THROW(Koala::BretscherCorneilHabibPaulCographRecognition{G}, std::runtime_error);
        EXPECT_THROW(Koala::CorneilPerlStewartCographRecognition{G}, std::runtime_error);
        EXPECT_THROW(Koala::DahlhausCographRecognition{G}, std::runtime_error);
        EXPECT_THROW(Koala::HabibPaulCographRecognition{G}, std::runtime_error);
    };
    verify_invalid_input(NetworKit::Graph(0, false, true));
    NetworKit::Graph directed(2, false, true);
    directed.addEdge(0, 1);
    verify_invalid_input(directed);
    directed.addEdge(1, 0);
    verify_invalid_input(directed);
    NetworKit::Graph loop(1);
    loop.addEdge(0, 0);
    verify_invalid_input(loop);
    NetworKit::Graph parallel(2);
    parallel.addEdge(0, 1);
    parallel.addEdge(0, 1);
    verify_invalid_input(parallel);
}

TEST(CographRecognition, high_degree_and_oversized_complement_branches) {
    // All vertices of K_30 minus a matching are high. An additional isolated
    // vertex makes the dense core an oversized nonneighbor component.
    NetworKit::Graph G(30);
    for (unsigned v = 0; v < 30; ++v) {
        for (unsigned u = 0; u < v; ++u) {
            if (u / 2 != v / 2) {
                G.addEdge(u, v);
            }
        }
    }
    verify_recognizers(G, true);
    G.addNode();
    verify_recognizers(G, true);
    G.removeEdge(0, 2);
    verify_recognizers(G, false);
}

auto chordal_graphs = testing::Values(
    GraphRecognitionParameters{0, {}, true}, GraphRecognitionParameters{1, {}, true},
    GraphRecognitionParameters{4, {}, true},
    GraphRecognitionParameters{4, {{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}}, true},
    GraphRecognitionParameters{4, {{0, 1}, {1, 2}, {2, 3}, {3, 0}, {0, 2}}, true},
    GraphRecognitionParameters{4, {{0, 1}, {1, 2}, {2, 3}, {3, 0}}, false},
    GraphRecognitionParameters{5, {{0, 1}, {1, 2}, {2, 3}, {3, 4}, {4, 0}}, false},
    GraphRecognitionParameters{4, {{0, 1}, {0, 2}, {0, 3}}, true},
    GraphRecognitionParameters{
        5, {{0, 1}, {0, 2}, {0, 3}, {0, 4}, {1, 2}, {1, 3}, {1, 4}, {2, 3}, {2, 4}, {3, 4}}, true},
    GraphRecognitionParameters{5, {{0, 1}, {1, 2}, {2, 0}, {3, 4}}, true},
    GraphRecognitionParameters{
        6, {{0, 1}, {1, 2}, {2, 3}, {3, 4}, {4, 5}, {5, 0}, {1, 4}, {1, 5}, {2, 4}}, true},
    GraphRecognitionParameters{5, {{0, 1}, {1, 2}, {2, 3}, {3, 0}, {0, 4}}, false});

template <typename Algorithm>
void verify_chordal_recognition(GraphRecognitionParameters parameters) {
    NetworKit::Graph G = build_graph(parameters.N, parameters.E, false);
    auto algorithm = Algorithm(G);
    algorithm.run();

    auto is_chordal = algorithm.isChordal();
    EXPECT_EQ(is_chordal, parameters.is_recognized);
}

class ChordalGraphMCSRecognitionTest : public testing::TestWithParam<GraphRecognitionParameters> {};
class ChordalGraphLexBFSRecognitionTest
    : public testing::TestWithParam<GraphRecognitionParameters> {};

TEST_P(ChordalGraphMCSRecognitionTest, test_chordal_graphs) {
    verify_chordal_recognition<Koala::MaximumCardinalitySearchChordalGraphRecognition>(GetParam());
}

TEST_P(ChordalGraphLexBFSRecognitionTest, test_chordal_graphs) {
    verify_chordal_recognition<Koala::LexBFSChordalGraphRecognition>(GetParam());
}

TEST(ChordalRecognition, lexbfs_reverses_visit_order_for_sparse_vertex_ids) {
    // Visiting the star center first makes the forward order invalid for elimination.
    auto G = build_graph(9, {{1, 7}, {1, 3}, {1, 5}}, false);
    for (auto v : {0, 2, 4, 6}) {
        G.removeNode(v);
    }
    Koala::LexBFSChordalGraphRecognition recognition(G);
    for (int run = 0; run < 2; ++run) {
        recognition.run();
        ASSERT_TRUE(recognition.isChordal());
        const auto& peo = recognition.getPEO();
        const std::vector<NetworKit::node> expected{NetworKit::none, 8, 7, 5, 3, 1};
        ASSERT_EQ(peo.alpha_inv, expected);
        for (size_t i = 1; i < expected.size(); ++i) {
            EXPECT_EQ(peo.alpha.at(expected[i]), i);
        }
    }
}

TEST(ChordalRecognition, lexbfs_rejects_invalid_input_before_publishing_a_result) {
    NetworKit::Graph G(1);
    G.addEdge(0, 0);
    Koala::LexBFSChordalGraphRecognition recognition(G);
    EXPECT_THROW(recognition.run(), std::invalid_argument);
    EXPECT_THROW(recognition.getState(), std::runtime_error);
}

INSTANTIATE_TEST_SUITE_P(test_chordal_graphs_mcs, ChordalGraphMCSRecognitionTest, chordal_graphs);
INSTANTIATE_TEST_SUITE_P(
    test_chordal_graphs_lexbfs, ChordalGraphLexBFSRecognitionTest, chordal_graphs);
