#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <list>
#include <stdexcept>
#include <tuple>
#include <utility>
#include <vector>

#include <networkit/auxiliary/Random.hpp>
#include <networkit/graph/GraphTools.hpp>
#include "cpp/mst/MinimumSpanningTreeInternal.hpp"
#include "graph/GraphTools.hpp"
#include "mst/MinimumSpanningTree.hpp"
#include "structures/lca/OptimalLCA.hpp"

#include "test/helpers.hpp"

struct SpanningTreeParameters {
    int N;
    std::list<std::tuple<int, int, int>> EW;
    int treeWeight;
};

auto example_graphs = testing::Values(
    SpanningTreeParameters { 1, {}, 0 },
    SpanningTreeParameters { 2, { { 0, 1, 7 } }, 7 },
    SpanningTreeParameters { 3, { { 0, 1, 9 }, { 0, 2, 3 }, { 1, 2, 4 } }, 7 },
    SpanningTreeParameters {
        4, { { 0, 1, 1 }, { 1, 2, 1 }, { 2, 3, 1 }, { 3, 0, 1 }, { 0, 2, 5 } }, 3 },
    SpanningTreeParameters {
        4, { { 0, 1, 10 }, { 0, 2, 5 }, { 1, 2, 15 }, { 1, 3, 5 }, { 2, 3, 10 } }, 20 },
    SpanningTreeParameters {
        5, { { 0, 1, 8 }, { 0, 2, 2 }, { 1, 2, 3 }, { 1, 3, 1 }, { 2, 4, 4 },
             { 3, 4, 7 } }, 10 },
    SpanningTreeParameters {
        10, { {0, 3, 1}, {7, 8, 2}, {6, 9, 3}, {4, 5, 4}, {1, 2, 5}, {0, 1, 6},
              {2, 6, 7}, {8, 9, 8}, {5, 6, 9}, {4, 8, 10}, {1, 4, 11}, {3, 7, 12},
              {3, 4, 13} }, 45 },
    SpanningTreeParameters {
        17, { {0, 1, 81}, {0, 5, 92}, {0, 14, 167}, {0, 16, 1}, {1, 15, 3}, {1, 6, 14},
              {1, 11, 52}, {2, 6, 115}, {2, 14, 4}, {3, 1, 140}, {3, 4, 120}, {3, 6, 94},
              {3, 13, 5}, {4, 6, 32}, {4, 12, 6}, {5, 1, 181}, {5, 4, 165}, {5, 11, 7},
              {6, 10, 2}, {7, 0, 90}, {7, 2, 84}, {7, 9, 8}, {7, 11, 26}, {8, 5, 127},
              {8, 12, 193}, {8, 14, 9}, {9, 6, 102}, {9, 11, 113}, {9, 13, 103}, {10, 11, 122},
              {10, 14, 153}, {11, 6, 179}, {11, 15, 136}, {12, 13, 24}, {13, 1, 190},
              {13, 4, 148}, {13, 6, 44}, {14, 4, 75}, {14, 7, 64}, {14, 11, 93}, {15, 6, 192},
              {15, 12, 34}, {16, 2, 95} }, 338 },
    SpanningTreeParameters{
        17, { {0, 2, 509}, {0, 4, 574}, {0, 6, 478}, {0, 8, 31}, {0, 11, 293}, {0, 12, 977},
              {0, 16, 1}, {1, 0, 404}, {1, 3, 306}, {1, 5, 292}, {1, 9, 872}, {1, 10, 222},
              {1, 11, 980}, {1, 15, 2}, {2, 3, 656}, {2, 6, 792}, {2, 9, 743}, {2, 14, 3},
              {2, 15, 333}, {3, 4, 561}, {3, 5, 286}, {3, 6, 318}, {3, 7, 469}, {3, 8, 544},
              {3, 12, 847}, {3, 13, 4}, {4, 5, 798}, {4, 7, 936}, {4, 10, 933}, {4, 12, 5},
              {4, 14, 226}, {5, 6, 747}, {5, 8, 429}, {5, 11, 6}, {5, 12, 620}, {6, 7, 322},
              {6, 10, 7}, {7, 8, 756}, {7, 9, 8}, {7, 11, 776}, {8, 14, 30}, {9, 12, 617},
              {9, 13, 341}, {10, 11, 835}, {11, 16, 316}, {12, 15, 948}, {12, 16, 40},
              {13, 16, 727} }, 1552 }
);

template <class Algorithm>
void expect_mst_can_run_twice() {
    auto G = build_graph(
        4, {{0, 1, 10}, {0, 2, 5}, {1, 2, 15}, {1, 3, 5}, {2, 3, 10}}, false);
    auto mst = Algorithm(G);

    for (int iteration = 0; iteration < 2; ++iteration) {
        mst.run();
        int tree_weight = 0;
        mst.getForest().forEdges(
            [&](NetworKit::node, NetworKit::node, NetworKit::edgeweight weight) {
                tree_weight += weight;
            });
        EXPECT_EQ(mst.getForest().numberOfEdges(), 3);
        EXPECT_EQ(tree_weight, 20);
        mst.check();
    }
}

void expect_approximate_mst_can_run_twice() {
    auto G = build_graph(
        4, {{0, 1, 10}, {0, 2, 5}, {1, 2, 15}, {1, 3, 5}, {2, 3, 10}}, false);
    auto mst = Koala::ChazelleRubinfeldTrevisanMinimumSpanningTree(G);
    constexpr unsigned int max_weight = 15;
    constexpr float eps = 0.45;

    for (int iteration = 0; iteration < 2; ++iteration) {
        mst.run(max_weight, eps);
        EXPECT_GE(mst.getTreeWeight(), 20 * (1 - eps));
        EXPECT_LE(mst.getTreeWeight(), 20 * (1 + eps));
    }
}

template <class Algorithm>
void expect_mst_rejects_directed_graph() {
    auto G = build_graph(2, {{0, 1, 1}}, true);
    auto mst = Algorithm(G);

    EXPECT_THROW(mst.run(), std::runtime_error);
}

template <class Algorithm>
class MinimumSpanningTreeTest : public testing::TestWithParam<SpanningTreeParameters> {
 public:
    void test_mst() {
        SpanningTreeParameters const& parameters = GetParam();
        auto G = build_graph(parameters.N, parameters.EW, false);
        auto mst = Algorithm(G);
        mst.run();
        int tree_weight = 0;
        mst.getForest().forEdges(
            [&](NetworKit::node, NetworKit::node, NetworKit::edgeweight w) {
                tree_weight += w;
            });
        EXPECT_EQ(parameters.N - 1, mst.getForest().numberOfEdges());
        EXPECT_EQ(tree_weight, parameters.treeWeight);
        mst.check();
    }

    void test_approximate_mst() {
        SpanningTreeParameters const& parameters = GetParam();
        auto G = build_graph(parameters.N, parameters.EW, false);
        auto mst = Algorithm(G);

        int max_w = 0;
        G.forEdges([&max_w](NetworKit::node, NetworKit::node,
            NetworKit::edgeweight ew, NetworKit::edgeid) {
            max_w = std::max(max_w, static_cast<int>(ew));
        });

        if (max_w == 0) {
            EXPECT_EQ(parameters.treeWeight, 0);
            return;
        }

        for (float eps : {0.005f, 0.01f, 0.025f, 0.05f, 0.15f, 0.25f, 0.35f, 0.45f}) {
            mst.run(max_w, eps);
            EXPECT_GE(mst.getTreeWeight(), parameters.treeWeight * (1 - eps));
            EXPECT_LE(mst.getTreeWeight(), parameters.treeWeight * (1 + eps));
        }
    }
};

class KruskalMinimumSpanningTreeTest
    : public MinimumSpanningTreeTest<Koala::KruskalMinimumSpanningTree> { };

TEST_P(KruskalMinimumSpanningTreeTest, test_example) {
    test_mst();
}

TEST(KruskalMinimumSpanningTreeTest, can_run_twice) {
    expect_mst_can_run_twice<Koala::KruskalMinimumSpanningTree>();
}

TEST(KruskalMinimumSpanningTreeTest, rejects_directed_graph) {
    expect_mst_rejects_directed_graph<Koala::KruskalMinimumSpanningTree>();
}

INSTANTIATE_TEST_SUITE_P(test_example_graphs, KruskalMinimumSpanningTreeTest, example_graphs);

class PrimMinimumSpanningTreeTest
    : public MinimumSpanningTreeTest<Koala::PrimMinimumSpanningTree> { };

TEST_P(PrimMinimumSpanningTreeTest, test_example) {
    test_mst();
}

TEST(PrimMinimumSpanningTreeTest, can_run_twice) {
    expect_mst_can_run_twice<Koala::PrimMinimumSpanningTree>();
}

TEST(PrimMinimumSpanningTreeTest, rejects_directed_graph) {
    expect_mst_rejects_directed_graph<Koala::PrimMinimumSpanningTree>();
}

INSTANTIATE_TEST_SUITE_P(test_example, PrimMinimumSpanningTreeTest, example_graphs);

class BoruvkaMinimumSpanningTreeTest
    : public MinimumSpanningTreeTest<Koala::BoruvkaMinimumSpanningTree> { };

TEST_P(BoruvkaMinimumSpanningTreeTest, test_example) {
    test_mst();
}

TEST(BoruvkaMinimumSpanningTreeTest, can_run_twice) {
    expect_mst_can_run_twice<Koala::BoruvkaMinimumSpanningTree>();
}

TEST(BoruvkaMinimumSpanningTreeTest, rejects_directed_graph) {
    expect_mst_rejects_directed_graph<Koala::BoruvkaMinimumSpanningTree>();
}

INSTANTIATE_TEST_SUITE_P(test_example, BoruvkaMinimumSpanningTreeTest, example_graphs);

class KargerKleinTarjanMinimumSpanningTreeTest
    : public MinimumSpanningTreeTest<Koala::KargerKleinTarjanMinimumSpanningTree> { };

TEST_P(KargerKleinTarjanMinimumSpanningTreeTest, test_example) {
    test_mst();
}

TEST(KargerKleinTarjanMinimumSpanningTreeTest, can_run_twice) {
    expect_mst_can_run_twice<Koala::KargerKleinTarjanMinimumSpanningTree>();
}

TEST(KargerKleinTarjanMinimumSpanningTreeTest, rejects_directed_graph) {
    expect_mst_rejects_directed_graph<Koala::KargerKleinTarjanMinimumSpanningTree>();
}

INSTANTIATE_TEST_SUITE_P(test_example, KargerKleinTarjanMinimumSpanningTreeTest, example_graphs);

class ChazelleRubinfeldTrevisanMinimumSpanningTreeTest
    : public MinimumSpanningTreeTest<Koala::ChazelleRubinfeldTrevisanMinimumSpanningTree> { };

TEST_P(ChazelleRubinfeldTrevisanMinimumSpanningTreeTest, test_example) {
    test_approximate_mst();
}

INSTANTIATE_TEST_SUITE_P(test_example, ChazelleRubinfeldTrevisanMinimumSpanningTreeTest,
    example_graphs);

TEST(ChazelleRubinfeldTrevisanMinimumSpanningTreeTest, can_run_twice) {
    expect_approximate_mst_can_run_twice();
}

TEST(ChazelleRubinfeldTrevisanMinimumSpanningTreeTest, rejects_directed_graph) {
    auto G = build_graph(2, {{0, 1, 1}}, true);
    auto mst = Koala::ChazelleRubinfeldTrevisanMinimumSpanningTree(G);

    EXPECT_THROW(mst.run(1), std::runtime_error);
}

class Chazelle2000MinimumSpanningTreeTest
    : public MinimumSpanningTreeTest<Koala::Chazelle2000MinimumSpanningTree> { };

TEST_P(Chazelle2000MinimumSpanningTreeTest, test_example) {
    test_mst();
}

TEST(Chazelle2000MinimumSpanningTreeTest, can_run_twice) {
    expect_mst_can_run_twice<Koala::Chazelle2000MinimumSpanningTree>();
}

TEST(Chazelle2000MinimumSpanningTreeTest, rejects_directed_graph) {
    expect_mst_rejects_directed_graph<Koala::Chazelle2000MinimumSpanningTree>();
}

INSTANTIATE_TEST_CASE_P(test_example, Chazelle2000MinimumSpanningTreeTest, example_graphs);

template<class Algorithm>
static void expect_forest(
    NetworKit::Graph &G, NetworKit::count rank, NetworKit::edgeweight optimum) {
    Algorithm algorithm(G);
    EXPECT_THROW(algorithm.getForest(), std::runtime_error);
    EXPECT_THROW(algorithm.check(), std::runtime_error);
    algorithm.run();
    const auto& F = algorithm.getForest();
    EXPECT_EQ(F.numberOfEdges(), rank);
    EXPECT_EQ(F.numberOfNodes(), G.numberOfNodes());
    EXPECT_EQ(F.upperNodeIdBound(), G.upperNodeIdBound());
    double weight = 0;
    F.forEdges([&](NetworKit::node, NetworKit::node, double w) { weight += w; });
    EXPECT_EQ(weight, optimum);
    algorithm.check();
}

static void expect_all_forests(NetworKit::Graph &G, NetworKit::count rank, double optimum) {
    expect_forest<Koala::KruskalMinimumSpanningTree>(G, rank, optimum);
    expect_forest<Koala::PrimMinimumSpanningTree>(G, rank, optimum);
    expect_forest<Koala::BoruvkaMinimumSpanningTree>(G, rank, optimum);
    expect_forest<Koala::KargerKleinTarjanMinimumSpanningTree>(G, rank, optimum);
    expect_forest<Koala::Chazelle2000MinimumSpanningTree>(G, rank, optimum);
}

TEST(MinimumForest, exhaustive_four_vertices) {
    // All 3^6 assignments of absent, negative and positive edges.
    for (int code = 0; code < 729; ++code) {
        SCOPED_TRACE(code);
        NetworKit::Graph G(4, true, false, false);
        int digits = code;
        std::vector<std::tuple<int, int, double>> edges;
        for (int u = 0; u < 4; ++u) {
            for (int v = u + 1; v < 4; ++v) {
                int digit = digits % 3;
                digits /= 3;
                if (!digit) continue;
                double weight = digit == 1 ? -0.5 : 1.25;
                G.addEdge(u, v, weight);
                edges.emplace_back(u, v, weight);
            }
        }
        // Enumerate all acyclic subsets. The largest cardinality spans,
        // even on disconnected graphs. Minimize weight within that rank.
        unsigned rank = 0;
        double optimum = 0;
        for (unsigned mask = 1; mask < (1u << edges.size()); ++mask) {
            std::array<int, 4> label{0, 1, 2, 3};
            unsigned size = 0;
            double sum = 0;
            for (unsigned i = 0; i < edges.size(); ++i) {
                if (!(mask & (1u << i))) continue;
                auto [u, v, w] = edges[i];
                if (label[u] == label[v]) {
                    size = 0;
                    break;
                }
                auto old = label[v];
                for (auto& x : label) {
                    if (x == old) x = label[u];
                }
                ++size;
                sum += w;
            }
            if (size && (size > rank || (size == rank && sum < optimum))) {
                rank = size;
                optimum = sum;
            }
        }
        expect_all_forests(G, rank, optimum);
    }
}

TEST(MinimumForest, holes_loops_parallel_edges_and_isolates) {
    NetworKit::Graph empty(0, true, false, false);
    expect_all_forests(empty, 0, 0);
    NetworKit::Graph G(16, true, false, true);
    G.addEdge(2, 11, 42);
    G.removeEdge(2, 11);
    for (auto u : {0, 1, 4, 6, 9, 10, 13, 14, 15}) G.removeNode(u);
    G.addEdge(2, 2, -500);
    G.addEdge(2, 11, 1.5);
    G.addEdge(2, 11, -1.5);
    G.addEdge(5, 11, 0);
    G.addEdge(2, 5, 0);
    G.addEdge(7, 12, 4.25);
    expect_all_forests(G, 3, 2.75);
    EXPECT_EQ(G.numberOfEdges(), 6);
    EXPECT_TRUE(G.hasEdgeIds());
}

class CandidateForest : public Koala::MinimumSpanningTree {
 public:
    using MinimumSpanningTree::MinimumSpanningTree;
    void run() override {
        initialize();
        hasRun = true;
    }
    void add(NetworKit::node u, NetworKit::node v, double w) { tree.addEdge(u, v, w); }
};

TEST(Hagerup, down_and_upper_median_by_definition) {
    for (unsigned a = 0; a < 256; ++a) {
        for (unsigned b = 0; b < 256; ++b) {
            unsigned expected = 0;
            for (unsigned i = 1; i < 256; i <<= 1) {
                if (!(a & i)) continue;
                unsigned j = i << 1;
                while (j < 256 && !(b & j)) j <<= 1;
                if (j < 256) expected |= j;
            }
            ASSERT_EQ(Koala::mst_down(a, b), expected);
        }
    }
    auto medians = Koala::mst_medians(16);
    for (unsigned mask = 1; mask < medians.size(); ++mask) {
        std::array<unsigned, 17> positions;
        unsigned count = 0;
        for (unsigned i = 0; i < positions.size(); ++i) {
            if (mask & (1u << i)) positions[count++] = i;
        }
        ASSERT_EQ(medians[mask], positions[count / 2]);
    }
}

TEST(Hagerup, euler_blocks_and_ancestor_depths) {
    for (unsigned n : {1, 2, 8, 9, 17, 64, 128, 257, 513}) {
        std::vector<NetworKit::node> parent(n, NetworKit::none);
        std::vector<unsigned> depth(n);
        for (unsigned i = 1; i < n; ++i) {
            parent[i] = i % 3 ? i - 1 : i / 3;
            depth[i] = depth[parent[i]] + 1;
        }
        Koala::OptimalLCA lca(parent, 0);
        lca.verify();
        for (NetworKit::node u = 0; u < n; ++u) {
            ASSERT_EQ(lca.depth(u), depth[u]);
            for (NetworKit::node v = 0; v < n; ++v) {
                auto a = u, b = v;
                while (a != b) {
                    if (depth[a] > depth[b]) {
                        a = parent[a];
                    } else {
                        b = parent[b];
                    }
                }
                ASSERT_EQ(lca.query(u, v), a);
            }
        }
    }
}

TEST(Hagerup, verify_candidate_including_tied_alternatives) {
    NetworKit::Graph G(5, true, false, false);
    G.addEdge(0, 1, 1);
    G.addEdge(1, 2, 1);
    G.addEdge(0, 2, 1);
    G.addEdge(2, 3, 2);
    G.addEdge(0, 3, 4);
    CandidateForest F(G);
    F.run();
    F.add(1, 2, 1);
    F.add(0, 2, 1);
    EXPECT_THROW(F.check(), std::runtime_error);
    F.add(2, 3, 2);
    EXPECT_NO_THROW(F.check());
    F.add(0, 1, 1);
    EXPECT_THROW(F.check(), std::runtime_error);
    for (auto w : {3, 4}) {
        F.run();
        F.add(1, 2, 1);
        F.add(0, 2, 1);
        F.add(0, 3, w);
        EXPECT_THROW(F.check(), std::runtime_error);
    }
}

TEST(Hagerup, path_queries_and_recursive_kkt) {
    // Paths whose cheapest choices pair up in every round give logarithmic
    // branching depth, while direct traversal of the original path is linear.
    constexpr int n = 256;
    Koala::MstMinor path{n, {}};
    NetworKit::Graph G(n, true, false, false);
    double optimum = 0;
    for (NetworKit::node i = 1; i < n; ++i) {
        double w = (i & -i) - 0.125;
        G.addEdge(i - 1, i, w);
        path.edges.push_back({i - 1, i, i - 1, w});
        optimum += w;
    }
    std::vector<Koala::MstEdge> queries;
    std::vector<NetworKit::edgeid> expected;
    for (NetworKit::node u = 0; u < n; ++u) {
        auto best = u;
        for (auto v = u + 1; v < n; ++v) {
            if (path.edges[best] < path.edges[v - 1]) best = v - 1;
            queries.push_back({u, v, queries.size(), 0});
            expected.push_back(best);
            if (v > u + 1 && u % 4 == 0 && v % 4 == 0) G.addEdge(u, v, n);
        }
    }
    EXPECT_EQ(Koala::mst_path_maxima(path, queries), expected);
    Koala::MstInput input(G);
    std::vector<NetworKit::edgeid> path_ids;
    for (const auto& e : input.original.edges) {
        if (e.v == e.u + 1) path_ids.push_back(e.id);
    }
    for (unsigned bits : {0u, 255u, 85u, 137u}) {
        unsigned flips = 0;
        auto ids = input.kkt([&]() noexcept { return (bits >> (flips++ % 8)) & 1u; });
        EXPECT_GT(flips, 0u);
        std::sort(ids.begin(), ids.end());
        EXPECT_EQ(ids, path_ids);
    }
    for (int seed = 0; seed < 8; ++seed) {
        Aux::Random::setSeed(seed, false);
        expect_forest<Koala::KargerKleinTarjanMinimumSpanningTree>(G, n - 1, optimum);
    }
}

TEST(ChazelleHierarchy, retraction_fusion_and_bad_edge_restoration) {
    // Enter at step 3. Increasing path weights force fusions, decreasing
    // weights fill the hierarchy. Heavy chords cannot replace a path edge.
    Koala::MstChazelle driver(65536, 65536);
    ASSERT_EQ(driver.initial_t(), 2);
    EXPECT_EQ(driver.target(2, 1), 8);
    EXPECT_EQ(driver.target(2, 2), 64);
    for (int sign : {-1, 1}) {
        Koala::MstMinor G{1025, {}};
        for (NetworKit::node u = 0; u < G.n; ++u) {
            for (auto v = u + 1; v < G.n && v <= u + 50; ++v) {
                double w = v == u + 1 ? sign * static_cast<double>(v) : 2048;
                G.edges.push_back({u, v, G.edges.size(), w});
            }
        }
        auto parts = driver.hierarchy(G, 2);
        if (sign > 0) {
            EXPECT_FALSE(parts.bridges.empty());
        } else {
            EXPECT_FALSE(parts.minors.empty());
            // At least one edge required by the optimum must return in step 5.
            EXPECT_TRUE(std::any_of(
                parts.bad.begin(), parts.bad.end(),
                [&](auto id) { return G.edges[id].v == G.edges[id].u + 1; }));
        }
        std::vector<NetworKit::edgeid> result;
        driver.refine(G, std::move(parts), 2, result);
        ASSERT_EQ(result.size(), G.n - 1);
        for (auto id : result) EXPECT_EQ(G.edges[id].v, G.edges[id].u + 1);
    }
}

TEST(ChazelleHierarchy, increasing_path_fuses_every_edge) {
    // Chazelle, p. 1038. The only live border edge cannot be corrupted.
    Koala::MstChazelle driver(65536, 65536);
    for (unsigned n : {8, 9, 16, 100, 1025}) {
        Koala::MstMinor G{n, {}};
        for (unsigned i = 1; i < n; ++i) {
            G.edges.push_back({i - 1, i, i - 1, static_cast<double>(i)});
        }
        auto parts = driver.hierarchy(G, 2, true);
        EXPECT_TRUE(parts.minors.empty());
        EXPECT_TRUE(parts.bad.empty());
        ASSERT_EQ(parts.bridges.size(), n - 1);
        for (unsigned i = 0; i + 1 < n; ++i) EXPECT_EQ(parts.bridges[i], i);
    }
}

TEST(ChazelleHierarchy, active_path_invariants) {
    Koala::MstChazelle driver(65536, 65536);
    Koala::MstMinor G{96, {}};
    for (NetworKit::node u = 0; u < G.n; ++u) {
        for (auto v = u + 1; v < G.n; ++v) {
            double w = v == u + 1 ? -static_cast<double>(v) : (u + v) % 17;
            G.edges.push_back({u, v, G.edges.size(), w});
        }
    }
    auto parts = driver.hierarchy(G, 2, true);
    EXPECT_FALSE(parts.minors.empty());
    EXPECT_FALSE(parts.bad.empty());
}

TEST(CrtEstimator, conditional_expectation_and_budget_boundaries) {
    NetworKit::Graph G(8, true, false, false);
    G.addEdge(0, 1, 1);
    G.addEdge(1, 2, 2);
    G.addEdge(2, 3, 1);
    G.addEdge(2, 3, 1);
    G.addEdge(3, 4, 2);
    G.addEdge(4, 4, 1);
    G.addEdge(5, 6, 1);
    auto no_flip = [] {
        ADD_FAILURE() << "Unnecessary coin flip";
        return false;
    };
    EXPECT_EQ(Koala::mst_local_beta(G, 5, 1, 3, 1, no_flip), 1);
    EXPECT_EQ(Koala::mst_local_beta(G, 7, 1, 3, 1, no_flip), 2);
    EXPECT_EQ(Koala::mst_local_beta(G, 5, 1, 2, 1, no_flip), 0);
    EXPECT_EQ(Koala::mst_local_beta(G, 0, 1, 3, 1, no_flip), 0);
    for (unsigned threshold : {1u, 2u}) {
        long double expected = 0;
        for (auto u : G.nodeRange()) {
            int flips = 0;
            auto beta = Koala::mst_local_beta(
                G, u, threshold, 9, 8, [&]() noexcept { ++flips; return true; });
            for (int tails = 0; tails < flips; ++tails) {
                int count = 0;
                EXPECT_EQ(Koala::mst_local_beta(
                    G, u, threshold, 9, 8, [&]() noexcept { return count++ < tails; }), 0);
            }
            expected += std::ldexp(beta, -flips) / 2;
        }
        EXPECT_NEAR(expected, threshold == 1 ? 5 : 3, 1e-14);
    }
}

TEST(CrtEstimator, sampling_and_lifecycle) {
    // Above w ceil(64 / eps²), with a hole in the node IDs. The cycle
    // has uniform degree, so no cutoff or root choice can affect the sum.
    NetworKit::Graph G(2050, true, false, false);
    G.removeNode(3);
    NetworKit::node prev = 2049;
    for (auto u : G.nodeRange()) {
        G.addEdge(prev, u, 2);
        prev = u;
    }
    Koala::ChazelleRubinfeldTrevisanMinimumSpanningTree estimate(G);
    EXPECT_THROW(estimate.getTreeWeight(), std::runtime_error);
    // Every threshold-one component is a singleton with only private loops.
    estimate.run(2, 0.25f);
    EXPECT_EQ(estimate.getTreeWeight(), 4096);
    EXPECT_THROW(estimate.getForest(), std::runtime_error);
    EXPECT_THROW(estimate.check(), std::runtime_error);
    EXPECT_THROW(estimate.run(), std::runtime_error);
    EXPECT_THROW(estimate.getTreeWeight(), std::runtime_error);
    EXPECT_THROW(estimate.run(0), std::runtime_error);
    EXPECT_THROW(estimate.run(2, 0.5f), std::runtime_error);
}

TEST(CrtEstimator, exact_budget_and_output_precision) {
    NetworKit::Graph G(6, true, false, false);
    for (unsigned i = 0; i < 6; ++i) G.addEdge(i, (i + 1) % 6, 1);
    for (unsigned i = 0; i < 3; ++i) G.addEdge(i, i + 3, 2);
    Koala::ChazelleRubinfeldTrevisanMinimumSpanningTree estimate(G);
    for (float eps : {0x1p-22f, 0x1p-54f, 0x1p-120f}) {
        estimate.run(2, eps);
        EXPECT_EQ(estimate.getTreeWeight(), 5);
    }
    // Combine partial sums at the first gap in the double integer range.
    Koala::MstMinor G0{3, {{0, 1, 0, 0x1p53}, {1, 2, 1, 1}}};
    EXPECT_THROW(Koala::mst_exact_weight(G0, {0, 1}, 0x1p-54f), std::range_error);
    EXPECT_EQ(Koala::mst_exact_weight(G0, {0, 1}, 0x1p-53f), 0x1p53);
    G0.edges[1].weight = 2;
    EXPECT_EQ(Koala::mst_exact_weight(G0, {0, 1}, 0x1p-120f), 0x1p53 + 2);
}

TEST(CrtEstimator, switches_at_sampling_budget) {
    // At w = 2 and eps = 1/4, w r = 2048. Above the boundary every
    // threshold-one search hits the size cap or stops early on tails.
    NetworKit::Graph G(2049, true, false, false);
    for (NetworKit::node i = 1; i < G.numberOfNodes(); ++i) G.addEdge(i - 1, i, 1);
    Koala::ChazelleRubinfeldTrevisanMinimumSpanningTree estimate(G);
    estimate.run(2, 0.25f);
    EXPECT_EQ(estimate.getTreeWeight(), G.numberOfNodes() - 2);
    G.removeNode(2048);
    estimate.run(2, 0.25f);
    EXPECT_EQ(estimate.getTreeWeight(), G.numberOfNodes() - 1);
}
