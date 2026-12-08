#include "traversal/LexBFS.hpp"

#include <algorithm>
#include <numeric>
#include <stdexcept>
#include <vector>

#include <gtest/gtest.h>

// Direct LexBFS labels: the most significant entry describes adjacency to the first pivot.
static std::vector<NetworKit::node> label_order(
    const NetworKit::Graph &G, std::vector<NetworKit::node> remaining) {
    std::vector<std::vector<int>> label(G.upperNodeIdBound());
    std::vector<NetworKit::node> order;
    while (!remaining.empty()) {
        auto best = std::max_element(
            remaining.begin(), remaining.end(), [&](auto u, auto v) {
                return label[u] < label[v];
            });
        auto pivot = *best;
        order.push_back(pivot);
        remaining.erase(best);
        for (auto v : remaining) {
            label[v].push_back(G.hasEdge(pivot, v));
        }
    }
    return order;
}

TEST(LexBFS, all_graphs_and_tie_orders_through_four_vertices) {
    for (unsigned n = 0; n <= 4; ++n) {
        for (unsigned mask = 0; mask < (1u << (n * (n - 1) / 2)); ++mask) {
            NetworKit::Graph G(n), complement(n);
            unsigned bit = 0;
            for (unsigned v = 1; v < n; ++v) {
                for (unsigned u = 0; u < v; ++u, ++bit) {
                    if (mask & (1u << bit)) {
                        G.addEdge(u, v);
                    } else {
                        complement.addEdge(u, v);
                    }
                }
            }
            std::vector<NetworKit::node> ties(n);
            std::iota(ties.begin(), ties.end(), 0);
            do {
                ASSERT_EQ(Koala::Traversal::LexBFS(G, ties), label_order(G, ties));
                ASSERT_EQ(Koala::Traversal::LexBFS(G, ties, true), label_order(complement, ties));
            } while (std::next_permutation(ties.begin(), ties.end()));
        }
    }
}

TEST(LexBFS, freeze_cells_before_a_later_pivot_splits_them) {
    // At 0, visiting 2 splits the remaining vertices into {1} and {3,4}.
    // Visiting 1 subsequently splits {3,4}, after the cells of 0 are frozen.
    NetworKit::Graph path(5), complement(5);
    path.addEdge(0, 2);
    path.addEdge(2, 1);
    path.addEdge(1, 3);
    for (unsigned v = 1; v < 5; ++v) {
        for (unsigned u = 0; u < v; ++u) {
            if (!path.hasEdge(u, v)) {
                complement.addEdge(u, v);
            }
        }
    }
    const std::vector<NetworKit::node> ties{0, 1, 2, 3, 4};
    const std::vector<NetworKit::node> expected{0, 2, 1, 3, 4};
    for (bool reverse_adjacency : {false, true}) {
        auto order = Koala::Traversal::LexBFSWithSlices(
            reverse_adjacency ? complement : path, ties, reverse_adjacency);
        ASSERT_EQ(order.vertices, expected);
        for (size_t i = 0; i < expected.size(); ++i) {
            EXPECT_EQ(order.rank[expected[i]], i);
        }
        EXPECT_EQ(order.nonneighbor_cells[0], (std::vector<size_t>{2, 3}));
    }
}

TEST(LexBFS, sparse_ids_and_reciprocal_weighted_arcs) {
    NetworKit::Graph G(9, true, true, true);
    for (auto v : {0, 1, 3, 4, 6, 8}) {
        G.removeNode(v);
    }
    G.addEdge(7, 5, 1.5);
    G.addEdge(5, 7, 2.5);
    const std::vector<NetworKit::node> ties{7, 2, 5};
    EXPECT_EQ(Koala::Traversal::LexBFS(G, ties), (std::vector<NetworKit::node>{7, 5, 2}));
    auto order = Koala::Traversal::LexBFSWithSlices(G, ties, true);
    ASSERT_EQ(order.vertices, ties);
    EXPECT_EQ(order.rank[7], 0);
    EXPECT_EQ(order.rank[2], 1);
    EXPECT_EQ(order.rank[5], 2);
}

TEST(LexBFS, requires_a_permutation_of_live_vertices) {
    NetworKit::Graph G(4);
    G.removeNode(1);
    EXPECT_THROW(Koala::Traversal::LexBFS(G, {0, 2}), std::invalid_argument);
    EXPECT_THROW(Koala::Traversal::LexBFS(G, {0, 2, 2}), std::invalid_argument);
    EXPECT_THROW(Koala::Traversal::LexBFS(G, {0, 1, 2}), std::invalid_argument);
}

TEST(LexBFS, requires_simple_symmetric_adjacency) {
    NetworKit::Graph directed(2, false, true);
    directed.addEdge(0, 1);
    EXPECT_THROW(Koala::Traversal::LexBFS(directed, {0, 1}), std::invalid_argument);
    NetworKit::Graph parallel(2);
    parallel.addEdge(0, 1);
    parallel.addEdge(0, 1);
    EXPECT_THROW(Koala::Traversal::LexBFS(parallel, {0, 1}), std::invalid_argument);
    NetworKit::Graph loop(1);
    loop.addEdge(0, 0);
    EXPECT_THROW(Koala::Traversal::LexBFS(loop, {0}), std::invalid_argument);
}
