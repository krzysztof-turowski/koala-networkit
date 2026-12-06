#include <gtest/gtest.h>

#include "pathwidth/CographPathwidth.hpp"
#include "recognition/CographRecognition.hpp"

static void verify_pathwidth(NetworKit::Graph &G, NetworKit::count expected) {
    Koala::HabibPaulCographRecognition recognition(G);
    recognition.run();
    ASSERT_TRUE(recognition.isCograph());
    auto canonical = recognition.getCanonicalCotree();
    for (auto *tree : {&recognition.cotree, &canonical}) {
        Koala::CographPathwidth algorithm(G, *tree);
        algorithm.run();
        EXPECT_EQ(algorithm.getPathwidthSize(), expected);
        algorithm.run();
        EXPECT_EQ(algorithm.getPathwidthSize(), expected);
    }
}

TEST(CographPathwidthTest, empty_graph_and_singleton_have_width_zero) {
    NetworKit::Graph G;
    verify_pathwidth(G, 0);
    G.addNode();
    verify_pathwidth(G, 0);
}

TEST(CographPathwidthTest, complete_bipartite_two_by_four_has_width_two) {
    NetworKit::Graph G(6, false, true);
    for (auto u : {0, 5}) {
        for (auto v : {1, 2, 3, 4}) {
            G.addEdge(u, v);
            G.addEdge(v, u);
        }
    }
    verify_pathwidth(G, 2);
}

TEST(CographPathwidthTest, join_accounts_for_child_widths_and_leaf_counts) {
    // Join a triangle plus an isolated vertex to three independent vertices.
    // The two join candidates are 2 + 3 and 0 + 4. Vertex 8 is a separate component.
    NetworKit::Graph G(9);
    G.removeNode(1);
    G.addEdge(0, 2);
    G.addEdge(2, 3);
    G.addEdge(3, 0);
    for (auto u : {0, 2, 3, 4}) {
        for (auto v : {5, 6, 7}) {
            G.addEdge(u, v);
        }
    }
    verify_pathwidth(G, 4);
}
