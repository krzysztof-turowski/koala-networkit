#pragma once

#include <span>
#include <vector>

#include <networkit/graph/AdjListGraph.hpp>

namespace Koala {

std::vector<NetworKit::count> first_fit(
    const NetworKit::Graph &graph, const std::vector<NetworKit::node> &order);

std::vector<NetworKit::node> smallest_last(const NetworKit::Graph &graph);

std::vector<NetworKit::node> greedy_largest_first(const NetworKit::Graph &graph);

// A supplied seed must be a clique. Color it in order before selecting by saturation.
std::vector<NetworKit::count> dsatur(
    const NetworKit::Graph &graph, std::vector<NetworKit::node> &order,
    std::span<const NetworKit::node> seed = {});

// The minimum cursor moves down only on insertion, by at most one on a decrement.
// Aux::BucketPQ also searches for a new maximum before reinsertion, which can
// repeatedly traverse a large empty gap (e.g. at the center of a star).
class ColoringBuckets {
 public:
    explicit ColoringBuckets(const NetworKit::Graph &graph);
    void insert(NetworKit::node u, NetworKit::count key);
    void remove(NetworKit::node u);
    void decrease(NetworKit::node u);
    bool contains(NetworKit::node u) const;
    NetworKit::node pop();

 private:
    struct Entry {
        NetworKit::count key = NetworKit::none;
        NetworKit::node prev, next;
    };
    std::vector<Entry> entries;
    std::vector<NetworKit::node> head;
    NetworKit::count minimum;
};

// Insert-only sets for the distinct colors seen at each vertex during a forward pass.
// A compressed binary trie takes two records per new color at most, even if a
// degree-one vertex sees a huge color. Paths test strictly decreasing bit positions.
class NeighborColors {
 public:
    explicit NeighborColors(NetworKit::count bound);
    bool insert(NetworKit::node u, NetworKit::count color);
    void clear(NetworKit::node u);

 private:
    struct Branch {
        NetworKit::count sample, bit;
        NetworKit::index child[2];
    };
    std::vector<std::vector<Branch>> trees;
};

} /* namespace Koala */
