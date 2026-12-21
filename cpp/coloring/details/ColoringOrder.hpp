#pragma once

#include <span>
#include <vector>

#include <networkit/graph/AdjListGraph.hpp>

namespace Koala {

inline constexpr NetworKit::count UNCOLORED = 0;

/**
 * Minimum-key buckets for vertices with integer keys from zero through the vertex count.
 * Ties favor the most recent insertion. A decrease reinserts the vertex.
 *
 * The minimum cursor moves down only on insertion, by at most one on a decrement.
 * Aux::BucketPQ also searches for a new maximum before reinsertion, which can
 * repeatedly traverse a large empty gap (e.g. at the center of a star).
 */
class ColoringBuckets {
 public:
    /** Initialize empty buckets for the vertex IDs of graph. */
    explicit ColoringBuckets(const NetworKit::Graph &graph);

    /** Insert a vertex that is currently outside the buckets. */
    void insert(NetworKit::node u, NetworKit::count key);

    /** @return Whether u is currently in a bucket. */
    bool contains(NetworKit::node u) const;

    /** Remove a vertex currently in a bucket. */
    void remove(NetworKit::node u);

    /** Decrease the positive key of a stored vertex by one. */
    void decrease(NetworKit::node u);

    /** @return A minimum-key vertex, removing it, or NetworKit::none if empty. */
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

/** @return First-fit colors indexed by vertex ID for the supplied order. */
std::vector<NetworKit::count> first_fit(
    const NetworKit::Graph &graph, const std::vector<NetworKit::node> &order);

/** @return The reverse of successive minimum-degree removals. */
std::vector<NetworKit::node> smallest_last(const NetworKit::Graph &graph);

/** @return A greedy largest-first order, breaking ties by original degree and then ID. */
std::vector<NetworKit::node> greedy_largest_first(const NetworKit::Graph &graph);

/**
 * Write the DSATUR order, starting with the supplied clique in its given order.
 * @return Colors indexed by vertex ID.
 */
std::vector<NetworKit::count> dsatur(
    const NetworKit::Graph &graph, std::vector<NetworKit::node> &order,
    std::span<const NetworKit::node> seed = {});

} /* namespace Koala */
