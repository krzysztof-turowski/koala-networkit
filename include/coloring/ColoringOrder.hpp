#pragma once

#include <span>
#include <vector>

#include <networkit/graph/AdjListGraph.hpp>

namespace Koala {

inline constexpr NetworKit::count UNCOLORED = 0;

/**
 * Minimum-key buckets for smallest-last ordering, Johnson's D2 and Korman's search.
 *
 * Each vertex belongs to at most one bucket. Keys range from zero through the vertex
 * count. Ties favor the most recent insertion, including reinsertion after a decrease.
 * Decreasing a key moves the minimum cursor back by at most one bucket.
 *
 * Aux::BucketPQ also searches for a new maximum before reinsertion, which can repeatedly
 * scan a large gap when the center of a star loses neighbors.
 */
class ColoringBuckets {
 public:
    /**
     * Initialize empty buckets.
     *
     * @param graph Graph whose vertex IDs and vertex count determine the storage sizes.
     */
    explicit ColoringBuckets(const NetworKit::Graph &graph);

    /**
     * Insert a vertex at the front of a bucket.
     *
     * @param u   Vertex currently outside the buckets.
     * @param key Bucket index between zero and the vertex count, inclusive.
     */
    void insert(NetworKit::node u, NetworKit::count key);

    /**
     * @param u Vertex to look up.
     * @return Whether the vertex is currently in a bucket.
     */
    bool contains(NetworKit::node u) const;

    /**
     * Remove a vertex from its bucket.
     *
     * @param u Vertex currently in a bucket.
     */
    void remove(NetworKit::node u);

    /**
     * Reinsert a vertex with its key decreased by one.
     *
     * @param u Stored vertex with a positive key.
     */
    void decrease(NetworKit::node u);

    /**
     * Remove the first vertex in the lowest nonempty bucket.
     *
     * @return The removed vertex, or NetworKit::none if all buckets are empty.
     */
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

/**
 * Assign each vertex the smallest positive color unused by its earlier neighbors.
 *
 * @param graph Simple undirected graph to color.
 * @param order Permutation of its live vertices.
 * @return First-fit colors indexed by vertex ID.
 */
std::vector<NetworKit::count> first_fit(
    const NetworKit::Graph &graph, const std::vector<NetworKit::node> &order);

/**
 * Repeatedly remove a vertex of minimum degree in the remaining graph.
 *
 * @param graph Simple undirected graph to order.
 * @return The vertices in reverse order of removal.
 */
std::vector<NetworKit::node> smallest_last(const NetworKit::Graph &graph);

/**
 * Choose the vertex with the most neighbors already in the order at each step.
 *
 * @param graph Simple undirected graph to order.
 * @return The greedy largest-first order, preferring higher original degree and then
 *         smaller vertex ID on ties.
 */
std::vector<NetworKit::node> greedy_largest_first(const NetworKit::Graph &graph);

/**
 * Color the supplied clique first and continue with Brélaz's DSATUR rule.
 *
 * @param graph Simple undirected graph to color.
 * @param order Output sequence of vertices in the order they receive colors.
 * @param seed  Optional clique in the order in which to color its vertices.
 * @return First-fit colors indexed by vertex ID.
 */
std::vector<NetworKit::count> dsatur(
    const NetworKit::Graph &graph, std::vector<NetworKit::node> &order,
    std::span<const NetworKit::node> seed = {});

} /* namespace Koala */
