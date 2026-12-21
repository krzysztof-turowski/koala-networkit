/*
 * MinimumSpanningTree.hpp
 *
 *  Created on: 08.04.2023
 *      Author: Krzysztof Turowski (krzysztof.szymon.turowski@gmail.com)
 */

#pragma once

#include <unordered_map>
#include <utility>
#include <vector>

#include <networkit/base/Algorithm.hpp>
#include <networkit/graph/AdjListGraph.hpp>

namespace Koala {

using EdgeMap = std::unordered_map<NetworKit::Edge, NetworKit::Edge>;

/**
 * @ingroup mst
 * Minimum spanning forests of undirected graphs with ordered, non-NaN weights.
 * Exact algorithms take a snapshot, ignore loops, break ties by input edge order and
 * retain isolated vertices and node IDs. Let U denote upperNodeIdBound().
 */
class MinimumSpanningTree : public NetworKit::Algorithm {
 public:
    /**
     * Given an input graph, set up the minimum spanning tree procedure.
     *
     * @param graph The input graph.
     */
    explicit MinimumSpanningTree(NetworKit::Graph &graph);

    /**
     * Return the forest after a successful exact run.
     *
     * @return The minimum spanning forest, owned by this instance.
     */
    virtual const NetworKit::Graph& getForest() const;

    /**
     * Verify spanning, acyclicity and optimality with Hagerup's path maxima in O(U + m).
     * Throws std::runtime_error for an invalid forest or without a finished exact run.
     */
    void check() const;

 protected:
    NetworKit::Graph graph, tree;
    void initialize();

    // Endpoints change under contraction. Original IDs break weight ties
    // and identify output edges independently of the input graph's indexing.
    struct Edge {
        NetworKit::node u, v;
        NetworKit::edgeid id;
        NetworKit::edgeweight weight;

        bool operator<(const Edge &other) const {
            return weight == other.weight ? id < other.id : weight < other.weight;
        }
    };

    struct Components;
    static std::vector<Edge> collect_edges(
        const NetworKit::Graph &G, std::vector<NetworKit::node> &vertices);
    static std::vector<std::pair<NetworKit::count, std::vector<Edge>>> split(
        NetworKit::count n, const std::vector<Edge> &edges);
    static std::vector<NetworKit::edgeid> path_maxima(
        NetworKit::count n, const std::vector<Edge> &forest, const std::vector<Edge> &queries);
    void run_exact(
        std::vector<NetworKit::edgeid> (*solve)(
            const std::vector<Edge>&, const std::vector<NetworKit::node>&));

 private:
    static void solve_tree(
        NetworKit::count n, std::vector<Edge> edges, const std::vector<Edge> &batch,
        std::vector<NetworKit::edgeid> &result);

    friend class ChazelleRubinfeldTrevisanMinimumSpanningTree;
    MinimumSpanningTree() = default;
};

/**
 * @ingroup mst
 * Kruskal's greedy minimum spanning forest algorithm.
 *
 * The algorithm considers edges in nondecreasing order of weight and joins two components
 * whenever the selected edge does not create a cycle.
 *
 * @see https://doi.org/10.1090/S0002-9939-1956-0078686-7
 */
class KruskalMinimumSpanningTree final : public MinimumSpanningTree {
 public:
    using MinimumSpanningTree::MinimumSpanningTree;

    /**
     * Execute the Kruskal minimum spanning tree algorithm.
     */
    void run() override;
};

/**
 * @ingroup mst
 * Prim's greedy minimum spanning tree algorithm.
 *
 * Starting from one vertex per component, repeatedly add the cheapest edge leaving
 * the current tree.
 *
 * @see https://doi.org/10.1002/j.1538-7305.1957.tb01515.x
 */
class PrimMinimumSpanningTree final : public MinimumSpanningTree {
 public:
    using MinimumSpanningTree::MinimumSpanningTree;

    /**
     * Execute the Prim minimum spanning tree algorithm.
     */
    void run() override;
};

/**
 * @ingroup mst
 * Boruvka's component-contraction minimum spanning forest algorithm.
 *
 * Each phase chooses a cheapest outgoing edge for every current component and contracts the
 * resulting forest.
 */
class BoruvkaMinimumSpanningTree : public MinimumSpanningTree {
    friend class MinimumSpanningTree;
    friend class Chazelle2000MinimumSpanningTree;

 public:
    using MinimumSpanningTree::MinimumSpanningTree;

    /**
     * Execute the Boruvka minimum spanning tree algorithm.
     */
    void run() override;

 protected:
    static void simplify(NetworKit::count n, std::vector<Edge> &edges);
    static void drop_isolates(NetworKit::count &n, std::vector<Edge> &edges);

    /** Append the chosen original edge IDs and contract one round in place. */
    static void step(
        NetworKit::count &n, std::vector<Edge> &edges, std::vector<NetworKit::edgeid> &forest);

    /** Perform at most steps rounds, stopping when no edges remain. */
    static void iterate(
        NetworKit::count &n, std::vector<Edge> &edges, std::vector<NetworKit::edgeid> &forest,
        NetworKit::count steps = NetworKit::none);

 private:
    // King's reduction needs the choices and component labels before contraction.
    static void step(NetworKit::count &n, std::vector<Edge> &edges, const auto &record);
};

/**
 * @ingroup mst
 * Randomized linear-time minimum spanning tree algorithm of Karger, Klein, and Tarjan.
 *
 * The algorithm combines Boruvka contractions, random sampling, and removal of edges that are
 * heavy with respect to a recursively computed forest. Expected time is O(U + m).
 *
 * @see https://doi.org/10.1145/201019.201022
 */
class KargerKleinTarjanMinimumSpanningTree final : public BoruvkaMinimumSpanningTree {
    friend class ChazelleRubinfeldTrevisanMinimumSpanningTree;

 public:
    using BoruvkaMinimumSpanningTree::BoruvkaMinimumSpanningTree;

    /**
     * Execute the Karger-Klein-Tarjan randomized minimum spanning tree algorithm.
     */
    void run() override;

 private:
    static std::vector<NetworKit::edgeid> solve(
        const std::vector<Edge> &original, const std::vector<NetworKit::node> &vertices);
};

/**
 * @ingroup mst
 * Sublinear-time MST-weight approximation algorithm of Chazelle, Rubinfeld, and Trevisan.
 *
 * For a connected adjacency-list graph with weights in {1, ..., w}, the algorithm estimates
 * the MST weight within relative error eps with probability at least 3/4.
 * For dense node IDs and average degree d, expected time is
 * O(d w eps^(-2) log(d w / eps)). Sparse IDs can cost an additional O(U).
 *
 * @see https://doi.org/10.1137/S0097539702403244
 */
class ChazelleRubinfeldTrevisanMinimumSpanningTree final : public MinimumSpanningTree {
 public:
    /**
     * Borrow the adjacency lists in constant time. The graph must outlive the estimator
     * and remain unchanged during each run.
     */
    explicit ChazelleRubinfeldTrevisanMinimumSpanningTree(NetworKit::Graph &graph);

    /**
     * Estimate the minimum spanning tree weight.
     *
     * Connectivity and the weight range are preconditions. Checking them by a full
     * scan would exceed the sampling budget. Uses exact KKT when
     * w ceil(64 / eps²) >= n and the weight is not already known.
     *
     * @throws std::range_error if computing the exact weight would round an integer
     *         in long double, or converting the exact total to edgeweight exceeds eps.
     *
     * @param w Maximum edge weight. The algorithm assumes weights from {1, ..., w}.
     * @param eps Relative-error bound in (0, 0.5).
     */
    void run(unsigned int w, float eps = 0.1);

    /**
     * Throw because the approximation algorithm requires explicit bounds.
     */
    void run() override;

    /**
     * Throw because the approximation algorithm computes only a weight estimate.
     */
    const NetworKit::Graph& getForest() const override;

    /**
     * Return the approximate minimum spanning tree weight.
     *
     * @return The MST-weight estimate calculated by run().
     */
    NetworKit::edgeweight getTreeWeight() const;

 private:
    const NetworKit::Graph& input;
    NetworKit::edgeweight tree_weight = NetworKit::nullWeight;
};

/**
 * @ingroup mst
 * Chazelle's deterministic minimum spanning tree algorithm.
 *
 * The comparison-based algorithm uses Boruvka contractions and soft heaps to achieve
 * O(m alpha(m, n)) time on connected graphs after O(U + m) input preparation.
 * Local vertex and edge records use RAM indices. Weights are only compared.
 *
 * @see https://doi.org/10.1145/355541.355562
 */
class Chazelle2000MinimumSpanningTree final : public MinimumSpanningTree {
 public:
    using MinimumSpanningTree::MinimumSpanningTree;

    /**
     * Execute Chazelle's deterministic minimum spanning tree algorithm.
     */
    void run() override;

 private:
    static auto build_hierarchy(
        NetworKit::count n, const std::vector<Edge> &edges, NetworKit::count height,
        const auto &target, std::vector<NetworKit::edgeid> &retained);
};

}  // namespace Koala
