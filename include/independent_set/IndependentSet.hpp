/*
 * IndependentSet.hpp
 *
 *  Created on: 30.12.2022
 *      Author: Artur Salawa
 */

#pragma once

#include <map>
#include <set>
#include <vector>

#include <networkit/base/Algorithm.hpp>
#include <networkit/graph/AdjListGraph.hpp>

namespace Koala {

/**
 * @ingroup independent_set
 * Base class for independent set algorithms.
 *
 * No edge may have both endpoints in the returned set.
 * The graph must outlive the algorithm. Keep it unchanged between run() and check().
 */
class IndependentSet : public NetworKit::Algorithm {
 public:
    /**
     * Bind the graph for the independent-set algorithm.
     *
     * @param graph Input graph, which must outlive the algorithm.
     */
    explicit IndependentSet(const NetworKit::Graph &graph);

    /** Prevent borrowing a temporary graph. */
    explicit IndependentSet(const NetworKit::Graph&&) = delete;

    /**
     * @return The computed independent set.
     */
    const std::vector<NetworKit::node>& getIndependentSet() const;

    /**
     * Compute an independent set.
     */
    virtual void run() = 0;

    /**
     * Assert that no edge has both endpoints in the set.
     */
    void check() const;

 protected:
    /**
     * Comparator for EdgeSet type
     */
    static bool edgeComparator(const NetworKit::Edge &a, const NetworKit::Edge &b);
    using EdgeSet = std::set<NetworKit::Edge, decltype(&edgeComparator)>;

    const NetworKit::Graph& graph;
    std::vector<NetworKit::node> independentSet;
};

/**
 * @ingroup independentSet
 * The class for the brute force algorithm.
 */
class BruteForceIndependentSet final : public IndependentSet {
 public:
    using IndependentSet::IndependentSet;

    /**
     * Execute the brute force algorithm.
     */
    void run();
};

/**
 * @ingroup independentSet
 * An abstract class for recursive algorithms
 */
class RecursiveIndependentSet : public IndependentSet {
 public:
    using IndependentSet::IndependentSet;

    /** Compute an independent set on a fresh working copy of the input graph. */
    void run() override;

 protected:
    /** Solve the current subproblem using the mutable working graph. */
    virtual std::vector<NetworKit::node> recursive(NetworKit::Graph &G) = 0;

    /**
     * @return N(v) - neigbors of vertex v
    */
    static std::vector<NetworKit::node> getNeighbors(const NetworKit::Graph &G, NetworKit::node v);

    /**
     * @return N[v] - neigbors of vertex v and v
    */
    static std::vector<NetworKit::node> getNeighborsPlus(
        const NetworKit::Graph &G, NetworKit::node v);

    /**
     * @return N^2(v) - neigbors in a distance 2 of v
    */
    static std::vector<NetworKit::node> getNeighbors2(const NetworKit::Graph &G, NetworKit::node v);

    static EdgeSet getConnectedEdges(
        const NetworKit::Graph &G, const std::vector<NetworKit::node> &nodes);
    static EdgeSet getInducedEdges(
        const NetworKit::Graph &G, const std::vector<NetworKit::node> &nodes);
    static std::vector<NetworKit::node> getMirrors(const NetworKit::Graph &G, NetworKit::node v);

    static NetworKit::node getMinimumDegreeNode(const NetworKit::Graph &G);
    static NetworKit::node getMaximumDegreeNode(const NetworKit::Graph &G);
    static void removeElements(NetworKit::Graph &G, const std::vector<NetworKit::node> &nodes);
    template <typename T>
    static void restoreElements(
        NetworKit::Graph &G, const std::vector<NetworKit::node> &nodes, const T &edges);
    static std::vector<NetworKit::node> runIndependentSetDegree2(const NetworKit::Graph &G);
};

/**
 * @ingroup independentSet
 * The class for the mis1 algorithm.
 */
class Mis1IndependentSet final : public RecursiveIndependentSet {
 public:
    using RecursiveIndependentSet::RecursiveIndependentSet;

 protected:
    /**
     * Execute the mis1 algorithm.
     */
    std::vector<NetworKit::node> recursive(NetworKit::Graph &G) override;
};

/**
 * @ingroup independentSet
 * The class for the mis2 algorithm.
 */
class Mis2IndependentSet final : public RecursiveIndependentSet {
 public:
    using RecursiveIndependentSet::RecursiveIndependentSet;

 protected:
    /**
     * Execute the mis2 algorithm.
     */
    std::vector<NetworKit::node> recursive(NetworKit::Graph &G) override;
};

/**
 * @ingroup independentSet
 * The class for the mis3 algorithm.
 */
class Mis3IndependentSet final : public RecursiveIndependentSet {
 public:
    using RecursiveIndependentSet::RecursiveIndependentSet;

 protected:
    /**
     * Execute the mis3 algorithm.
     */
    std::vector<NetworKit::node> recursive(NetworKit::Graph &G) override;
};

/**
 * @ingroup independentSet
 * The class for the mis4 algorithm.
 */
class Mis4IndependentSet final : public RecursiveIndependentSet {
 public:
    using RecursiveIndependentSet::RecursiveIndependentSet;

 protected:
    /**
     * Execute the mis4 algorithm.
     */
    std::vector<NetworKit::node> recursive(NetworKit::Graph &G) override;
};

/**
 * @ingroup independentSet
 * The class for the mis5 algorithm.
 */
class Mis5IndependentSet final : public RecursiveIndependentSet {
 public:
    using RecursiveIndependentSet::RecursiveIndependentSet;

 protected:
    /**
     * Execute the mis5 algorithm.
     */
    std::vector<NetworKit::node> recursive(NetworKit::Graph &G) override;
};

/**
 * @ingroup independentSet
 * The class for the Measue and Conquer Simple O(2^0.288n) algorithm.
 */
class MeasureAndConquerIndependentSet final : public RecursiveIndependentSet {
 public:
    using RecursiveIndependentSet::RecursiveIndependentSet;

 protected:
    /**
     * Execute the Measue and Conquer Simple algorithm.
     */
    std::vector<NetworKit::node> recursive(NetworKit::Graph &G) override;
};

template <typename T>
void RecursiveIndependentSet::restoreElements(
    NetworKit::Graph &G, const std::vector<NetworKit::node> &nodes, const T &edges) {
    for (auto v : nodes) {
        G.restoreNode(v);
    }
    for (auto e : edges) {
        G.addEdge(e.u, e.v);
    }
}

} /* namespace Koala */
