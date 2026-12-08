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
     * @param a First edge.
     * @param b Second edge.
     * @return Whether the endpoint pair of a precedes that of b lexicographically.
     */
    static bool edgeComparator(const NetworKit::Edge &a, const NetworKit::Edge &b);
    using EdgeSet = std::set<NetworKit::Edge, decltype(&edgeComparator)>;

    const NetworKit::Graph& graph;
    std::vector<NetworKit::node> independentSet;
};

/**
 * @ingroup independent_set
 * Maximum independent set by subset enumeration.
 *
 * Vertex IDs must be consecutive starting at zero, and the number of subsets must be
 * representable by the implementation's integer shift.
 */
class BruteForceIndependentSet final : public IndependentSet {
 public:
    using IndependentSet::IndependentSet;

    /**
     * Enumerate vertex subsets and retain a largest subset containing no edge.
     */
    void run();
};

/**
 * @ingroup independent_set
 * Base class for exact independent-set algorithms that branch on a mutable working graph.
 *
 * Each run starts from a fresh copy. A recursive branch restores the vertices and edges
 * needed by the next branch. The MIS1–MIS5 names follow the repository's implementation
 * report.
 */
class RecursiveIndependentSet : public IndependentSet {
 public:
    using IndependentSet::IndependentSet;

    /**
     * Compute an independent set on a fresh working copy of the input graph.
     */
    void run() override;

 protected:
    /**
     * Solve a subproblem on the working graph.
     *
     * @param G Mutable graph for the current branch.
     * @return The vertex IDs of a maximum independent set in this subproblem.
     */
    virtual std::vector<NetworKit::node> recursive(NetworKit::Graph &G) = 0;

    /**
     * @param G Current working graph.
     * @param v Vertex whose neighborhood is requested.
     * @return The open neighborhood of v.
     */
    static std::vector<NetworKit::node> getNeighbors(const NetworKit::Graph &G, NetworKit::node v);

    /**
     * @param G Current working graph.
     * @param v Vertex whose neighborhood is requested.
     * @return The closed neighborhood of v, including v itself.
     */
    static std::vector<NetworKit::node> getNeighborsPlus(
        const NetworKit::Graph &G, NetworKit::node v);

    /**
     * @param G Current working graph.
     * @param v Vertex whose neighborhood is requested.
     * @return The vertices at distance exactly two from v.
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
 * @ingroup independent_set
 * MIS1 maximum independent set by minimum-degree branching.
 *
 * Try including each vertex in the closed neighborhood of a minimum-degree vertex.
 */
class Mis1IndependentSet final : public RecursiveIndependentSet {
 public:
    using RecursiveIndependentSet::RecursiveIndependentSet;

 protected:
    std::vector<NetworKit::node> recursive(NetworKit::Graph &G) override;
};

/**
 * @ingroup independent_set
 * MIS2 maximum independent set by degree-specific reductions and branching.
 *
 * Handle low-degree neighborhoods separately and use mirror vertices to reduce
 * exclusion branches. When a degree-two vertex has nonadjacent neighbors and exactly one
 * vertex at distance two, the implementation takes both neighbors in a single branch.
 */
class Mis2IndependentSet final : public RecursiveIndependentSet {
 public:
    using RecursiveIndependentSet::RecursiveIndependentSet;

 protected:
    std::vector<NetworKit::node> recursive(NetworKit::Graph &G) override;
};

/**
 * @ingroup independent_set
 * MIS3 maximum independent set by low-degree reduction and maximum-degree branching.
 *
 * Take isolated vertices and leaves first, then branch on a maximum-degree vertex
 * or solve paths and cycles directly.
 */
class Mis3IndependentSet final : public RecursiveIndependentSet {
 public:
    using RecursiveIndependentSet::RecursiveIndependentSet;

 protected:
    std::vector<NetworKit::node> recursive(NetworKit::Graph &G) override;
};

/**
 * @ingroup independent_set
 * MIS4 maximum independent set by inclusion and exclusion.
 *
 * Branch on a vertex of degree at least three. Solve components of maximum degree two
 * directly.
 */
class Mis4IndependentSet final : public RecursiveIndependentSet {
 public:
    using RecursiveIndependentSet::RecursiveIndependentSet;

 protected:
    std::vector<NetworKit::node> recursive(NetworKit::Graph &G) override;
};

/**
 * @ingroup independent_set
 * MIS5 maximum independent set by maximum-degree branching.
 *
 * Try including and excluding a maximum-degree vertex. Solve paths and cycles directly
 * once the maximum degree is at most two.
 */
class Mis5IndependentSet final : public RecursiveIndependentSet {
 public:
    using RecursiveIndependentSet::RecursiveIndependentSet;

 protected:
    std::vector<NetworKit::node> recursive(NetworKit::Graph &G) override;
};

/**
 * @ingroup independent_set
 * Fomin–Grandoni–Kratsch maximum independent set algorithm.
 *
 * Split components, apply domination and vertex folding, then branch on the reduced graph.
 *
 * @see F. V. Fomin, F. Grandoni, and D. Kratsch,
 *      "Measure and conquer: a simple \f$O(2^{0.288n})\f$ independent set algorithm", SODA 2006.
 *      https://doi.org/10.1145/1109557.1109560
 */
class MeasureAndConquerIndependentSet final : public RecursiveIndependentSet {
 public:
    using RecursiveIndependentSet::RecursiveIndependentSet;

 protected:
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
