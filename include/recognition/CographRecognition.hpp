/*
 * CographRecognition.hpp
 *
 *  Created on: 29.10.2023
 *      Author: fixikmila
 */

#pragma once

#include <cstddef>
#include <stdexcept>
#include <vector>

#include <networkit/base/Algorithm.hpp>
#include <networkit/graph/AdjListGraph.hpp>

#include "structures/Cotree.hpp"

namespace Koala {

/**
 * @ingroup recognition
 * Base class for recognizing cographs and constructing their canonical cotrees.
 *
 * A cograph has no induced path on four vertices. Recognition uses adjacency only,
 * ignoring weights and edge IDs. After run(), isCograph() reports the decision and
 * getCotree() supplies the decomposition on success. Keep the graph unchanged while
 * using these results. Calling a result accessor before run() throws std::runtime_error.
 */
class CographRecognition : public NetworKit::Algorithm {
 public:
    /**
     * Classification of the input. UNKNOWN is the initial state before recognition.
     */
    enum class State { UNKNOWN, COGRAPH, NOT_COGRAPH };

    /**
     * Validate and borrow the input graph.
     *
     * @param graph A simple undirected graph that must remain simple and undirected and
     *              outlive the recognizer.
     * @throws std::runtime_error for directed storage, self-loops, or parallel edges.
     */
    explicit CographRecognition(const NetworKit::Graph &graph);

    explicit CographRecognition(const NetworKit::Graph&&) = delete;

    /**
     * Recognize the current graph and construct its canonical cotree on acceptance.
     */
    void run() override = 0;

    /**
     * @return Whether the graph was accepted by the most recent run().
     */
    virtual bool isCograph() const;

    /**
     * @return The classification from the most recent completed run().
     */
    virtual State getState() const;

    /**
     * @return The canonical cotree for the accepted graph, with original vertex IDs on its leaves.
     * @throws std::logic_error if recognition rejected the graph.
     */
    const Cotree& getCotree() const;

    /**
     * Canonical cotree after successful recognition.
     */
    Cotree cotree;

    /**
     * Check the decision independently by searching for an induced four-vertex path.
     *
     * @throws std::logic_error if the decision disagrees with the search.
     */
    void check() const;

 protected:
    const NetworKit::Graph& graph;
    State is_cograph = State::UNKNOWN;
};

/**
 * @ingroup recognition
 * Three-sweep LexBFS recognition of cographs.
 *
 * An initial order breaks ties in a complement sweep, whose order breaks ties in the final
 * graph sweep. Neighborhood inclusions in the latter two orders determine acceptance.
 *
 * For \f$n\f$ vertices and \f$m\f$ edges, recognition takes \f$O(n + m)\f$ time
 * in the standard adjacency-list model.
 *
 * @note This implements the WG 2003 variant and omits extraction of an induced
 *       \f$P_4\f$ on rejection.
 *
 * @see A. Bretscher, D. Corneil, M. Habib, and C. Paul,
 *      "A Simple Linear Time LexBFS Cograph Recognition Algorithm", WG 2003.
 *      https://doi.org/10.1007/978-3-540-39890-5_11
 */
class BretscherCorneilHabibPaulCographRecognition final : public CographRecognition {
 public:
    using CographRecognition::CographRecognition;

    /**
     * Test the LexBFS neighborhood inclusions and build the cotree on success.
     */
    void run() override;
};

/**
 * @ingroup recognition
 * Incremental cograph recognition by cotree insertion.
 *
 * For each new vertex, MARK propagates adjacency to the current cotree and FIND-LOWEST
 * locates the attachment point. Successful recognition suppresses the unary join root
 * used during insertion for disconnected graphs.
 *
 * For \f$n\f$ vertices and \f$m\f$ edges, recognition takes \f$O(n + m)\f$ time
 * in the standard adjacency-list model.
 *
 * @note Rejection ends the run without exposing the accepted prefix as a result.
 *
 * @see D. G. Corneil, Y. Perl, and L. K. Stewart,
 *      "A Linear Recognition Algorithm for Cographs", 1985.
 *      https://doi.org/10.1137/0214065
 */
class CorneilPerlStewartCographRecognition final : public CographRecognition {
 public:
    using CographRecognition::CographRecognition;

    /**
     * Insert vertices in order, stopping at the first rejection.
     */
    void run() override;

 private:
    std::vector<NetworKit::node> leaves;
    std::vector<bool> marked;
    // md[w] counts children of w that completed marking for the current insertion.
    std::vector<NetworKit::count> md;

    void initialize_cotree(NetworKit::node v_1, NetworKit::node v_2, bool adjacent);

    bool insert(NetworKit::node x, const std::vector<NetworKit::node> &neighbors);

    std::vector<NetworKit::node> mark(const std::vector<NetworKit::node> &neighbors);

    NetworKit::node find_lowest(const std::vector<NetworKit::node> &touched);

    void attach(NetworKit::node u, NetworKit::node leaf);

    NetworKit::node add_leaf(NetworKit::node x);
};

/**
 * @ingroup recognition
 * Sequential adaptation of Dahlhaus's parallel cograph recognition algorithm (Section 3).
 *
 * Balanced pivot and degree decompositions construct a candidate cotree. Verification
 * counts its represented edges and uses heavy paths to check that the endpoints of every
 * input edge have a join as their least common ancestor.
 *
 * For \f$n\f$ vertices and \f$m\f$ edges, recognition takes \f$O((n + m)\log(n + 1))\f$ time
 * in the standard adjacency-list model.
 *
 * @see E. Dahlhaus,
 *      "Efficient parallel recognition algorithms of cographs and distance hereditary
 *      graphs", 1995.
 *      https://doi.org/10.1016/0166-218X(93)E0138-O
 */
class DahlhausCographRecognition final : public CographRecognition {
 public:
    using CographRecognition::CographRecognition;

    /**
     * Build the candidate cotree and verify that it represents the input graph.
     */
    void run() override;

 private:
    // Dahlhaus's decomposition parameter must exceed 4.
    static constexpr NetworKit::count A = 5;

    struct Branch;
    std::vector<bool> member, neighbor;
    std::vector<NetworKit::count> degree;
    std::vector<NetworKit::node> index;
    std::vector<NetworKit::index> join_bucket;

    bool build_cotree();

    bool decompose(const Branch &branch);

    NetworKit::node choose_pivot(
        const std::vector<NetworKit::node> &vertices, NetworKit::count low, NetworKit::count high);

    bool large_component(const Branch &branch, NetworKit::count bound);

    std::vector<Branch> pivot_branches(const Branch &branch, NetworKit::node v);

    std::vector<std::vector<NetworKit::node>> nonneighbor_components(
        const std::vector<NetworKit::node> &vertices, NetworKit::node v);

    std::vector<std::vector<NetworKit::index>> order_by_gamma_size(
        const std::vector<std::vector<NetworKit::node>> &groups, NetworKit::count n);

    std::vector<std::vector<NetworKit::node>> neighborhood_differences(
        const std::vector<NetworKit::node> &vertices,
        const std::vector<std::vector<NetworKit::node>> &groups,
        const std::vector<std::vector<NetworKit::index>> &by_size);

    std::vector<Branch> construct_spine(
        NetworKit::node parent, NetworKit::node v,
        std::vector<std::vector<NetworKit::node>> &groups,
        const std::vector<std::vector<NetworKit::index>> &by_size,
        std::vector<std::vector<NetworKit::node>> &joins);

    std::vector<std::vector<NetworKit::node>> induced_components(
        const std::vector<NetworKit::node> &vertices, bool complement);

    bool verify_cotree(std::vector<NetworKit::node> &leaf) const;

    bool represented_edge_count_matches(
        const std::vector<NetworKit::node> &order, std::vector<NetworKit::node> &heavy) const;

    bool every_edge_has_join_lca(
        const std::vector<NetworKit::node> &order, const std::vector<NetworKit::node> &heavy,
        const std::vector<NetworKit::node> &leaf) const;
};

/**
 * @ingroup recognition
 * Cograph recognition by partition refinement and twin elimination.
 *
 * Algorithm 2 orders the vertices. Algorithm 5 contracts successive twins in that order.
 * On success the binary contraction tree is reduced to the canonical cotree.
 *
 * For \f$n\f$ vertices and \f$m\f$ edges, recognition takes \f$O(n + m)\f$ time
 * in the standard adjacency-list model.
 *
 * @see M. Habib and C. Paul,
 *      "A simple linear time algorithm for cograph recognition", 2005.
 *      https://doi.org/10.1016/j.dam.2004.01.011
 */
class HabibPaulCographRecognition final : public CographRecognition {
 public:
    using CographRecognition::CographRecognition;

    /**
     * Compute a factorizing permutation and test it by twin elimination.
     */
    void run() override;

    /**
     * @return The order from Algorithm 2. For a cograph, every strong module is an interval
     *         of this order.
     */
    const std::vector<NetworKit::node>& getPermutation() const;

    /**
     * @return The original vertices surviving twin elimination after rejection. Their induced
     *         subgraph contains a \f$P_4\f$.
     * @throws std::logic_error if the input was accepted.
     */
    const std::vector<NetworKit::node>& getResidualVertices() const;

 private:
    std::vector<NetworKit::node> permutation, residual;
    std::vector<NetworKit::node> factorizing_permutation() const;
};

} /* namespace Koala */
