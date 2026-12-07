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
 * Exact cograph recognition on simple graphs with undirected storage.
 * Weights and edge IDs do not affect adjacency.
 * With B = upperNodeIdBound(), the three linear-time recognizers run in
 * O(B + m) time. Sequential Dahlhaus takes O(B + (n + m) log(n + 1)) time.
 */
class CographRecognition : public NetworKit::Algorithm {
 public:
    enum class State { UNKNOWN, COGRAPH, NOT_COGRAPH };

    /**
     * Borrow the graph. It must outlive the recognizer and remain simple and undirected.
     * Throw std::runtime_error for directed storage, loops, or parallel edges.
     */
    explicit CographRecognition(const NetworKit::Graph &graph);

    /** Prevent borrowing a temporary graph. */
    explicit CographRecognition(const NetworKit::Graph&&) = delete;

    /** Recognize the current graph. Keep it unchanged while using the result. */
    void run() override = 0;

    /** Return the decision after run(). */
    virtual bool isCograph() const;

    /** Return the classification after run(). */
    virtual State getState() const;

    /** Return the canonical cotree of the input after successful recognition. */
    const Cotree& getCotree() const;

    /** Canonical cotree after successful recognition. */
    Cotree cotree;

    /** Independently verify the result by enumerating candidate induced four-vertex paths. */
    void check() const;

 protected:
    const NetworKit::Graph& graph;
    State is_cograph = State::UNKNOWN;
};

/**
 * Bretscher, Corneil, Habib and Paul (WG 2003), three LexBFS sweeps.
 * On rejection, there is no induced-P4 extraction.
 */
class BretscherCorneilHabibPaulCographRecognition final : public CographRecognition {
 public:
    using CographRecognition::CographRecognition;

    /** Test the LexBFS neighborhood inclusions and build the cotree on success. */
    void run() override;
};

/**
 * Corneil, Perl and Stewart (1985), incremental cotree construction.
 * On rejection, there is no accepted prefix cotree preserved.
 */
class CorneilPerlStewartCographRecognition final : public CographRecognition {
 public:
    using CographRecognition::CographRecognition;

    /** Insert vertices in order, stopping at the first rejection. */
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

/** Sequential execution of Dahlhaus (1995), section 3. */
class DahlhausCographRecognition final : public CographRecognition {
 public:
    using CographRecognition::CographRecognition;

    /** Build the candidate cotree and verify that it represents the input graph. */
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

/** Habib and Paul (2005), factorizing permutation and twin elimination. */
class HabibPaulCographRecognition final : public CographRecognition {
 public:
    using CographRecognition::CographRecognition;

    /** Compute a factorizing permutation and test it by twin elimination. */
    void run() override;

    /** Algorithm 2's vertex order. It is factorizing whenever the input is a cograph. */
    const std::vector<NetworKit::node>& getPermutation() const;

    /** Surviving original vertices after rejection. Their induced subgraph contains a P4. */
    const std::vector<NetworKit::node>& getResidualVertices() const;

 private:
    std::vector<NetworKit::node> permutation, residual;
    std::vector<NetworKit::node> factorizing_permutation() const;
};

} /* namespace Koala */
