/*
 * CographRecognition.hpp
 *
 *  Created on: 29.10.2023
 *      Author: fixikmila
 */

#pragma once

#include <array>
#include <cstddef>
#include <vector>

#include <networkit/base/Algorithm.hpp>
#include <networkit/graph/AdjListGraph.hpp>

#include "structures/Cotree.hpp"

namespace Koala {

/**
 * @ingroup recognition
 * Exact recognition of simple undirected cographs. Directed storage must contain
 * both arcs of every edge. Weights and edge IDs do not affect adjacency.
 * With B = upperNodeIdBound(), the three linear-time recognizers run in
 * O(B + m) time. Sequential Dahlhaus takes O(B + (n + m) log(n + 1)) time.
 */
class CographRecognition : public NetworKit::Algorithm {
 public:
    enum class State { UNKNOWN, COGRAPH, NOT_COGRAPH };

    /** Take a snapshot of the input graph. */
    explicit CographRecognition(const NetworKit::Graph &graph);
    void run() override = 0;
    /** Return the decision after run(). */
    virtual bool isCograph() const;
    /** Return the classification after run(). */
    virtual State getState() const;

    /** Return the cotree of the input after successful recognition. */
    const Cotree &getCotree() const;

    /** Cotree result. Habib-Paul retains the binary form used by existing callers. */
    Cotree cotree;

    /** Independently verify the result by enumerating candidate induced four-vertex paths. */
    void check() const;

 protected:
    NetworKit::Graph graph;
    State is_cograph = State::UNKNOWN;
};

/** Bretscher, Corneil, Habib and Paul (WG 2003), three LexBFS sweeps. */
class BretscherCorneilHabibPaulCographRecognition : public CographRecognition {
 public:
    using CographRecognition::CographRecognition;
    void run() override;

    /** Four original vertices in induced path order after rejection. */
    const std::array<NetworKit::node, 4> &getInducedP4() const;

 private:
    std::array<NetworKit::node, 4> path{};
};

/** Corneil, Perl and Stewart (1985), incremental cotree construction. */
class CorneilStewartPerlCographRecognition : public CographRecognition {
 public:
    using CographRecognition::CographRecognition;
    /** Insert vertices in order, stopping at the first rejected insertion. */
    void run() override;

    /** Cotree of the prefix preceding the first failed insertion, or of the whole graph. */
    const Cotree &getAcceptedPrefixCotree() const;

 private:
    struct InsertionState;

    void initialize_cotree(
        InsertionState &state, NetworKit::node u, NetworKit::node v, bool adjacent);
    bool insert(
        InsertionState &state, NetworKit::node x, const std::vector<NetworKit::node> &neighbors);
    NetworKit::node add_leaf(InsertionState &state, NetworKit::node x);
    std::vector<NetworKit::node> mark(
        InsertionState &state, const std::vector<NetworKit::node> &neighbors);
    NetworKit::node find_lowest(
        InsertionState &state, const std::vector<NetworKit::node> &touched);
    void attach(const InsertionState &state, NetworKit::node u, NetworKit::node leaf);
};

/** Sequential execution of Dahlhaus (1995), section 3. */
class DahlhausCographRecognition : public CographRecognition {
 public:
    using CographRecognition::CographRecognition;
    /** Build the candidate cotree and verify that it represents the input graph. */
    void run() override;

 private:
    struct Branch;
    struct DecompositionState;

    bool build_cotree();
    bool decompose(DecompositionState &state, const Branch &branch);
    bool large_component(DecompositionState &state, const Branch &branch, std::size_t bound);
    std::vector<Branch> pivot_branches(
        DecompositionState &state, const Branch &branch, NetworKit::node pivot);
    NetworKit::node choose_pivot(
        DecompositionState &state, const std::vector<NetworKit::node> &vertices,
        std::size_t low, std::size_t high);
    std::vector<std::vector<NetworKit::node>> components(
        DecompositionState &state, const std::vector<NetworKit::node> &vertices, bool complement);
    NetworKit::node attach(
        NodeType type, NetworKit::node parent, NetworKit::node number = NetworKit::none);
};

/** Habib and Paul (2005), factorizing permutation and twin elimination. */
class HabibPaulCographRecognition : public CographRecognition {
 public:
    using CographRecognition::CographRecognition;
    void run() override;

    /** Algorithm 2's vertex order. It is factorizing whenever the input is a cograph. */
    const std::vector<NetworKit::node> &getPermutation() const;
    /** Surviving original vertices after rejection. Their induced subgraph contains a P4. */
    const std::vector<NetworKit::node> &getResidualVertices() const;
    /** Merge adjacent equal operations of the binary cotree after successful recognition. */
    Cotree getCanonicalCotree() const;

 private:
    std::vector<NetworKit::node> permutation, residual;
};

} /* namespace Koala */
