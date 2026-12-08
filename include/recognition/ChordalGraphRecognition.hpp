/*
 * ChordalGraphRecognition.hpp
 *
 *  Created on: 2026-06-26
 *      Author: Mateusz Przebieracz
 */

#pragma once

#include <stdexcept>
#include <vector>

#include <networkit/base/Algorithm.hpp>
#include <networkit/graph/AdjListGraph.hpp>

namespace Koala {

/**
 * @ingroup recognition
 * Vertex ordering with positions numbered from one. In a perfect elimination ordering,
 * the later neighbors of each vertex form a clique.
 */
struct PerfectEliminationOrdering {
    std::vector<NetworKit::index> alpha;     // node -> position in ordering
    std::vector<NetworKit::node> alpha_inv;  // position in ordering -> node

    /**
     * Allocate the forward and inverse maps.
     *
     * @param n     Number of vertices to order.
     * @param bound Exclusive upper bound on vertex IDs.
     */
    explicit PerfectEliminationOrdering(NetworKit::count n = 0, NetworKit::count bound = 0);

    /**
     * Record a vertex and its inverse position.
     *
     * @param v   Vertex ID below the allocated bound.
     * @param pos Position in the ordering, between one and the number of vertices.
     */
    void set(NetworKit::node v, NetworKit::index pos);
};

/**
 * @ingroup recognition
 * Base class for recognizing chordal graphs.
 *
 * A graph is chordal if every cycle of length at least four has a chord. The recognizer
 * owns a copy of the input and supplies a perfect elimination ordering on acceptance.
 */
class ChordalGraphRecognition : public NetworKit::Algorithm {
 public:
    /**
     * Classification of the input. UNKNOWN is the initial state before recognition.
     */
    enum class State { UNKNOWN, CHORDAL, NOT_CHORDAL };

    /**
     * Construct a chordality test.
     *
     * @param graph Undirected input graph to copy.
     */
    explicit ChordalGraphRecognition(const NetworKit::Graph &graph);

    /**
     * Execute the chordal graph recognition procedure.
     */
    virtual void run() = 0;

    /**
     * @return Whether the graph was accepted by run().
     */
    virtual bool isChordal() const;

    /**
     * @return The classification from the most recent completed run().
     */
    virtual State getState() const;

    /**
     * @return The perfect elimination ordering of the accepted graph.
     * @throws std::logic_error if recognition rejected the graph.
     */
    virtual const PerfectEliminationOrdering& getPEO() const;

 protected:
    NetworKit::Graph graph;
    State is_chordal;
    PerfectEliminationOrdering peo;
};

/**
 * @ingroup recognition
 * Tarjan–Yannakakis chordality test by maximum cardinality search.
 *
 * Order vertices by the number of previously chosen neighbors and check that eliminating
 * them in reverse search order requires no fill edges.
 *
 * @see R. E. Tarjan and M. Yannakakis,
 *      "Simple Linear-Time Algorithms to Test Chordality of Graphs, Test Acyclicity of
 *      Hypergraphs, and Selectively Reduce Acyclic Hypergraphs", 1984.
 *      https://doi.org/10.1137/0213035
 */
class MaximumCardinalitySearchChordalGraphRecognition : public ChordalGraphRecognition {
 public:
    using ChordalGraphRecognition::ChordalGraphRecognition;

    /**
     * Execute the MCS chordal graph recognition algorithm.
     */
    void run() override;

 private:
    /**
     * Phase 1: Construct an ordering using MCS.
     */
    PerfectEliminationOrdering getMCSOrdering() const;

    /**
     * Phase 2: Verify if the generated ordering has zero fill-in.
     */
    bool isZeroFillIn(const PerfectEliminationOrdering &ordering) const;

    /**
     * Helper structure to maintain the array of sets in O(1) time
     * using doubly linked lists.
     */
    class SetArray {
     public:
        explicit SetArray(const NetworKit::Graph &graph);
        void add(NetworKit::node v, NetworKit::index set);
        void remove(NetworKit::node v, NetworKit::index set);
        NetworKit::node getHead(NetworKit::index set) const;
        bool isEmpty(NetworKit::index set) const;

        static constexpr NetworKit::index INITIAL_SET = 0;

     private:
        struct VertexNode {
            NetworKit::node prev{NetworKit::none};
            NetworKit::node next{NetworKit::none};
        };

        std::vector<NetworKit::node> head;
        std::vector<VertexNode> vertices;
    };
};

/**
 * @ingroup recognition
 * Rose–Tarjan–Lueker chordality test by lexicographic breadth-first search.
 *
 * Reverse the LexBFS visitation order and check that it introduces no fill edges.
 *
 * @see D. J. Rose, R. E. Tarjan, and G. S. Lueker,
 *      "Algorithmic Aspects of Vertex Elimination on Graphs", 1976.
 *      https://doi.org/10.1137/0205021
 */
class LexBFSChordalGraphRecognition final : public ChordalGraphRecognition {
 public:
    using ChordalGraphRecognition::ChordalGraphRecognition;

    /**
     * Execute the LexBFS chordal graph recognition algorithm.
     */
    void run() override;

 private:
    /**
     * Phase 1: Construct an ordering using LexBFS.
     */
    PerfectEliminationOrdering get_lex_bfs_ordering() const;

    /**
     * Phase 2: Verify if the generated ordering has zero fill-in
     */
    bool is_zero_fill_in(const PerfectEliminationOrdering &ordering) const;
};

} /* namespace Koala */
