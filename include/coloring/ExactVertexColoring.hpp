/*
 * ExactVertexColoring.hpp
 *
 * Created on: 06.02.2023
 *   Author: Zofia Glapa (zofia.glapa@student.uj.edu.pl)
 */

#pragma once

#include <vector>

#include "coloring/VertexColoring.hpp"

namespace Koala {

/**
 * @ingroup coloring
 * Minimum coloring by implicit enumeration with positive color labels. The search is exponential.
 * Forward passes take O(n + m) time (average case for Korman).
 * In DSATUR and Korman, hash set insertion takes O(1) on average and O(n) in the worst case.
 * Backtracking takes O(n) time for Brown, Christofides and Korman, and O(n + m) for Brélaz.
 * @see M. Kubale and B. Jackowski, A Generalized Implicit Enumeration Algorithm for
 *      Graph Coloring, §§2–3 (1985). https://doi.org/10.1145/3341.3350
 */
class EnumerationVertexColoring : public VertexColoring {
 public:
    using VertexColoring::VertexColoring;

 protected:
    // Only [0, depth) has nonzero colors in the partial coloring C'.
    std::vector<NetworKit::node> order;
    std::vector<NetworKit::count> colors;
    NetworKit::index depth = 0;
    // The persistent CP set for fixed orders with restricted backtracking.
    // Brown and Korman leave it empty to consider every predecessor.
    std::vector<bool> pending;

    void initialize(NetworKit::count upper_bound);
    void enumerate(NetworKit::count lower_bound);
    bool assign(NetworKit::count first);
    bool advance(NetworKit::count lower_bound);

    /** Restore a prefix that admits another feasible color, if one exists. */
    virtual bool backwards();
    bool pop_predecessor();
    bool can_resume() const;

 private:
    void record_improvement();

    // Incumbent C and the maximum of C' before each position in the order.
    std::vector<NetworKit::count> best, prefix_max;
    // Next member of FC(i) for this prefix, or none. The strict bound ub can still shrink.
    std::vector<NetworKit::count> next_color;
    std::vector<bool> pc;  // Prohibited colors for the current vertex.
    NetworKit::count ub = 0;
};

/** Brown's ordinary algorithm (§3.1.1), with a fixed greedy largest-first order. */
class BrownEnumerationVertexColoring : public EnumerationVertexColoring {
 public:
    using EnumerationVertexColoring::EnumerationVertexColoring;

    /** Enumerate feasible colors, allowing at most one new label per vertex. */
    void run() override;
};

/**
 * Corrected Christofides algorithm (§3.2) with increasing vertex ID order.
 * Its increasing-path closure takes O(B + n² + nm) time and O(n²) bits beyond
 * the O(B) words of search state, where B is the upper node ID bound.
 */
class ChristofidesEnumerationVertexColoring : public BrownEnumerationVertexColoring {
 public:
    using BrownEnumerationVertexColoring::BrownEnumerationVertexColoring;

    /** Restrict backtracking to predecessors along increasing paths. */
    void run() override;

    /**
     * @return After run(), entry [i][j] indicates a positive-length increasing path
     * from the i-th to the j-th live vertex (zero-based ranks in ID order).
     */
    const std::vector<std::vector<bool>>& getTransitiveClosure() const;

 private:
    std::vector<std::vector<bool>> closure;

    bool backwards() override;
};

/**
 * Corrected Brélaz algorithm (§3.3) with Matula–DSATUR preordering.
 * @see D. Brélaz, New methods to color the vertices of a graph, §§1–2 (1979).
 *      https://doi.org/10.1145/359094.359101
 */
class BrelazEnumerationVertexColoring : public EnumerationVertexColoring {
 public:
    using EnumerationVertexColoring::EnumerationVertexColoring;

    /** Fix the initial clique and backtrack using earliest representatives of colors. */
    void run() override;

 private:
    NetworKit::count w = 0;  // Size of the fixed initial clique.
    std::vector<NetworKit::index> rank, rep;

    bool backwards() override;
    void add_representatives(NetworKit::index i);
};

/** Korman's dynamic reordering algorithm (§3.4). */
class KormanEnumerationVertexColoring : public BrownEnumerationVertexColoring {
 public:
    using BrownEnumerationVertexColoring::BrownEnumerationVertexColoring;

    /** Select a vertex with the fewest feasible colors at each forward step. */
    void run() override;
};

} /* namespace Koala */
