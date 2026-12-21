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
 * Kubale–Jackowski implicit enumeration framework for minimum vertex coloring.
 *
 * A forward pass extends a partial coloring in vertex order, trying feasible colors
 * in increasing order and allowing at most one new label. Each improvement tightens
 * the upper bound. Backtracking resumes at a predecessor with another feasible color.
 *
 * The search can take exponential time. A forward pass takes \f$O(n + m)\f$ time
 * (on average for Korman). A backward pass takes \f$O(n)\f$ time for Brown,
 * Christofides and Korman, and \f$O(n + m)\f$ for Brélaz.
 *
 * @note The implementation caches only the next feasible color at each position
 *       and recomputes further choices when it returns to that position.
 *
 * @see M. Kubale and B. Jackowski,
 *      "A Generalized Implicit Enumeration Algorithm for Graph Coloring", 1985, §2.
 *      https://doi.org/10.1145/3341.3350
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

    /**
     * Reset the search after choosing the vertex order.
     *
     * @param upper_bound Inclusive upper bound on the chromatic number.
     */
    void initialize(NetworKit::count upper_bound);

    /**
     * Search with a fixed vertex order and store a minimum coloring.
     *
     * @param lower_bound Stop once a coloring uses at most this many colors.
     */
    void enumerate(NetworKit::count lower_bound);

    /**
     * Try to extend the colored prefix by one vertex.
     *
     * @param first Smallest color to consider at the current position.
     * @return Whether a feasible color was assigned.
     */
    bool assign(NetworKit::count first);

    /**
     * Record a complete coloring if found, then backtrack or finish the search.
     *
     * @param lower_bound Stop once a coloring uses at most this many colors.
     * @return Whether the next forward pass can start from the revised prefix.
     */
    bool advance(NetworKit::count lower_bound);

    /**
     * Undo assignments until a predecessor can change color. Overrides restrict which
     * predecessors may be revisited.
     *
     * @return Whether depth now identifies a vertex with another feasible color.
     */
    virtual bool backwards();

    /**
     * Clear the suffix through the latest eligible predecessor.
     *
     * @return Whether such a predecessor was found.
     */
    bool pop_predecessor();

    /**
     * @return Whether the cached alternative at depth is below the current upper bound.
     */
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

/**
 * @ingroup coloring
 * Brown's basic algorithm for minimum vertex coloring.
 *
 * The fixed greedy largest-first order favors vertices with the most earlier neighbors,
 * then greater original degree, then smaller vertex ID. Every predecessor is eligible
 * for backtracking.
 *
 * @see J. R. Brown,
 *      "Chromatic Scheduling and the Chromatic Number Problem", 1972.
 *      https://doi.org/10.1287/mnsc.19.4.456
 */
class BrownEnumerationVertexColoring : public EnumerationVertexColoring {
 public:
    using EnumerationVertexColoring::EnumerationVertexColoring;

    /**
     * Compute the vertex order and enumerate colorings without look-ahead.
     */
    void run() override;
};

/**
 * @ingroup coloring
 * Corrected Christofides algorithm for minimum vertex coloring.
 *
 * The search uses increasing vertex ID order. Computing the transitive closure takes
 * \f$O(n^2 + nm)\f$ time and \f$O(n^2)\f$ bits in addition to the linear search state.
 *
 * @note Christofides backtracks to the last earlier neighbor. The corrected rule keeps
 *       pending choices and adds every predecessor from which an increasing path leads
 *       to the current vertex.
 *
 * @see N. Christofides,
 *      "Graph Theory: An Algorithmic Approach", Academic Press, 1975, pp. 70–71.
 *      https://iucat.iu.edu/iuk/3944226
 */
class ChristofidesEnumerationVertexColoring : public BrownEnumerationVertexColoring {
 public:
    using BrownEnumerationVertexColoring::BrownEnumerationVertexColoring;

    /**
     * Compute the increasing-path closure and use it to restrict backtracking.
     */
    void run() override;

    /**
     * @return The reachability matrix after run(). Entry \f$(i,j)\f$ is true exactly when
     *         a path of positive length follows strictly increasing vertex IDs from rank
     *         \f$i\f$ to rank \f$j\f$. Ranks start at zero and count only live vertices.
     */
    const std::vector<std::vector<bool>>& getTransitiveClosure() const;

 private:
    std::vector<std::vector<bool>> closure;

    bool backwards() override;
};

/**
 * @ingroup coloring
 * Corrected Brélaz algorithm for minimum vertex coloring.
 *
 * Matula–DSATUR compares the initial cliques of the smallest-last and DSATUR trials.
 * It selects the larger clique, breaking ties by fewer trial colors, then in favor of
 * DSATUR. Continuing DSATUR from that clique sets the bounds and order for enumeration.
 *
 * @note Peemöller's correction expands the pending set at every backtracking step.
 *       Each prohibited color contributes its earliest adjacent predecessor unless
 *       that vertex belongs to the fixed clique. The optional look-ahead rule is omitted.
 *
 * @see D. Brélaz,
 *      "New methods to color the vertices of a graph", 1979, §§1–2.
 *      https://doi.org/10.1145/359094.359101
 * @see J. Peemöller,
 *      "A correction to Brelaz's modification of Brown's coloring algorithm", 1983.
 *      https://doi.org/10.1145/358161.358171
 */
class BrelazEnumerationVertexColoring : public EnumerationVertexColoring {
 public:
    using EnumerationVertexColoring::EnumerationVertexColoring;

    /**
     * Keep the initial clique fixed and search for improvements if the bounds differ.
     */
    void run() override;

 private:
    NetworKit::count w = 0;  // Size of the fixed initial clique.
    std::vector<NetworKit::index> rank, rep;

    bool backwards() override;
    void add_representatives(NetworKit::index i);
};

/**
 * @ingroup coloring
 * Korman's dynamic reordering algorithm for minimum vertex coloring.
 *
 * The search starts in greedy largest-first order. Each forward step moves a vertex
 * with the fewest feasible colors to the front of the uncolored suffix. After
 * backtracking, the algorithm rebuilds the suffix priorities from the retained prefix.
 *
 * @note The linear bound per forward pass assumes average-case hash set insertion
 *       in \f$O(1)\f$ time. A single insertion can take \f$O(n)\f$ time.
 *
 * @see S. M. Korman,
 *      "The graph-colouring problem", in Combinatorial Optimization, edited by
 *      N. Christofides, A. Mingozzi, P. Toth, and C. Sandi, Wiley, 1979, pp. 211–235.
 *      https://ci.nii.ac.jp/ncid/BA03703940
 */
class KormanEnumerationVertexColoring : public BrownEnumerationVertexColoring {
 public:
    using BrownEnumerationVertexColoring::BrownEnumerationVertexColoring;

    /**
     * Enumerate colorings while updating the order of the uncolored vertices.
     */
    void run() override;
};

} /* namespace Koala */
