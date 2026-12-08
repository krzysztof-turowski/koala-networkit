#pragma once

#include <networkit/base/Algorithm.hpp>

#include "decomposition/TreeDecomposition.hpp"

namespace Koala {

/**
 * Base class for algorithms that construct a rooted tree decomposition.
 *
 * After run(), the reported width is the largest bag size minus one. It bounds the
 * treewidth of the input graph from above.
 */
class Treewidth : public NetworKit::Algorithm {
 public:
    /**
     * Bind the input graph.
     *
     * @param graph Graph to decompose, which must outlive the algorithm.
     */
    explicit Treewidth(const NetworKit::Graph &graph);
    explicit Treewidth(const NetworKit::Graph&&) = delete;

    /** Construct a rooted tree decomposition. */
    void run() override = 0;

    /**
     * @return The computed rooted tree decomposition.
     */
    const TreeDecomposition& getTreeDecomposition() const &;

    /**
     * @return The computed decomposition. Run the algorithm again after moving the result out.
     */
    TreeDecomposition getTreeDecomposition() &&;

    /**
     * @return The width of the computed decomposition.
     */
    std::ptrdiff_t getTreewidthSize() const;

    /** Check the decomposition against the graph. */
    void check() const;

 protected:
    const NetworKit::Graph& graph;
    TreeDecomposition decomposition;
};
}  // namespace Koala
