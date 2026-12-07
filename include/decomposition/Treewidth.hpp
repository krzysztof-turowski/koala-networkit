#pragma once

#include <networkit/base/Algorithm.hpp>

#include "decomposition/TreeDecomposition.hpp"

namespace Koala {
/** Base for algorithms constructing a tree decomposition of a graph. */
class Treewidth : public NetworKit::Algorithm {
 public:
    /** Construct a decomposition algorithm for the supplied graph, which must outlive it. */
    explicit Treewidth(const NetworKit::Graph &graph);
    /** Construct a rooted tree decomposition of the input graph. */
    void run() override = 0;
    /** Return the rooted decomposition from the completed run. */
    const TreeDecomposition& getTreeDecomposition() const;
    /** Return the width of the decomposition from the completed run. */
    std::ptrdiff_t getTreewidthSize() const;
    /** Verify the completed decomposition against the input graph. */
    void check() const;

 protected:
    const NetworKit::Graph& graph;
    TreeDecomposition decomposition;
};
}  // namespace Koala
