#pragma once

#include <networkit/base/Algorithm.hpp>

#include "decomposition/TreeDecomposition.hpp"

namespace Koala {
/** Base for algorithms constructing a tree decomposition of a graph. */
class Treewidth : public NetworKit::Algorithm {
 public:
    explicit Treewidth(const NetworKit::Graph &graph);
    void run() override = 0;
    const TreeDecomposition &getTreeDecomposition() const;
    std::ptrdiff_t getTreewidthSize() const;
    void check() const;

 protected:
    const NetworKit::Graph &graph;
    TreeDecomposition decomposition;
};
}  // namespace Koala
