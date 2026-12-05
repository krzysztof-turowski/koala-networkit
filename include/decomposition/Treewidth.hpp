#pragma once

#include <networkit/base/Algorithm.hpp>

#include "decomposition/TreewidthDecomposition.hpp"

namespace Koala {
/** Base for algorithms constructing a tree decomposition of a graph. */
class Treewidth : public NetworKit::Algorithm {
 public:
    explicit Treewidth(const NetworKit::Graph &graph);
    void run() override = 0;
    const TreewidthDecomposition &getTreewidthDecomposition() const;
    std::ptrdiff_t getTreewidthSize() const;
    void check() const;

 protected:
    const NetworKit::Graph &graph;
    TreewidthDecomposition decomposition;
};
}  // namespace Koala
