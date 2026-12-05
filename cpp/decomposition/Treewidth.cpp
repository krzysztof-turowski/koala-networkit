#include "decomposition/Treewidth.hpp"

#include <stdexcept>

namespace Koala {
Treewidth::Treewidth(const NetworKit::Graph &graph) : graph(graph) {}
const TreeDecomposition &Treewidth::getTreeDecomposition() const {
    assureFinished();
    return decomposition;
}
std::ptrdiff_t Treewidth::getTreewidthSize() const { return getTreeDecomposition().width(); }
void Treewidth::check() const {
    if (!getTreeDecomposition().isValid(graph))
        throw std::logic_error("Invalid decomposition");
}
}  // namespace Koala
