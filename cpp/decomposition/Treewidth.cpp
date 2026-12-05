#include "decomposition/Treewidth.hpp"

#include <stdexcept>

namespace Koala {
Treewidth::Treewidth(const NetworKit::Graph &G) : graph(G) {}
const TreewidthDecomposition &Treewidth::getTreewidthDecomposition() const {
    assureFinished();
    return decomposition;
}
std::ptrdiff_t Treewidth::getTreewidthSize() const { return getTreewidthDecomposition().width(); }
void Treewidth::check() const {
    if (!getTreewidthDecomposition().isValid(graph))
        throw std::logic_error("Invalid decomposition");
}
}  // namespace Koala
