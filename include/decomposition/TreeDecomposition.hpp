#pragma once

#include <cstddef>
#include <vector>

#include <networkit/graph/AdjListGraph.hpp>

namespace Koala {

/** Rooted tree of bags of original graph vertices. A single empty bag has width -1. */
class TreeDecomposition {
 public:
    using BagId = std::size_t;
    using Bag = std::vector<NetworKit::node>;

    TreeDecomposition();
    /** parents[root] == root; every other bag has a path of parents to that root. */
    TreeDecomposition(std::vector<Bag> bags, std::vector<BagId> parents);

    BagId getRoot() const { return order.front(); }
    BagId getParent(BagId i) const { return parents.at(i); }
    const std::vector<BagId> &getChildren(BagId i) const { return children.at(i); }
    /** Every parent precedes its children, regardless of the caller's bag numbering. */
    const std::vector<BagId> &getTopDownOrder() const { return order; }
    const Bag &getBag(BagId i) const { return bags.at(i); }
    std::size_t numberOfBags() const { return bags.size(); }
    std::size_t maximumBagSize() const { return largest; }
    std::ptrdiff_t width() const;
    bool isValid(const NetworKit::Graph &graph) const;
    /** Validate graph coverage and running intersection. Return each vertex's highest bag. */
    std::vector<BagId> vertexOwners(const NetworKit::Graph &graph) const;
    /** Given the endpoints' owner bags, return the highest bag containing the edge. */
    BagId edgeOwner(BagId first_owner, BagId second_owner) const {
        return depth[first_owner] >= depth[second_owner] ? first_owner : second_owner;
    }

 private:
    std::vector<Bag> bags;
    std::vector<BagId> parents, order;
    std::vector<std::vector<BagId>> children;
    std::vector<std::size_t> depth;
    std::size_t largest = 0;
};

}  // namespace Koala
