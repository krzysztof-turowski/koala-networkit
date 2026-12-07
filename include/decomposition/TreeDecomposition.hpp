#pragma once

#include <cstddef>
#include <vector>

#include <networkit/Globals.hpp>
#include <networkit/graph/AdjListGraph.hpp>

namespace Koala {

/** Rooted tree of bags of original graph vertices. A single empty bag has width -1. */
class TreeDecomposition {
 public:
    using BagId = NetworKit::index;
    using Bag = std::vector<NetworKit::node>;

    /** Construct a decomposition of width -1 with a single empty root bag. */
    TreeDecomposition();
    /** parents[root] == root; every other bag has a path of parents to that root. */
    TreeDecomposition(std::vector<Bag> bags, std::vector<BagId> parents);

    /** Return the ID of the root bag. */
    BagId getRoot() const { return order.front(); }
    /** Return the parent of bag i. The root is its own parent. */
    BagId getParent(BagId i) const { return parents.at(i); }
    /** Return the children of bag i in traversal order. */
    const std::vector<BagId>& getChildren(BagId i) const { return children.at(i); }
    /** Every parent precedes its children, regardless of the caller's bag numbering. */
    const std::vector<BagId>& getTopDownOrder() const { return order; }
    /** Return the sorted, duplicate-free vertices of bag i. */
    const Bag& getBag(BagId i) const { return bags.at(i); }
    /** Return the number of bags, including empty bags. */
    NetworKit::count numberOfBags() const { return bags.size(); }
    /** Return the largest number of distinct vertices in a bag. */
    NetworKit::count maximumBagSize() const { return largest; }
    /** Return the largest bag size minus one, including -1 for an empty root bag. */
    std::ptrdiff_t width() const;
    /** Validate graph coverage and running intersection. Return each vertex's highest bag. */
    std::vector<BagId> vertexOwners(const NetworKit::Graph &graph) const;
    /** Given the endpoints' owner bags, return the highest bag containing the edge. */
    BagId edgeOwner(BagId first_owner, BagId second_owner) const {
        return depth[first_owner] >= depth[second_owner] ? first_owner : second_owner;
    }
    /** Return whether the bags cover the undirected graph and satisfy running intersection. */
    bool isValid(const NetworKit::Graph &graph) const;

 private:
    std::vector<Bag> bags;
    std::vector<BagId> parents, order;
    std::vector<std::vector<BagId>> children;
    std::vector<NetworKit::count> depth;
    NetworKit::count largest = 0;
};

}  // namespace Koala
