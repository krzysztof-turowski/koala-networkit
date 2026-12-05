#pragma once

#include <cstddef>
#include <vector>

#include <networkit/graph/AdjListGraph.hpp>

namespace Koala {

/** Unrooted tree of bags of original graph vertices. A single empty bag has width -1. */
class TreewidthDecomposition {
 public:
    using BagId = std::size_t;
    using Bag = std::vector<NetworKit::node>;

    BagId addBag(Bag vertices);
    void addEdge(BagId first, BagId second);
    const Bag &getBag(BagId i) const { return bags.at(i); }
    const std::vector<BagId> &getNeighbors(BagId i) const { return adjacency.at(i); }
    std::size_t numberOfBags() const { return bags.size(); }
    std::size_t maximumBagSize() const { return largest; }
    std::ptrdiff_t width() const;
    bool isValid(const NetworKit::Graph &graph) const;

 private:
    std::vector<Bag> bags;
    std::vector<std::vector<BagId>> adjacency;
    std::size_t largest = 0;
};

struct RootedTreewidthDecomposition {
    using BagId = TreewidthDecomposition::BagId;
    struct Intersection {
        NetworKit::node vertex;
        std::size_t parentPosition, childPosition;
    };
    BagId root;
    std::vector<BagId> parent, postorder, owner;
    std::vector<std::size_t> depth;
    std::vector<std::vector<BagId>> children;
    std::vector<TreewidthDecomposition::Bag> ownedVertices;
    std::vector<std::vector<Intersection>> parentIntersections;

    BagId edgeOwner(NetworKit::node u, NetworKit::node v) const {
        return depth[owner[u]] >= depth[owner[v]] ? owner[u] : owner[v];
    }
};

/** Validate running intersection and edge coverage, and build a rooted view. */
RootedTreewidthDecomposition rootTree(
    const NetworKit::Graph &graph, const TreewidthDecomposition &decomposition,
    TreewidthDecomposition::BagId root = 0);

}  // namespace Koala
