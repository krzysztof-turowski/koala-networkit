#pragma once

#include <cstddef>
#include <vector>

#include <networkit/Globals.hpp>
#include <networkit/graph/AdjListGraph.hpp>

namespace Koala {

/**
 * Rooted tree of bags of original graph vertices.
 *
 * Bag IDs index the input array. Bags contain sorted, distinct vertices. The constructor
 * checks the parent tree. vertexOwners() checks graph coverage and running intersection.
 */
class TreeDecomposition {
 public:
    using BagId = NetworKit::index;
    using Bag = std::vector<NetworKit::node>;

    /** Construct a decomposition of width -1 with a single empty root bag. */
    TreeDecomposition();

    /**
     * Build the rooted tree and normalize its bags.
     *
     * @param bags Vertex lists indexed by bag ID.
     * @param parents Parent ID for each bag. Exactly one bag is its own parent.
     * @throws std::invalid_argument If the parent array does not describe a single rooted tree.
     */
    TreeDecomposition(std::vector<Bag> bags, std::vector<BagId> parents);

    /**
     * @return The root bag ID.
     */
    BagId getRoot() const { return order.front(); }

    /**
     * @param i Bag ID.
     * @return Its parent ID, or i itself at the root.
     */
    BagId getParent(BagId i) const { return parents.at(i); }

    /**
     * @param i Bag ID.
     * @return The child bag IDs in traversal order.
     */
    const std::vector<BagId>& getChildren(BagId i) const { return children.at(i); }

    /**
     * @return Bag IDs in parent-before-child order.
     */
    const std::vector<BagId>& getTopDownOrder() const { return order; }

    /**
     * @param i Bag ID.
     * @return The sorted, duplicate-free vertices of bag i.
     */
    const Bag& getBag(BagId i) const { return bags.at(i); }

    /**
     * @return The number of bags.
     */
    NetworKit::count numberOfBags() const { return bags.size(); }

    /**
     * @return The largest bag size.
     */
    NetworKit::count maximumBagSize() const { return largest; }

    /**
     * @return The largest bag size minus one.
     */
    std::ptrdiff_t width() const;

    /**
     * Find the highest bag containing each vertex and validate the decomposition.
     *
     * @param graph Undirected graph represented by the bags.
     * @return Vertex-ID-indexed owners, with numberOfBags() at absent vertex IDs.
     * @throws std::invalid_argument For directed inputs, invalid vertex IDs, missing vertex or
     *         edge coverage, or disconnected bags for a vertex.
     */
    std::vector<BagId> vertexOwners(const NetworKit::Graph &graph) const;

    /**
     * Locate the highest bag containing both endpoints of an edge in a valid decomposition.
     *
     * @param first_owner Highest bag containing the first endpoint.
     * @param second_owner Highest bag containing the second endpoint.
     * @return The deeper of the endpoint owners.
     */
    BagId edgeOwner(BagId first_owner, BagId second_owner) const {
        return depth[first_owner] >= depth[second_owner] ? first_owner : second_owner;
    }

    /**
     * Check vertex and edge coverage and the running-intersection property.
     *
     * @param graph Graph to check against the bags.
     * @return True if graph is undirected and these bags form a valid decomposition of it.
     */
    bool isValid(const NetworKit::Graph &graph) const;

 private:
    std::vector<Bag> bags;
    std::vector<BagId> parents, order;
    std::vector<std::vector<BagId>> children;
    std::vector<NetworKit::count> depth;
    NetworKit::count largest = 0;
};

}  // namespace Koala
