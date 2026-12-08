#pragma once

#include <vector>

#include <networkit/graph/AdjListGraph.hpp>

namespace Koala {

/**
 * Kind of cotree node. A union adds no edges between children, while a join adds all
 * such edges. COMPLEMENT_NODE is a compatibility spelling for JOIN_NODE.
 */
enum class NodeType { UNKNOWN, LEAF, UNION_NODE, JOIN_NODE, COMPLEMENT_NODE = JOIN_NODE };

/**
 * Links and label of one cotree node.
 *
 * Links use cotree node IDs and NetworKit::none for absent relatives. The size field
 * counts immediate children. For a leaf, number is the original graph vertex ID.
 */
class Conode {
 public:
    NetworKit::node first_child = NetworKit::none, next_sibling = NetworKit::none;
    NetworKit::node previous_sibling = NetworKit::none, parent = NetworKit::none;
    NetworKit::count size = 0;
    NodeType type = NodeType::UNKNOWN;
    NetworKit::node number = NetworKit::none;

    /**
     * Create an unlinked, unlabeled node.
     */
    Conode() = default;

    /**
     * Initialize the three supplied links, leaving the node unlabeled.
     *
     * @param child   First child.
     * @param sibling Next sibling.
     * @param p       Parent.
     */
    Conode(NetworKit::node child, NetworKit::node sibling, NetworKit::node p) noexcept
        : first_child(child), next_sibling(sibling), parent(p) {}
};

/**
 * Rooted decomposition of a cograph into disjoint unions and joins.
 *
 * Leaves carry graph vertex IDs. Two vertices are adjacent exactly when their leaves'
 * least common ancestor is a join. Only nodes reachable from getRoot() participate in
 * the represented graph. Detached nodes keep their IDs until clear() or canonicalize().
 */
class Cotree {
 public:
    /**
     * Reserve storage without allocating node IDs.
     *
     * @param n Desired capacity in cotree nodes.
     */
    void reserve(NetworKit::count n);

    /**
     * Remove all nodes and clear the root.
     */
    void clear();

    /**
     * @return The selected root, or NetworKit::none if no root is selected.
     */
    NetworKit::node getRoot() const;

    /**
     * @return The exclusive upper bound on allocated node IDs, including detached nodes.
     */
    NetworKit::node upperNodeIdBound() const;

    /**
     * @param i An allocated cotree node ID.
     * @return A mutable reference to its record.
     */
    Conode& getNode(NetworKit::node i) { return nodes[i]; }

    /**
     * @param i An allocated cotree node ID.
     * @return A read-only reference to its record.
     */
    const Conode& getNode(NetworKit::node i) const { return nodes[i]; }

    /**
     * Visit the children in sibling order.
     *
     * @tparam F A callable accepting a cotree node ID.
     * @param u      The parent to traverse.
     * @param handle Called once per child. It must preserve the visited node and sibling chain.
     */
    template <typename F>
    void forChildren(NetworKit::node u, F &&handle) const {
        for (auto v = nodes[u].first_child; v != NetworKit::none; v = nodes[v].next_sibling) {
            handle(v);
        }
    }

    /**
     * Allocate a detached node.
     *
     * @param type   Kind of node to create.
     * @param number Original graph vertex ID for a leaf, ignored for internal nodes.
     * @return The allocated node ID.
     */
    NetworKit::node add(NodeType type, NetworKit::node number = NetworKit::none);

    /**
     * Insert a leaf.
     *
     * @param parent Attachment point, or NetworKit::none to install a new root.
     * @param vertex Original graph vertex ID.
     * @return The new leaf ID.
     */
    NetworKit::node addLeaf(NetworKit::node parent, NetworKit::node vertex);

    /**
     * Insert an internal node even when the parent has the same operation.
     *
     * @param parent Attachment point, or NetworKit::none to install a new root.
     * @param type   UNION_NODE or JOIN_NODE.
     * @return The new operation node ID.
     */
    NetworKit::node addOperation(NetworKit::node parent, NodeType type);

    /**
     * Reuse a matching parent operation or insert the requested operation beneath it.
     *
     * @param parent Attachment point, or NetworKit::none to install a new root.
     * @param type   UNION_NODE or JOIN_NODE.
     * @return The reused or newly allocated operation node ID.
     */
    NetworKit::node ensureOperation(NetworKit::node parent, NodeType type);

    /**
     * Select a subtree as the represented tree, detaching its root from any parent.
     *
     * @param node New root, or NetworKit::none to clear the designation. Nodes stay allocated.
     */
    void setRoot(NetworKit::node node);

    /**
     * Detach a node from any previous parent and prepend it to the new parent's children.
     *
     * @param parent New parent, outside the subtree being moved.
     * @param child  Subtree to move. Select another root before moving the designated root.
     */
    void addChild(NetworKit::node parent, NetworKit::node child);

    /**
     * Detach a subtree if it belongs to the given parent.
     *
     * @param parent Expected parent of the subtree.
     * @param child  Root of the subtree to detach.
     */
    void removeChild(NetworKit::node parent, NetworKit::node child);

    /**
     * Replace a child in sibling order, detaching the old child and unlinking the replacement
     * from any previous parent. Naming a different parent or the same child has no effect.
     *
     * @param parent    Expected parent of the old child.
     * @param old_child Child to detach.
     * @param new_child Replacement subtree. Preserve acyclicity and the designated root.
     */
    void replaceChild(NetworKit::node parent, NetworKit::node old_child, NetworKit::node new_child);

    /**
     * Prepend a child to its sibling list if it belongs to the given parent.
     *
     * @param parent Expected parent.
     * @param child  Child to move.
     */
    void moveChildToFront(NetworKit::node parent, NetworKit::node child);

    /**
     * Rebuild the selected tree, suppressing unary operations and merging adjacent like
     * operations. Discard detached nodes. Existing node IDs and references may be invalidated.
     */
    void canonicalize();

 private:
    std::vector<Conode> nodes;
    NetworKit::node root = NetworKit::none;

    NetworKit::node insert_node(NetworKit::node parent, NodeType type, NetworKit::node number);
};
} /* namespace Koala */
