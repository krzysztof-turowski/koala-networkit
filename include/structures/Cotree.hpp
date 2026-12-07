#pragma once

#include <vector>

#include <networkit/graph/AdjListGraph.hpp>

namespace Koala {
enum class NodeType { UNKNOWN, LEAF, UNION_NODE, JOIN_NODE, COMPLEMENT_NODE = JOIN_NODE };

/** Store the operation or vertex label and sibling links of one cotree node. */
class Conode {
 public:
    NetworKit::node first_child = NetworKit::none, next_sibling = NetworKit::none;
    NetworKit::node previous_sibling = NetworKit::none, parent = NetworKit::none;
    NetworKit::count size = 0;
    NodeType type = NodeType::UNKNOWN;
    NetworKit::node number = NetworKit::none;

    /** Create an unlinked, unlabeled node. */
    Conode() = default;

    /** Initialize the first-child, next-sibling and parent links. */
    Conode(NetworKit::node child, NetworKit::node sibling, NetworKit::node p) noexcept
        : first_child(child), next_sibling(sibling), parent(p) {}
};

/** Represent a rooted cograph decomposition with union and join nodes and labeled leaves. */
class Cotree {
 public:
    /** Reserve storage for n cotree nodes. */
    void reserve(NetworKit::count n);

    /** Remove all nodes and clear the root. */
    void clear();

    /** Return the root identifier or NetworKit::none when no root is selected. */
    NetworKit::node getRoot() const;

    /** Return the exclusive upper bound on allocated cotree node identifiers. */
    NetworKit::node upperNodeIdBound() const;

    /** Return the node record for the allocated identifier i. */
    Conode& getNode(NetworKit::node i) { return nodes[i]; }

    /** Return the node record for the allocated identifier i. */
    const Conode& getNode(NetworKit::node i) const { return nodes[i]; }

    /**
     * Call handle once per child of u, in sibling order.
     * The handler must preserve the visited ID and the sibling chain being traversed.
     */
    template <typename F>
    void forChildren(NetworKit::node u, F &&handle) const {
        for (auto v = nodes[u].first_child; v != NetworKit::none; v = nodes[v].next_sibling) {
            handle(v);
        }
    }

    /** Return the ID of a new unattached node. For leaves, number labels the vertex. */
    NetworKit::node add(NodeType type, NetworKit::node number = NetworKit::none);

    /** Insert a leaf under parent, or as the root when parent is none. */
    NetworKit::node addLeaf(NetworKit::node parent, NetworKit::node vertex);

    /** Insert a union or join under parent, or as the root when parent is none. */
    NetworKit::node addOperation(NetworKit::node parent, NodeType type);

    /** Reuse a parent of the same operation type, otherwise insert the operation. */
    NetworKit::node ensureOperation(NetworKit::node parent, NodeType type);

    /**
     * Select the subtree rooted at node, detaching it from its parent if necessary.
     * Pass NetworKit::none to clear the root designation.
     */
    void setRoot(NetworKit::node node);

    /**
     * Move child to the front of the child list of parent.
     * To attach the designated root, select the new root first.
     * The move must preserve acyclicity.
     */
    void addChild(NetworKit::node parent, NetworKit::node child);

    /** Detach child if it belongs to parent. */
    void removeChild(NetworKit::node parent, NetworKit::node child);

    /**
     * Put new_child in the list position of old_child and detach old_child.
     * An already attached replacement is first unlinked from its current parent.
     * Replacing a child with itself or naming a different parent has no effect.
     * For a move, new_child must differ from the designated root and the resulting
     * parent links must be acyclic.
     */
    void replaceChild(NetworKit::node parent, NetworKit::node old_child, NetworKit::node new_child);

    /** Move an existing child of parent to the head of its sibling list. */
    void moveChildToFront(NetworKit::node parent, NetworKit::node child);

    /** Suppress unary nodes and merge like operations. Node identifiers may change. */
    void canonicalize();

 private:
    std::vector<Conode> nodes;
    NetworKit::node root = NetworKit::none;

    NetworKit::node insert_node(NetworKit::node parent, NodeType type, NetworKit::node number);
};
} /* namespace Koala */
