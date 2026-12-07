#pragma once

#include <ranges>

#include <cstddef>
#include <iterator>
#include <vector>

#include <networkit/graph/AdjListGraph.hpp>

namespace Koala {
enum class NodeType {
    UNKNOWN,
    LEAF,
    UNION_NODE,
    JOIN_NODE,
    COMPLEMENT_NODE = JOIN_NODE
};

class Conode {
 public:
    NetworKit::node first_child = NetworKit::none, next_sibling = NetworKit::none;
    NetworKit::node previous_sibling = NetworKit::none, parent = NetworKit::none;
    NetworKit::count size = 0;
    NodeType type = NodeType::UNKNOWN;
    NetworKit::node number = NetworKit::none;

    Conode() = default;
    Conode(NetworKit::node child, NetworKit::node sibling, NetworKit::node p) noexcept
        : first_child(child), next_sibling(sibling), parent(p) { }
};

class Cotree {
 private:
    std::vector<Conode> nodes;
    NetworKit::node root = NetworKit::none;

    class ChildIterator {
     public:
        using value_type = NetworKit::node;
        using difference_type = std::ptrdiff_t;
        using iterator_concept = std::forward_iterator_tag;
        using iterator_category = std::input_iterator_tag;

        ChildIterator() = default;
        NetworKit::node operator*() const { return child; }
        ChildIterator &operator++() {
            child = nodes[child].next_sibling;
            return *this;
        }
        ChildIterator operator++(int) {
            auto previous = *this;
            ++*this;
            return previous;
        }
        bool operator==(const ChildIterator &) const = default;

     private:
        friend class Cotree;
        ChildIterator(std::vector<Conode>::const_iterator nodes, NetworKit::node child)
            : nodes(nodes), child(child) { }
        std::vector<Conode>::const_iterator nodes{};
        NetworKit::node child = NetworKit::none;
    };

    NetworKit::node insert_node(NetworKit::node parent, NodeType type, NetworKit::node number);

 public:
    void reserve(NetworKit::count n);

    NetworKit::node add(NodeType type, NetworKit::node number = NetworKit::none);

    /** Insert a leaf under parent, or as the root when parent is none. */
    NetworKit::node addLeaf(NetworKit::node parent, NetworKit::node vertex);
    /** Insert a union or join under parent, or as the root when parent is none. */
    NetworKit::node addOperation(NetworKit::node parent, NodeType type);
    /** Reuse a parent of the same operation type, otherwise insert the operation. */
    NetworKit::node ensureOperation(NetworKit::node parent, NodeType type);
    /** Replace an attached subtree or the root, detaching the replacement if necessary. */
    void replaceSubtree(NetworKit::node old_node, NetworKit::node replacement);
    /** Borrow the children in sibling order. Clearing, replacing, reallocating or destroying
     * the nodes invalidates the range, as does changing a traversed sibling link. */
    auto children(NetworKit::node u) const {
        return std::ranges::subrange(
            ChildIterator(nodes.begin(), nodes[u].first_child),
            ChildIterator(nodes.begin(), NetworKit::none));
    }
    /** Suppress unary nodes and merge like operations. Node identifiers may change. */
    void canonicalize();

    void clear();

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

    void removeChild(NetworKit::node parent, NetworKit::node child);

    /**
     * Put new_child in the list position of old_child and detach old_child.
     * An already attached replacement is first unlinked from its current parent.
     * Replacing a child with itself or naming a different parent has no effect.
     * For a move, new_child must differ from the designated root and the resulting
     * parent links must be acyclic.
     */
    void replaceChild(
            NetworKit::node parent, NetworKit::node old_child, NetworKit::node new_child);

    void moveChildToFront(NetworKit::node parent, NetworKit::node child);

    Conode &getNode(NetworKit::node i) {
        return nodes[i];
    }

    const Conode &getNode(NetworKit::node i) const {
        return nodes[i];
    }

    NetworKit::node getRoot() const;
    NetworKit::node upperNodeIdBound() const;
};
} /* namespace Koala */
