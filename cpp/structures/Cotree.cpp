#include "structures/Cotree.hpp"

#include <utility>

namespace Koala {

NetworKit::node Cotree::getRoot() const {
    return root;
}

NetworKit::node Cotree::upperNodeIdBound() const {
    return nodes.size();
}

void Cotree::reserve(NetworKit::count n) {
    nodes.reserve(n);
}

NetworKit::node Cotree::add(NodeType type, NetworKit::node number) {
    NetworKit::node node = nodes.size();
    auto& record = nodes.emplace_back();
    record.type = type;
    if (type == NodeType::LEAF) {
        record.number = number;
    }
    return node;
}

NetworKit::node Cotree::insert_node(NetworKit::node parent, NodeType type, NetworKit::node number) {
    auto u = add(type, number);
    if (parent == NetworKit::none) {
        setRoot(u);
    } else {
        addChild(parent, u);
    }
    return u;
}

NetworKit::node Cotree::addLeaf(NetworKit::node parent, NetworKit::node vertex) {
    return insert_node(parent, NodeType::LEAF, vertex);
}

NetworKit::node Cotree::addOperation(NetworKit::node parent, NodeType type) {
    return insert_node(parent, type, NetworKit::none);
}

NetworKit::node Cotree::ensureOperation(NetworKit::node parent, NodeType type) {
    return parent != NetworKit::none && nodes[parent].type == type
        ? parent : addOperation(parent, type);
}

void Cotree::replaceSubtree(NetworKit::node old_node, NetworKit::node replacement) {
    if (old_node == root) {
        setRoot(replacement);
    } else {
        replaceChild(nodes[old_node].parent, old_node, replacement);
    }
}

void Cotree::canonicalize() {
    Cotree result;
    std::vector<std::pair<NetworKit::node, NetworKit::node>> stack;
    if (root != NetworKit::none) {
        stack.emplace_back(root, NetworKit::none);
    }
    while (!stack.empty()) {
        auto [u, parent] = stack.back();
        stack.pop_back();
        const auto& node = nodes[u];
        if (node.type == NodeType::LEAF) {
            result.addLeaf(parent, node.number);
        } else {
            if (node.size != 1) {
                parent = result.ensureOperation(parent, node.type);
            }
            for (auto v : children(u)) {
                stack.emplace_back(v, parent);
            }
        }
    }
    nodes.swap(result.nodes);
    root = result.root;
}

void Cotree::clear() {
    nodes.clear();
    root = NetworKit::none;
}

void Cotree::setRoot(NetworKit::node node) {
    if (node != NetworKit::none && nodes[node].parent != NetworKit::none) {
        removeChild(nodes[node].parent, node);
    }
    root = node;
}

void Cotree::addChild(NetworKit::node parent, NetworKit::node child) {
    if (nodes[child].parent != NetworKit::none) {
        removeChild(nodes[child].parent, child);
    }
    auto& p = nodes[parent];
    auto& v = nodes[child];
    v.parent = parent;
    v.previous_sibling = NetworKit::none;
    v.next_sibling = p.first_child;
    if (p.first_child != NetworKit::none) {
        nodes[p.first_child].previous_sibling = child;
    }
    p.first_child = child;
    ++p.size;
}

void Cotree::removeChild(NetworKit::node parent, NetworKit::node child) {
    if (nodes[child].parent != parent) {
        return;
    }
    NetworKit::node previous = nodes[child].previous_sibling;
    NetworKit::node next = nodes[child].next_sibling;
    if (previous != NetworKit::none) {
        nodes[previous].next_sibling = next;
    } else {
        nodes[parent].first_child = next;
    }
    if (next != NetworKit::none) {
        nodes[next].previous_sibling = previous;
    }
    nodes[child].parent = NetworKit::none;
    nodes[child].previous_sibling = NetworKit::none;
    nodes[child].next_sibling = NetworKit::none;
    nodes[parent].size--;
}

void Cotree::replaceChild(
        NetworKit::node parent, NetworKit::node old_child, NetworKit::node new_child) {
    if (nodes[old_child].parent != parent || old_child == new_child) {
        return;
    }
    if (nodes[new_child].parent != NetworKit::none) {
        removeChild(nodes[new_child].parent, new_child);
    }
    NetworKit::node previous = nodes[old_child].previous_sibling;
    NetworKit::node next = nodes[old_child].next_sibling;
    nodes[new_child].parent = parent;
    nodes[new_child].previous_sibling = previous;
    nodes[new_child].next_sibling = next;
    if (previous != NetworKit::none) {
        nodes[previous].next_sibling = new_child;
    } else {
        nodes[parent].first_child = new_child;
    }
    if (next != NetworKit::none) {
        nodes[next].previous_sibling = new_child;
    }
    nodes[old_child].parent = NetworKit::none;
    nodes[old_child].previous_sibling = NetworKit::none;
    nodes[old_child].next_sibling = NetworKit::none;
}

void Cotree::moveChildToFront(NetworKit::node parent, NetworKit::node child) {
    if (nodes[child].parent != parent || nodes[parent].first_child == child) {
        return;
    }
    removeChild(parent, child);
    addChild(parent, child);
}

} /* namespace Koala */
