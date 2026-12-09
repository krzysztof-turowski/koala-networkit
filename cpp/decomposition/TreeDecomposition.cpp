#include "decomposition/TreeDecomposition.hpp"

#include <algorithm>
#include <array>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

namespace Koala {

static void normalize_bag(TreeDecomposition::Bag &vertices) {
    // Radix sorting large bags avoids both degree-dependent logarithms and
    // scratch arrays indexed by an unvalidated external vertex ID.
    if (vertices.size() < 64) {
        std::sort(vertices.begin(), vertices.end());
    } else {
        TreeDecomposition::Bag scratch(vertices.size());
        for (unsigned shift = 0; shift < std::numeric_limits<NetworKit::node>::digits; shift += 8) {
            std::array<std::size_t, 256> offsets{};
            for (auto v : vertices) ++offsets[(v >> shift) & 255];
            std::size_t next = 0;
            for (auto& offset : offsets) {
                auto count = offset;
                offset = next;
                next += count;
            }
            for (auto v : vertices) scratch[offsets[(v >> shift) & 255]++] = v;
            vertices.swap(scratch);
        }
    }
    vertices.erase(std::unique(vertices.begin(), vertices.end()), vertices.end());
}

TreeDecomposition::TreeDecomposition() : TreeDecomposition({{}}, {0}) {}

TreeDecomposition::TreeDecomposition(
    std::vector<Bag> vertices, std::vector<BagId> parent_bags)
    : bags(std::move(vertices)), parents(std::move(parent_bags)),
      children(bags.size()), depth(bags.size()) {
    if (parents.size() != bags.size()) throw std::invalid_argument("Missing bag parents");
    for (BagId i = 0; i < bags.size(); ++i) {
        normalize_bag(bags[i]);
        largest = std::max<NetworKit::count>(largest, bags[i].size());
        auto parent = parents[i];
        if (parent >= bags.size()) throw std::invalid_argument("Invalid bag parent");
        if (parent == i) {
            order.push_back(i);
        } else {
            children[parent].push_back(i);
        }
    }
    if (order.size() != 1) throw std::invalid_argument("Expected one decomposition root");
    for (std::size_t j = 0; j < order.size(); ++j) {
        auto parent = order[j];
        for (auto child : children[parent]) {
            depth[child] = depth[parent] + 1;
            order.push_back(child);
        }
    }
    if (order.size() != bags.size()) throw std::invalid_argument("Cycle in bag parents");
}

std::ptrdiff_t TreeDecomposition::width() const {
    // A vector's maximum size fits in its signed difference_type.
    return static_cast<std::ptrdiff_t>(largest) - 1;
}

std::vector<TreeDecomposition::BagId> TreeDecomposition::vertexOwners(
    const NetworKit::Graph &graph) const {
    if (graph.isDirected()) throw std::invalid_argument("Expected an undirected graph");
    const auto none = bags.size();
    std::vector<BagId> owner(graph.upperNodeIdBound(), none);
    for (auto v : bags[getRoot()]) {
        if (!graph.hasNode(v)) throw std::invalid_argument("Invalid bag vertex");
        owner[v] = getRoot();
    }
    std::vector<BagId> marked_parent(graph.upperNodeIdBound(), none);
    for (auto parent : order) {
        if (children[parent].empty()) continue;
        for (auto v : bags[parent]) marked_parent[v] = parent;
        for (auto child : children[parent]) {
            for (auto v : bags[child]) {
                if (!graph.hasNode(v)) throw std::invalid_argument("Invalid bag vertex");
                if (marked_parent[v] == parent) continue;
                if (owner[v] != none) throw std::invalid_argument("Disconnected vertex bags");
                owner[v] = child;
            }
        }
    }
    for (auto u : graph.nodeRange())
        if (owner[u] == none) throw std::invalid_argument("Missing vertex in decomposition");
    for (auto [u, v] : graph.edgeRange()) {
        const auto& bag = bags[edgeOwner(owner[u], owner[v])];
        if (!std::binary_search(bag.begin(), bag.end(), u)
            || !std::binary_search(bag.begin(), bag.end(), v))
            throw std::invalid_argument("Missing edge in decomposition");
    }
    return owner;
}

bool TreeDecomposition::isValid(const NetworKit::Graph &graph) const {
    try {
        vertexOwners(graph);
        return true;
    } catch (const std::invalid_argument &) {
        return false;
    }
}
}  // namespace Koala
