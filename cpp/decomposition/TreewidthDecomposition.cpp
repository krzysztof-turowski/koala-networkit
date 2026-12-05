#include "decomposition/TreewidthDecomposition.hpp"

#include <algorithm>
#include <array>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

namespace Koala {
using BagId = TreewidthDecomposition::BagId;

BagId TreewidthDecomposition::addBag(Bag vertices) {
    // Radix sorting large bags avoids both degree-dependent logarithms and
    // scratch arrays indexed by an unvalidated external vertex ID.
    if (vertices.size() < 64) {
        std::sort(vertices.begin(), vertices.end());
    } else {
        Bag scratch(vertices.size());
        for (unsigned shift = 0; shift < std::numeric_limits<NetworKit::node>::digits; shift += 8) {
            std::array<std::size_t, 256> offsets{};
            for (auto v : vertices) ++offsets[(v >> shift) & 255];
            std::size_t next = 0;
            for (auto &offset : offsets) {
                auto count = offset;
                offset = next;
                next += count;
            }
            for (auto v : vertices) scratch[offsets[(v >> shift) & 255]++] = v;
            vertices.swap(scratch);
        }
    }
    vertices.erase(std::unique(vertices.begin(), vertices.end()), vertices.end());
    largest = std::max(largest, vertices.size());
    bags.push_back(std::move(vertices));
    adjacency.emplace_back();
    return bags.size() - 1;
}

void TreewidthDecomposition::addEdge(BagId a, BagId b) {
    if (a == b || a >= bags.size() || b >= bags.size())
        throw std::invalid_argument("Invalid decomposition edge");
    const auto &shorter = adjacency[a].size() < adjacency[b].size() ? adjacency[a] : adjacency[b];
    auto target = &shorter == &adjacency[a] ? b : a;
    if (std::find(shorter.begin(), shorter.end(), target) != shorter.end())
        throw std::invalid_argument("Duplicate decomposition edge");
    adjacency[a].push_back(b);
    adjacency[b].push_back(a);
}

std::ptrdiff_t TreewidthDecomposition::width() const {
    // A vector's maximum size fits in its signed difference_type.
    return static_cast<std::ptrdiff_t>(largest) - 1;
}

RootedTreewidthDecomposition rootTree(
    const NetworKit::Graph &G, const TreewidthDecomposition &td, BagId root) {
    const auto n = td.numberOfBags();
    constexpr auto none = std::numeric_limits<BagId>::max();
    if (root >= n || G.isDirected())
        throw std::invalid_argument("Invalid decomposition root/graph");
    RootedTreewidthDecomposition tree;
    tree.root = root;
    tree.parent.assign(n, none);
    tree.children.resize(n);
    tree.depth.resize(n);
    tree.postorder = {root};
    tree.owner.assign(G.upperNodeIdBound(), none);
    tree.ownedVertices.resize(n);
    tree.parentIntersections.resize(n);
    tree.parent[root] = root;
    for (std::size_t i = 0; i < tree.postorder.size(); ++i) {
        auto a = tree.postorder[i];
        const auto &bag = td.getBag(a);
        const auto &parent = td.getBag(tree.parent[a]);
        std::size_t p = 0;
        for (std::size_t j = 0; j < bag.size(); ++j) {
            auto v = bag[j];
            if (!G.hasNode(v)) throw std::invalid_argument("Invalid bag vertex");
            while (p < parent.size() && parent[p] < v) ++p;
            if (a != root && p < parent.size() && parent[p] == v) {
                tree.parentIntersections[a].push_back({v, p, j});
            } else {
                if (tree.owner[v] != none) throw std::invalid_argument("Disconnected vertex bags");
                tree.owner[v] = a;
                tree.ownedVertices[a].push_back(v);
            }
        }
        for (auto b : td.getNeighbors(a)) {
            if (b == tree.parent[a]) continue;
            if (tree.parent[b] != none) throw std::invalid_argument("Cycle in bag tree");
            tree.parent[b] = a;
            tree.children[a].push_back(b);
            tree.depth[b] = tree.depth[a] + 1;
            tree.postorder.push_back(b);
        }
    }
    if (tree.postorder.size() != n) throw std::invalid_argument("Disconnected bag tree");
    for (auto u : G.nodeRange())
        if (tree.owner[u] == none) throw std::invalid_argument("Missing vertex in decomposition");
    for (auto [u, v] : G.edgeRange()) {
        const auto &bag = td.getBag(tree.edgeOwner(u, v));
        if (!std::binary_search(bag.begin(), bag.end(), u)
            || !std::binary_search(bag.begin(), bag.end(), v))
            throw std::invalid_argument("Missing edge in decomposition");
    }
    std::reverse(tree.postorder.begin(), tree.postorder.end());
    return tree;
}

bool TreewidthDecomposition::isValid(const NetworKit::Graph &graph) const {
    try {
        rootTree(graph, *this);
        return true;
    } catch (const std::invalid_argument &) {
        return false;
    }
}
}  // namespace Koala
