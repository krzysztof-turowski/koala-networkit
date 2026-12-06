#include <iterator>
#include <list>
#include <stdexcept>
#include <utility>
#include <vector>

#include "recognition/CographRecognition.hpp"

namespace Koala {

// Habib-Paul, algorithm 2. Each part occupies a fixed interval until a split.
// The active list skips exhausted singleton parts but retains the current origin.
class FactorizingPartition {
    struct Part {
        size_t begin, end;
        size_t marked = 0;
        NetworKit::node pivot = NetworKit::none;
        std::list<size_t>::iterator active;
    };

 public:
    explicit FactorizingPartition(const NetworKit::Graph &G)
        : G(G), position(G.upperNodeIdBound()), owner(G.upperNodeIdBound(), 0) {
        for (auto v : G.nodeRange()) {
            position[v] = order.size();
            order.push_back(v);
        }
        active.push_back(0);
        parts.push_back({0, order.size(), 0, NetworKit::none, active.begin()});
    }

    std::vector<NetworKit::node> compute() {
        auto origin = order.front();
        while (true) {
            initialize(origin);
            while (!unused.empty()) {
                auto i = unused.back();
                unused.pop_back();
                auto pivot = order[parts[i].begin];
                parts[i].pivot = pivot;
                refine(pivot, false);
            }
            auto at = parts[owner[origin]].active;
            while (at != active.begin() && singleton(*std::prev(at))) {
                active.erase(std::prev(at));
            }
            while (std::next(at) != active.end() && singleton(*std::next(at))) {
                active.erase(std::next(at));
            }
            if (active.size() == 1) {
                return std::move(order);
            }
            if (at == active.begin()) {
                origin = parts[*std::next(at)].pivot;
            } else if (std::next(at) == active.end()) {
                origin = parts[*std::prev(at)].pivot;
            } else {
                auto left = parts[*std::prev(at)].pivot;
                auto right = parts[*std::next(at)].pivot;
                origin = G.hasEdge(left, right) ? left : right;
            }
            active.erase(at);
        }
    }

 private:
    const NetworKit::Graph &G;
    std::vector<NetworKit::node> order;
    std::vector<size_t> position, owner;
    std::list<size_t> active;
    std::vector<Part> parts;
    std::vector<size_t> unused;

    bool singleton(size_t i) const {
        return parts[i].end - parts[i].begin == 1;
    }

    void mark(NetworKit::node v) {
        auto &part = parts[owner[v]];
        auto last = part.end - ++part.marked;
        position[order[last]] = position[v];
        std::swap(order[last], order[position[v]]);
        position[v] = last;
    }

    size_t split(size_t i) {
        auto end = parts[i].end;
        auto cut = end - parts[i].marked;
        parts[i].marked = 0;
        if (cut == parts[i].begin || cut == end) {
            return i;
        }
        auto right = parts.size();
        auto it = active.insert(std::next(parts[i].active), right);
        parts.push_back({cut, end, 0, NetworKit::none, it});
        parts[i].end = cut;
        for (auto j = cut; j < end; ++j) {
            owner[order[j]] = right;
        }
        return right;
    }

    void refine(NetworKit::node pivot, bool own_part) {
        std::vector<size_t> touched;
        auto home = owner[pivot];
        for (auto v : G.neighborRange(pivot)) {
            auto i = owner[v];
            if ((i == home) != own_part || singleton(i)) {
                continue;
            }
            if (parts[i].marked == 0) {
                touched.push_back(i);
            }
            mark(v);
        }
        for (auto i : touched) {
            auto right = split(i);
            if (i == right) {
                continue;
            }
            // Procedure 4. A used pivot stays with its half. The old
            // unused half already has one entry on the stack.
            auto previous = parts[i].pivot;
            if (previous != NetworKit::none && owner[previous] == right) {
                parts[right].pivot = previous;
                parts[i].pivot = NetworKit::none;
                unused.push_back(i);
            } else {
                unused.push_back(right);
            }
        }
    }

    void initialize(NetworKit::node origin) {
        auto i = owner[origin];
        parts[i].pivot = origin;
        refine(origin, true);
        // Procedure 3 orders nonneighbors, origin, then neighbors.
        mark(origin);
        auto middle = split(i);
        if (middle != i) {
            parts[middle].pivot = origin;
            parts[i].pivot = NetworKit::none;
            unused.push_back(i);
        }
    }
};

// Algorithm 5 needs sorted neighborhoods in the surviving induced graph.
// Reverse incidence iterators allow deletion of a twin in time O(degree).
struct TwinIncidence {
    NetworKit::node vertex;
    std::list<TwinIncidence>::iterator reverse;
};

class TwinReduction {
 public:
    explicit TwinReduction(const NetworKit::Graph &G) : adj(G.upperNodeIdBound()) {
        // Larger endpoints arrive in ascending order. Prepend the reverse
        // incidences in descending order of the smaller endpoint.
        for (auto v : G.nodeRange()) {
            for (auto u : G.neighborRange(v)) {
                if (u < v) {
                    adj[u].push_back({v, {}});
                }
            }
        }
        for (size_t u = adj.size(); u-- > 0;) {
            for (auto arc = adj[u].begin(); arc != adj[u].end(); ++arc) {
                arc->reverse = adj[arc->vertex].insert(adj[arc->vertex].begin(), {u, arc});
            }
        }
    }

    NodeType twins(NetworKit::node u, NetworKit::node v) const {
        if (adj[u].size() != adj[v].size()) {
            return NodeType::UNKNOWN;
        }
        auto a = adj[u].begin();
        auto b = adj[v].begin();
        bool adjacent = false;
        while (a != adj[u].end() || b != adj[v].end()) {
            if (a != adj[u].end() && a->vertex == v) {
                adjacent = true;
                ++a;
            } else if (b != adj[v].end() && b->vertex == u) {
                ++b;
            } else if (a == adj[u].end() || b == adj[v].end() || a->vertex != b->vertex) {
                return NodeType::UNKNOWN;
            } else {
                ++a;
                ++b;
            }
        }
        return adjacent ? NodeType::COMPLEMENT_NODE : NodeType::UNION_NODE;
    }

    void erase(NetworKit::node u) {
        for (auto &arc : adj[u]) {
            adj[arc.vertex].erase(arc.reverse);
        }
        adj[u].clear();
    }

 private:
    std::vector<std::list<TwinIncidence>> adj;
};

void HabibPaulCographRecognition::run() {
    hasRun = false;
    cotree.clear();
    permutation.clear();
    residual.clear();
    if (graph.numberOfNodes() != 0) {
        permutation = FactorizingPartition(graph).compute();
        TwinReduction reduction(graph);
        Cotree binary;
        std::vector<std::pair<NetworKit::node, NetworKit::node>> prefix;
        // The processed prefix has no consecutive twins. A contraction can
        // expose a new pair only at its right boundary (theorem 26).
        for (auto v : permutation) {
            auto root = binary.add(NodeType::LEAF, v);
            while (!prefix.empty()) {
                auto [u, other] = prefix.back();
                auto type = reduction.twins(u, v);
                if (type == NodeType::UNKNOWN) {
                    break;
                }
                reduction.erase(u);
                auto parent = binary.add(type);
                binary.addChild(parent, other);
                binary.addChild(parent, root);
                root = parent;
                prefix.pop_back();
            }
            prefix.emplace_back(v, root);
        }
        if (prefix.size() == 1) {
            // Section 5's binary series-parallel tree records one internal
            // node per contraction. Library consumers use this binary form.
            binary.setRoot(prefix.back().second);
            cotree = std::move(binary);
        } else {
            for (const auto &entry : prefix) {
                residual.push_back(entry.first);
            }
        }
    }
    cotree.prepared = graph.numberOfNodes() == 0 || cotree.getRoot() != NetworKit::none;
    is_cograph = cotree.prepared ? State::COGRAPH : State::NOT_COGRAPH;
    hasRun = true;
}

const std::vector<NetworKit::node> &HabibPaulCographRecognition::getPermutation() const {
    assureFinished();
    return permutation;
}

const std::vector<NetworKit::node> &HabibPaulCographRecognition::getResidualVertices() const {
    if (isCograph()) {
        throw std::logic_error("A residual obstruction is available after rejection");
    }
    return residual;
}

Cotree HabibPaulCographRecognition::getCanonicalCotree() const {
    const auto &binary = getCotree();
    Cotree result;
    std::vector<std::pair<NetworKit::node, NetworKit::node>> stack;
    if (binary.getRoot() != NetworKit::none) {
        stack.emplace_back(binary.getRoot(), NetworKit::none);
    }
    while (!stack.empty()) {
        auto [v, parent] = stack.back();
        stack.pop_back();
        const auto &node = binary.getNode(v);
        if (parent == NetworKit::none || result.getNode(parent).type != node.type) {
            auto child = result.add(node.type, node.number);
            if (parent == NetworKit::none) {
                result.setRoot(child);
            } else {
                result.addChild(parent, child);
            }
            parent = child;
        }
        for (auto w = node.first_child; w != NetworKit::none; w = binary.getNode(w).next_sibling) {
            stack.emplace_back(w, parent);
        }
    }
    result.prepared = true;
    return result;
}

} /* namespace Koala */
