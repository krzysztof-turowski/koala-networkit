#include <iterator>
#include <list>
#include <optional>
#include <stdexcept>
#include <utility>
#include <vector>

#include "recognition/CographRecognition.hpp"

namespace Koala {
namespace {

// Habib-Paul, algorithm 2. Each part occupies a fixed interval until a split.
// The active list skips exhausted singleton parts but retains the current origin.
class FactorizingPartition {
    struct Part {
        NetworKit::index begin, end;
        NetworKit::count marked = 0;
        NetworKit::node pivot = NetworKit::none;
        std::list<NetworKit::index>::iterator active;
    };

 public:
    explicit FactorizingPartition(const NetworKit::Graph& G)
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
        while (origin != NetworKit::none) {
            initialize(origin);
            while (!unused.empty()) {
                auto i = unused.back();
                unused.pop_back();
                auto y = order[parts[i].begin];
                parts[i].pivot = y;
                refine(y);
            }
            origin = choose_next_origin(origin);
        }
        return std::move(order);
    }

 private:
    const NetworKit::Graph& G;
    std::vector<NetworKit::node> order;
    std::vector<NetworKit::index> position, owner;
    std::list<NetworKit::index> active;
    std::vector<Part> parts;
    std::vector<NetworKit::index> unused;

    NetworKit::node choose_next_origin(NetworKit::node origin) {
        auto at = parts[owner[origin]].active;
        while (at != active.begin() && singleton(*std::prev(at))) {
            active.erase(std::prev(at));
        }
        while (std::next(at) != active.end() && singleton(*std::next(at))) {
            active.erase(std::next(at));
        }
        if (active.size() == 1) {
            return NetworKit::none;
        }
        if (at == active.begin()) {
            origin = parts[*std::next(at)].pivot;
        } else if (std::next(at) == active.end()) {
            origin = parts[*std::prev(at)].pivot;
        } else {
            auto z_l = parts[*std::prev(at)].pivot;
            auto z_r = parts[*std::next(at)].pivot;
            origin = G.hasEdge(z_l, z_r) ? z_l : z_r;
        }
        active.erase(at);
        return origin;
    }

    bool singleton(NetworKit::index i) const {
        return parts[i].end - parts[i].begin == 1;
    }

    void mark(NetworKit::node v) {
        auto& part = parts[owner[v]];
        auto last = part.end - ++part.marked;
        position[order[last]] = position[v];
        std::swap(order[last], order[position[v]]);
        position[v] = last;
    }

    void split_and_schedule(NetworKit::index i) {
        auto end = parts[i].end;
        auto cut = end - parts[i].marked;
        parts[i].marked = 0;
        if (cut == parts[i].begin || cut == end) {
            return;
        }
        auto right = parts.size();
        auto it = active.insert(std::next(parts[i].active), right);
        parts.push_back({cut, end, 0, NetworKit::none, it});
        parts[i].end = cut;
        for (auto j = cut; j < end; ++j) {
            owner[order[j]] = right;
        }
        // An unused left half already has one stack entry. A used half keeps its pivot.
        auto pivot = parts[i].pivot;
        if (pivot != NetworKit::none && owner[pivot] == right) {
            parts[right].pivot = pivot;
            parts[i].pivot = NetworKit::none;
            unused.push_back(i);
        } else {
            unused.push_back(right);
        }
    }

    void refine(NetworKit::node pivot) {
        std::vector<NetworKit::index> touched;
        auto home = owner[pivot];
        for (auto v : G.neighborRange(pivot)) {
            auto i = owner[v];
            if (i == home || singleton(i)) {
                continue;
            }
            if (parts[i].marked == 0) {
                touched.push_back(i);
            }
            mark(v);
        }
        for (auto i : touched) {
            split_and_schedule(i);
        }
    }

    void initialize(NetworKit::node x) {
        auto i = owner[x];
        parts[i].pivot = x;
        // Procedure 3 orders nonneighbors, x, then neighbors within the origin's part.
        for (auto v : G.neighborRange(x)) {
            if (owner[v] == i) {
                mark(v);
            }
        }
        split_and_schedule(i);
        mark(x);
        split_and_schedule(i);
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
    explicit TwinReduction(const NetworKit::Graph& G) : adj(G.upperNodeIdBound()) {
        // Larger endpoints arrive in ascending order. Prepend the reverse
        // incidences in descending order of the smaller endpoint.
        for (auto v : G.nodeRange()) {
            for (auto u : G.neighborRange(v)) {
                if (u < v) {
                    adj[u].push_back({v, {}});
                }
            }
        }
        for (NetworKit::node u = adj.size(); u-- > 0;) {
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
        return adjacent ? NodeType::JOIN_NODE : NodeType::UNION_NODE;
    }

    void erase(NetworKit::node u) {
        for (auto& arc : adj[u]) {
            adj[arc.vertex].erase(arc.reverse);
        }
        adj[u].clear();
    }

 private:
    std::vector<std::list<TwinIncidence>> adj;
};

// Algorithm 5. On rejection, residual contains the surviving vertices in permutation order.
std::optional<Cotree> twin_elimination(
    const NetworKit::Graph& G, const std::vector<NetworKit::node>& permutation,
    std::vector<NetworKit::node>& residual) {
    residual.clear();
    if (permutation.empty()) {
        return Cotree{};
    }
    TwinReduction reduction(G);
    Cotree binary;
    std::vector<std::pair<NetworKit::node, NetworKit::node>> reduced_prefix;
    // The processed prefix has no consecutive twins. A contraction can
    // expose a new pair only at its right boundary (theorem 26).
    for (auto z : permutation) {
        auto root = binary.add(NodeType::LEAF, z);
        while (!reduced_prefix.empty()) {
            auto [prec_z, other] = reduced_prefix.back();
            auto type = reduction.twins(prec_z, z);
            if (type == NodeType::UNKNOWN) {
                break;
            }
            reduction.erase(prec_z);
            auto parent = binary.add(type);
            binary.addChild(parent, other);
            binary.addChild(parent, root);
            root = parent;
            reduced_prefix.pop_back();
        }
        reduced_prefix.emplace_back(z, root);
    }
    if (reduced_prefix.size() == 1) {
        binary.setRoot(reduced_prefix.back().second);
        return binary;
    }
    for (const auto& entry : reduced_prefix) {
        residual.push_back(entry.first);
    }
    return std::nullopt;
}

}  // namespace

std::vector<NetworKit::node> HabibPaulCographRecognition::factorizing_permutation() const {
    if (graph.numberOfNodes() == 0) {
        return {};
    }
    return FactorizingPartition(graph).compute();
}

void HabibPaulCographRecognition::run() {
    hasRun = false;
    permutation = factorizing_permutation();
    if (auto binary = twin_elimination(graph, permutation, residual)) {
        cotree = std::move(*binary);
        cotree.canonicalize();
        is_cograph = State::COGRAPH;
    } else {
        cotree.clear();
        is_cograph = State::NOT_COGRAPH;
    }
    hasRun = true;
}

const std::vector<NetworKit::node>& HabibPaulCographRecognition::getPermutation() const {
    assureFinished();
    return permutation;
}

const std::vector<NetworKit::node>& HabibPaulCographRecognition::getResidualVertices() const {
    if (isCograph()) {
        throw std::logic_error("A residual obstruction is available after rejection");
    }
    return residual;
}

} /* namespace Koala */
