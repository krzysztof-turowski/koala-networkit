#include <bit>

#include <algorithm>
#include <cstddef>
#include <stdexcept>
#include <utility>
#include <vector>

#include "./MinimumSpanningTreeInternal.hpp"
#include "mst/MinimumSpanningTree.hpp"
#include "structures/lca/OptimalLCA.hpp"

namespace Koala {

static std::size_t bit(std::size_t i) {
    return std::size_t{1} << i;
}

// Hagerup §4. Carries reach exactly the strict successors in B.
std::size_t mst_down(std::size_t A, std::size_t B) {
    return B & (~(A | B) ^ (A + (A | ~B)));
}

std::vector<std::size_t> mst_medians(std::size_t h) {
    // §4 upper median table. Removing both extremes preserves the median
    // rank relative to the remaining set. That smaller mask is already built.
    std::vector<std::size_t> result(bit(h + 1));
    for (std::size_t mask = 1; mask < result.size(); ++mask) {
        auto inner = (mask & (mask - 1)) & ~std::bit_floor(mask);
        result[mask] = inner ? result[inner] : std::bit_width(mask) - 1;
    }
    return result;
}

class MstBranchingTree {
    std::vector<std::vector<NetworKit::node>> children;
    std::vector<MstEdge> up;
    std::vector<std::vector<std::pair<std::size_t, std::size_t>>> queries;
    std::vector<std::size_t> D, median;
    std::vector<NetworKit::node> path;

    // King's reduction, Hagerup pp. 179-180. The selected tree components
    // become parents. Even a mutual choice labels BOTH of its child arcs.
    std::vector<NetworKit::node> build(MstMinor T) {
        std::vector<NetworKit::node> parent(T.n, NetworKit::none);
        NetworKit::node offset = 0;
        children.resize(T.n);
        up.resize(T.n);
        path.push_back(0);
        while (T.n > 1) {
            auto choice = T.choices();
            MstComponents groups(T.selected_edges(choice));
            auto first = children.size();
            children.resize(first + groups.size.size());
            up.resize(children.size());
            parent.resize(children.size(), NetworKit::none);
            for (NetworKit::node u = 0; u < T.n; ++u) {
                up[offset + u] = T.edges[choice[u]];
                parent[offset + u] = first + groups.label[u];
                children[parent[offset + u]].push_back(offset + u);
            }
            offset = first;
            T.contract(groups.label, groups.size.size());
            path.push_back(0);
        }
        return parent;
    }

    std::size_t init(NetworKit::node u, std::size_t d) {
        for (auto v : children[u]) D[u] |= init(v, d + 1) & ~bit(d);
        return D[u];
    }

    std::size_t search(std::size_t X, const MstEdge &edge) const {
        while (X & (X - 1)) {
            auto j = median[X];
            auto lower = bit(j) - 1;
            X &= edge < up[path[j]] ? ~lower : lower;
        }
        return X && edge < up[path[median[X]]] ? median[X] : 0;
    }

    void visit(
        NetworKit::node u, std::size_t d, std::size_t parent,
        std::vector<const MstEdge*> &answers) {
        path[d] = u;
        // §3, p. 183. S = D[u] ↓ M[u], retaining only suffix maxima that
        // can answer a query. Search the decreasing keys in D[u] ↓ S[parent].
        std::size_t S = 0;
        if (d) {
            auto k = search(mst_down(D[u], parent), up[u]);
            S = mst_down(D[u], (parent & (bit(k + 1) - 1)) | bit(d));
        }
        for (auto [i, upper] : queries[u]) {
            const auto& e = up[path[median[mst_down(bit(upper), S)]]];
            if (!answers[i] || *answers[i] < e) answers[i] = &e;
        }
        for (auto v : children[u]) visit(v, d + 1, S, answers);
    }

 public:
    void solve(
        MstMinor T, const std::vector<MstEdge> &batch,
        std::vector<NetworKit::edgeid> &result) {
        auto parent = build(std::move(T));
        auto root = children.size() - 1;
        OptimalLCA lca(parent, root);
        queries.resize(children.size());
        D.resize(children.size());
        for (std::size_t i = 0; i < batch.size(); ++i) {
            const auto& e = batch[i];
            auto upper = lca.depth(lca.query(e.u, e.v));
            for (auto leaf : {e.u, e.v}) {
                queries[leaf].emplace_back(i, upper);
                D[leaf] |= bit(upper);
            }
        }
        median = mst_medians(path.size() - 1);
        init(root, 0);
        std::vector<const MstEdge*> answers(batch.size());
        visit(root, 0, 0, answers);
        for (std::size_t i = 0; i < batch.size(); ++i) {
            result[batch[i].id] = answers[i]->id;
        }
    }
};

std::vector<NetworKit::edgeid> mst_path_maxima(
    const MstMinor &forest, const std::vector<MstEdge> &queries) {
    MstComponents groups(forest);
    if (forest.edges.size() + groups.size.size() != forest.n) {
        throw std::runtime_error("Candidate contains a cycle");
    }
    auto trees = groups.split(forest);
    std::vector<std::vector<MstEdge>> batches(trees.size());
    std::vector<NetworKit::edgeid> result(queries.size(), NetworKit::none);
    for (std::size_t i = 0; i < queries.size(); ++i) {
        const auto& e = queries[i];
        if (groups.label[e.u] != groups.label[e.v]) continue;
        batches[groups.label[e.u]].push_back({groups.local[e.u], groups.local[e.v], i, 0});
    }
    for (std::size_t i = 0; i < trees.size(); ++i) {
        if (!batches[i].empty()) {
            MstBranchingTree().solve(std::move(trees[i]), batches[i], result);
        }
    }
    return result;
}

void MinimumSpanningTree::check() const {
    const auto& candidate = getForest();
    MstInput input(graph), output(candidate);
    const auto& G = input.original;
    const auto& F = output.original;
    if (candidate.isDirected() || candidate.numberOfSelfLoops() || input.vertex != output.vertex) {
        throw std::runtime_error("Invalid spanning forest");
    }
    // Match edges in linear time even for stars and parallel input edges.
    std::vector<std::vector<const MstEdge*>> edges(G.n), wanted(G.n);
    for (const auto& e : G.edges) edges[e.u].push_back(&e);
    for (const auto& e : F.edges) wanted[e.u].push_back(&e);
    std::vector<const MstEdge*> slot(G.n);
    for (NetworKit::node u = 0; u < G.n; ++u) {
        for (auto e : wanted[u]) slot[e->v] = e;
        for (auto e : edges[u]) {
            auto& f = slot[e->v];
            if (f && f->weight == e->weight) f = nullptr;
        }
        for (auto e : wanted[u]) {
            if (slot[e->v]) throw std::runtime_error("Forest edge absent from input");
        }
    }
    auto maxima = mst_path_maxima(F, G.edges);
    for (const auto& e : G.edges) {
        auto id = maxima[e.id];
        if (id == NetworKit::none) throw std::runtime_error("Forest does not span input");
        // Compare raw weights here. Any minimum forest is a valid certificate.
        if (F.edges[id].weight > e.weight) throw std::runtime_error("Improving swap exists");
    }
}

}  // namespace Koala
