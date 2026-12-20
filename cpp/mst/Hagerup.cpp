#include <bit>

#include <algorithm>
#include <cstddef>
#include <stdexcept>
#include <utility>
#include <vector>

#include "detail/MstGraph.hpp"
#include "mst/MinimumSpanningTree.hpp"

namespace Koala {

// Euler depths change by one. Tabulate the minima of every block shape once
// and use overlapping power-of-two intervals only for whole blocks.
class MstLca {
    std::vector<NetworKit::node> tour;
    std::vector<std::size_t> first, depth, shape;
    std::vector<std::vector<std::size_t>> sparse;
    std::vector<std::size_t> table;
    std::size_t width;

    NetworKit::node shallower(NetworKit::node u, NetworKit::node v) const {
        return depth[u] <= depth[v] ? u : v;
    }

    void visit(
        const std::vector<std::vector<NetworKit::node>> &children,
        NetworKit::node v, std::size_t d) {
        depth[v] = d;
        first[v] = tour.size();
        tour.push_back(v);
        for (auto u : children[v]) {
            visit(children, u, d + 1);
            tour.push_back(v);
        }
    }

    NetworKit::node within(std::size_t block, std::size_t l, std::size_t r) const {
        return tour[block * width + table[(shape[block] * width + l) * width + r]];
    }

 public:
    MstLca(const std::vector<std::vector<NetworKit::node>> &children, NetworKit::node root)
        : first(children.size()), depth(children.size()) {
        visit(children, root, 0);
        width = std::max<std::size_t>(1, (std::bit_width(tour.size()) - 1) / 2);
        auto patterns = std::size_t{1} << (width - 1);
        table.resize(patterns * width * width);
        for (std::size_t mask = 0; mask < patterns; ++mask) {
            for (std::size_t l = 0; l < width; ++l) {
                int level = 0, minimum = 0;
                auto best = l;
                for (auto r = l; r < width; ++r) {
                    if (level < minimum) {
                        minimum = level;
                        best = r;
                    }
                    table[(mask * width + l) * width + r] = best;
                    level += (mask >> r) & 1 ? 1 : -1;
                }
            }
        }
        sparse.emplace_back();
        for (std::size_t i = 0; i < tour.size(); i += width) {
            auto length = std::min(width, tour.size() - i);
            shape.push_back(0);
            for (std::size_t j = 1; j < length; ++j) {
                if (depth[tour[i + j]] > depth[tour[i + j - 1]]) {
                    shape.back() |= std::size_t{1} << (j - 1);
                }
            }
            sparse[0].push_back(within(shape.size() - 1, 0, length - 1));
        }
        for (std::size_t span = 2; span <= shape.size(); span *= 2) {
            const auto& prev = sparse.back();
            std::vector<std::size_t> row;
            for (std::size_t i = 0; i + span <= shape.size(); ++i) {
                row.push_back(shallower(prev[i], prev[i + span / 2]));
            }
            sparse.push_back(std::move(row));
        }
    }

    std::size_t lca_depth(NetworKit::node u, NetworKit::node v) const {
        auto l = std::min(first[u], first[v]), r = std::max(first[u], first[v]);
        auto a = l / width, b = r / width;
        if (a == b) return depth[within(a, l % width, r % width)];
        auto z = shallower(within(a, l % width, width - 1), within(b, 0, r % width));
        if (a + 1 < b) {
            auto k = std::bit_width(b - a - 1) - 1;
            z = shallower(z, sparse[k][a + 1]);
            z = shallower(z, sparse[k][b - (std::size_t{1} << k)]);
        }
        return depth[z];
    }
};

static std::size_t bit(std::size_t i) {
    return std::size_t{1} << i;
}

// Hagerup §4. Carries reach exactly the strict successors in B.
static std::size_t down(std::size_t A, std::size_t B) {
    return B & (~(A | B) ^ (A + (A | ~B)));
}

template<class Emit>
static void subsets(std::size_t n, std::size_t k, std::size_t mask, const Emit &emit) {
    if (k == 0 || n == k) {
        emit(mask | (bit(k) - 1));
        return;
    }
    subsets(n - 1, k, mask, emit);
    subsets(n - 1, k - 1, mask | bit(n - 1), emit);
}

static std::vector<std::size_t> medians(std::size_t h) {
    // Enumerate each mask once by its upper median. There are at least 2^h leaves.
    std::vector<std::size_t> result(bit(h + 1));
    for (std::size_t s = 0; s <= h; ++s) {
        for (std::size_t k = 0; k <= std::min(s, h - s); ++k) {
            subsets(h - s, k, 0, [&](auto high) {
                auto set = [&](auto low) { result[(high << (s + 1)) | bit(s) | low] = s; };
                subsets(s, k, 0, set);
                if (k < s) subsets(s, k + 1, 0, set);
            });
        }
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
    void build(MstMinor T) {
        NetworKit::node offset = 0;
        children.resize(T.n);
        up.resize(T.n);
        path.push_back(0);
        while (T.n > 1) {
            auto choice = T.choices();
            MstMinor selected{T.n, {}};
            for (NetworKit::node u = 0; u < T.n; ++u) {
                up[offset + u] = T.edges[choice[u]];
                selected.edges.push_back(up[offset + u]);
            }
            MstComponents groups(selected);
            auto first = children.size();
            children.resize(first + groups.size.size());
            up.resize(children.size());
            for (NetworKit::node u = 0; u < T.n; ++u) {
                children[first + groups.label[u]].push_back(offset + u);
            }
            offset = first;
            T.contract(groups.label, groups.size.size());
            path.push_back(0);
        }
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
            auto k = search(down(D[u], parent), up[u]);
            S = down(D[u], (parent & (bit(k + 1) - 1)) | bit(d));
        }
        for (auto [i, upper] : queries[u]) {
            const auto& e = up[path[median[down(bit(upper), S)]]];
            if (!answers[i] || *answers[i] < e) answers[i] = &e;
        }
        for (auto v : children[u]) visit(v, d + 1, S, answers);
    }

 public:
    void solve(
        MstMinor T, const std::vector<MstEdge> &batch,
        std::vector<NetworKit::edgeid> &result) {
        build(std::move(T));
        auto root = children.size() - 1;
        MstLca lca(children, root);
        queries.resize(children.size());
        D.resize(children.size());
        for (std::size_t i = 0; i < batch.size(); ++i) {
            const auto& e = batch[i];
            auto upper = lca.lca_depth(e.u, e.v);
            for (auto leaf : {e.u, e.v}) {
                queries[leaf].emplace_back(i, upper);
                D[leaf] |= bit(upper);
            }
        }
        median = medians(path.size() - 1);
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
