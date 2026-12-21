#include <algorithm>
#include <cassert>
#include <list>
#include <memory>
#include <utility>
#include <variant>
#include <vector>

#include "mst/MinimumSpanningTree.hpp"
#include "structures/heap/SoftHeap.hpp"

namespace Koala {

static NetworKit::count cube_ceiling(NetworKit::count n) {
    NetworKit::count lo = 1, hi = n;
    while (lo < hi) {
        auto x = lo + (hi - lo) / 2;
        if ((n - 1) / x / x < x) {
            hi = x;
        } else {
            lo = x + 1;
        }
    }
    return lo;
}

// Chazelle's constant c controls both the initial phases and the heap error rate.
static constexpr NetworKit::count boruvka_rounds = 16;
static constexpr float heap_rate = 1.0f / boruvka_rounds;

// Step 3 returns the local graphs C_z minus B. Accumulate B and the good
// fusion bridges in retained for the final recursion on G0.
auto Chazelle2000MinimumSpanningTree::build_hierarchy(
    NetworKit::count n, const std::vector<Edge> &edges, NetworKit::count height,
    const auto &target, std::vector<NetworKit::edgeid> &retained) {
    struct Border {
        const Edge* key = nullptr;
        const Edge* ckey = nullptr;
        NetworKit::node inside = NetworKit::none, outside = NetworKit::none;
        bool corrupted = false, removed = false, bad = false;

        const Edge& working() const { return bad ? *ckey : *key; }
    };

    struct PriceLess {
        bool operator()(const Edge *a, const Edge *b) const { return *a < *b; }
    };

    // INV1. Keep all nondiscarded edges between frames and their minimum
    // by working cost. A handle's price freezes when it leaves the border.
    struct Links {
        std::list<const Border*> edges;
        const Border* best = nullptr;

        void consider(const Border *link) {
            if (link && (!best || link->working() < best->working())) best = link;
        }

        void absorb(Links &other) {
            consider(other.best);
            edges.splice(edges.end(), other.edges);
        }
    };

    struct Frame {
        NetworKit::count height;
        NetworKit::count n = 1;
        std::vector<Edge> edges;
        std::list<NetworKit::node> expansion;
        std::vector<Links> links;
        std::vector<SoftHeap<Border*, PriceLess>> paired;
        SoftHeap<Border*, PriceLess> extra;

        Frame(NetworKit::count height, std::size_t j)
            : height(height), links(j), extra(heap_rate) {
            paired.reserve(j);
            for (std::size_t i = 0; i < j; ++i) paired.emplace_back(heap_rate);
        }
    };

    struct PathVertex {
        std::size_t frame = 0;
        NetworKit::node local = 0;
        std::vector<Border*> incident;

        // INV2 height list. One witness per adjacent frame suffices because
        // all paired edges to this vertex in that frame have the same predecessor.
        std::vector<Border*> witnesses;
        Border* winner = nullptr;
        bool lost_pair = false;
    };

    std::vector<Border> items(edges.size());
    std::vector<PathVertex> vertices(n);
    for (std::size_t i = 0; i < items.size(); ++i) {
        const auto& e = edges[i];
        items[i].key = &e;
        vertices[e.u].incident.push_back(&items[i]);
        vertices[e.v].incident.push_back(&items[i]);
    }
    const auto* greatest = &*std::max_element(edges.begin(), edges.end());
    std::vector<std::pair<NetworKit::count, std::vector<Edge>>> minors;
    std::vector<std::unique_ptr<Frame>> path(1);
    auto last = [&] { return path.size() - 1; };
    auto owner = [&](const Border *item) { return vertices[item->inside].frame; };

    auto minimum_border = [&] {
        Border* best = nullptr;
        auto inspect = [&](auto &heap) {
            auto result = heap.lookupMin();
            if (auto found = std::get_if<Border*>(&result)) {
                auto item = *found;
                if (!best || *item->ckey < *best->ckey) best = item;
            }
        };
        for (std::size_t j = 1; j <= last(); ++j) {
            inspect(path[j]->extra);
            for (auto& heap : path[j]->paired) inspect(heap);
        }
        return best;
    };

    // §2 extension and Lemma 3.2. First minimize i, then the working
    // price among links from i to the suffix, so the bridge is cheapest at b.
    auto fusion_link = [&](const Edge &price) -> std::pair<std::size_t, const Border*> {
        for (std::size_t i = 1; i < last(); ++i) {
            const Border* best = nullptr;
            for (auto j = i + 1; j <= last(); ++j) {
                auto link = path[j]->links[i].best;
                if (link && (!best || link->working() < best->working())) best = link;
            }
            if (best && !(price < best->working())) return {i, best};
        }
        return {0, nullptr};
    };

    auto append = [&](NetworKit::node v, Border *pending) {
        // Empty leftmost ancestors are implicit. A new leaf stays on the
        // path until we know whether the next extension induces a fusion.
        auto h = last() && path.back()->height == 1 ? 0 : 1;
        auto j = path.size();
        path.push_back(std::make_unique<Frame>(h, j));
        auto& next = *path.back();
        next.expansion.push_back(v);
        vertices[v].frame = j;
        for (auto item : vertices[v].incident) {
            auto& e = *item->key;
            auto u = e.u == v ? e.v : e.u;
            auto& neighbor = vertices[u];
            if (!neighbor.frame) {
                item->inside = v;
                item->outside = u;
                auto& list = neighbor.witnesses;
                auto i = list.empty() ? 0 : owner(list.back());
                next.paired[i].insert(item);
                list.push_back(item);
            } else {
                if (item->removed && item != pending) continue;
                if (item->bad && item != pending) {
                    SoftHeap<Border*, PriceLess>::retire(item, greatest);
                } else {
                    SoftHeap<Border*, PriceLess>::erase(item);
                }
                auto& links = next.links[neighbor.frame];
                links.edges.push_back(item);
                links.consider(item);
            }
        }
        assert(j == 1 || next.links[j - 1].best);
    };

    // §2, pp. 1035-1037. Snapshot every source column before any
    // destruction, reinsertion or meld can cause further corruption.
    auto mark_bad_border = [&](std::size_t i) {
        auto mark = [&](auto &heap) {
            for (auto item : heap.takeNewlyCorrupted()) {
                item->bad = true;
                retained.push_back(item->key->id);
            }
        };
        for (auto j = i + 1; j <= last(); ++j) {
            mark(path[j]->extra);
            for (auto& heap : path[j]->paired) mark(heap);
        }
    };

    auto destroy_and_cluster = [&](std::size_t i) {
        std::vector<NetworKit::node> touched;
        auto cluster = [&](auto &heap, std::size_t j, bool paired) {
            for (auto item : heap.drain()) {
                auto& s = vertices[item->outside];
                if (!s.lost_pair && !s.winner && (paired || !item->bad)) {
                    touched.push_back(item->outside);
                }
                if (paired) {
                    if (owner(s.witnesses.back()) == j) s.witnesses.pop_back();
                    s.lost_pair = true;
                }
                if (item->bad || (s.winner && *s.winner->key < *item->key)) {
                    item->removed = true;
                } else {
                    if (s.winner) s.winner->removed = true;
                    s.winner = item;
                }
            }
        };
        // Descending order pops precisely the destroyed paired witnesses.
        for (auto j = last(); j > i; --j) {
            auto& frame = *path[j];
            cluster(frame.extra, j, false);
            for (auto h = i; h < j; ++h) cluster(frame.paired[h], j, true);
        }
        return touched;
    };

    auto route_winners = [&](
        std::size_t i, Border *pending, const std::vector<NetworKit::node> &touched) {
        // A clean pending edge participates in clustering and wins by
        // minimality. It is reserved for immediate admission in append.
        if (pending) SoftHeap<Border*, PriceLess>::erase(pending);
        for (auto v : touched) {
            auto& s = vertices[v];
            if (s.winner && s.winner != pending) {
                if (s.lost_pair) {
                    path[i]->extra.insert(s.winner);
                } else {
                    // Case 2, p. 1036. Charge reinsertion to the surviving pair.
                    auto& list = s.witnesses;
                    auto j = owner(list.back());
                    auto h = list.size() < 2 ? 0 : owner(list[list.size() - 2]);
                    path[j]->paired[h].insert(s.winner);
                }
            }
            s.lost_pair = false;
            s.winner = nullptr;
        }
    };

    auto meld_survivors = [&](std::size_t i) {
        for (auto j = i + 1; j <= last(); ++j) {
            for (std::size_t h = 0; h < i; ++h) {
                path[i]->paired[h].meld(path[j]->paired[h]);
            }
        }
    };

    auto seal = [&](const Border *bridge) {
        auto i = last() - 1;
        auto& child = *path.back();
        auto& parent = *path[i];
        // The earlier endpoint stays in the parent until all its links are
        // consumed. A fusion reuses that vertex, a retraction adds a new one.
        auto a = bridge ? vertices[bridge->inside].local : parent.n++;
        if (bridge && !bridge->bad) retained.push_back(bridge->key->id);
        for (auto link : child.links[i].edges) {
            auto u = vertices[link->inside].local;
            // Only border edges can become bad (§1.2). Emit C_z minus B
            // directly, omitting the whole parallel bundle of a fusion.
            if (u == a || link->bad) continue;
            const auto& e = *link->key;
            parent.edges.push_back({u, a, e.id, e.weight});
        }
        for (std::size_t h = 1; h < i; ++h) parent.links[h].absorb(child.links[h]);
        // Group the border by its original inside vertex. Each owner record
        // moves to a strictly higher frame at most d times, O(d n0) total.
        for (auto u : child.expansion) {
            vertices[u].frame = i;
            vertices[u].local = a;
        }
        parent.expansion.splice(parent.expansion.end(), child.expansion);
        if (child.n > 1) minors.emplace_back(child.n, std::move(child.edges));
        path.pop_back();
    };

    auto collapse = [&](std::size_t i, const Border *bridge, Border *pending) {
        mark_bad_border(i);
        route_winners(i, pending, destroy_and_cluster(i));
        meld_survivors(i);
        while (last() > i + 1) seal(nullptr);
        seal(bridge);
    };

    auto retract = [&] {
        auto& child = *path.back();
        auto h = child.height + 1;
        if (last() == 1 || path[last() - 1]->height > h) {
            // Expose an omitted parent. Transfer the incoming links to it
            // via seal, just as when retracting into a nonempty frame.
            auto j = last();
            auto parent = std::make_unique<Frame>(h, j);
            parent->n = 0;
            path.insert(path.end() - 1, std::move(parent));
            child.links.emplace_back();
            child.paired.emplace_back(heap_rate);
            for (auto u : child.expansion) vertices[u].frame = j + 1;
        }
        collapse(last() - 1, nullptr, nullptr);
    };

    append(0, nullptr);
    while (true) {
        auto& frame = *path.back();
        if (frame.height && frame.height < height && frame.n == target(frame.height)) {
            retract();
            continue;
        }
        auto e = minimum_border();
        if (!e) break;
        auto price = e->ckey;
        auto [i, bridge] = fusion_link(*price);
        if (bridge) {
            collapse(i, bridge, e);
            // The extension took part in the bad-edge snapshot. Its chain-link
            // keeps the price at selection, even if the heap was destroyed.
            e->ckey = price;
        } else if (!frame.height) {
            // A leaf cannot grow. Retraction can change border prices,
            // so find a fresh minimum before extending its parent.
            retract();
            continue;
        }
        assert(owner(e) == last());
        append(e->outside, e);
    }
    // With two singleton frames the last cut consists solely of
    // parallel links. Resolve it directly (increasing path, p. 1038).
    if (last() == 2 && path[1]->n == 1 && !path[2]->height) {
        seal(path[2]->links[1].best);
    }
    while (last() > 1) seal(nullptr);
    if (path[1]->n > 1) minors.emplace_back(path[1]->n, std::move(path[1]->edges));
    return minors;
}

void Chazelle2000MinimumSpanningTree::run() {
    run_exact([](const auto &original, const auto &vertices) {
        std::vector<NetworKit::edgeid> forest;
        if (original.empty()) return forest;

        // §1.1 and (1). Saturate as soon as the cube covers the entire input.
        const NetworKit::count limit = vertices.size(), m = original.size();
        const auto cap = cube_ceiling(limit);
        auto product = [&](auto x, auto y) { return x > cap / y ? cap : x * y; };
        auto cube = [&](auto x) { return x >= cap ? limit : x * x * x; };
        const auto d = product(boruvka_rounds, cube_ceiling(1 + (m - 1) / limit));
        std::vector<std::vector<NetworKit::count>> S(1);
        do {
            auto i = S.size();
            S.emplace_back(cap + 1, 0);
            S[i][1] = 2;
            for (NetworKit::index j = 2; j <= cap; ++j) {
                auto p = S[i][j - 1];
                S[i][j] = i == 1 ? product(2u, j) : product(p, S[i - 1][p]);
            }
        } while (S.back()[d] < cap);

        std::vector<bool> marked(m);
        auto msf = [&](
            auto &recurse, NetworKit::count n, std::vector<Edge> edges, NetworKit::count t,
            std::vector<NetworKit::edgeid> &result) -> void {
            if (edges.empty()) return;
            if (t == 1 || n <= 8) {
                BoruvkaMinimumSpanningTree::iterate(n, edges, result);
                return;
            }
            // C_z minus B can be disconnected, even on a connected outer input.
            for (auto& [size, part] : split(n, edges)) {
                BoruvkaMinimumSpanningTree::iterate(size, part, result, boruvka_rounds);
                if (part.empty()) continue;

                // Step 3. Use the smallest height sufficient for this component.
                NetworKit::count height = 1;
                while (cube(S[t][height]) < size) ++height;
                auto target = [&](NetworKit::count h) {
                    return h == 1 ? 8 : cube(S[t - 1][S[t][h - 1]]);
                };
                std::vector<NetworKit::edgeid> retained;
                auto minors = build_hierarchy(size, part, height, target, retained);

                // Step 4. Add the local forests to the bad IDs and good bridges.
                for (auto& [vertices, local] : minors) {
                    recurse(recurse, vertices, std::move(local), t - 1, retained);
                }

                // Step 5. Restrict G0 to F ∪ B, restoring the original endpoints.
                for (const auto& e : part) marked[e.id] = false;
                for (auto id : retained) marked[id] = true;
                std::erase_if(part, [&](const auto &e) { return !marked[e.id]; });
                recurse(recurse, size, std::move(part), t, result);
            }
        };
        msf(msf, limit, original, S.size() - 1, forest);
        return forest;
    });
}

}  // namespace Koala
