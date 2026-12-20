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

class Chazelle2000MinimumSpanningTree::Schedule {
    class ActivePath;

    // Step 3 returns the local problems and the IDs needed for steps 4 and 5.
    struct Hierarchy {
        std::vector<Minor> minors;
        std::vector<NetworKit::edgeid> bridges, bad;
    };

    static constexpr NetworKit::count c = 16;
    NetworKit::count limit, cap;
    std::vector<std::vector<NetworKit::count>> S;
    std::vector<bool> marked;

    NetworKit::count cube(NetworKit::count x) const {
        return x >= cap ? limit : x * x * x;
    }

    void msf(
        Minor G, NetworKit::count t, std::vector<NetworKit::edgeid> &result) {
        if (G.edges.empty()) return;
        if (t == 1 || G.n <= 8) {
            BoruvkaMinimumSpanningTree::iterate(G, result);
            return;
        }
        // C_z minus B can be disconnected, even on a connected outer input.
        auto components = G.split();
        for (auto& part : components) {
            BoruvkaMinimumSpanningTree::iterate(part, result, c);
            if (part.edges.empty()) continue;
            auto parts = hierarchy(part, t);
            refine(std::move(part), std::move(parts), t, result);
        }
    }

    NetworKit::count target(
        NetworKit::count t, NetworKit::count h) const {
        return h == 1 ? 8 : cube(S[t - 1][S[t][h - 1]]);
    }

    Hierarchy hierarchy(const Minor &G, NetworKit::count t) const;

    void refine(
        Minor G, Hierarchy parts, NetworKit::count t, std::vector<NetworKit::edgeid> &result) {
        // Step 4. All prices are original again. Filter ALL local graphs before
        // any recursive call can reuse the ID-indexed scratch marks.
        for (const auto& e : G.edges) marked[e.id] = false;
        for (auto id : parts.bad) marked[id] = true;
        std::vector<NetworKit::edgeid> F;
        for (auto id : parts.bridges) {
            if (!marked[id]) F.push_back(id);
        }
        for (auto& minor : parts.minors) {
            std::erase_if(minor.edges, [&](const auto &e) { return marked[e.id]; });
        }
        for (auto& minor : parts.minors) msf(std::move(minor), t - 1, F);

        // Step 5. Restore even discarded bad edges, with endpoints in G0.
        for (const auto& e : G.edges) marked[e.id] = false;
        for (auto id : parts.bad) marked[id] = true;
        for (auto id : F) marked[id] = true;
        std::erase_if(G.edges, [&](const auto &e) { return !marked[e.id]; });
        msf(std::move(G), t, result);
    }

 public:
    // §1.1 and (1). Saturate as soon as the cube covers the entire input.
    Schedule(NetworKit::count n, NetworKit::count m)
        : limit(n), cap(cube_ceiling(n)), S(1), marked(m) {
        auto product = [&](auto x, auto y) { return x > cap / y ? cap : x * y; };
        auto d = product(c, cube_ceiling(1 + (m - 1) / n));
        do {
            auto i = S.size();
            S.emplace_back(cap + 1, 0);
            S[i][1] = 2;
            for (NetworKit::index j = 2; j <= cap; ++j) {
                auto p = S[i][j - 1];
                S[i][j] = i == 1 ? product(2u, j) : product(p, S[i - 1][p]);
            }
        } while (S.back()[d] < cap);
    }

    std::vector<NetworKit::edgeid> solve(Minor G) {
        std::vector<NetworKit::edgeid> forest;
        msf(std::move(G), S.size() - 1, forest);
        return forest;
    }
};

class Chazelle2000MinimumSpanningTree::Schedule::ActivePath {
    struct Border {
        const Edge* key = nullptr;
        const Edge* ckey = nullptr;
        NetworKit::node inside = NetworKit::none, outside = NetworKit::none;
        bool corrupted = false, removed = false, bad = false;
    };

    struct PriceLess {
        bool operator()(const Edge *a, const Edge *b) const { return *a < *b; }
    };

    struct Extension {
        Border* item = nullptr;
        const Edge* current = nullptr;
    };

    // INV1. Keep all nondiscarded edges between frames, plus their minimum
    // by frozen working price. Only the earlier frame's endpoint is needed:
    // the later frame will become a single vertex when the edges become local.
    struct Link {
        Border* item;
        NetworKit::node first;
        const Edge* working;
    };

    struct Links {
        std::list<Link> edges;
        const Link* best = nullptr;

        void consider(const Link *link) {
            if (link && (!best || *link->working < *best->working)) best = link;
        }

        void absorb(Links &other) {
            consider(other.best);
            edges.splice(edges.end(), other.edges);
        }
    };

    struct Frame {
        NetworKit::count height;
        Minor minor{1, {}};
        std::list<NetworKit::node> expansion;
        Extension incoming;
        std::vector<Links> links;
        std::vector<SoftHeap<Border*, PriceLess>> paired;
        SoftHeap<Border*, PriceLess> extra;
        static constexpr float rate = 1.0f / c;

        Frame(NetworKit::count height, std::size_t j, Extension incoming)
            : height(height), incoming(incoming), links(j), extra(rate) {
            paired.reserve(j);
            for (std::size_t i = 0; i < j; ++i) paired.emplace_back(rate);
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
    const Schedule& schedule;
    NetworKit::count t, height;
    std::vector<Border> items;
    std::vector<PathVertex> vertices;
    std::vector<std::unique_ptr<Frame>> path{1};
    const Edge* greatest;
    Hierarchy parts;

    std::size_t last() const { return path.size() - 1; }

    std::size_t owner(const Border *item) const {
        return vertices[item->inside].frame;
    }

    Extension minimum_border() {
        Extension best;
        auto inspect = [&](auto &heap) {
            auto result = heap.lookupMin();
            if (auto found = std::get_if<Border*>(&result)) {
                auto item = *found;
                if (!best.item || *item->ckey < *best.current) best = {item, item->ckey};
            }
        };
        for (std::size_t j = 1; j <= last(); ++j) {
            inspect(path[j]->extra);
            for (auto& heap : path[j]->paired) inspect(heap);
        }
        return best;
    }

    // §2 extension and Lemma 3.2. First minimize i, then the working
    // price among links from i to the suffix, so the bridge is cheapest at b.
    std::pair<std::size_t, const Link*> fusion_link(const Edge &price) const {
        for (std::size_t i = 1; i < last(); ++i) {
            const Link* best = nullptr;
            for (auto j = i + 1; j <= last(); ++j) {
                auto link = path[j]->links[i].best;
                if (link && (!best || *link->working < *best->working)) best = link;
            }
            if (best && !(price < *best->working)) return {i, best};
        }
        return {0, nullptr};
    }

    void append(NetworKit::node v, Extension extension) {
        // Empty leftmost ancestors are implicit. A new leaf stays on the
        // path until we know whether the next extension induces a fusion.
        auto h = last() && path.back()->height == 1 ? 0 : 1;
        auto j = path.size();
        path.push_back(std::make_unique<Frame>(h, j, extension));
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
                if (item->removed && item != extension.item) continue;
                // Working costs freeze here. The selected edge keeps its
                // pre-fusion price. Other bad edges can be raised on deletion.
                auto working = &e;
                if (item->bad && item != extension.item) {
                    working = SoftHeap<Border*, PriceLess>::retire(item, greatest);
                } else {
                    if (item->bad) working = extension.current;
                    SoftHeap<Border*, PriceLess>::erase(item);
                }
                auto& links = next.links[neighbor.frame];
                links.edges.push_back({item, neighbor.local, working});
                links.consider(&links.edges.back());
            }
        }
        assert(j == 1 || next.links[j - 1].best);
    }

    // §2, pp. 1035-1037. Snapshot every source column before any
    // destruction, reinsertion or meld can cause further corruption.
    void mark_bad_border(std::size_t i) {
        auto mark = [&](auto &heap) {
            for (auto item : heap.takeNewlyCorrupted()) {
                item->bad = true;
                parts.bad.push_back(item->key->id);
            }
        };
        for (auto j = i + 1; j <= last(); ++j) {
            mark(path[j]->extra);
            for (auto& heap : path[j]->paired) mark(heap);
        }
    }

    std::vector<NetworKit::node> destroy_and_cluster(std::size_t i) {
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
    }

    void route_winners(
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
    }

    void meld_survivors(std::size_t i) {
        for (auto j = i + 1; j <= last(); ++j) {
            for (std::size_t h = 0; h < i; ++h) {
                path[i]->paired[h].meld(path[j]->paired[h]);
            }
        }
    }

    // Seal a partial or full child. On fusion the receiving vertex already
    // exists. Keep all edges from the suffix to OTHER vertices of the parent.
    void seal(const Link *bridge) {
        auto i = last() - 1;
        auto& child = *path.back();
        auto& parent = *path[i];
        auto a = bridge ? bridge->first : parent.minor.n++;
        if (bridge) parts.bridges.push_back(bridge->item->key->id);
        for (const auto& link : child.links[i].edges) {
            if (link.first == a) continue;
            const auto& e = *link.item->key;
            parent.minor.edges.push_back({link.first, a, e.id, e.weight});
        }
        for (std::size_t h = 1; h < i; ++h) parent.links[h].absorb(child.links[h]);
        // Group the border by its original inside vertex. Each owner record
        // moves to a strictly higher frame at most d times, O(d n0) total.
        for (auto u : child.expansion) {
            vertices[u].frame = i;
            vertices[u].local = a;
        }
        parent.expansion.splice(parent.expansion.end(), child.expansion);
        if (child.minor.n > 1) parts.minors.push_back(std::move(child.minor));
        path.pop_back();
    }

    void commit_contraction(std::size_t i, const Link *bridge) {
        while (last() > i + 1) seal(nullptr);
        seal(bridge);
    }

    void collapse(std::size_t i, const Link *bridge, Border *pending) {
        mark_bad_border(i);
        route_winners(i, pending, destroy_and_cluster(i));
        meld_survivors(i);
        commit_contraction(i, bridge);
    }

    void retract() {
        auto& child = *path.back();
        auto h = child.height + 1;
        if (last() == 1 || path[last() - 1]->height > h) {
            // Expose an omitted parent. Transfer the incoming links to it
            // via seal, just as when retracting into a nonempty frame.
            auto j = last();
            auto parent = std::make_unique<Frame>(h, j, child.incoming);
            parent->minor.n = 0;
            path.insert(path.end() - 1, std::move(parent));
            child.links.emplace_back();
            child.paired.emplace_back(Frame::rate);
            for (auto u : child.expansion) vertices[u].frame = j + 1;
        }
        collapse(last() - 1, nullptr, nullptr);
    }

 public:
    ActivePath(
        const Minor &G, const Schedule &schedule, NetworKit::count t, NetworKit::count d)
        : schedule(schedule), t(t), height(d), items(G.edges.size()), vertices(G.n),
          greatest(&*std::max_element(G.edges.begin(), G.edges.end())) {
        for (std::size_t i = 0; i < items.size(); ++i) {
            auto& e = G.edges[i];
            items[i].key = &e;
            vertices[e.u].incident.push_back(&items[i]);
            vertices[e.v].incident.push_back(&items[i]);
        }
    }

    Hierarchy build() {
        append(0, {});
        while (true) {
            auto& frame = *path.back();
            if (frame.height && frame.height < height &&
                    frame.minor.n == schedule.target(t, frame.height)) {
                retract();
                continue;
            }
            auto e = minimum_border();
            if (!e.item) break;
            auto [i, bridge] = fusion_link(*e.current);
            if (bridge) {
                collapse(i, bridge, e.item);
            } else if (!frame.height) {
                // A leaf cannot grow. Retraction can change border prices,
                // so find a fresh minimum before extending its parent.
                retract();
                continue;
            }
            assert(owner(e.item) == last());
            append(e.item->outside, e);
        }
        // With two singleton frames the last cut consists solely of
        // parallel links. Resolve it directly (increasing path, p. 1038).
        if (last() == 2 && path[1]->minor.n == 1 && !path[2]->height) {
            seal(path[2]->links[1].best);
        }
        while (last() > 1) seal(nullptr);
        if (path[1]->minor.n > 1) parts.minors.push_back(std::move(path[1]->minor));
        return std::move(parts);
    }
};

auto Chazelle2000MinimumSpanningTree::Schedule::hierarchy(
    const Minor &G, NetworKit::count t) const -> Hierarchy {
    NetworKit::count d = 1;
    while (cube(S[t][d]) < G.n) ++d;
    return ActivePath(G, *this, t, d).build();
}

void Chazelle2000MinimumSpanningTree::run() {
    run_exact([](const Minor &G) {
        if (G.edges.empty()) return std::vector<NetworKit::edgeid>{};
        return Schedule(G.n, G.edges.size()).solve(G);
    });
}

}  // namespace Koala
