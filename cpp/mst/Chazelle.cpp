#include <algorithm>
#include <cassert>
#include <list>
#include <memory>
#include <utility>
#include <vector>

#include "detail/BorderHeap.hpp"
#include "detail/Chazelle.hpp"
#include "mst/MinimumSpanningTree.hpp"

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

// §1.1 and (1). Saturate as soon as the cube covers the entire input.
MstChazelle::MstChazelle(NetworKit::count n, NetworKit::count m)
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

NetworKit::count MstChazelle::cube(NetworKit::count x) const {
    return x >= cap ? limit : x * x * x;
}

NetworKit::count MstChazelle::target(NetworKit::count t, NetworKit::count h) const {
    return h == 1 ? 8 : cube(S[t - 1][S[t][h - 1]]);
}

// INV1. Keep all nondiscarded edges between frames, plus their minimum
// by frozen working price. Only the earlier frame's endpoint is needed:
// the later frame will become a single vertex when the edges become local.
struct MstLink {
    MstBorder* item;
    NetworKit::node first;
    const MstEdge* working;
};

struct MstLinks {
    std::list<MstLink> edges;
    const MstLink* best = nullptr;

    void consider(const MstLink *link) {
        if (link && (!best || *link->working < *best->working)) best = link;
    }

    void absorb(MstLinks &other) {
        consider(other.best);
        edges.splice(edges.end(), other.edges);
    }
};

struct MstFrame {
    NetworKit::count height;
    MstMinor minor{1, {}};
    std::list<NetworKit::node> expansion;
    MstExtension incoming;
    std::vector<MstLinks> links;
    std::vector<MstBorderHeap> paired;
    MstBorderHeap extra;

    MstFrame(NetworKit::count height, std::size_t j, MstExtension incoming)
        : height(height), incoming(incoming), links(j), paired(j) {}
};

struct MstPathVertex {
    std::size_t frame = 0;
    NetworKit::node local = 0;
    std::vector<MstBorder*> incident;

    // INV2 height list. One witness per adjacent frame suffices because
    // all paired edges to this vertex in that frame have the same predecessor.
    std::vector<MstBorder*> witnesses;
    MstBorder* winner = nullptr;
    bool lost_pair = false;
};

class MstActivePath {
    const MstChazelle& schedule;
    NetworKit::count t, height;
    std::vector<MstBorder> items;
    std::vector<MstPathVertex> vertices;
    std::vector<std::unique_ptr<MstFrame>> path{1};
    const MstEdge* greatest;
    MstHierarchy parts;

    std::size_t last() const { return path.size() - 1; }

    std::size_t owner(const MstBorder *item) const {
        return vertices[item->inside].frame;
    }

    MstExtension minimum_border() {
        MstExtension best;
        auto inspect = [&](MstBorderHeap &heap) {
            auto e = heap.minimum();
            if (e.item && (!best.item || *e.current < *best.current)) best = e;
        };
        for (std::size_t j = 1; j <= last(); ++j) {
            inspect(path[j]->extra);
            for (auto& heap : path[j]->paired) inspect(heap);
        }
        return best;
    }

    // §2 extension and Lemma 3.2. First minimize i, then the working
    // price among links from i to the suffix, so the bridge is cheapest at b.
    std::pair<std::size_t, const MstLink*> fusion_link(const MstEdge &price) const {
        for (std::size_t i = 1; i < last(); ++i) {
            const MstLink* best = nullptr;
            for (auto j = i + 1; j <= last(); ++j) {
                auto link = path[j]->links[i].best;
                if (link && (!best || *link->working < *best->working)) best = link;
            }
            if (best && !(price < *best->working)) return {i, best};
        }
        return {0, nullptr};
    }

    void append(NetworKit::node v, MstExtension extension) {
        // Empty leftmost ancestors are implicit. At height one a new leaf
        // retracts immediately. Otherwise it starts the next height-one frame.
        auto h = last() && path.back()->height == 1 ? 0 : 1;
        auto j = path.size();
        path.push_back(std::make_unique<MstFrame>(h, j, extension));
        auto& next = *path.back();
        next.expansion.push_back(v);
        vertices[v].frame = j;
        for (auto item : vertices[v].incident) {
            auto& e = *item->edge;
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
                item->removed = true;
                // A delete may raise an already corrupt key. Use the largest
                // original price for a nonselected bad handle just before
                // deletion. This cannot create corruption or lower a price.
                // The selected edge keeps its saved price throughout fusion.
                auto working = item->bad ? greatest : &e;
                if (item->bad && item == extension.item) working = extension.current;
                auto& links = next.links[neighbor.frame];
                links.edges.push_back({item, neighbor.local, working});
                links.consider(&links.edges.back());
            }
        }
        assert(j == 1 || next.links[j - 1].best);
        if (h == 0) collapse(j - 1, nullptr, nullptr);
    }

    // §2 pp. 1035-1037. Snapshot ALL source columns before draining or
    // melding any heap. A pending extension remains a chain-link even if
    // its source heap is destroyed. Reserve it after taking that snapshot.
    void move_border(std::size_t i, MstBorder *pending) {
        for (auto j = i + 1; j <= last(); ++j) {
            auto& frame = *path[j];
            frame.extra.mark_bad(parts.bad);
            for (auto& heap : frame.paired) heap.mark_bad(parts.bad);
        }
        if (pending) pending->removed = true;

        std::vector<NetworKit::node> touched;
        auto cluster = [&](MstBorderHeap &heap, std::size_t j, bool paired) {
            for (auto item : heap.drain()) {
                if (item->removed && item != pending) continue;
                auto& s = vertices[item->outside];
                if (paired) {
                    if (owner(s.witnesses.back()) == j) s.witnesses.pop_back();
                    if (!s.lost_pair && !s.winner) touched.push_back(item->outside);
                    s.lost_pair = true;
                }
                if (item->bad) {
                    item->removed = true;
                    continue;
                }
                if (!s.winner) {
                    if (!s.lost_pair) touched.push_back(item->outside);
                    s.winner = item;
                } else if (*item->edge < *s.winner->edge) {
                    s.winner->removed = true;
                    s.winner = item;
                } else {
                    item->removed = true;
                }
            }
        };
        // Descending order pops precisely the destroyed paired witnesses.
        for (auto j = last(); j > i; --j) {
            auto& frame = *path[j];
            cluster(frame.extra, j, false);
            for (auto h = i; h < j; ++h) cluster(frame.paired[h], j, true);
        }
        for (auto v : touched) {
            auto& s = vertices[v];
            // A clean pending edge participates in clustering and wins by
            // minimality. It is already reserved for immediate admission.
            if (!s.winner || s.winner == pending) {
                s.winner = nullptr;
                s.lost_pair = false;
                continue;
            }
            if (s.lost_pair) {
                path[i]->extra.insert(s.winner);
            } else {
                // Case 2, p. 1036. Charge this reinsertion to the paired
                // group that survives, never bounce it between extra heaps.
                auto& list = s.witnesses;
                auto j = owner(list.back());
                auto h = list.size() < 2 ? 0 : owner(list[list.size() - 2]);
                path[j]->paired[h].insert(s.winner);
            }
            s.lost_pair = false;
            s.winner = nullptr;
        }
        for (auto j = i + 1; j <= last(); ++j) {
            for (std::size_t h = 0; h < i; ++h) {
                path[i]->paired[h].meld(path[j]->paired[h]);
            }
        }
    }

    // Seal a partial or full child. On fusion the receiving vertex already
    // exists. Keep all edges from the suffix to OTHER vertices of the parent.
    void seal(const MstLink *bridge) {
        auto i = last() - 1;
        auto& child = *path.back();
        auto& parent = *path[i];
        auto a = bridge ? bridge->first : parent.minor.n++;
        if (bridge) parts.bridges.push_back(bridge->item->edge->id);
        for (const auto& link : child.links[i].edges) {
            if (link.first == a) continue;
            const auto& e = *link.item->edge;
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

    void collapse(std::size_t i, const MstLink *bridge, MstBorder *pending) {
        move_border(i, pending);
        while (last() > i + 1) seal(nullptr);
        seal(bridge);
    }

    void retract() {
        auto& child = *path.back();
        auto h = child.height + 1;
        if (last() == 1 || path[last() - 1]->height > h) {
            // Expose an omitted parent. Transfer the incoming links to it
            // via seal, just as when retracting into a nonempty frame.
            auto j = last();
            auto parent = std::make_unique<MstFrame>(h, j, child.incoming);
            parent->minor.n = 0;
            path.insert(path.end() - 1, std::move(parent));
            child.links.emplace_back();
            child.paired.emplace_back();
            for (auto u : child.expansion) vertices[u].frame = j + 1;
        }
        collapse(last() - 1, nullptr, nullptr);
    }

 public:
    MstActivePath(
        const MstMinor &G, const MstChazelle &schedule, NetworKit::count t, NetworKit::count d)
        : schedule(schedule), t(t), height(d), items(G.edges.size()), vertices(G.n),
          greatest(&*std::max_element(G.edges.begin(), G.edges.end())) {
        for (std::size_t i = 0; i < items.size(); ++i) {
            auto& e = G.edges[i];
            items[i].edge = &e;
            vertices[e.u].incident.push_back(&items[i]);
            vertices[e.v].incident.push_back(&items[i]);
        }
    }

    MstHierarchy build() {
        append(0, {});
        while (true) {
            auto& frame = *path.back();
            if (frame.height < height && frame.minor.n == schedule.target(t, frame.height)) {
                retract();
                continue;
            }
            auto e = minimum_border();
            if (!e.item) break;
            auto [i, bridge] = fusion_link(*e.current);
            if (bridge) collapse(i, bridge, e.item);
            assert(owner(e.item) == last());
            append(e.item->outside, e);
        }
        while (last() > 1) seal(nullptr);
        if (path[1]->minor.n > 1) parts.minors.push_back(std::move(path[1]->minor));
        return std::move(parts);
    }
};

MstHierarchy MstChazelle::hierarchy(const MstMinor &G, NetworKit::count t) const {
    NetworKit::count d = 1;
    while (cube(S[t][d]) < G.n) ++d;
    return MstActivePath(G, *this, t, d).build();
}

void MstChazelle::refine(
    MstMinor G, MstHierarchy parts, NetworKit::count t, std::vector<NetworKit::edgeid> &result) {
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

void MstChazelle::msf(
    MstMinor G, NetworKit::count t, std::vector<NetworKit::edgeid> &result) {
    if (G.edges.empty()) return;
    if (t == 1 || G.n <= 8) {
        while (!G.edges.empty()) G.boruvka(result);
        return;
    }
    // C_z minus B can be disconnected, even on a connected outer input.
    auto components = MstComponents(G).split(G);
    for (auto& part : components) {
        for (NetworKit::count j = 0; j < c && !part.edges.empty(); ++j) part.boruvka(result);
        if (part.edges.empty()) continue;
        auto parts = hierarchy(part, t);
        refine(std::move(part), std::move(parts), t, result);
    }
}

std::vector<NetworKit::edgeid> MstChazelle::solve(MstMinor G) {
    std::vector<NetworKit::edgeid> forest;
    msf(std::move(G), initial_t(), forest);
    return forest;
}

std::vector<NetworKit::edgeid> MstInput::chazelle() const {
    if (original.edges.empty()) return {};
    return MstChazelle(original.n, original.edges.size()).solve(original);
}

void Chazelle2000MinimumSpanningTree::run() {
    initialize();
    MstInput input(graph);
    input.write(tree, input.chazelle());
    hasRun = true;
}

}  // namespace Koala
