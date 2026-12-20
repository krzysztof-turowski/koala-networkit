#include <queue>
#include <vector>

#include "mst/MinimumSpanningTree.hpp"

namespace Koala {

void PrimMinimumSpanningTree::run() {
    run_exact([](const Minor &G) {
        std::vector<std::vector<NetworKit::edgeid>> incident(G.n);
        for (const auto& e : G.edges) {
            incident[e.u].push_back(e.id);
            incident[e.v].push_back(e.id);
        }
        auto heavier = [&](auto a, auto b) { return G.edges[b] < G.edges[a]; };
        std::priority_queue<NetworKit::edgeid, std::vector<NetworKit::edgeid>, decltype(heavier)>
            cut(heavier);
        std::vector<bool> reached(G.n);
        std::vector<NetworKit::edgeid> forest;
        auto visit = [&](auto u) {
            reached[u] = true;
            for (auto id : incident[u]) {
                const auto& e = G.edges[id];
                if (!reached[e.u] || !reached[e.v]) cut.push(id);
            }
        };
        for (NetworKit::node root = 0; root < G.n; ++root) {
            if (reached[root]) continue;
            visit(root);
            while (!cut.empty()) {
                const auto& e = G.edges[cut.top()];
                cut.pop();
                if (reached[e.u] && reached[e.v]) continue;
                forest.push_back(e.id);
                visit(reached[e.u] ? e.v : e.u);
            }
        }
        return forest;
    });
}

}  // namespace Koala
