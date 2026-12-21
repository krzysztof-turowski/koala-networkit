#include "coloring/CographVertexColoring.hpp"

#include <algorithm>
#include <ranges>
#include <utility>
#include <vector>

namespace Koala {

CographVertexColoring::CographVertexColoring(const NetworKit::Graph &graph, const Cotree &cotree)
    : VertexColoring(graph), cotree(cotree) {}

void CographVertexColoring::run() {
    hasRun = false;
    std::vector<NetworKit::count> colors(graph.upperNodeIdBound());
    std::vector<NetworKit::node> order;
    if (cotree.getRoot() != NetworKit::none) {
        order.push_back(cotree.getRoot());
    }
    for (NetworKit::index i = 0; i < order.size(); ++i) {
        cotree.forChildren(order[i], [&](auto v) { order.push_back(v); });
    }

    // Table 1 gives the minimum palette width of each represented subgraph.
    std::vector<NetworKit::count> chi(cotree.upperNodeIdBound());
    for (auto u : std::views::reverse(order)) {
        const auto type = cotree.getNode(u).type;
        chi[u] = type == NodeType::LEAF ? 1 : 0;
        cotree.forChildren(
            u, [&](auto v) {
                chi[u] = type == NodeType::JOIN_NODE ? chi[u] + chi[v] : std::max(chi[u], chi[v]);
            });
    }

    // Replace each subtree's width with its palette offset once its parent reads it.
    if (!order.empty()) {
        chi[order.front()] = 0;
    }
    for (auto u : order) {
        const auto& node = cotree.getNode(u);
        if (node.type == NodeType::LEAF) {
            colors[node.number] = chi[u] + 1;
        } else {
            auto start = chi[u];
            cotree.forChildren(
                u, [&](auto v) {
                    const auto width = std::exchange(chi[v], start);
                    if (node.type == NodeType::JOIN_NODE) {
                        start += width;
                    }
                });
        }
    }
    finish(colors);
}

} /* namespace Koala */
