#include "coloring/CographVertexColoring.hpp"

#include <algorithm>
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
    for (size_t i = 0; i < order.size(); ++i) {
        cotree.forChildren(order[i], [&](auto v) { order.push_back(v); });
    }

    // Table 1 gives the minimum palette width of each represented subgraph.
    std::vector<NetworKit::count> width(cotree.upperNodeIdBound());
    for (auto it = order.rbegin(); it != order.rend(); ++it) {
        const auto u = *it;
        const auto type = cotree.getNode(u).type;
        width[u] = type == NodeType::LEAF ? 1 : 0;
        cotree.forChildren(u, [&](auto v) {
            width[u] = type == NodeType::JOIN_NODE ? width[u] + width[v]
                                                   : std::max(width[u], width[v]);
        });
    }

    std::vector<NetworKit::count> offset(cotree.upperNodeIdBound());
    for (auto u : order) {
        const auto& node = cotree.getNode(u);
        if (node.type == NodeType::LEAF) {
            colors[node.number] = offset[u] + 1;
        } else {
            auto start = offset[u];
            cotree.forChildren(u, [&](auto v) {
                offset[v] = start;
                if (node.type == NodeType::JOIN_NODE) {
                    start += width[v];
                }
            });
        }
    }
    finish(colors);
}

} /* namespace Koala */
