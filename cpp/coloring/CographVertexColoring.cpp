#include "coloring/CographVertexColoring.hpp"

#include <algorithm>
#include <vector>

namespace Koala {

void CographVertexColoring::run() {
    hasRun = false;
    colors.clear();
    if (graph.numberOfNodes() == 0) {
        hasRun = true;
        return;
    }
    color.assign(cotree.upperNodeIdBound(), 0);
    number_of_colors.assign(cotree.upperNodeIdBound(), 0);
    used.assign(cotree.upperNodeIdBound(), false);
    st.push(cotree.getRoot());
    subtree_colors();
    st.push(cotree.getRoot());
    end_of_coloring();
    hasRun = true;
}

void CographVertexColoring::subtree_colors() {
    while (!st.empty()) {
        NetworKit::node v = st.top();
        const Conode& node = cotree.getNode(v);
        if (used[v] == false) {
            used[v] = true;
            cotree.forChildren(v, [&](auto child) { st.push(child); });
        } else {
            st.pop();
            if (node.type == NodeType::LEAF) {
                color[v] = 0;
                number_of_colors[v] = 1;
            } else if (node.type == NodeType::COMPLEMENT_NODE) {
                NetworKit::count color_offset = 0;
                cotree.forChildren(
                    v, [&](auto child) {
                        color[child] += color_offset;
                        color_offset += number_of_colors[child];
                        number_of_colors[v] += number_of_colors[child];
                    });
            } else {
                cotree.forChildren(
                    v, [&](auto child) {
                        number_of_colors[v] =
                            std::max(number_of_colors[v], number_of_colors[child]);
                    });
            }
        }
    }
}

void CographVertexColoring::end_of_coloring() {
    std::vector<NetworKit::count> vertex_colors(graph.upperNodeIdBound());
    while (!st.empty()) {
        NetworKit::node v = st.top();
        st.pop();
        const auto& node = cotree.getNode(v);
        if (node.type == NodeType::LEAF) {
            vertex_colors[node.number] = color[v];
        } else {
            cotree.forChildren(
                v, [&](auto child) {
                    color[child] += color[v];
                    st.push(child);
                });
        }
    }
    // Live IDs are increasing, so end() is the insertion position for every color.
    for (auto v : graph.nodeRange()) {
        colors.emplace_hint(colors.end(), v, vertex_colors[v]);
    }
}

} /* namespace Koala */
