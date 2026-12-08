#include "clique/CographClique.hpp"

#include <algorithm>

namespace Koala {

void CographMaxClique::run() {
    hasRun = false;
    max_clique.clear();
    if (graph.numberOfNodes() == 0) {
        hasRun = true;
        return;
    }
    subgraph_clique_size.assign(cotree.upperNodeIdBound(), 0);
    used.assign(cotree.upperNodeIdBound(), false);
    st.push(cotree.getRoot());
    recurse_run();
    st.push(cotree.getRoot());
    add_to_set();
    hasRun = true;
}

void CographMaxClique::recurse_run() {
    while (!st.empty()) {
        NetworKit::node v = st.top();
        const Conode& node = cotree.getNode(v);
        if (used[v] == false) {
            used[v] = true;
            cotree.forChildren(v, [&](auto child) { st.push(child); });
        } else {
            st.pop();
            if (node.type == NodeType::LEAF) {
                subgraph_clique_size[v] = 1;
            } else if (node.type == NodeType::UNION_NODE) {
                cotree.forChildren(
                    v, [&](auto child) {
                        subgraph_clique_size[v] =
                            std::max(subgraph_clique_size[v], subgraph_clique_size[child]);
                    });
            } else {
                cotree.forChildren(
                    v, [&](auto child) { subgraph_clique_size[v] += subgraph_clique_size[child]; });
            }
        }
    }
}

void CographMaxClique::add_to_set() {
    while (!st.empty()) {
        NetworKit::node v = st.top();
        st.pop();
        const Conode& node = cotree.getNode(v);
        if (node.type == NodeType::LEAF) {
            max_clique.push_back(node.number);
        } else if (node.type == NodeType::UNION_NODE) {
            NetworKit::node best = NetworKit::none;
            cotree.forChildren(
                v, [&](auto child) {
                    if (best == NetworKit::none ||
                        subgraph_clique_size[child] > subgraph_clique_size[best]) {
                        best = child;
                    }
                });
            if (best != NetworKit::none) {
                st.push(best);
            }
        } else {
            cotree.forChildren(v, [&](auto child) { st.push(child); });
        }
    }
}

} /* namespace Koala */
