#include <algorithm>

#include "graph/GraphTools.hpp"

#include "clique/CographClique.hpp"
#include "recognition/CographRecognition.hpp"

namespace Koala {

void CographMaxClique::recurse_run() {
    while (!st.empty()) {
        NetworKit::node v = st.top();
        Conode& V = cotree.getNode(v);
        if (used[v] == false) {
            used[v] = true;
            for (auto child = V.first_child; child != NetworKit::none;
                    child = cotree.getNode(child).next_sibling) {
                st.push(child);
            }
        } else {
            st.pop();
            if (V.type == NodeType::LEAF) {
                subgraph_clique_size[v] = 1;
            } else if (V.type == NodeType::UNION_NODE) {
                for (auto child = V.first_child; child != NetworKit::none;
                        child = cotree.getNode(child).next_sibling) {
                    subgraph_clique_size[v] = std::max(
                        subgraph_clique_size[v], subgraph_clique_size[child]);
                }
            } else {
                for (auto child = V.first_child; child != NetworKit::none;
                        child = cotree.getNode(child).next_sibling) {
                    subgraph_clique_size[v] += subgraph_clique_size[child];
                }
            }
        }
    }
}

void CographMaxClique::add_to_set() {
    while (!st.empty()) {
        NetworKit::node v = st.top();
        st.pop();
        Conode& V = cotree.getNode(v);
        if (V.type == NodeType::LEAF) {
            max_clique.push_back(V.number);
        } else if (V.type == NodeType::UNION_NODE) {
            NetworKit::node best = NetworKit::none;
            for (auto child = V.first_child; child != NetworKit::none;
                    child = cotree.getNode(child).next_sibling) {
                if (best == NetworKit::none
                        || subgraph_clique_size[child] > subgraph_clique_size[best]) {
                    best = child;
                }
            }
            if (best != NetworKit::none) {
                st.push(best);
            }
        } else {
            for (auto child = V.first_child; child != NetworKit::none;
                    child = cotree.getNode(child).next_sibling) {
                st.push(child);
            }
        }
    }
}

void CographMaxClique::run() {
    max_clique.clear();
    if (graph->numberOfNodes() == 0) {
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

} /* namespace Koala */
