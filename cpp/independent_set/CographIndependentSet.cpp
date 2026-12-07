#include "independent_set/CographIndependentSet.hpp"

#include <algorithm>

namespace Koala {

void CographIndependentSet::run() {
    hasRun = false;
    independentSet.clear();
    if (graph.numberOfNodes() == 0) {
        hasRun = true;
        return;
    }
    independent_set_size.assign(cotree.upperNodeIdBound(), 0);
    st.push(cotree.getRoot());
    used.assign(cotree.upperNodeIdBound(), false);
    recurse_run();
    st.push(cotree.getRoot());
    add_to_set();
    hasRun = true;
}

void CographIndependentSet::recurse_run() {
    while (!st.empty()) {
        NetworKit::node v = st.top();
        const Conode& node = cotree.getNode(v);
        if (used[v] == false) {
            used[v] = true;
            cotree.forChildren(v, [&](auto child) { st.push(child); });
        } else {
            st.pop();
            if (node.type == NodeType::LEAF) {
                independent_set_size[v] = 1;
            } else if (node.type == NodeType::COMPLEMENT_NODE) {
                cotree.forChildren(
                    v, [&](auto child) {
                        independent_set_size[v] =
                            std::max(independent_set_size[v], independent_set_size[child]);
                    });
            } else {
                cotree.forChildren(
                    v, [&](auto child) { independent_set_size[v] += independent_set_size[child]; });
            }
        }
    }
}

void CographIndependentSet::add_to_set() {
    while (!st.empty()) {
        NetworKit::node v = st.top();
        const Conode& node = cotree.getNode(v);
        st.pop();
        if (node.type == NodeType::LEAF) {
            independentSet.push_back(node.number);
        } else if (node.type == NodeType::COMPLEMENT_NODE) {
            NetworKit::node best = NetworKit::none;
            cotree.forChildren(
                v, [&](auto child) {
                    if (best == NetworKit::none ||
                        independent_set_size[child] > independent_set_size[best]) {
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
