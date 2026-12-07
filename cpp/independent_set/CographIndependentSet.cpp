#include <algorithm>

#include <graph/GraphTools.hpp>
#include <independent_set/CographIndependentSet.hpp>

namespace Koala {

void CographIndependentSet::recurse_run() {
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
                independent_set_size[v] = 1;
            } else if (V.type == NodeType::COMPLEMENT_NODE) {
                for (auto child = V.first_child; child != NetworKit::none;
                        child = cotree.getNode(child).next_sibling) {
                    independent_set_size[v] = std::max(
                        independent_set_size[v], independent_set_size[child]);
                }
            } else {
                for (auto child = V.first_child; child != NetworKit::none;
                        child = cotree.getNode(child).next_sibling) {
                    independent_set_size[v] += independent_set_size[child];
                }
            }
        }
    }
}

void CographIndependentSet::add_to_set() {
    while (!st.empty()) {
        NetworKit::node v = st.top();
        Conode& V = cotree.getNode(v);
        st.pop();
        if (V.type == NodeType::LEAF) {
            independentSet.push_back(V.number);
        } else if (V.type == NodeType::COMPLEMENT_NODE) {
            NetworKit::node best = NetworKit::none;
            for (auto child = V.first_child; child != NetworKit::none;
                    child = cotree.getNode(child).next_sibling) {
                if (best == NetworKit::none
                        || independent_set_size[child] > independent_set_size[best]) {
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

void CographIndependentSet::run() {
    independentSet.clear();
    if (graph->numberOfNodes() == 0) {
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

} /* namespace Koala */
