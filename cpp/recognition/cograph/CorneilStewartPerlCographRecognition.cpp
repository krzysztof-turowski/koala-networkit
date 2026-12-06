/*
 * CorneilStewartPerlCographRecognition.cpp
 *
 *  Created on: 06.03.2024
 *      Author: fixikmila
 */

#include <utility>
#include <vector>

#include "recognition/CographRecognition.hpp"

namespace Koala {

struct CorneilStewartPerlCographRecognition::InsertionState {
    explicit InsertionState(const NetworKit::Graph &G)
        : leaves(G.upperNodeIdBound()), marked(2 * G.numberOfNodes()),
          full(marked.size()), last_full(marked.size()) { }

    std::vector<NetworKit::node> leaves;
    std::vector<bool> marked;
    std::vector<NetworKit::count> full;
    std::vector<NetworKit::node> last_full;
};

void CorneilStewartPerlCographRecognition::initialize_cotree(
    InsertionState &state, NetworKit::node u, NetworKit::node v, bool adjacent) {
    // At most n leaves, n-1 branching nodes, and one unary root.
    cotree.reserve(state.marked.size());
    auto root = cotree.add(NodeType::COMPLEMENT_NODE);
    cotree.setRoot(root);
    auto parent = root;
    if (!adjacent) {
        parent = cotree.add(NodeType::UNION_NODE);
        cotree.addChild(root, parent);
    }
    cotree.addChild(parent, add_leaf(state, u));
    cotree.addChild(parent, add_leaf(state, v));
}

bool CorneilStewartPerlCographRecognition::insert(
    InsertionState &state, NetworKit::node x, const std::vector<NetworKit::node> &neighbors) {
    auto root = cotree.getRoot();
    if (neighbors.empty()) {
        auto leaf = add_leaf(state, x);
        if (cotree.getNode(root).size == 1) {
            cotree.addChild(cotree.getNode(root).first_child, leaf);
        } else {
            auto new_root = cotree.add(NodeType::COMPLEMENT_NODE);
            auto group = cotree.add(NodeType::UNION_NODE);
            cotree.setRoot(new_root);
            cotree.addChild(new_root, group);
            cotree.addChild(group, root);
            cotree.addChild(group, leaf);
        }
        return true;
    }

    auto touched = mark(state, neighbors);
    if (state.full[root] == cotree.getNode(root).size) {
        cotree.addChild(root, add_leaf(state, x));
    } else {
        auto lowest = find_lowest(state, touched);
        if (lowest == NetworKit::none) {
            return false;
        }
        attach(state, lowest, add_leaf(state, x));
    }
    for (auto p : touched) {
        state.full[p] = 0;
    }
    return true;
}

NetworKit::node CorneilStewartPerlCographRecognition::add_leaf(
    InsertionState &state, NetworKit::node x) {
    state.leaves[x] = cotree.add(NodeType::LEAF, x);
    return state.leaves[x];
}

std::vector<NetworKit::node> CorneilStewartPerlCographRecognition::mark(
    InsertionState &state, const std::vector<NetworKit::node> &neighbors) {
    auto root = cotree.getRoot();
    // MARK, section 3.1. Completed children occupy a prefix of each
    // sibling list. Percolate a node exactly when its last child completes.
    std::vector<NetworKit::node> touched;
    for (auto y : neighbors) {
        auto v = state.leaves[y];
        while (v != root) {
            auto p = cotree.getNode(v).parent;
            cotree.moveChildToFront(p, v);
            if (state.full[p]++ == 0) {
                state.last_full[p] = v;
                touched.push_back(p);
            }
            if (state.full[p] < cotree.getNode(p).size) {
                break;
            }
            v = p;
        }
    }
    return touched;
}

NetworKit::node CorneilStewartPerlCographRecognition::find_lowest(
    InsertionState &state, const std::vector<NetworKit::node> &touched) {
    // FIND-LOWEST, pp. 931-932. Keep md in full even after unmarking:
    // step 2.5 still needs the A/B boundary of the lowest marked node.
    auto root = cotree.getRoot();
    for (auto p : touched) {
        state.marked[p] = state.full[p] < cotree.getNode(p).size;
    }
    if (cotree.getNode(root).size == 1) {
        state.marked[root] = true;
    }
    if (!state.marked[root]) {
        return NetworKit::none;
    }
    state.marked[root] = false;
    auto w = root;
    bool exceptional = state.full[root] != cotree.getNode(root).size - 1;
    for (auto u : touched) {
        if (!state.marked[u]) {
            continue;
        }
        if (exceptional) {
            return NetworKit::none;
        }
        state.marked[u] = false;
        auto t = cotree.getNode(u).parent;
        if (cotree.getNode(u).type == NodeType::COMPLEMENT_NODE) {
            if (state.marked[t]) {
                return NetworKit::none;
            }
            exceptional = state.full[u] != cotree.getNode(u).size - 1;
            t = cotree.getNode(t).parent;
        } else {
            exceptional = true;
        }
        // Each proper join consumed on the u-w path is unmarked once.
        while (t != w) {
            if (t == root || !state.marked[t] || state.full[t] != cotree.getNode(t).size - 1) {
                return NetworKit::none;
            }
            auto parent = cotree.getNode(t).parent;
            if (state.marked[parent]) {
                return NetworKit::none;
            }
            state.marked[t] = false;
            t = cotree.getNode(parent).parent;
        }
        w = u;
    }
    return w;
}

void CorneilStewartPerlCographRecognition::attach(
    const InsertionState &state, NetworKit::node u, NetworKit::node leaf) {
    // Step 2.5. At a union group A (the completed prefix), at a join
    // group B (the rest). Only A may be walked, including when B is large.
    bool join = cotree.getNode(u).type == NodeType::COMPLEMENT_NODE;
    auto opposite = join ? NodeType::UNION_NODE : NodeType::COMPLEMENT_NODE;
    auto count = join ? cotree.getNode(u).size - state.full[u] : state.full[u];
    if (count == 1) {
        auto child = join ? cotree.getNode(state.last_full[u]).next_sibling
                          : cotree.getNode(u).first_child;
        if (cotree.getNode(child).type == NodeType::LEAF) {
            auto group = cotree.add(opposite);
            cotree.replaceChild(u, child, group);
            cotree.addChild(group, child);
            child = group;
        }
        cotree.addChild(child, leaf);
        return;
    }
    auto group = cotree.add(cotree.getNode(u).type);
    for (NetworKit::count i = 0; i < state.full[u]; ++i) {
        cotree.addChild(group, cotree.getNode(u).first_child);
    }
    if (join) {
        auto parent = cotree.getNode(u).parent;
        if (parent == NetworKit::none) {
            cotree.setRoot(group);
        } else {
            cotree.replaceChild(parent, u, group);
        }
        std::swap(u, group);
    }
    auto middle = cotree.add(opposite);
    cotree.addChild(u, middle);
    cotree.addChild(middle, group);
    cotree.addChild(middle, leaf);
}

void CorneilStewartPerlCographRecognition::run() {
    hasRun = false;
    cotree.clear();
    bool accepted = true;
    if (graph.numberOfNodes() == 1) {
        cotree.setRoot(cotree.add(NodeType::LEAF, *graph.nodeRange().begin()));
    } else if (graph.numberOfNodes() >= 2) {
        // Materialize the live order and earlier neighbors in preprocessing.
        // Each insertion then costs O(1 + deg_prefix(x)), even with gaps in IDs.
        std::vector<NetworKit::node> order;
        order.reserve(graph.numberOfNodes());
        std::vector<std::vector<NetworKit::node>> earlier(graph.upperNodeIdBound());
        for (auto v : graph.nodeRange()) {
            order.push_back(v);
            for (auto u : graph.neighborRange(v)) {
                if (u < v) {
                    earlier[v].push_back(u);
                }
            }
        }
        InsertionState state(graph);
        initialize_cotree(state, order[0], order[1], !earlier[order[1]].empty());
        for (size_t i = 2; i < order.size(); ++i) {
            auto x = order[i];
            if (!insert(state, x, earlier[x])) {
                accepted = false;
                break;
            }
        }
    }
    cotree.prepared = true;
    is_cograph = accepted ? State::COGRAPH : State::NOT_COGRAPH;
    hasRun = true;
}

const Cotree &CorneilStewartPerlCographRecognition::getAcceptedPrefixCotree() const {
    assureFinished();
    return cotree;
}

} /* namespace Koala */
