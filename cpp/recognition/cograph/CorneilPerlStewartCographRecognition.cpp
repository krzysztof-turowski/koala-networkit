/*
 * CorneilPerlStewartCographRecognition.cpp
 *
 *  Created on: 06.03.2024
 *      Author: fixikmila
 */

#include <utility>
#include <vector>

#include "recognition/CographRecognition.hpp"

namespace Koala {

void CorneilPerlStewartCographRecognition::initialize_cotree(
    NetworKit::node v_1, NetworKit::node v_2, bool adjacent) {
    // At most n leaves, n-1 branching nodes, and one unary root.
    leaves.resize(graph.upperNodeIdBound());
    marked.assign(2 * graph.numberOfNodes(), false);
    full.assign(marked.size(), 0);
    last_full.resize(marked.size());
    cotree.reserve(marked.size());
    auto R = cotree.add(NodeType::COMPLEMENT_NODE);
    cotree.setRoot(R);
    auto parent = R;
    if (!adjacent) {
        parent = cotree.add(NodeType::UNION_NODE);
        cotree.addChild(R, parent);
    }
    cotree.addChild(parent, add_leaf(v_1));
    cotree.addChild(parent, add_leaf(v_2));
}

bool CorneilPerlStewartCographRecognition::insert(
    NetworKit::node x, const std::vector<NetworKit::node> &neighbors) {
    auto R = cotree.getRoot();
    if (neighbors.empty()) {
        auto leaf = add_leaf(x);
        if (cotree.getNode(R).size == 1) {
            cotree.addChild(cotree.getNode(R).first_child, leaf);
        } else {
            auto new_root = cotree.add(NodeType::COMPLEMENT_NODE);
            auto group = cotree.add(NodeType::UNION_NODE);
            cotree.setRoot(new_root);
            cotree.addChild(new_root, group);
            cotree.addChild(group, R);
            cotree.addChild(group, leaf);
        }
        return true;
    }

    auto touched = mark(neighbors);
    if (full[R] == cotree.getNode(R).size) {
        cotree.addChild(R, add_leaf(x));
    } else {
        auto u = find_lowest(touched);
        if (u == NetworKit::none) {
            return false;
        }
        attach(u, add_leaf(x));
    }
    for (auto p : touched) {
        full[p] = 0;
    }
    return true;
}

NetworKit::node CorneilPerlStewartCographRecognition::add_leaf(NetworKit::node x) {
    leaves[x] = cotree.add(NodeType::LEAF, x);
    return leaves[x];
}

std::vector<NetworKit::node> CorneilPerlStewartCographRecognition::mark(
    const std::vector<NetworKit::node> &neighbors) {
    auto R = cotree.getRoot();
    // MARK, section 3.1. Completed children occupy a prefix of each
    // sibling list. Percolate a node exactly when its last child completes.
    std::vector<NetworKit::node> touched;
    for (auto y : neighbors) {
        auto u = leaves[y];
        while (u != R) {
            auto w = cotree.getNode(u).parent;
            cotree.moveChildToFront(w, u);
            if (full[w]++ == 0) {
                last_full[w] = u;
                touched.push_back(w);
            }
            if (full[w] < cotree.getNode(w).size) {
                break;
            }
            u = w;
        }
    }
    return touched;
}

NetworKit::node CorneilPerlStewartCographRecognition::find_lowest(
    const std::vector<NetworKit::node> &touched) {
    // FIND-LOWEST, pp. 931-932. Keep md in full even after unmarking:
    // step 2.5 still needs the A/B boundary of the lowest marked node.
    auto R = cotree.getRoot();
    for (auto p : touched) {
        marked[p] = full[p] < cotree.getNode(p).size;
    }
    if (cotree.getNode(R).size == 1) {
        marked[R] = true;
    }
    if (!marked[R]) {
        return NetworKit::none;
    }
    marked[R] = false;
    auto w = R;
    bool exceptional = full[R] != cotree.getNode(R).size - 1;
    for (auto u : touched) {
        if (!marked[u]) {
            continue;
        }
        if (exceptional) {
            return NetworKit::none;
        }
        marked[u] = false;
        auto t = cotree.getNode(u).parent;
        if (cotree.getNode(u).type == NodeType::COMPLEMENT_NODE) {
            if (marked[t]) {
                return NetworKit::none;
            }
            exceptional = full[u] != cotree.getNode(u).size - 1;
            t = cotree.getNode(t).parent;
        } else {
            exceptional = true;
        }
        // Each proper join consumed on the u-w path is unmarked once.
        while (t != w) {
            if (t == R || !marked[t] || full[t] != cotree.getNode(t).size - 1) {
                return NetworKit::none;
            }
            auto parent = cotree.getNode(t).parent;
            if (marked[parent]) {
                return NetworKit::none;
            }
            marked[t] = false;
            t = cotree.getNode(parent).parent;
        }
        w = u;
    }
    return w;
}

void CorneilPerlStewartCographRecognition::attach(
    NetworKit::node u, NetworKit::node leaf) {
    // Step 2.5. At a union group A (the completed prefix), at a join
    // group B (the rest). Only A may be walked, including when B is large.
    bool join = cotree.getNode(u).type == NodeType::COMPLEMENT_NODE;
    auto opposite = join ? NodeType::UNION_NODE : NodeType::COMPLEMENT_NODE;
    auto count = join ? cotree.getNode(u).size - full[u] : full[u];
    if (count == 1) {
        auto child = join ? cotree.getNode(last_full[u]).next_sibling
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
    for (NetworKit::count i = 0; i < full[u]; ++i) {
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

void CorneilPerlStewartCographRecognition::run() {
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
        initialize_cotree(order[0], order[1], !earlier[order[1]].empty());
        for (size_t i = 2; i < order.size(); ++i) {
            auto x = order[i];
            if (!insert(x, earlier[x])) {
                accepted = false;
                break;
            }
        }
    }
    cotree.prepared = true;
    is_cograph = accepted ? State::COGRAPH : State::NOT_COGRAPH;
    hasRun = true;
}

const Cotree &CorneilPerlStewartCographRecognition::getAcceptedPrefixCotree() const {
    assureFinished();
    return cotree;
}

} /* namespace Koala */
