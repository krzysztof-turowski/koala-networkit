#include "decomposition/CographPathwidth.hpp"

#include <algorithm>
#include <vector>

namespace Koala {

void CographPathwidth::run() {
    hasRun = false;
    if (graph.numberOfNodes() == 0) {
        width = 0;
        hasRun = true;
        return;
    }

    auto root = cotree.getRoot();
    std::vector<NetworKit::node> order{root};
    for (size_t i = 0; i < order.size(); ++i) {
        cotree.forChildren(order[i], [&](auto child) { order.push_back(child); });
    }

    struct Subgraph {
        NetworKit::count size = 0;
        NetworKit::count width = 0;
    };
    std::vector<Subgraph> subgraphs(cotree.upperNodeIdBound());
    for (size_t i = order.size(); i-- > 0;) {
        const auto& node = cotree.getNode(order[i]);
        auto& result = subgraphs[order[i]];
        if (node.type == NodeType::LEAF) {
            result.size = 1;
            continue;
        }

        // Fold the children using the binary recurrence of Bodlaender and Möhring (section 4).
        // At a join, all vertices of one operand can share every bag of the other.
        cotree.forChildren(
            order[i], [&](auto child) {
                const auto& part = subgraphs[child];
                if (node.type == NodeType::UNION_NODE) {
                    result.width = std::max(result.width, part.width);
                } else {
                    result.width = std::min(result.width + part.size, part.width + result.size);
                }
                result.size += part.size;
            });
    }
    width = subgraphs[root].width;
    hasRun = true;
}

} /* namespace Koala */
