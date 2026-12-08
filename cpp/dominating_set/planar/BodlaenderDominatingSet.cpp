#include "dominating_set/planar/BodlaenderDominatingSet.hpp"

#include "dominating_set/FixedTreewidthDominatingSet.hpp"
#include "techniques/bodlaender/BodlaenderFixedTreewidthScheme.hpp"

namespace Koala {

BakerLayerLayout BodlaenderDominatingSet::getLayerLayout(double epsilon, NetworKit::count n) {
    const auto k = BakerLayerLayout::parameter(epsilon, n, 2);
    return {k, k, 1, 1, k % 2 == 0 ? 2u : 1u};
}

void BodlaenderDominatingSet::prepare(const NetworKit::Graph &graph) {
    if (!required.empty() && required.size() < graph.upperNodeIdBound())
        throw std::invalid_argument("Incomplete ECC domination mask");
    cardinality.prepare(graph);
    domains.assign(graph.upperNodeIdBound(), {});
    for (auto v : graph.nodeRange()) {
        auto& labels = domains[v];
        bool optional = !required.empty() && !required[v];
        if (!optional || !cardinality.isolated(v)) labels.push_back(v);
        for (auto u : graph.neighborRange(v))
            if (v != u) labels.push_back(u);
        if (optional) labels.push_back(NetworKit::none);
    }
}

void BodlaenderFixedTreewidthDominatingSet::run() {
    hasRun = false;
    BodlaenderFixedTreewidthScheme<BodlaenderDominatingSet> solver;
    dominating_set = solver.solve(graph, decomposition);
    hasRun = true;
}

}  // namespace Koala
