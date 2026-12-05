#include "dominating_set/BodlaenderDominatingSet.hpp"

#include "dominating_set/BodlaenderFixedTreewidthDominatingSet.hpp"
#include "dominating_set/BodlaenderPlanarGraphDominatingSet.hpp"

namespace Koala {

void BodlaenderDominatingSet::prepare(const NetworKit::Graph &G) {
    if (!required.empty() && required.size() < G.upperNodeIdBound())
        throw std::invalid_argument("Incomplete ECC domination mask");
    cardinality.prepare(G);
    domains.assign(G.upperNodeIdBound(), {});
    for (auto v : G.nodeRange()) {
        auto &labels = domains[v];
        bool optional = !required.empty() && !required[v];
        if (!optional || !cardinality.isolated(v)) labels.push_back(v);
        for (auto u : G.neighborRange(v))
            if (v != u) labels.push_back(u);
        if (optional) labels.push_back(NetworKit::none);
    }
}

void BodlaenderFixedTreewidthDominatingSet::run() {
    hasRun = false;
    BodlaenderFixedTreewidthScheme<BodlaenderDominatingSet> solver;
    dominating_set = solver.solve(*graph, decomposition);
    hasRun = true;
}

void BodlaenderPlanarGraphDominatingSet::run() {
    hasRun = false;
    dominating_set = solve();
    hasRun = true;
}
}  // namespace Koala
