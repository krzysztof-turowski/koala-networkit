#pragma once

#include <stack>
#include <vector>

#include "clique/Clique.hpp"
#include "structures/Cotree.hpp"

namespace Koala {

/** Find a maximum clique by evaluating the joins and unions of a cotree. */
class CographMaxClique final : public MaxClique {
 public:
    /**
     * Use the supplied cotree representing the graph.
     * @param graph Input graph, which must outlive the algorithm.
     * @param cotree Cotree that must outlive the algorithm.
     */
    CographMaxClique(const NetworKit::Graph &graph, const Cotree &cotree)
        : MaxClique(graph), cotree(cotree) {}

    /** Prevent borrowing a temporary graph. */
    CographMaxClique(const NetworKit::Graph&&, const Cotree&) = delete;

    /** Prevent borrowing a temporary cotree. */
    CographMaxClique(const NetworKit::Graph&, const Cotree&&) = delete;

    /** Compute a maximum clique from the cotree. */
    void run() override;

 private:
    void recurse_run();

    void add_to_set();

    const Cotree& cotree;

    std::vector<NetworKit::count> subgraph_clique_size;

    std::vector<bool> used;

    std::stack<NetworKit::node> st;
};

} /* namespace Koala */
