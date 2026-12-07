#pragma once

#include <stack>
#include <vector>

#include "independent_set/IndependentSet.hpp"
#include "structures/Cotree.hpp"

namespace Koala {

/** Find a maximum independent set by evaluating the joins and unions of a cotree. */
class CographIndependentSet final : public IndependentSet {
 public:
    /**
     * Use the supplied cotree representing the graph.
     * @param graph Input graph, which must outlive the algorithm.
     * @param cotree Cotree that must outlive the algorithm.
     */
    CographIndependentSet(const NetworKit::Graph &graph, const Cotree &cotree)
        : IndependentSet(graph), cotree(cotree) {}

    /** Prevent borrowing a temporary graph. */
    CographIndependentSet(const NetworKit::Graph&&, const Cotree&) = delete;

    /** Prevent borrowing a temporary cotree. */
    CographIndependentSet(const NetworKit::Graph&, const Cotree&&) = delete;

    /** Compute a maximum independent set from the cotree. */
    void run() override;

 private:
    void recurse_run();

    void add_to_set();

    const Cotree& cotree;

    std::vector<NetworKit::count> independent_set_size;

    std::vector<bool> used;

    std::stack<NetworKit::node> st;
};

} /* namespace Koala */
