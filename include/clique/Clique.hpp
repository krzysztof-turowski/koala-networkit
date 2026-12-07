#pragma once

#include <vector>

#include <networkit/base/Algorithm.hpp>
#include <networkit/graph/AdjListGraph.hpp>

namespace Koala {
/** Base class for algorithms that find a maximum clique. */
class MaxClique : public NetworKit::Algorithm {
 public:
    /** Borrow the input graph for the lifetime of the algorithm. */
    explicit MaxClique(const NetworKit::Graph &graph);

    /** Prevent borrowing a temporary graph. */
    explicit MaxClique(const NetworKit::Graph&&) = delete;

    /** Compute a maximum clique of the input graph. */
    virtual void run() = 0;

    /** Return the vertices in the maximum clique after run(). */
    std::vector<NetworKit::node>& getMaxClique();

    /** Assert that every pair of distinct result vertices is adjacent. */
    void check() const;

 protected:
    std::vector<NetworKit::node> max_clique;
    const NetworKit::Graph& graph;
};

} /* namespace Koala */
