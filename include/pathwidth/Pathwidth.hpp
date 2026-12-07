#pragma once

#include <networkit/base/Algorithm.hpp>
#include <networkit/graph/AdjListGraph.hpp>

namespace Koala {
/** Base class for algorithms that compute the pathwidth of a graph. */
class Pathwidth : public NetworKit::Algorithm {
 public:
    /** Borrow the input graph for the lifetime of the algorithm. */
    explicit Pathwidth(const NetworKit::Graph &graph);

    /** Prevent borrowing a temporary graph. */
    explicit Pathwidth(const NetworKit::Graph&&) = delete;

    /** Compute the pathwidth of the input graph. */
    virtual void run() = 0;

    /** Return the width computed by run(). */
    NetworKit::count getPathwidthSize();

 protected:
    NetworKit::count width = 0;
    const NetworKit::Graph& graph;
};

} /* namespace Koala */
