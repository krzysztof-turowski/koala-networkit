#include "decomposition/Pathwidth.hpp"

namespace Koala {

Pathwidth::Pathwidth(const NetworKit::Graph &graph) : graph(graph) {}

NetworKit::count Pathwidth::getPathwidthSize() {
    assureFinished();
    return width;
}

} /* namespace Koala */
