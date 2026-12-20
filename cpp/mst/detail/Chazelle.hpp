#pragma once

#include <vector>

#include "./MstGraph.hpp"

namespace Koala {

// Step 3 returns the local problems and the IDs needed for steps 4 and 5.
// Keeping these boundaries visible also permits tests on G0 without first
// constructing an exponentially larger graph for the initial contractions.
struct MstHierarchy {
    std::vector<MstMinor> minors;
    std::vector<NetworKit::edgeid> bridges, bad;
};

class MstChazelle {
    static constexpr NetworKit::count c = 16;
    NetworKit::count limit, cap;
    std::vector<std::vector<NetworKit::count>> S;
    std::vector<bool> marked;

    NetworKit::count cube(NetworKit::count x) const;
    void msf(MstMinor G, NetworKit::count t, std::vector<NetworKit::edgeid> &result);

 public:
    MstChazelle(NetworKit::count n, NetworKit::count m);
    NetworKit::count initial_t() const { return S.size() - 1; }
    NetworKit::count target(NetworKit::count t, NetworKit::count h) const;
    MstHierarchy hierarchy(const MstMinor &G, NetworKit::count t) const;
    void refine(
        MstMinor G, MstHierarchy parts, NetworKit::count t,
        std::vector<NetworKit::edgeid> &result);
    std::vector<NetworKit::edgeid> solve(MstMinor G);
};

}  // namespace Koala
