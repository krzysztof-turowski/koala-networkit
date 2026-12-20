#pragma once

#include <cstddef>
#include <functional>
#include <vector>

#include <networkit/graph/AdjListGraph.hpp>

namespace Koala {

// Local endpoints change on contraction. The immutable ID indexes the outer edge
// list, independently of whether the NetworKit graph has (possibly sparse) IDs.
struct MstEdge {
    NetworKit::node u, v;
    NetworKit::edgeid id;
    NetworKit::edgeweight weight;

    bool operator<(const MstEdge &other) const {
        return weight == other.weight ? id < other.id : weight < other.weight;
    }
};

struct MstMinor {
    NetworKit::count n = 0;
    std::vector<MstEdge> edges;

    void simplify();
    void drop_isolates();
    std::vector<NetworKit::index> choices() const;
    MstMinor selected_edges(const std::vector<NetworKit::index> &choice) const;
    void contract(const std::vector<NetworKit::node> &label, NetworKit::count size);
    void boruvka(std::vector<NetworKit::edgeid> &forest);
};

struct MstComponents {
    explicit MstComponents(const MstMinor &G);
    std::vector<NetworKit::node> label, local;
    std::vector<NetworKit::count> size;
    std::vector<MstMinor> split(const MstMinor &G) const;
};

struct MstInput {
    explicit MstInput(const NetworKit::Graph &G);
    std::vector<NetworKit::node> vertex;
    MstMinor original;

    void write(NetworKit::Graph &tree, const std::vector<NetworKit::edgeid> &ids) const;
    std::vector<NetworKit::edgeid> kkt() const;
    std::vector<NetworKit::edgeid> kkt(const std::function<bool()> &heads) const;
    std::vector<NetworKit::edgeid> chazelle() const;
};

// Hagerup §§2-4. Depth masks fit in a word on a full branching tree.
std::size_t mst_down(std::size_t A, std::size_t B);
std::vector<std::size_t> mst_medians(std::size_t height);

// Queries have distinct endpoints. Return one maximum ID per query, or none
// across different trees.
std::vector<NetworKit::edgeid> mst_path_maxima(
    const MstMinor &forest, const std::vector<MstEdge> &queries);

// Exact integer branch of CRT. Check representability before returning.
NetworKit::edgeweight mst_exact_weight(
    const MstMinor &G, const std::vector<NetworKit::edgeid> &ids, float eps);

// One trial from Fig. 1 with an injectable coin for exact expectation tests.
long double mst_local_beta(
    const NetworKit::Graph &G, NetworKit::node root, unsigned int threshold,
    NetworKit::count cap, NetworKit::count cutoff, const std::function<bool()> &heads);

// Step 3 returns the local problems and the IDs needed for steps 4 and 5.
// Keeping these boundaries visible also permits tests on G0 without first
// constructing an exponentially larger graph for the initial contractions.
struct MstHierarchy {
    std::vector<MstMinor> minors;
    std::vector<NetworKit::edgeid> bridges, bad;
};

class MstChazelle {
    NetworKit::count limit, cap;
    std::vector<std::vector<NetworKit::count>> S;
    std::vector<bool> marked;

    NetworKit::count cube(NetworKit::count x) const;
    void msf(MstMinor G, NetworKit::count t, std::vector<NetworKit::edgeid> &result);

 public:
    static constexpr NetworKit::count c = 16;
    MstChazelle(NetworKit::count n, NetworKit::count m);
    NetworKit::count initial_t() const { return S.size() - 1; }
    NetworKit::count target(NetworKit::count t, NetworKit::count h) const;
    MstHierarchy hierarchy(
        const MstMinor &G, NetworKit::count t, bool verify = false) const;
    void refine(
        MstMinor G, MstHierarchy parts, NetworKit::count t,
        std::vector<NetworKit::edgeid> &result);
    std::vector<NetworKit::edgeid> solve(MstMinor G);
};

}  // namespace Koala
