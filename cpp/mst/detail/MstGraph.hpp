#pragma once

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
    std::vector<NetworKit::edgeid> choices() const;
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
    std::vector<NetworKit::edgeid> chazelle() const;
};

// One maximum ID per query in input order, or none across different trees.
std::vector<NetworKit::edgeid> mst_path_maxima(
    const MstMinor &forest, const std::vector<MstEdge> &queries);

}  // namespace Koala
