#pragma once

#include <algorithm>
#include <cstddef>
#include <limits>
#include <optional>
#include <stdexcept>
#include <utility>
#include <vector>

#include <networkit/graph/AdjListGraph.hpp>

namespace Koala {

enum class BakerFakeEdgeType { BRIDGE_COPY, CONNECTIVITY, TRIANGULATION };
struct BakerFakeEdge {
    NetworKit::node u, v;
    BakerFakeEdgeType type;
};

enum class BakerFaceTreeVertexType { FACE, EXTERIOR_EDGE, SINGLETON };
/** One occurrence per layer on either side, innermost first (B1–B3). */
struct BakerSliceBoundary {
    std::vector<NetworKit::node> left, right;
    std::size_t size() const { return left.size() + right.size(); }
    NetworKit::node operator[](std::size_t i) const {
        return i < left.size() ? left[i] : right[i - left.size()];
    }
};

/** Ordered face-tree vertex. LB and RB index cuts between the enclosing face's children. */
struct BakerFaceTreeVertex {
    BakerFaceTreeVertexType type = BakerFaceTreeVertexType::FACE;
    NetworKit::node labelLeft = NetworKit::none, labelRight = NetworKit::none;
    std::optional<std::size_t> parent;
    std::vector<std::size_t> children;
    std::optional<std::size_t> enclosedTree;
    std::size_t leftBoundaryIndex = 0, rightBoundaryIndex = 0, middleBoundaryIndex = 0;
    BakerSliceBoundary boundary;
    bool originalLabelEdge = false;
};

struct BakerFaceTree {
    NetworKit::count level = 0;
    std::vector<NetworKit::node> component;
    std::vector<BakerFaceTreeVertex> vertices;
    std::vector<std::size_t> leaves;
    std::size_t root = 0;
    std::optional<std::size_t> enclosingTree, enclosingVertex;
};

struct BakerOperationStatistics {
    std::size_t recursiveCalls = 0, adjustCalls = 0, mergeCalls = 0, contractCalls = 0;
    std::size_t createCalls = 0, extendCalls = 0, tableEntries = 0, mergeTransitions = 0;
    std::size_t maximumTableEntries = 0, maximumMergeTransitions = 0;
};

/** Cyclic neighbor order at each input ID, excluding self-loops. */
struct BakerPlaneEmbedding {
    std::vector<std::vector<NetworKit::node>> rotation;
};

struct BakerForest {
    BakerForest() = default;
    explicit BakerForest(std::vector<NetworKit::count> layer_numbers)
        : levels(std::move(layer_numbers)),
          depth(levels.empty() ? 0 : *std::max_element(levels.begin(), levels.end())) {}

    std::vector<BakerFaceTree> trees;
    std::vector<std::size_t> roots;
    std::vector<NetworKit::count> levels;
    BakerPlaneEmbedding embedding;
    std::vector<BakerFakeEdge> fakeEdges;
    BakerOperationStatistics statistics;

    NetworKit::count outerplanarity() const { return depth; }
    std::size_t width() const;
    bool hasTwoKBoundaryBound() const;

 private:
    NetworKit::count depth = 0;
};

/** Build the ordered face trees, bridge copies, interlevel triangulations, and slice boundaries. */
BakerForest buildBakerForest(const NetworKit::Graph &graph);
/** Select the exterior by its vertex set in each connected component. */
BakerForest buildBakerForest(
    const NetworKit::Graph &graph,
    const std::vector<NetworKit::node> &outer_face_vertices);
/** Restrict both the rotation system and the exterior face in each component. */
BakerForest buildBakerForest(
    const NetworKit::Graph &graph, const BakerPlaneEmbedding &embedding,
    const std::vector<NetworKit::node> &outer_face_vertices);

namespace BakerDetail {

// The shifting scheme only needs the level numbers and the unaugmented rotation.
BakerForest layer(const NetworKit::Graph &graph);

// Every simple planar subgraph has a vertex of degree at most five. Store
// an edge at its first peeled endpoint for bounded-cost membership queries.
class OriginalEdges {
 public:
    explicit OriginalEdges(const NetworKit::Graph &graph);
    bool hasEdge(NetworKit::node u, NetworKit::node v) const {
        if (u == v) return loops[u];
        auto contains = [](const auto &row, auto x) {
            return std::find(row.begin(), row.end(), x) != row.end();
        };
        return contains(later[u], v) || contains(later[v], u);
    }
    operator const NetworKit::Graph &() const { return graph; }

 private:
    const NetworKit::Graph &graph;
    std::vector<std::vector<NetworKit::node>> later;
    std::vector<bool> loops;
};

template <class Problem>
class SliceProgram {
    using Value = typename Problem::Value;
    using Solution = typename Problem::Solution;
    using States = std::vector<std::size_t>;
    using Side = std::vector<NetworKit::node>;
    static constexpr auto none = std::numeric_limits<std::size_t>::max();

    struct Entry {
        Value value;
        std::size_t first = 0, second = 0;
    };
    struct Table {
        BakerSliceBoundary boundary;
        std::size_t first, second;
        std::vector<Entry> entries;
    };

    const NetworKit::Graph &G;
    OriginalEdges edges;
    const Problem &problem;
    BakerForest &forest;
    BakerOperationStatistics &stats;
    std::vector<Table> tables;
    const std::size_t radix;

    std::size_t power(std::size_t exponent) const {
        std::size_t result = 1;
        while (exponent--) {
            if (radix == 0 || result > none / radix)
                throw std::length_error("Baker state index overflow");
            result *= radix;
        }
        return result;
    }

    std::size_t table(BakerSliceBoundary boundary, std::size_t a = none, std::size_t b = none) {
        const auto count = power(boundary.size());
        tables.push_back(
            {std::move(boundary), a, b,
             std::vector<Entry>(count, Entry{problem.infeasibleValue()})});
        stats.tableEntries += count;
        stats.maximumTableEntries = std::max(stats.maximumTableEntries, count);
        return tables.size() - 1;
    }

    std::size_t encode(const States &states) const {
        std::size_t key = 0;
        for (auto s : states) key = radix * key + s;
        return key;
    }

    States decode(std::size_t key, std::size_t length) const {
        States states(length);
        for (auto i = length; i > 0; --i) {
            states[i - 1] = key % radix;
            key /= radix;
        }
        return states;
    }

    void offer(Entry &entry, Value value, std::size_t a, std::size_t b = 0) {
        if (problem.better(value, entry.value)) entry = {value, a, b};
    }

    std::size_t create(NetworKit::node x, NetworKit::node y, const Side &cut) {
        ++stats.createCalls;
        BakerSliceBoundary boundary{{x}, {y}};
        for (auto v : cut) {
            boundary.left.push_back(v);
            boundary.right.push_back(v);
        }
        auto id = table(boundary);
        auto &entries = tables[id].entries;
        for (std::size_t i = 0; i < entries.size(); ++i) {
            auto value = problem.directValue(edges, boundary, decode(i, boundary.size()));
            if (value) entries[i].value = *value;
        }
        return id;
    }

    std::size_t adjust(std::size_t a) {
        ++stats.adjustCalls;
        auto id = table(tables[a].boundary, a);
        auto &out = tables[id];
        const auto &b = out.boundary;
        for (std::size_t i = 0; i < out.entries.size(); ++i) {
            auto s = decode(i, b.size());
            States in;
            auto x = b.left.front(), y = b.right.front();
            for (std::size_t t = 0; t < problem.adjustmentCount(); ++t) {
                if (!problem.adjustInputStates(edges, b, x, y, s, t, in)) continue;
                auto key = encode(in);
                auto value = tables[a].entries[key].value;
                if (!problem.isInfeasible(value))
                    offer(out.entries[i], problem.adjustValue(value, x, y, s), key);
            }
        }
        return id;
    }

    std::size_t extend(NetworKit::node x, std::size_t a) {
        ++stats.extendCalls;
        auto b = tables[a].boundary;
        b.left.insert(b.left.begin(), x);
        b.right.insert(b.right.begin(), x);
        auto id = table(b, a);
        for (std::size_t i = 0; i < tables[id].entries.size(); ++i) {
            auto s = decode(i, b.size());
            States in;
            if (!problem.extendInputStates(edges, x, tables[a].boundary, s, in)) continue;
            auto key = encode(in);
            auto value = tables[a].entries[key].value;
            if (!problem.isInfeasible(value))
                offer(tables[id].entries[i], problem.extendValue(value, x, s.front()), key);
        }
        return id;
    }

    std::size_t contract(std::size_t a, const BakerSliceBoundary &b) {
        ++stats.contractCalls;
        auto id = table(b, a);
        const auto &in = tables[a];
        auto h = in.boundary.left.size();
        for (std::size_t i = 0; i < in.entries.size(); ++i) {
            if (problem.isInfeasible(in.entries[i].value)) continue;
            auto s = decode(i, 2 * h);
            if (s[0] != s[h] || !problem.canContract(in.boundary.left[0], s[0])) continue;
            s.erase(s.begin() + h);
            s.erase(s.begin());
            offer(tables[id].entries[encode(s)], in.entries[i].value, i);
        }
        return id;
    }

    // Figure 13: enumerate one routing state per shared occurrence. The adapter
    // determines the two child states, including who supplies domination there.
    std::size_t merge(std::size_t a, std::size_t b) {
        ++stats.mergeCalls;
        auto id = table({tables[a].boundary.left, tables[b].boundary.right}, a, b);
        auto &out = tables[id];
        const auto &middle = tables[a].boundary.right;
        auto h = middle.size();
        const auto limit = power(3 * h);
        std::size_t examined = 0;
        const auto side = power(h);
        States shared(h);
        std::vector<Value> corrections;
        if constexpr (requires(Value v) { problem.mergeCorrectedValues(v, v, v); }) {
            corrections.reserve(side);
            for (std::size_t key = 0; key < side; ++key)
                corrections.push_back(
                    problem.mergeValue(
                        problem.identityValue(), problem.identityValue(), middle,
                        decode(key, h)));
        }
        // Build all three table addresses incrementally. Prefix enumeration
        // visits a geometric series of nodes, O(r^(3h)) even for variable h.
        auto enumerate = [&](
            auto &recurse, std::size_t j, std::size_t i1, std::size_t i2,
            std::size_t dst, std::size_t mid) -> void {
            if (j == h) {
                auto l = tables[a].entries[i1].value, r = tables[b].entries[i2].value;
                if (problem.isInfeasible(l) || problem.isInfeasible(r)) return;
                Value value;
                if constexpr (requires { problem.mergeCorrectedValues(l, r, l); })
                    value = problem.mergeCorrectedValues(l, r, corrections[mid]);
                else
                    value = problem.mergeValue(l, r, middle, shared);
                offer(out.entries[dst], value, i1, i2);
                return;
            }
            auto x = out.boundary.left[j], y = out.boundary.right[j];
            for (std::size_t l = 0; l < radix; ++l) {
                for (std::size_t m = 0; m < radix; ++m) {
                    for (std::size_t r = 0; r < radix; ++r) {
                        if (j + 1 == h) ++examined;
                        std::size_t ll, lm, rm, rr, ol, oright;
                        if (!problem.mergeInputStates(x, middle[j], y, l, m, r, ll, lm, rm, rr)
                            || !problem.canonicalMergeOutputStates(x, y, l, r, ol, oright))
                            continue;
                        // A certificate-routing code can differ from either child's
                        // membership state. Subtract the actual shared contribution.
                        shared[j] = lm;
                        recurse(
                            recurse, j + 1, radix * i1 + side * ll + lm,
                            radix * i2 + side * rm + rr, radix * dst + side * ol + oright,
                            radix * mid + lm);
                    }
                }
            }
        };
        enumerate(enumerate, 0, 0, 0, 0, 0);
        if (examined > limit) throw std::logic_error("Baker merge exceeded its state bound");
        stats.mergeTransitions += examined;
        stats.maximumMergeTransitions = std::max(stats.maximumMergeTransitions, examined);
        return id;
    }

    // Figure 13 as a postfix evaluation. Both stacks live on the heap because
    // even a level-one path can have a face tree of linear height.
    std::size_t slice(std::size_t root) {
        enum class Op { visit, create, merge, prepend, adjust, extend, contract };
        struct Task {
            Op op;
            std::size_t tree = 0, vertex = 0;
            NetworKit::node introduced = NetworKit::none;
        };
        std::vector<Task> tasks{{Op::visit, root, forest.trees[root].root}};
        std::vector<std::size_t> values;
        while (!tasks.empty()) {
            auto [op, tree, vertex, introduced] = tasks.back();
            tasks.pop_back();
            const auto &t = forest.trees[tree];
            const auto &v = t.vertices[vertex];
            switch (op) {
                case Op::merge:
                case Op::prepend: {
                    auto b = values.back();
                    values.pop_back();
                    auto a = values.back();
                    values.back() = op == Op::merge ? merge(a, b) : merge(b, a);
                    break;
                }
                case Op::adjust: values.back() = adjust(values.back()); break;
                case Op::extend: values.back() = extend(introduced, values.back()); break;
                case Op::contract: values.back() = contract(values.back(), v.boundary); break;
                case Op::create: {
                    Side cut;
                    if (t.enclosingTree) {
                        const auto &p = forest.trees[*t.enclosingTree].vertices;
                        const auto &children = p[*t.enclosingVertex].children;
                        auto j = v.middleBoundaryIndex;
                        cut = j == children.size() ? p[children.back()].boundary.right
                                                   : p[children[j]].boundary.left;
                    }
                    values.push_back(create(v.labelLeft, v.labelRight, cut));
                    break;
                }
                case Op::visit: {
                    ++stats.recursiveCalls;
                    if (v.enclosedTree) {
                        auto child = *v.enclosedTree;
                        tasks.push_back({Op::adjust});
                        tasks.push_back({Op::contract, tree, vertex});
                        tasks.push_back({Op::visit, child, forest.trees[child].root});
                    } else if (!v.children.empty()) {
                        tasks.push_back({Op::adjust});
                        for (auto i = v.children.size(); i-- > 0;) {
                            if (i) tasks.push_back({Op::merge});
                            tasks.push_back({Op::visit, tree, v.children[i]});
                        }
                    } else {
                        if (t.enclosingTree) {
                            auto parent = *t.enclosingTree;
                            const auto &children =
                                forest.trees[parent].vertices[*t.enclosingVertex].children;
                            for (auto j = v.rightBoundaryIndex; j > v.middleBoundaryIndex; --j) {
                                tasks.push_back({Op::merge});
                                tasks.push_back({Op::extend, tree, vertex, v.labelRight});
                                tasks.push_back({Op::visit, parent, children[j - 1]});
                            }
                            for (auto j = v.leftBoundaryIndex; j < v.middleBoundaryIndex; ++j) {
                                tasks.push_back({Op::prepend});
                                tasks.push_back({Op::extend, tree, vertex, v.labelLeft});
                                tasks.push_back({Op::visit, parent, children[j]});
                            }
                        }
                        tasks.push_back({Op::create, tree, vertex});
                    }
                    break;
                }
                default: throw std::logic_error("Unknown Baker table operation");
            }
        }
        return values.back();
    }

 public:
    SliceProgram(const NetworKit::Graph &graph, const Problem &p, BakerForest &f)
        : G(graph), edges(graph), problem(p), forest(f), stats(f.statistics),
          radix(p.stateCount()) {}

    Solution run() {
        Solution solution;
        std::vector<bool> selected(G.upperNodeIdBound());
        auto record = [&](NetworKit::node u, std::size_t state) {
            if constexpr (requires { problem.isSelectedState(state); }) {
                if (problem.isSelectedState(state)) selected[u] = true;
            } else {
                problem.appendToSolution(u, state, solution);
            }
        };
        for (auto root : forest.roots) {
            auto a = slice(root);
            const auto &t = tables[a];
            auto best = none;
            for (std::size_t i = 0; i < t.entries.size(); ++i) {
                if (!problem.isInfeasible(t.entries[i].value)
                    && problem.isFinalAssignment(t.boundary, decode(i, t.boundary.size()))
                    && (best == none || problem.better(t.entries[i].value, t.entries[best].value)))
                    best = i;
            }
            if (best == none) throw std::logic_error("No feasible Baker root assignment");
            std::vector<std::pair<std::size_t, std::size_t>> work{{a, best}};
            while (!work.empty()) {
                auto [id, key] = work.back();
                work.pop_back();
                const auto &current = tables[id];
                auto s = decode(key, current.boundary.size());
                for (std::size_t i = 0; i < current.boundary.left.size(); ++i) {
                    record(current.boundary.left[i], s[i]);
                    record(current.boundary.right[i], s[i + current.boundary.left.size()]);
                }
                const auto &decision = current.entries[key];
                if (current.first != none) work.emplace_back(current.first, decision.first);
                if (current.second != none) work.emplace_back(current.second, decision.second);
            }
            tables.clear();
        }
        if constexpr (requires { problem.isSelectedState(std::size_t{}); }) {
            for (auto u : G.nodeRange())
                if (selected[u]) solution.insert(solution.end(), u);
        } else {
            problem.finalizeSolution(solution);
        }
        return solution;
    }
};
}  // namespace BakerDetail

/**
 * Exact finite-state optimization on Baker's ordered slices (Sections 3 and 4).
 * Accepts undirected planar graphs. Loops constrain the optimization only.
 * Parallel input edges are unsupported. The embedding depth k is measured from
 * one prescribed face per component, or from a longest face by default.
 *
 * For the supplied r-state adapters, a component with k levels uses O(n r^(3k)) time
 * and O(n r^(2k)) space. Input-ID-indexed arrays additionally cost O(upperNodeIdBound()).
 */
template <class Problem>
class BakerKOuterplanarGraphScheme {
 public:
    using Value = typename Problem::Value;
    using Solution = typename Problem::Solution;
    BakerKOuterplanarGraphScheme() = default;
    explicit BakerKOuterplanarGraphScheme(const NetworKit::Graph &graph) : input(&graph) {}
    explicit BakerKOuterplanarGraphScheme(Problem p) : problem(std::move(p)) {}
    BakerKOuterplanarGraphScheme(const NetworKit::Graph &graph, Problem p)
        : input(&graph), problem(std::move(p)) {}

    Solution solve() {
        if (!input) throw std::logic_error("Baker solve requires a graph");
        return solve(*input);
    }
    Solution solve(const NetworKit::Graph &graph) {
        return evaluate(graph, buildBakerForest(graph));
    }
    Solution solve(const NetworKit::Graph &graph, const std::vector<NetworKit::node> &outer) {
        return evaluate(graph, buildBakerForest(graph, outer));
    }
    Solution solve(
        const NetworKit::Graph &graph, const BakerPlaneEmbedding &embedding,
        const std::vector<NetworKit::node> &outer) {
        return evaluate(graph, buildBakerForest(graph, embedding, outer));
    }
    const BakerForest &getBakerForest() const { return forest; }

 private:
    const NetworKit::Graph *input = nullptr;
    Problem problem;
    BakerForest forest;

    Solution evaluate(const NetworKit::Graph &graph, BakerForest f) {
        forest = std::move(f);
        return BakerDetail::SliceProgram<Problem>(graph, problem, forest).run();
    }
};

}  // namespace Koala
