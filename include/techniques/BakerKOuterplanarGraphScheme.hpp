#pragma once

#include <algorithm>
#include <cstddef>
#include <iterator>
#include <limits>
#include <memory>
#include <optional>
#include <stdexcept>
#include <utility>
#include <vector>

#include <networkit/graph/AdjListGraph.hpp>

namespace Koala {

/** Immutable B1–B2 path. Prepending one occurrence shares the entire lower path. */
class BakerBoundaryPath {
    static constexpr auto end_index = std::numeric_limits<std::size_t>::max();
    struct Link {
        NetworKit::node vertex;
        std::size_t next;
    };
    using Storage = std::vector<Link>;
    std::shared_ptr<const Storage> storage;
    std::size_t head = end_index, length = 0;

 public:
    class Builder;

    class Iterator {
        friend class BakerBoundaryPath;
        const Storage *storage = nullptr;
        std::size_t index = end_index;
        Iterator(const Storage *s, std::size_t i) noexcept : storage(s), index(i) {}

     public:
        using iterator_category = std::forward_iterator_tag;
        using value_type = NetworKit::node;
        using difference_type = std::ptrdiff_t;

        Iterator() = default;
        value_type operator*() const noexcept { return (*storage)[index].vertex; }
        Iterator &operator++() noexcept {
            index = (*storage)[index].next;
            return *this;
        }
        Iterator operator++(int) noexcept {
            auto previous = *this;
            ++*this;
            return previous;
        }
        bool operator==(const Iterator &) const = default;
    };

    Iterator begin() const noexcept { return {storage.get(), head}; }
    Iterator end() const noexcept { return {storage.get(), end_index}; }
    std::size_t size() const noexcept { return length; }
    bool empty() const noexcept { return length == 0; }
    NetworKit::node front() const { return *begin(); }
    // Inspection by position walks the path. DP tables materialize it once for random access.
    NetworKit::node operator[](std::size_t i) const { return *std::next(begin(), i); }
    bool operator==(const BakerBoundaryPath &other) const {
        return size() == other.size() && std::equal(begin(), end(), other.begin());
    }
    bool hasTail(const BakerBoundaryPath &tail) const {
        return length == tail.length + 1
            && (tail.empty() || (storage == tail.storage && (*storage)[head].next == tail.head));
    }
    std::vector<NetworKit::node> nodes() const { return {begin(), end()}; }
};

/** One occurrence per layer on either side, innermost first (B1–B2). */
struct BakerSliceBoundary {
    std::vector<NetworKit::node> left, right;
    std::size_t size() const { return left.size() + right.size(); }
    NetworKit::node operator[](std::size_t i) const {
        return i < left.size() ? left[i] : right[i - left.size()];
    }
};

enum class BakerFakeEdgeType { BRIDGE_COPY, CONNECTIVITY, TRIANGULATION };
struct BakerFakeEdge {
    NetworKit::node u, v;
    BakerFakeEdgeType type;
};

enum class BakerFaceTreeVertexType { FACE, EXTERIOR_EDGE, SINGLETON };
struct BakerFaceBoundary {
    BakerBoundaryPath left, right;
    std::size_t size() const { return left.size() + right.size(); }
    NetworKit::node operator[](std::size_t i) const {
        return i < left.size() ? left[i] : right[i - left.size()];
    }
    BakerSliceBoundary nodes() const { return {left.nodes(), right.nodes()}; }
};

/** Ordered face-tree vertex. LB and RB index cuts between the enclosing face's children. */
struct BakerFaceTreeVertex {
    BakerFaceTreeVertexType type = BakerFaceTreeVertexType::FACE;
    NetworKit::node labelLeft = NetworKit::none, labelRight = NetworKit::none;
    std::optional<std::size_t> parent;
    std::vector<std::size_t> children;
    std::optional<std::size_t> enclosedTree;
    std::size_t leftBoundaryIndex = 0, rightBoundaryIndex = 0, middleBoundaryIndex = 0;
    BakerFaceBoundary boundary;
    bool originalLabelEdge = false;
};

struct BakerFaceTree {
    NetworKit::count level = 0;
    std::vector<NetworKit::node> component;
    std::vector<BakerFaceTreeVertex> vertices;
    std::vector<std::size_t> leaves;
    std::size_t root = 0;
    std::optional<std::size_t> enclosingTree, enclosingVertex;

    /** B2 cut between consecutive children, including the final right boundary. */
    const BakerBoundaryPath &cut(std::size_t face, std::size_t index) const {
        const auto &children = vertices[face].children;
        return index == children.size() ? vertices[children.back()].boundary.right
                                        : vertices[children[index]].boundary.left;
    }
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

// Every simple planar subgraph has a vertex of degree at most five. Store
// an edge at its first peeled endpoint for bounded-cost membership queries.
class BakerOriginalEdges {
 public:
    explicit BakerOriginalEdges(const NetworKit::Graph &graph);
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

template <class Value>
struct BakerSliceTable {
    struct Entry {
        Value value;
        std::size_t first = 0, second = 0;
    };

    BakerSliceBoundary boundary;
    std::size_t side;  // Number of assignments to one side. Address (L,R) as L * side + R.
    Value infeasible;
    std::size_t first, second;
    std::vector<Entry> entries;

    BakerSliceTable(
        BakerSliceBoundary b, std::size_t side_count, Value undefined,
        std::size_t first_child, std::size_t second_child)
        : boundary(std::move(b)), side(side_count), infeasible(undefined),
          first(first_child), second(second_child) {
        if (side == 0 || side > std::numeric_limits<std::size_t>::max() / side)
            throw std::length_error("Baker state index overflow");
        entries.assign(side * side, Entry{infeasible});
    }
};

// Figure 13 create uses one copy of the lower cut. Its vertices have distinct
// levels. Only consecutive levels, the two top vertices, and loops can be adjacent.
struct BakerSharedCut {
    std::vector<NetworKit::node> vertices;
    std::vector<std::pair<std::size_t, std::size_t>> edges;
    bool separate_tops;

    BakerSharedCut(const BakerOriginalEdges &graph, const BakerSliceBoundary &b);

    // Digits in key are x, optionally y, then the common lower suffix.
    std::size_t entry(std::size_t key, std::size_t side, std::size_t tails) const {
        auto left = separate_tops ? (key / side) * tails + key % tails : key;
        return left * side + key % side;
    }
};

std::vector<std::size_t> decodeBakerStates(
    std::size_t key, std::size_t radix, std::size_t length);

// Full-boundary operations for user-defined problem adapters.
template <class Problem>
class BakerSliceOperations {
    using Table = BakerSliceTable<typename Problem::Value>;
    const Problem &problem;
    const std::size_t radix;

    std::size_t encode(const std::vector<std::size_t> &states) const {
        std::size_t key = 0;
        for (auto s : states) key = radix * key + s;
        return key;
    }

 public:
    explicit BakerSliceOperations(const Problem &p) : problem(p), radix(p.stateCount()) {}

    void create(const BakerOriginalEdges &edges, Table &out) const {
        for (std::size_t i = 0; i < out.entries.size(); ++i) {
            auto states = decodeBakerStates(i, radix, out.boundary.size());
            auto value = problem.directValue(edges, out.boundary, states);
            if (value) out.entries[i].value = *value;
        }
    }

    void adjust(const BakerOriginalEdges &edges, const Table &in, Table &out) const {
        auto x = out.boundary.left.front(), y = out.boundary.right.front();
        for (std::size_t i = 0; i < out.entries.size(); ++i) {
            auto states = decodeBakerStates(i, radix, out.boundary.size());
            std::vector<std::size_t> source;
            for (std::size_t t = 0; t < problem.adjustmentCount(); ++t) {
                if (!problem.adjustInputStates(edges, in.boundary, x, y, states, t, source))
                    continue;
                auto key = encode(source);
                auto value = in.entries[key].value;
                if (problem.isInfeasible(value)) continue;
                value = problem.adjustValue(value, x, y, states);
                if (problem.better(value, out.entries[i].value)) out.entries[i] = {value, key};
            }
        }
    }

    void extend(const BakerOriginalEdges &edges, const Table &in, Table &out) const {
        auto x = out.boundary.left.front();
        for (std::size_t i = 0; i < out.entries.size(); ++i) {
            auto states = decodeBakerStates(i, radix, out.boundary.size());
            std::vector<std::size_t> source;
            if (!problem.extendInputStates(edges, x, in.boundary, states, source)) continue;
            auto key = encode(source);
            auto value = in.entries[key].value;
            if (problem.isInfeasible(value)) continue;
            value = problem.extendValue(value, x, states.front());
            if (problem.better(value, out.entries[i].value)) out.entries[i] = {value, key};
        }
    }
};

// The built-in adapters overload this function to supply their own slice operations.
template <class Problem>
BakerSliceOperations<Problem> bakerSliceOperations(const Problem &problem) {
    return BakerSliceOperations<Problem>(problem);
}

// The shifting scheme only needs the level numbers and the unaugmented rotation.
BakerForest buildBakerLayers(const NetworKit::Graph &graph);

template <class Problem>
class BakerSliceProgram {
    using Value = typename Problem::Value;
    using Solution = typename Problem::Solution;
    using States = std::vector<std::size_t>;
    using Side = std::vector<NetworKit::node>;
    static constexpr auto none = std::numeric_limits<std::size_t>::max();

    using Table = BakerSliceTable<Value>;
    using Entry = typename Table::Entry;

    const NetworKit::Graph &G;
    BakerOriginalEdges edges;
    const Problem &problem;
    decltype(bakerSliceOperations(problem)) operations;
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

    std::size_t allocateTable(
        BakerSliceBoundary boundary, std::size_t a = none, std::size_t b = none) {
        auto side = power(boundary.left.size());
        tables.emplace_back(std::move(boundary), side, problem.infeasibleValue(), a, b);
        auto count = tables.back().entries.size();
        stats.tableEntries += count;
        stats.maximumTableEntries = std::max(stats.maximumTableEntries, count);
        return tables.size() - 1;
    }

    void offer(Entry &entry, Value value, std::size_t a, std::size_t b = 0) {
        if (problem.better(value, entry.value)) entry = {value, a, b};
    }

    std::size_t create(NetworKit::node x, NetworKit::node y, const Side &cut) {
        ++stats.createCalls;
        BakerSliceBoundary boundary{{x}, {y}};
        boundary.left.insert(boundary.left.end(), cut.begin(), cut.end());
        boundary.right.insert(boundary.right.end(), cut.begin(), cut.end());
        auto id = allocateTable(std::move(boundary));
        operations.create(edges, tables[id]);
        return id;
    }

    std::size_t adjust(std::size_t a) {
        ++stats.adjustCalls;
        auto id = allocateTable(tables[a].boundary, a);
        operations.adjust(edges, tables[a], tables[id]);
        return id;
    }

    std::size_t extend(NetworKit::node x, std::size_t a) {
        ++stats.extendCalls;
        auto boundary = tables[a].boundary;
        boundary.left.insert(boundary.left.begin(), x);
        boundary.right.insert(boundary.right.begin(), x);
        auto id = allocateTable(std::move(boundary), a);
        operations.extend(edges, tables[a], tables[id]);
        return id;
    }

    std::size_t contract(std::size_t a, BakerSliceBoundary b) {
        ++stats.contractCalls;
        const auto tails = power(b.left.size()), side = radix * tails;
        auto id = allocateTable(std::move(b), a);
        const auto &in = tables[a];
        for (std::size_t i = 0; i < in.entries.size(); ++i) {
            if (problem.isInfeasible(in.entries[i].value)) continue;
            auto left = i / side, right = i % side;
            auto state = left / tails;
            if (state != right / tails || !problem.canContract(in.boundary.left.front(), state))
                continue;
            offer(
                tables[id].entries[(left % tails) * tails + right % tails],
                in.entries[i].value, i);
        }
        return id;
    }

    // Figure 13: enumerate one routing state per shared occurrence. The adapter
    // maps each routing state to the two child states.
    std::size_t merge(std::size_t a, std::size_t b) {
        ++stats.mergeCalls;
        auto id = allocateTable({tables[a].boundary.left, tables[b].boundary.right}, a, b);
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
                        decodeBakerStates(key, radix, h)));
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
                        // The overlap correction uses the first child's shared state.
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

    enum class Op { visit, create, merge, prepend, adjust, extend, contract };
    struct Task {
        Op op;
        std::size_t tree = 0, vertex = 0;
        NetworKit::node introduced = NetworKit::none;
    };

    // Figure 13, S1 and S2. Schedule in reverse order for the evaluation stack.
    void tableFace(std::size_t tree, std::size_t vertex, std::vector<Task> &tasks) const {
        const auto &v = forest.trees[tree].vertices[vertex];
        if (v.enclosedTree) {
            auto child = *v.enclosedTree;
            tasks.push_back({Op::adjust});
            tasks.push_back({Op::contract, tree, vertex});
            tasks.push_back({Op::visit, child, forest.trees[child].root});
        } else {
            tasks.push_back({Op::adjust});
            for (auto i = v.children.size(); i-- > 0;) {
                if (i) tasks.push_back({Op::merge});
                tasks.push_back({Op::visit, tree, v.children[i]});
            }
        }
    }

    // S3 and S4, including the (z,z) singleton. The triangulation supplies
    // middleBoundaryIndex, so the pivot already names its exact cut occurrence.
    void tableLeaf(std::size_t tree, std::size_t vertex, std::vector<Task> &tasks) const {
        const auto &t = forest.trees[tree];
        const auto &v = t.vertices[vertex];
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

    // Figure 13 as a postfix evaluation. Both stacks live on the heap because
    // even a level-one path can have a face tree of linear height.
    std::size_t table(std::size_t root) {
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
                case Op::contract:
                    values.back() = contract(values.back(), v.boundary.nodes());
                    break;
                case Op::create: {
                    Side cut;
                    if (t.enclosingTree) {
                        const auto &parent = forest.trees[*t.enclosingTree];
                        cut = parent.cut(*t.enclosingVertex, v.middleBoundaryIndex).nodes();
                    }
                    values.push_back(create(v.labelLeft, v.labelRight, cut));
                    break;
                }
                case Op::visit: {
                    ++stats.recursiveCalls;
                    if (v.enclosedTree || !v.children.empty()) {
                        tableFace(tree, vertex, tasks);
                    } else {
                        tableLeaf(tree, vertex, tasks);
                    }
                    break;
                }
                default: throw std::logic_error("Unknown Baker table operation");
            }
        }
        return values.back();
    }

    std::size_t findOptimalEntry(const Table &t) const {
        auto best = none;
        for (std::size_t i = 0; i < t.entries.size(); ++i) {
            if (!problem.isInfeasible(t.entries[i].value)
                && problem.isFinalAssignment(
                    t.boundary, decodeBakerStates(i, radix, t.boundary.size()))
                && (best == none || problem.better(t.entries[i].value, t.entries[best].value)))
                best = i;
        }
        if (best == none) throw std::logic_error("No feasible Baker root assignment");
        return best;
    }

    void reconstructSolution(
        std::size_t root, std::size_t best, std::vector<bool> &selected, Solution &solution) const {
        auto record = [&](NetworKit::node u, std::size_t state) {
            if constexpr (requires { problem.isSelectedState(state); }) {
                if (problem.isSelectedState(state)) selected[u] = true;
            } else {
                problem.appendToSolution(u, state, solution);
            }
        };
        std::vector<std::pair<std::size_t, std::size_t>> work{{root, best}};
        while (!work.empty()) {
            auto [id, key] = work.back();
            work.pop_back();
            const auto &current = tables[id];
            auto s = decodeBakerStates(key, radix, current.boundary.size());
            for (std::size_t i = 0; i < current.boundary.left.size(); ++i) {
                record(current.boundary.left[i], s[i]);
                record(current.boundary.right[i], s[i + current.boundary.left.size()]);
            }
            const auto &decision = current.entries[key];
            if (current.first != none) work.emplace_back(current.first, decision.first);
            if (current.second != none) work.emplace_back(current.second, decision.second);
        }
    }

 public:
    BakerSliceProgram(const NetworKit::Graph &graph, const Problem &p, BakerForest &f)
        : G(graph), edges(graph), problem(p), operations(bakerSliceOperations(p)), forest(f),
          stats(f.statistics), radix(p.stateCount()) {}

    Solution run() {
        Solution solution;
        std::vector<bool> selected(G.upperNodeIdBound());
        for (auto root : forest.roots) {
            auto a = table(root);
            reconstructSolution(a, findOptimalEntry(tables[a]), selected, solution);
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
/**
 * Exact finite-state optimization on Baker's ordered slices (Sections 3 and 4).
 * Accepts undirected planar graphs. Loops constrain the optimization only.
 * Parallel input edges are unsupported. The embedding depth k is measured from
 * one prescribed face per component, or from a longest face by default.
 *
 * Face-tree boundary paths use O(n) links. At level h the built-in operations take
 * O(r^(2h) + h r^(h+1)) for create and O(r^(2h)) for adjust, extend and contract.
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
        return BakerSliceProgram<Problem>(graph, problem, forest).run();
    }
};

}  // namespace Koala
