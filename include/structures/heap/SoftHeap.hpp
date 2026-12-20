#pragma once

#include <concepts>

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <functional>
#include <iterator>
#include <list>
#include <memory>
#include <optional>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <variant>
#include <vector>

template<typename T>
concept SoftHeapElement = requires(T a) {
    a->ckey = a->key;
    a->corrupted = true;
    a->removed = true;
} && std::copy_constructible<T>;

/**
 * Meldable soft heap with comparison-only keys (Chazelle, MST §1.3).
 *
 * Handles point to distinct records with an immutable key, a current key ckey,
 * and corrupted and removed flags. Keep the records alive until the heap has
 * released them, including lazy deletions. Extraction and draining release
 * handles immediately. Each live batch shares one current price. Reading
 * a minimum or enumerating items materializes that price in ckey.
 *
 * At most eps times the number of insertions are corrupt simultaneously.
 * Insert costs O(log(1/eps)) amortized and minimum, deletion and meld O(1)
 * amortized, charging batch transfers and suffix repairs to insertions.
 */
template<SoftHeapElement T, class Compare = std::less<>>
class SoftHeap {
    struct Entry {
        T item;
        // List nodes survive splicing. Cancel a pending notification in O(1)
        // when the handle is extracted, even if it is immediately reused.
        std::optional<typename std::list<Entry*>::iterator> notification;
    };

    struct Node {
        unsigned rank;
        std::remove_cv_t<decltype(std::declval<T>()->key)> price;
        std::list<Entry> clean, raised;
        std::unique_ptr<Node> left, right;

        explicit Node(T item) : rank(0), price(item->key), clean{{item, {}}} {}

        Node(std::unique_ptr<Node> a, std::unique_ptr<Node> b)
            : rank(a->rank + 1), price(a->price), left(std::move(a)), right(std::move(b)) {}

        std::size_t size() const { return clean.size() + raised.size(); }
    };

    struct Root {
        std::unique_ptr<Node> tree;
        typename std::list<Root>::iterator best;
    };

    std::list<Root> roots;
    std::list<Entry*> changed;
    Compare less;
    unsigned threshold;

    // At most I/2^k nodes have rank k after I insertions. The final splice
    // overshoots its target by at most the child capacity minus one. Thus
    // capacity(k)-1 <= sum_{j<=k} (target(j)-1). Summing over ranks gives
    // <= 3I / 2^threshold corrupt items. Equal keys can stay clean together.
    std::size_t target(unsigned rank) const {
        return std::size_t{1} << ((std::max(rank, threshold) - threshold) / 2);
    }

    void fill(Node &x) {
        while (x.size() < target(x.rank) && (x.left || x.right)) {
            if (!x.left || (x.right && less(x.right->price, x.left->price))) {
                std::swap(x.left, x.right);
            }
            if (!x.clean.empty() && less(x.price, x.left->price)) {
                for (auto& entry : x.clean) {
                    if (entry.item->removed) continue;
                    entry.item->corrupted = true;
                    entry.notification = changed.insert(changed.end(), &entry);
                }
                x.raised.splice(x.raised.end(), x.clean);
            }
            x.price = x.left->price;
            x.clean.splice(x.clean.end(), x.left->clean);
            x.raised.splice(x.raised.end(), x.left->raised);
            fill(*x.left);
            if (!x.left->size()) x.left.reset();
        }
    }

    // Only the prefix before end changed. Low ranks cost at most threshold
    // per deletion. For high ranks sum (k+1)/target(k) = O(threshold).
    void repair(typename std::list<Root>::iterator end) {
        while (end != roots.begin()) {
            auto here = std::prev(end);
            here->best = here;
            if (end != roots.end() && less(end->best->tree->price, here->tree->price)) {
                here->best = end->best;
            }
            end = here;
        }
    }

    void pop() {
        auto best = roots.front().best;
        auto& x = *best->tree;
        auto& batch = x.raised.empty() ? x.clean : x.raised;
        if (auto slot = batch.front().notification) changed.erase(*slot);
        batch.pop_front();
        if (x.size()) return;
        fill(x);
        repair(x.size() ? std::next(best) : roots.erase(best));
    }

    template<class Visit>
    void traverse(const Node &x, const Visit &visit) const {
        for (const auto* batch : {&x.clean, &x.raised}) {
            for (const auto& entry : *batch) {
                auto item = entry.item;
                if (item->removed) continue;
                item->ckey = x.price;
                visit(item);
            }
        }
        if (x.left) traverse(*x.left, visit);
        if (x.right) traverse(*x.right, visit);
    }

 public:
    /** Error rate shared by all trees. Keep this value fixed after construction. */
    float eps;

    /** Construct an empty heap with 0 < eps <= 1/2 and the given key order. */
    explicit SoftHeap(float eps = 0.3f, Compare compare = {})
        : less(std::move(compare)), eps(eps) {
        if (!(eps > 0 && eps <= 0.5f)) throw std::invalid_argument("Invalid soft heap rate");
        threshold = 2 - std::ilogb(eps);
    }

    /** Construct a singleton with the supplied rate. */
    explicit SoftHeap(T item, float eps = 0.3f, Compare compare = {})
        : SoftHeap(eps, std::move(compare)) {
        item->ckey = item->key;
        item->removed = item->corrupted = false;
        roots.push_back({std::make_unique<Node>(item), {}});
        repair(roots.end());
    }

    /** Transfer the root lists and pending notifications. */
    SoftHeap(SoftHeap&&) noexcept = default;
    /** Replace this heap by a moved heap. */
    SoftHeap& operator=(SoftHeap&&) noexcept = default;

    /** Insert a fresh handle or one released by a destructive drain. */
    void insert(T item) {
        SoftHeap singleton(item, eps, less);
        meld(singleton);
    }

    /** Consume a disjoint heap with the same rate and equivalent order. */
    void meld(SoftHeap &source) {
        if (source.eps != eps) throw std::invalid_argument("Different soft heap rates");
        changed.splice(changed.end(), source.changed);
        // Binary addition. Stop at the untouched suffix of the larger heap.
        // Each carry consumes a root, and the shorter rank range disappears.
        std::list<Root> prefix;
        std::unique_ptr<Node> carry;
        while (carry || (!roots.empty() && !source.roots.empty())) {
            if (roots.empty() || (!source.roots.empty() &&
                    roots.front().tree->rank > source.roots.front().tree->rank)) {
                roots.swap(source.roots);
            }
            if (carry && (roots.empty() || carry->rank < roots.front().tree->rank)) {
                prefix.push_back({std::move(carry), {}});
            } else if (carry && roots.front().tree->rank < carry->rank) {
                // Three addends at the preceding rank left one output bit.
                prefix.splice(prefix.end(), roots, roots.begin());
            } else if (carry) {
                carry = std::make_unique<Node>(std::move(carry), std::move(roots.front().tree));
                roots.pop_front();
                fill(*carry);
            } else if (roots.front().tree->rank == source.roots.front().tree->rank) {
                carry = std::move(roots.front().tree);
                roots.pop_front();
            } else {
                prefix.splice(prefix.end(), roots, roots.begin());
            }
        }
        roots.splice(roots.end(), source.roots);
        auto suffix = roots.begin();
        roots.splice(suffix, prefix);
        repair(suffix);
    }

    /** Return the live minimum by current price, or false for an empty heap. */
    std::variant<T, bool> lookupMin() {
        while (!roots.empty()) {
            auto& x = *roots.front().best->tree;
            auto item = (x.raised.empty() ? x.clean : x.raised).front().item;
            if (!item->removed) {
                item->ckey = x.price;
                return item;
            }
            pop();
        }
        return false;
    }

    /** Return whether the heap has any live handles left. */
    bool empty() { return std::holds_alternative<bool>(lookupMin()); }

    /** Remove and return the current minimum. Requires a nonempty heap. */
    T extractMin() {
        auto item = std::get<T>(lookupMin());
        item->removed = true;
        pop();
        return item;
    }

    /** Lazily delete a live handle. The item must outlive the physical entry. */
    static void erase(T item) { item->removed = true; }

    /**
     * Retire a nonminimum handle, raising its price to a supplied upper bound
     * only if already corrupt. Returns the final key without walking its batch.
     */
    static auto retire(T item, const decltype(std::declval<T>()->key) &upper) {
        item->ckey = item->corrupted ? upper : item->key;
        erase(item);
        return item->ckey;
    }

    /** Consume first-raise notifications, omitting handles deleted since the raise. */
    std::vector<T> takeNewlyCorrupted() {
        std::vector<T> result;
        for (auto entry : changed) {
            entry->notification.reset();
            if (!entry->item->removed) result.push_back(entry->item);
        }
        changed.clear();
        return result;
    }

    /** Visit every live handle with its current price in linear time. */
    template<class Visit>
    void forEach(const Visit &visit) const {
        for (const auto& root : roots) traverse(*root.tree, visit);
    }

    /** Return all live corrupted items with their current prices in linear time. */
    std::vector<T> corruptedElements() const {
        std::vector<T> result;
        forEach([&](T item) {
            if (item->corrupted) result.push_back(item);
        });
        return result;
    }

    /** Count the live corrupted handles in linear time. */
    std::size_t corruptedCount() const {
        std::size_t count = 0;
        forEach([&](T item) { count += item->corrupted; });
        return count;
    }

    /** Release all handles and return the live ones, preserving current prices. */
    std::vector<T> drain() {
        std::vector<T> result;
        forEach([&](T item) { result.push_back(item); });
        roots.clear();
        changed.clear();
        return result;
    }

    /** Check root ordering, suffix minima, prices and optionally live size. */
    void assertValidState(
        std::size_t expected, bool check_size = true, bool check_suffix = true) const {
        std::size_t live = 0;
        forEach([&](T item) {
            assert(!less(item->ckey, item->key));
            assert(item->corrupted == less(item->key, item->ckey));
            ++live;
        });
        assert(!check_size || live == expected);
        for (auto it = roots.begin(); it != roots.end(); ++it) {
            auto next = std::next(it);
            assert(next == roots.end() || it->tree->rank < next->tree->rank);
            if (!check_suffix) continue;
            auto best = next != roots.end() && less(next->best->tree->price, it->tree->price)
                ? next->best : it;
            assert(it->best == best);
        }
    }
};

/** Insert an item into an rvalue heap and return the resulting heap. */
template<SoftHeapElement T, class Compare>
SoftHeap<T, Compare> insert(SoftHeap<T, Compare> &&heap, T item) {
    heap.insert(item);
    return std::move(heap);
}

/** Destructively meld two rvalue heaps and return the resulting heap. */
template<SoftHeapElement T, class Compare>
SoftHeap<T, Compare> meld(SoftHeap<T, Compare> &&left, SoftHeap<T, Compare> &&right) {
    left.meld(right);
    return std::move(left);
}
