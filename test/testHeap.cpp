#include <gtest/gtest.h>

#include <algorithm>
#include <functional>
#include <stdexcept>
#include <utility>
#include <variant>
#include <vector>

#include <structures/Heap.hpp>

typedef testing::Types<
    Koala::BinomialHeap<int, std::greater<int>>,
    Koala::FibonacciHeap<int, std::greater<int>>,
    Koala::PairingHeap<int, std::greater<int>>> Heaps;

template <typename Heap>
class HeapTest : public testing::Test {
 public:
    Heap heap;

    typename Heap::iterator get_iterator(NetworKit::index i) {
        return typename Heap::iterator(i);
    }
};

TYPED_TEST_SUITE(HeapTest, Heaps);

TYPED_TEST(HeapTest, PushPopIncreasing) {
    const int MAX = 1000;
    for (int i = 0; i < MAX; i++) {
        this->heap.push(i);
        this->heap.check();
    }
    for (int i = 0; i < MAX; i++) {
        ASSERT_EQ(this->heap.top(), i);
        this->heap.pop();
        this->heap.check();
    }
}

TYPED_TEST(HeapTest, PushPopDecreasing) {
    const int MAX = 1000;
    for (int i = MAX - 1; i >= 0; i--) {
        this->heap.push(i);
        this->heap.check();
    }
    for (int i = 0; i < MAX; i++) {
        ASSERT_EQ(this->heap.top(), i);
        this->heap.pop();
        this->heap.check();
    }
}

TYPED_TEST(HeapTest, EraseIncreasing) {
    const int MAX = 1000;
    for (int i = 0; i < MAX; i++) {
        this->heap.push(i);
        this->heap.check();
    }
    for (int i = 0; i < MAX; i++) {
        ASSERT_EQ(this->heap.top(), i);
        this->heap.erase(this->get_iterator(i));
        this->heap.check();
    }
}

TYPED_TEST(HeapTest, EraseIncreasingNext) {
    const int MAX = 1000;
    for (int i = 0; i < MAX; i++) {
        this->heap.push(i);
        this->heap.check();
    }
    for (int i = 1; i < MAX; i++) {
        ASSERT_EQ(this->heap.top(), 0);
        this->heap.erase(this->get_iterator(i));
        this->heap.check();
    }
}

TYPED_TEST(HeapTest, EraseDecreasing) {
    const int MAX = 1000;
    for (int i = 0; i < MAX; i++) {
        this->heap.push(i);
        this->heap.check();
    }
    for (int i = MAX - 1; i > 0; i--) {
        ASSERT_EQ(this->heap.top(), 0);
        this->heap.erase(this->get_iterator(i));
        this->heap.check();
    }
}

TYPED_TEST(HeapTest, UpdateDecreasing) {
    const int MAX = 1000;
    for (int i = 0; i < MAX; i++) {
        this->heap.push(i);
        this->heap.check();
    }
    for (int i = 0; i < MAX; i++) {
        this->heap.update(this->get_iterator(i), -i);
        ASSERT_EQ(this->heap.top(), -i);
        this->heap.check();
    }
}

TYPED_TEST(HeapTest, UpdateDecreasing_Half) {
    const int MAX = 1000;
    for (int i = 0; i < MAX; i++) {
        this->heap.push(i);
        this->heap.check();
    }
    for (int i = MAX - 1; i >= MAX / 2; i--) {
        this->heap.update(this->get_iterator(i), i - MAX / 2);
        ASSERT_EQ(this->heap.top(), 0);
        this->heap.check();
    }
}

TYPED_TEST(HeapTest, UpdateDecreasing_Other) {
    const int MAX = 1000;
    for (int i = 0; i < MAX; i++) {
        this->heap.push(i);
        this->heap.check();
    }
    for (int i = MAX - 1; i >= 0; i--) {
        this->heap.update(this->get_iterator(i), i - MAX);
        ASSERT_EQ(this->heap.top(), i - MAX);
        this->heap.check();
    }
}

struct SoftHeapItem {
    double key = 0, ckey = 0;
    bool corrupted = false, removed = false;
};

TEST(SoftHeapTest, fractional_prices_ties_and_rate) {
    SoftHeapItem a{0.25}, b{-0.5}, c{0.75};
    SoftHeap<SoftHeapItem*> heap(&a, 0.0625f);
    heap = insert(std::move(heap), &b);
    heap = meld(std::move(heap), SoftHeap<SoftHeapItem*>(&c, 0.0625f));
    EXPECT_EQ(heap.eps, 0.0625f);
    EXPECT_EQ(heap.extractMin(), &b);
    EXPECT_EQ(heap.extractMin(), &a);
    EXPECT_EQ(heap.extractMin(), &c);
    EXPECT_TRUE(heap.empty());
    EXPECT_THROW(SoftHeap<SoftHeapItem*>(0.0f), std::invalid_argument);
    SoftHeap<SoftHeapItem*> other;
    EXPECT_THROW(heap.meld(other), std::invalid_argument);

    std::vector<SoftHeapItem> items(2048, {0.25});
    for (auto& item : items) heap.insert(&item);
    EXPECT_TRUE(heap.takeNewlyCorrupted().empty());
    EXPECT_EQ(heap.corruptedCount(), 0u);
    EXPECT_EQ(heap.drain().size(), items.size());
}

TEST(SoftHeapTest, destructive_meld_and_first_corruption) {
    constexpr std::size_t n = 4096;
    std::vector<SoftHeapItem> items(n);
    SoftHeap<SoftHeapItem*> left(0.0625f), right(0.0625f);
    for (std::size_t i = 0; i < n; ++i) {
        items[i].key = static_cast<double>((i * 197) % n) / n;
        (i % 3 ? left : right).insert(&items[i]);
    }
    left.meld(right);
    EXPECT_TRUE(right.empty());
    left.assertValidState(n);
    std::vector<bool> notified(n);
    double previous = 0;
    ASSERT_GT(left.corruptedCount(), 0u);
    for (std::size_t i = 0; i < n; ++i) {
        for (auto item : left.takeNewlyCorrupted()) {
            auto j = item - items.data();
            ASSERT_FALSE(notified[j]);
            notified[j] = true;
        }
        EXPECT_TRUE(left.takeNewlyCorrupted().empty());
        if (i % 32 == 0) {
            left.assertValidState(n - i);
            EXPECT_LE(left.corruptedCount(), n / 16);
        }
        auto item = left.extractMin();
        EXPECT_EQ(item->corrupted, notified[item - items.data()]);
        EXPECT_GE(item->ckey, item->key);
        EXPECT_GE(item->ckey, previous);
        previous = item->ckey;
    }
    EXPECT_TRUE(left.empty());
}

TEST(SoftHeapTest, extracted_handles_can_be_reused_before_notifications) {
    std::vector<SoftHeapItem> items(512);
    SoftHeap<SoftHeapItem*> heap(0.5f);
    for (std::size_t i = 0; i < items.size(); ++i) {
        items[i].key = i;
        heap.insert(&items[i]);
    }
    ASSERT_GT(heap.corruptedCount(), 0u);
    auto item = heap.extractMin();
    while (!item->corrupted) item = heap.extractMin();
    SoftHeap<SoftHeapItem*> next(item);
    for (auto changed : heap.takeNewlyCorrupted()) EXPECT_NE(changed, item);
    EXPECT_EQ(next.extractMin(), item);
}

TEST(SoftHeapTest, arbitrary_deletion_and_drain) {
    std::vector<SoftHeapItem> items(1024);
    SoftHeap<SoftHeapItem*, std::greater<>> heap(0.125f);
    for (std::size_t i = 0; i < items.size(); ++i) {
        items[i].key = i + 0.5;
        heap.insert(&items[i]);
    }
    auto raised = heap.corruptedElements();
    ASSERT_FALSE(raised.empty());
    EXPECT_EQ(heap.retire(raised.front(), -1), -1);
    for (std::size_t i = 0; i < items.size(); i += 3) heap.erase(&items[i]);
    for (auto item : heap.takeNewlyCorrupted()) EXPECT_FALSE(item->removed);
    auto count = std::count_if(
        items.begin(), items.end(), [](const auto &item) { return !item.removed; });
    heap.assertValidState(count);
    auto live = heap.drain();
    EXPECT_EQ(live.size(), static_cast<std::size_t>(count));
    EXPECT_TRUE(heap.empty());
    EXPECT_TRUE(heap.takeNewlyCorrupted().empty());
    for (auto item : live) {
        EXPECT_FALSE(item->removed);
        EXPECT_LE(item->ckey, item->key);
        heap.insert(item);
    }
    auto first = std::get<SoftHeapItem*>(heap.lookupMin());
    EXPECT_EQ(first, heap.extractMin());
    heap.assertValidState(count - 1);
}
