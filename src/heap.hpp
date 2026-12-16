// Hand-written array-based binary min-heap.
//
// Used by Dijkstra, A* and bidirectional Dijkstra.  Entries are (key, item)
// pairs.  We use *lazy deletion*: instead of decrease-key we push a new entry
// and ignore stale ones when they are popped.
//
//   push / pop : O(log h)      top : O(1)      h = current heap size
#pragma once
#include <cstddef>
#include <utility>
#include <vector>

template <class Item>
class MinHeap {
public:
    using Entry = std::pair<double, Item>;

    bool empty() const { return a_.empty(); }
    std::size_t size() const { return a_.size(); }
    const Entry& top() const { return a_.front(); }

    void push(double key, Item item) {
        a_.emplace_back(key, item);
        std::size_t i = a_.size() - 1;
        Entry entry = a_[i];
        while (i > 0) {                                  // sift up
            std::size_t parent = (i - 1) >> 1;
            if (a_[parent].first <= entry.first) break;
            a_[i] = a_[parent];
            i = parent;
        }
        a_[i] = entry;
    }

    Entry pop() {
        Entry last = a_.back();
        a_.pop_back();
        if (a_.empty()) return last;
        Entry top = a_[0];
        std::size_t i = 0, n = a_.size();
        for (;;) {                                       // sift 'last' down from the root
            std::size_t child = 2 * i + 1;
            if (child >= n) break;
            if (child + 1 < n && a_[child + 1].first < a_[child].first) ++child;
            if (a_[child].first >= last.first) break;
            a_[i] = a_[child];
            i = child;
        }
        a_[i] = last;
        return top;
    }

private:
    std::vector<Entry> a_;
};