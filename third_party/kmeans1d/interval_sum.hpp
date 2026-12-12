#ifndef INTERVAL_SUM_GUARD
#define INTERVAL_SUM_GUARD

#include <cstdlib>
#include <vector>

template<typename T>
class interval_sum {
public:
    interval_sum();
    interval_sum(const std::vector<T> &points);
    // Weighted items: per-item weight W, sum S1, sum of squares S2 (same length).
    interval_sum(const std::vector<T> &w, const std::vector<T> &wx, const std::vector<T> &wx2);
    T query_w(size_t i, size_t j) const;
    T query_sq(size_t i, size_t j) const;
    T query(size_t i, size_t j) const;
    // Inclusive [start, i]. Keep the arithmetic and edge handling of the
    // out-of-line version, but expose the prefix loads to the SMAWK loop.
    T cost_interval_l2(size_t start, size_t i) const {
        if (i <= start) return 0.0;
        const T S = prefix_sum[i + 1] - prefix_sum[start];
        const T S2 = prefix_sum_of_squares[i + 1] - prefix_sum_of_squares[start];
        const T W = prefix_w[i + 1] - prefix_w[start];
        if (W == 0) return 0.0;
        const T cost = S2 - (S * S) / W;
        if (cost < 0) return 0.0;
        return cost;
    }
    T mean(size_t i, size_t j) const;
    ~interval_sum();
private:
    std::vector<T> prefix_sum;
    std::vector<T> prefix_sum_of_squares;
    std::vector<T> prefix_w;
};

#endif
