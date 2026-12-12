#if defined(__clang__)
#pragma STDC FP_CONTRACT OFF
#elif defined(__GNUC__) && !defined(__clang__)
#pragma GCC optimize("-ffp-contract=off")
#endif
#include <limits>
#include <vector>
#include <algorithm>
#include <stdexcept>
#include <tuple>
#include "kmeans.h"

void kmeans_wilber::set_search_strategy(search_strategy strat) {
    this->search_strat = strat;
}

kmeans_wilber::kmeans_wilber(const std::vector<double> &points) :
    f(points.size() + 1, 0.0), bestleft(points.size() + 1, 0),
    is(points), points(points), n(points.size()), search_strat(search_strategy::INTERPOLATION) { }

kmeans_wilber::kmeans_wilber(const std::vector<double> &w, const std::vector<double> &wx, const std::vector<double> &wx2) :
    f(w.size() + 1, 0.0), bestleft(w.size() + 1, 0),
    is(w, wx, wx2), n(w.size()), search_strat(search_strategy::INTERPOLATION) {
    points.resize(n);
    for (size_t i = 0; i < n; ++i) points[i] = (w[i] == 0) ? 0.0 : wx[i] / w[i];
}

std::string kmeans_wilber::name() { return std::string("wilber"); }

std::unique_ptr<kmeans_result> kmeans_wilber::compute_binary_search(size_t k) {
    std::unique_ptr<kmeans_result> kmeans_res(new kmeans_result);
    double lo = 0.0;
    double hi = is.cost_interval_l2(0, n-1);

    double val_found;
    size_t k_found;
    while (true) {
        lambda = lo + (hi-lo) / 2;
        std::tie(val_found, k_found) = this->wilber(n);

        if (k_found == k) {
            break;
        } else if (k_found < k) {
            hi = lambda;
        } else {  // k_found > k
            lo = lambda;
        }
    }
    get_actual_cost(n, kmeans_res);
    return kmeans_res;
}

std::pair<std::unique_ptr<kmeans_result>, bool> kmeans_wilber::compute_interpolation_search(size_t k) {
    std::unique_ptr<kmeans_result> kmeans_res(new kmeans_result);

    double lo_intercept = 0;
    size_t lo_k = n;

    double hi = is.cost_interval_l2(0, n-1);
    double hi_intercept = hi;
    size_t hi_k = 1;

    double val_found;
    size_t k_found;
    size_t cnt = 0;

    while (true) {
        ++cnt;
        lambda = (hi_intercept - lo_intercept) / (lo_k - hi_k);

        std::tie(val_found, k_found) = this->wilber(n);
        if (k_found <= hi_k || k_found >= lo_k) {
            return std::make_pair(std::move(kmeans_res), false);
        }
        if (k_found > k) {
            lo_k = k_found;
            lo_intercept = val_found - lo_k * lambda;
        } else if (k_found < k) {
            hi_k = k_found;
            hi_intercept = val_found - hi_k * lambda;
        } else {
            break;
        }
        if (cnt > 1000) {
            throw std::runtime_error("wilber interpolation search exceeded 1000 iterations");
        }
    }
    get_actual_cost(n, kmeans_res);
    return std::make_pair(std::move(kmeans_res), true);
}

std::unique_ptr<kmeans_result> kmeans_wilber::compute(size_t k) {
    std::unique_ptr<kmeans_result> kmeans_res(new kmeans_result);
    if (k >= n) {
        kmeans_res->cost = 0.0;
        kmeans_res->centers.resize(k);
        for (size_t i = 0; i < n; ++i) {
            kmeans_res->centers[i] = points[i];
        }
        for (size_t i = n; i < k; ++i) {
            kmeans_res->centers[i] = points[n-1];
        }
        return kmeans_res;
    }
    if (k == 1) {
        kmeans_res->cost = is.cost_interval_l2(0, n-1);
        kmeans_res->centers.push_back(is.mean(0, n-1));
        return kmeans_res;
    }
    bool succ;
    switch (this->search_strat) {
    case search_strategy::BINARY:
      return compute_binary_search(k);
      break;
    case search_strategy::INTERPOLATION:
      std::tie(kmeans_res, succ) = compute_interpolation_search(k);
      if (!succ) {
        throw std::runtime_error("wilber interpolation search failed (empty lambda interval)");
      }
      return kmeans_res;
      break;
    default:
        throw std::runtime_error("unknown search strategy");
    }

}

std::unique_ptr<kmeans_result> kmeans_wilber::compute_and_report(size_t k) {
    return compute(k);
}

double kmeans_wilber::weight(size_t i, size_t j) {
    if (i >= j) return std::numeric_limits<double>::max();
    return is.cost_interval_l2(i, j-1) + lambda;
}

double kmeans_wilber::g(size_t i, size_t j) {
    return f[i] + weight(i, j);
}

double kmeans_wilber::get_actual_cost(size_t n, std::unique_ptr<kmeans_result> &res) {
    double cost = 0.0;
    size_t m = n;

    std::vector<double> centers;
    std::vector<size_t> path;
    //res->path.clear();
    res->path.push_back(m);
    while (m != 0) {
        size_t prev = bestleft[m];
	res->path.push_back(prev);
        cost += is.cost_interval_l2(prev, m-1);
        double avg = is.mean(prev, m-1);
        centers.push_back(avg);
        m = prev;
    }

    res->centers.resize(centers.size());
    for (size_t i = 0; i < centers.size(); ++i) {
        res->centers[i] = centers[centers.size() - i - 1];
    }
    res->cost = cost;
    return cost;
}

// Return indices into rows. Columns are contiguous in the original matrix,
// so j0 + stride * j replaces the explicit columns vector at every depth.
const std::vector<size_t>& kmeans_wilber::smawk_inner(
        size_t j0, size_t width, size_t stride, const std::vector<size_t>& rows, size_t depth) {
    const size_t count = 1 + (width - 1) / stride;
    auto& level = levels[depth];
    auto& minima = level.minima;
    minima.resize(count);
    if (rows.size() == 1) {
        std::fill(minima.begin(), minima.end(), 0);
        return minima;
    }

    const bool reduce = count < rows.size();
    auto& map = level.translate;
    auto& stack = level.reduced;
    if (reduce) {
        map.clear();
        stack.clear();
        for (size_t i = 0; i < rows.size(); ++i) {
            const size_t row = rows[i];
            while (!stack.empty()) {
                const size_t col = j0 + stride * (stack.size() - 1);
                if (!(g(row, col) <= g(stack.back(), col))) break;
                stack.pop_back();
                map.pop_back();
            }
            if (stack.size() < count) {
                stack.push_back(row);
                map.push_back(i);
            }
        }
    }
    // When no reduction is needed, reuse the input and the identity mapping.
    const auto& kept = reduce ? stack : rows;
    auto original = [&](size_t i) { return reduce ? map[i] : i; };
    if (count == 1) {
        minima[0] = original(0);
        return minima;
    }

    const auto& even = smawk_inner(j0, width, stride * 2, kept, depth + 1);
    for (size_t i = 0; i < even.size(); ++i) minima[2*i] = original(even[i]);
    for (size_t j = 1; j < count; j += 2) {
        const size_t col = j0 + stride * j;
        const size_t first = even[j / 2];
        const bool tail = j + 1 == count;
        const size_t last = tail ? kept.size() - 1 : even[j / 2 + 1];
        // Preserve both incumbent choices of the vendored routine, including
        // its untranslated first index for an interior column.
        size_t best = tail ? original(first) : first;
        double score = g(rows[best], col);
        for (size_t r = first; r <= last; ++r) {
            const double cand = g(kept[r], col);
            if (cand <= score) {
                best = original(r);
                score = cand;
            }
        }
        minima[j] = best;
    }
    return minima;
}

void kmeans_wilber::smawk(size_t i0, size_t i1, size_t j0, size_t j1) {
    const size_t width = j1 - j0 + 1;
    // Size the outer vector before recursing, so no level reference can
    // be invalidated. At depth h there are ceil(width / 2^h) columns.
    size_t depth_count = 1;
    for (size_t w = width; w > 1; w = (w + 1) / 2) ++depth_count;
    if (levels.size() < depth_count) levels.resize(depth_count);
    row_ids.resize(i1 - i0 + 1);
    for (size_t i = 0; i < row_ids.size(); ++i) row_ids[i] = i0 + i;
    const auto& indices = smawk_inner(j0, width, 1, row_ids, 0);
    argmins.resize(width);
    minima_values.resize(width);
    for (size_t j = 0; j < width; ++j) {
        argmins[j] = row_ids[indices[j]];
        minima_values[j] = g(argmins[j], j0 + j);
        if (minima_values[j] == std::numeric_limits<double>::max())
            throw std::runtime_error("wilber smawk returned sentinel max value");
    }
}
/**
 * @return f[j] = smallest value in column j0 <= j <= j1 of submatrix G[i0:i1,j0:j1] all inclusive.
 */
std::vector<double> kmeans_wilber::smawk_naive(size_t i0, size_t i1, size_t j0, size_t j1, std::vector<size_t> &idxes) {
    std::vector<double> column_minima(j1 - j0 + 1, std::numeric_limits<double>::max());
    idxes.resize(j1 - j0 + 1, n+10);
    for (size_t j = j0; j<= j1; ++j) {
        for (size_t i = i0; i <= i1; ++i) {
            if (i >= j) continue; // g(i, j) is infinity.
            double val = g(i, j);
            if (val < column_minima[j-j0]) {
                column_minima[j-j0] = val;
                idxes[j-j0] = i;
            }
        }
    }
    return column_minima;
}

std::pair<double, size_t> kmeans_wilber::wilber(size_t n) {
  //std::cout << "call " << name() << " with lambda=" << lambda << std::endl;
    f.resize(n+1, 0);
    bestleft.resize(n+1, 0);
    f[0] = 0;
    size_t c = 0, r = 0;

    while (c < n) {
        //std::cout << "hello" << std::endl;
        // step 1
        size_t p = std::min(2*c - r + 1, n);
        // step 2
        {
            smawk(r, c, c+1, p);
            for (size_t j = c+1; j <= p; ++j) {
                f[j] = minima_values[j - ( c + 1)];
                bestleft[j] = argmins[j - ( c + 1)];
            }
        }
        // step 3
        if (c+1 <= p-1) {
            smawk(c + 1, p - 1, c + 2, p);
            const auto& H = minima_values;
            // step 4
            size_t j0 = p+1;
            for (size_t j = p; j >= c+2; --j) {
                if (H[j-(c+2)] < f[j]) j0 = j;
            }
            //step 5
            if (j0 == p+1) {
                c = p;
            } else {
                f[j0] = H[j0-(c+2)];
                bestleft[j0] = argmins[j0-(c+2)];
                r = c + 1;
                c = j0;
            }
        } else {
            c = p;
        }
    }
    // find length
    size_t m = n;
    size_t length = 0;
    while (m > 0) {
        m = bestleft[m];
        ++length;
    }
    return std::make_pair(f[n], length);

}
