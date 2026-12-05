// SPDX-License-Identifier: Apache-2.0
#pragma once
#include <algorithm>
#include <cassert>
#include <cmath>
#include <span>
#include <cstddef>

namespace ecc::detail {
// Unified piecewise cost denominator D(C):
//   C >= 0 -> D(C) = 1 + C
//   C <  0 -> D(C) = 1 / sqrt(1 - 2C)  (rewards area/cap-shrinking moves)
inline double costDenominator(double norm_cost) {
    if (!std::isfinite(norm_cost)) {
        return 1e9;
    }
    if (norm_cost >= 0.0) {
        return 1.0 + norm_cost;
    }
    return 1.0 / std::sqrt(std::max(1.0, 1.0 - 2.0 * norm_cost));
}

inline double vgNetRoi(double setup_gain, double hold_price, double normalized_cost,
                       double weight) {
    return (setup_gain - hold_price) / costDenominator(normalized_cost) * weight;
}

// Units are seconds of setup benefit. High headroom costs 0.05 per second
// consumed, the last quarter FO4 costs 0.8, and new violations cost 3.
// Charge the worst loss plus breadth of newly negative slack at other pins.
inline double vgHoldPrice(std::span<const float> before, std::span<const float> after,
                          double fo4) {
    assert(before.size() == after.size());
    const double margin = 0.25 * fo4;
    auto debt = [margin](double slack) {
        return -0.05 * slack + 0.75 * std::max(0.0, margin - slack) +
               2.2 * std::max(0.0, -slack);
    };
    double worst = 0.0, negative_sum = 0.0, negative_max = 0.0;
    for (size_t i = 0; i < before.size(); ++i) {
        if (!std::isfinite(before[i]) || !std::isfinite(after[i]))
            continue;
        worst = std::max(worst, debt(after[i]) - debt(before[i]));
        const double loss =
            std::max(0.0f, std::min(0.0f, before[i]) - std::min(0.0f, after[i]));
        negative_sum += loss;
        negative_max = std::max(negative_max, loss);
    }
    return worst + 0.25 * (negative_sum - negative_max);
}
} // namespace ecc::detail
