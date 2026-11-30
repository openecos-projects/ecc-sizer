// SPDX-FileCopyrightText: 2026 ICT, CAS
// SPDX-License-Identifier: Apache-2.0
#include "algorithms/delay_penalty.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <limits>
#include <tuple>

namespace ecc {

bool isDelayCellName(const std::string& name) {
    if (name.empty()) {
        return false;
    }
    std::string upper;
    upper.reserve(name.size());
    for (unsigned char ch : name) {
        upper.push_back(static_cast<char>(std::toupper(ch)));
    }
    if (upper.rfind("DLY", 0) == 0 || upper.rfind("DEL", 0) == 0) {
        return true;
    }
    return upper.find("DELAY") != std::string::npos ||
           upper.find("_DLY") != std::string::npos ||
           upper.find("_DEL") != std::string::npos;
}

namespace {

constexpr double kCapRelEps = 1e-9;
constexpr double kParetoEps = 1e-18;
constexpr double kPsToSec = 1e-12;
constexpr double kDefaultSeedSlewSec = 50e-12;
constexpr std::size_t kMaxFrontierStates = 64;

bool validTiming(double delay, double slew) {
    return std::isfinite(delay) && std::isfinite(slew) && delay >= 0.0 &&
           slew >= 0.0;
}

double calibrateNominalSlew(const DapBufferModel& smallest,
                            double requested_slew) {
    if (std::isfinite(requested_slew) && requested_slew > 0.0) {
        return requested_slew;
    }
    double slew = kDefaultSeedSlewSec;
    const double fo4_cap = 4.0 * smallest.input_cap;
    for (int iter = 0; iter < 6; ++iter) {
        const auto [d, s] = smallest.evaluate(fo4_cap, slew);
        if (!validTiming(d, s) || s <= 0.0) {
            break;
        }
        slew = s;
    }
    return slew;
}

} // namespace

void DelayPenaltyTable::prunePareto(std::vector<DapState>& states) {
    if (states.size() <= 1) {
        return;
    }
    std::sort(states.begin(), states.end(),
              [](const DapState& a, const DapState& b) {
                  if (a.delay != b.delay) {
                      return a.delay < b.delay;
                  }
                  return a.output_slew < b.output_slew;
              });
    std::vector<DapState> frontier;
    frontier.reserve(states.size());
    double best_slew = std::numeric_limits<double>::infinity();
    for (const auto& state : states) {
        if (!validTiming(state.delay, state.output_slew)) {
            continue;
        }
        if (state.output_slew + kParetoEps < best_slew) {
            best_slew = state.output_slew;
            frontier.push_back(state);
        }
    }
    if (frontier.size() > kMaxFrontierStates) {
        // Uniformly subsample interior points while preserving both extremes
        // (minimum delay and minimum output slew).
        std::vector<DapState> reduced;
        reduced.reserve(kMaxFrontierStates);
        reduced.push_back(frontier.front());
        const double step = static_cast<double>(frontier.size() - 1) /
                            static_cast<double>(kMaxFrontierStates - 1);
        for (std::size_t k = 1; k + 1 < kMaxFrontierStates; ++k) {
            const auto idx = static_cast<std::size_t>(std::llround(k * step));
            reduced.push_back(frontier[std::min(idx, frontier.size() - 2)]);
        }
        reduced.push_back(frontier.back());
        frontier = std::move(reduced);
    }
    states.swap(frontier);
}

DelayPenaltyTable DelayPenaltyTable::build(std::vector<DapBufferModel> buffers,
                                           double nominal_slew, double c_max,
                                           std::size_t table_size) {
    DelayPenaltyTable table;
    // Filter to valid non-inverting, non-delay buffers with positive finite input cap.
    std::vector<DapBufferModel> clean;
    clean.reserve(buffers.size());
    for (auto& buf : buffers) {
        if (buf.evaluate && !isDelayCellName(buf.name) &&
            std::isfinite(buf.input_cap) && buf.input_cap > 0.0) {
            clean.push_back(std::move(buf));
        }
    }
    if (clean.empty()) {
        return table;
    }
    // Filter out extreme intrinsic-delay outlier cells (unnamed hold-delay cells)
    // whose self-loaded delay exceeds 3x the library median.
    if (clean.size() >= 3) {
        const double probe_slew =
            (std::isfinite(nominal_slew) && nominal_slew > 0.0)
                ? nominal_slew
                : kDefaultSeedSlewSec;
        std::vector<double> self_delays;
        self_delays.reserve(clean.size());
        std::vector<double> per_buf_delay(clean.size(),
                                          std::numeric_limits<double>::infinity());
        for (std::size_t i = 0; i < clean.size(); ++i) {
            const auto [d, s] = clean[i].evaluate(clean[i].input_cap, probe_slew);
            if (validTiming(d, s)) {
                per_buf_delay[i] = d;
                self_delays.push_back(d);
            }
        }
        if (self_delays.size() >= 3) {
            std::sort(self_delays.begin(), self_delays.end());
            const double median = self_delays[self_delays.size() / 2];
            if (median > 0.0) {
                const double cutoff = 3.0 * median;
                std::vector<DapBufferModel> filtered;
                filtered.reserve(clean.size());
                for (std::size_t i = 0; i < clean.size(); ++i) {
                    if (per_buf_delay[i] <= cutoff) {
                        filtered.push_back(std::move(clean[i]));
                    }
                }
                if (!filtered.empty()) {
                    clean = std::move(filtered);
                }
            }
        }
    }
    std::sort(clean.begin(), clean.end(),
              [](const DapBufferModel& a, const DapBufferModel& b) {
                  return std::make_tuple(a.input_cap, a.area_um2, a.name) <
                         std::make_tuple(b.input_cap, b.area_um2, b.name);
              });

    table.buffers_ = std::move(clean);
    table.c_min_ = table.buffers_.front().input_cap;
    const double max_buf_cap = table.buffers_.back().input_cap;
    const double default_c_max = std::max(100.0 * max_buf_cap, 2.0 * table.c_min_);
    table.c_max_ = (std::isfinite(c_max) && c_max > table.c_min_)
                       ? std::max(c_max, 2.0 * max_buf_cap)
                       : default_c_max;
    table.nominal_slew_ =
        calibrateNominalSlew(table.buffers_.front(), nominal_slew);

    const std::size_t n = table.buffers_.size();
    table.frontiers_.resize(n);

    // Base stage: all minimum-cap buffers (including equal-cap VT flavors)
    // start with zero upstream delay penalty and the calibrated nominal slew.
    double base_delay = std::numeric_limits<double>::infinity();
    const double base_cap_tol = table.c_min_ * (1.0 + kCapRelEps);
    for (std::size_t i = 0; i < n; ++i) {
        if (table.buffers_[i].input_cap <= base_cap_tol) {
            table.frontiers_[i].push_back({0.0, table.nominal_slew_});
            const auto [d, s] =
                table.buffers_[i].evaluate(table.c_min_, table.nominal_slew_);
            if (validTiming(d, s)) {
                base_delay = std::min(base_delay, d);
            }
        }
    }
    if (!std::isfinite(base_delay)) {
        table.buffers_.clear();
        table.frontiers_.clear();
        return table;
    }
    table.base_delay_ = base_delay;

    // Discrete buffer-chain DP with (delay, output_slew) Pareto pruning:
    // For each buffer B_i with C_{B_i} > C_{B_1}, compute the Pareto frontier
    // of chains ending at a strictly smaller buffer B_j driving C_{B_i}.
    for (std::size_t i = 0; i < n; ++i) {
        if (!table.frontiers_[i].empty()) {
            continue;
        }
        const double target_cap = table.buffers_[i].input_cap;
        const double strict_limit = target_cap * (1.0 - kCapRelEps);
        std::vector<DapState> states;
        for (std::size_t j = 0; j < i; ++j) {
            if (table.buffers_[j].input_cap >= strict_limit ||
                table.frontiers_[j].empty()) {
                continue;
            }
            for (const auto& prev : table.frontiers_[j]) {
                const auto [step_delay, out_slew] =
                    table.buffers_[j].evaluate(target_cap, prev.output_slew);
                if (validTiming(step_delay, out_slew)) {
                    states.push_back({prev.delay + step_delay, out_slew});
                }
            }
        }
        prunePareto(states);
        table.frontiers_[i] = std::move(states);
    }

    // Populate log-spaced LUT over [C_min, C_max] for O(1) queries.
    const std::size_t entries = std::max<std::size_t>(2, table_size);
    table.lut_.resize(entries, 0.0);
    const double log_ratio = std::log(table.c_max_ / table.c_min_);
    table.inv_log_ratio_ = (log_ratio > 0.0) ? (1.0 / log_ratio) : 0.0;
    table.lut_[0] = 0.0;
    double prev_c = table.c_min_;
    for (std::size_t k = 1; k < entries; ++k) {
        const double frac =
            static_cast<double>(k) / static_cast<double>(entries - 1);
        const double c = table.c_min_ * std::exp(frac * log_ratio);
        const double val = table.evaluateExact(c);
        // Enforce monotonicity in case of minor NLDM table non-monotonicities.
        table.lut_[k] = std::max(table.lut_[k - 1], val);
        if (k + 1 == entries && c > prev_c) {
            table.top_slope_ =
                std::max(0.0, (table.lut_[k] - table.lut_[k - 1]) / (c - prev_c));
        }
        prev_c = c;
    }
    return table;
}

double DelayPenaltyTable::rawChainDelay(double load_cap) const {
    double best = std::numeric_limits<double>::infinity();
    const double strict_limit = load_cap * (1.0 - kCapRelEps);
    for (std::size_t j = 0; j < buffers_.size(); ++j) {
        if (buffers_[j].input_cap >= strict_limit &&
            buffers_[j].input_cap > c_min_ * (1.0 + kCapRelEps)) {
            continue;
        }
        if (frontiers_[j].empty()) {
            continue;
        }
        for (const auto& prev : frontiers_[j]) {
            const auto [step_delay, out_slew] =
                buffers_[j].evaluate(load_cap, prev.output_slew);
            if (validTiming(step_delay, out_slew)) {
                best = std::min(best, prev.delay + step_delay);
            }
        }
    }
    return best;
}

double DelayPenaltyTable::evaluateExact(double load_cap) const {
    if (buffers_.empty() || !std::isfinite(load_cap) || load_cap <= c_min_) {
        return 0.0;
    }
    const double raw = rawChainDelay(load_cap);
    if (!std::isfinite(raw)) {
        return 0.0;
    }
    return std::max(0.0, raw - base_delay_);
}

double DelayPenaltyTable::query(double load_cap) const {
    if (lut_.empty() || !std::isfinite(load_cap) || load_cap <= c_min_) {
        return 0.0;
    }
    if (load_cap >= c_max_) {
        return lut_.back() + top_slope_ * (load_cap - c_max_);
    }
    const double scaled =
        std::log(load_cap / c_min_) * inv_log_ratio_ *
        static_cast<double>(lut_.size() - 1);
    const auto idx = static_cast<std::size_t>(scaled);
    if (idx + 1 >= lut_.size()) {
        return lut_.back();
    }
    const double frac = scaled - static_cast<double>(idx);
    return lut_[idx] * (1.0 - frac) + lut_[idx + 1] * frac;
}

double DelayPenaltyTable::penaltyDelta(double c_p, double c_p0,
                                       double area_p_um2, double area_p0_um2,
                                       double alpha_ps_per_um2) const {
    return jointPenaltyDelta(c_p, c_p0, area_p_um2, area_p0_um2, 0.0,
                             alpha_ps_per_um2);
}

double DelayPenaltyTable::jointPenaltyDelta(double c_p, double c_p0,
                                            double area_p_um2,
                                            double area_p0_um2,
                                            double extra_buffer_area_um2,
                                            double alpha_ps_per_um2) const {
    const double d_delta = query(c_p) - query(c_p0);
    const double area_delta_um2 =
        (area_p_um2 - area_p0_um2) + extra_buffer_area_um2;
    const double alpha_sec_per_um2 = alpha_ps_per_um2 * kPsToSec;
    return d_delta + alpha_sec_per_um2 * area_delta_um2;
}

} // namespace ecc
