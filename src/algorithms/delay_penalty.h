// SPDX-FileCopyrightText: 2026 ICT, CAS
// SPDX-License-Identifier: Apache-2.0
#pragma once

#include <cmath>
#include <cstddef>
#include <functional>
#include <limits>
#include <string>
#include <utility>
#include <vector>

namespace ecc {

// True when a buffer cell name matches hold-delay cell naming conventions
// (e.g. DLY1X6H7R, DEL1, DELAY_X1, *_DLY*).
bool isDelayCellName(const std::string& name);

// Discrete buffer descriptor for Alpert/Chu/Hu (ISPD'02) DAP precomputation.
// Units: input_cap and max_cap in Farads, area_um2 in um^2,
// evaluate(load_cap_F, in_slew_s) -> {delay_s, out_slew_s}.
struct DapBufferModel {
    std::string name;
    double input_cap = 0.0;
    double area_um2 = 0.0;
    double max_cap = std::numeric_limits<double>::infinity();
    std::function<std::pair<double, double>(double, double)> evaluate;
};

struct DapState {
    double delay = 0.0;       // Seconds
    double output_slew = 0.0; // Seconds
};

// Precomputed discrete buffer-chain delay penalty D(C_L) with slew propagation
// and (delay, output_slew) Pareto pruning (Alpert, Chu, Hu, ISPD'02).
//
// For sorted non-inverting buffers C_B1 <= C_B2 <= ... <= C_Bn:
//   - D(C_L) = 0 for C_L <= C_B1
//   - For C_L > C_B1, D(C_L) is the minimum extra delay of a discrete buffer
//     chain rooted at a minimum-cap buffer driving C_L, relative to driving
//     C_B1 directly, tabulated into a log-spaced LUT over [C_min, C_max] for
//     O(1) queries.
class DelayPenaltyTable {
  public:
    static constexpr std::size_t kDefaultTableSize = 3000;

    DelayPenaltyTable() = default;

    // Build D(C_L) table from discrete non-inverting buffer models.
    // - nominal_slew <= 0 auto-calibrates via FO4 self-consistent slew on C_B1.
    // - c_max <= 0 defaults to 100 * max(C_Bn, C_B1).
    static DelayPenaltyTable build(std::vector<DapBufferModel> buffers,
                                   double nominal_slew = 0.0,
                                   double c_max = 0.0,
                                   std::size_t table_size = kDefaultTableSize);

    bool valid() const { return !lut_.empty(); }
    double cMin() const { return c_min_; }
    double cMax() const { return c_max_; }
    double nominalSlew() const { return nominal_slew_; }
    std::size_t tableSize() const { return lut_.size(); }
    std::size_t bufferCount() const { return buffers_.size(); }

    // Exact discrete buffer-chain DP delay penalty D(C_L) in seconds.
    double evaluateExact(double load_cap) const;

    // O(1) log-spaced LUT query for D(C_L) in seconds (0 for C_L <= C_B1).
    double query(double load_cap) const;

    // Total DAP penalty delta in seconds:
    //   (D(c_p) - D(c_p0)) + (alpha_ps_per_um2 * 1e-12) * (area_p_um2 - area_p0_um2)
    double penaltyDelta(double c_p, double c_p0,
                        double area_p_um2, double area_p0_um2,
                        double alpha_ps_per_um2) const;

    // Joint driver + buffer tree DAP penalty delta in seconds:
    //   (D(c_p) - D(c_p0)) + (alpha_ps_per_um2 * 1e-12) *
    //                        ((area_p_um2 - area_p0_um2) + extra_buffer_area_um2)
    double jointPenaltyDelta(double c_p, double c_p0,
                             double area_p_um2, double area_p0_um2,
                             double extra_buffer_area_um2,
                             double alpha_ps_per_um2) const;

    // Prune (delay, output_slew) states to Pareto-optimal frontier.
    static void prunePareto(std::vector<DapState>& states);

  private:
    double rawChainDelay(double load_cap) const;

    std::vector<DapBufferModel> buffers_;
    std::vector<std::vector<DapState>> frontiers_;
    std::vector<double> lut_;
    double c_min_ = 0.0;
    double c_max_ = 0.0;
    double inv_log_ratio_ = 0.0;
    double top_slope_ = 0.0;
    double nominal_slew_ = 0.0;
    double base_delay_ = 0.0;
};

// Header-only adapter to construct a DelayPenaltyTable from DesignAnalysis
// without coupling delay_penalty.cpp to OpenDB/OpenSTA headers.
template <typename Analysis>
DelayPenaltyTable buildDelayPenaltyTable(
    const Analysis& analysis, double dbu_per_micron,
    double nominal_slew = 0.0, double c_max = 0.0,
    std::size_t table_size = DelayPenaltyTable::kDefaultTableSize) {
    const double dbu_sq =
        (std::isfinite(dbu_per_micron) && dbu_per_micron > 0.0)
            ? (dbu_per_micron * dbu_per_micron)
            : 1.0;
    std::vector<DapBufferModel> models;
    const auto& buffers = analysis.bufferChoices();
    models.reserve(buffers.size());
    for (const auto& buf : buffers) {
        if (!buf.master || !buf.cell || !buf.input || !buf.output) {
            continue;
        }
        const std::string name = buf.master->getName();
        if (isDelayCellName(name)) {
            continue;
        }
        const double cin = static_cast<double>(buf.input->capacitance());
        if (!std::isfinite(cin) || cin <= 0.0) {
            continue;
        }
        DapBufferModel spec;
        spec.name = name;
        spec.input_cap = cin;
        spec.area_um2 = buf.area / dbu_sq;
        spec.max_cap = std::isfinite(buf.max_cap) && buf.max_cap > 0.0
                           ? static_cast<double>(buf.max_cap)
                           : std::numeric_limits<double>::infinity();
        const auto cell_copy = buf;
        spec.evaluate = [&analysis, cell_copy](double cap,
                                               double in_slew) -> std::pair<double, double> {
            const auto [d, s] = analysis.predictedTiming(
                cell_copy, static_cast<float>(cap), static_cast<float>(in_slew));
            return {static_cast<double>(d), static_cast<double>(s)};
        };
        models.push_back(std::move(spec));
    }
    return DelayPenaltyTable::build(std::move(models), nominal_slew, c_max,
                                    table_size);
}

} // namespace ecc
