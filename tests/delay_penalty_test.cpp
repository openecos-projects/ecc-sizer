// SPDX-FileCopyrightText: 2026 ICT, CAS
// SPDX-License-Identifier: Apache-2.0
#include "algorithms/delay_penalty.h"

#include <gtest/gtest.h>

#include <cmath>
#include <string>
#include <utility>
#include <vector>

namespace {

// Realistic NLDM-like buffer model with slew propagation:
//   delay(C, s_in) = t0 + R * C + k_slew * s_in
//   slew(C, s_in)  = hypot(0.25 * s_in, ln(9) * R * C + t_slew0)
ecc::DapBufferModel makeSyntheticBuffer(const std::string& name, double strength,
                                        double vt_scale = 1.0) {
    constexpr double kBaseCapF = 2.0e-15;    // 2 fF for X1
    constexpr double kBaseResOhm = 1200.0;   // 1.2 kOhm for X1
    constexpr double kBaseT0Sec = 20.0e-12;  // 20 ps intrinsic
    constexpr double kBaseAreaUm2 = 1.0;     // 1.0 um^2 for X1
    const double r = (kBaseResOhm / strength) * vt_scale;
    const double t0 = kBaseT0Sec * vt_scale;
    ecc::DapBufferModel model;
    model.name = name;
    model.input_cap = kBaseCapF * strength;
    model.area_um2 = kBaseAreaUm2 * strength;
    model.evaluate = [r, t0](double cap,
                             double in_slew) -> std::pair<double, double> {
        const double rc = r * cap;
        const double delay = t0 + rc + 0.18 * in_slew;
        const double out_slew =
            std::hypot(0.25 * in_slew, std::log(9.0) * rc + 8.0e-12);
        return {delay, out_slew};
    };
    return model;
}

std::vector<ecc::DapBufferModel> makeSyntheticLibrary() {
    std::vector<ecc::DapBufferModel> lib;
    for (double s : {1.0, 2.0, 4.0, 8.0, 16.0}) {
        lib.push_back(
            makeSyntheticBuffer("BUF_X" + std::to_string(int(s)) + "_RVT", s, 1.0));
        lib.push_back(
            makeSyntheticBuffer("BUF_X" + std::to_string(int(s)) + "_LVT", s, 0.85));
    }
    return lib;
}

} // namespace

TEST(DelayPenaltyTest, ZeroPenaltyAtOrBelowSmallestBufferCap) {
    const auto table = ecc::DelayPenaltyTable::build(makeSyntheticLibrary());
    ASSERT_TRUE(table.valid());
    EXPECT_EQ(table.tableSize(), ecc::DelayPenaltyTable::kDefaultTableSize);
    EXPECT_DOUBLE_EQ(table.cMin(), 2.0e-15);

    for (double c : {-1.0e-15, 0.0, 0.5e-15, 1.5e-15, 2.0e-15}) {
        EXPECT_DOUBLE_EQ(table.evaluateExact(c), 0.0);
        EXPECT_DOUBLE_EQ(table.query(c), 0.0);
    }
    EXPECT_GT(table.evaluateExact(2.5e-15), 0.0);
    EXPECT_GT(table.query(2.5e-15), 0.0);
}

TEST(DelayPenaltyTest, MonotonicityAcrossFullCapacitanceRange) {
    const auto table = ecc::DelayPenaltyTable::build(makeSyntheticLibrary());
    ASSERT_TRUE(table.valid());

    double prev_lut = 0.0;
    double prev_exact = 0.0;
    constexpr int kSamples = 400;
    const double log_min = std::log(table.cMin() * 0.5);
    const double log_max = std::log(table.cMax() * 2.0);
    for (int i = 0; i <= kSamples; ++i) {
        const double frac = static_cast<double>(i) / static_cast<double>(kSamples);
        const double c = std::exp(log_min + frac * (log_max - log_min));
        const double lut_val = table.query(c);
        const double exact_val = table.evaluateExact(c);
        EXPECT_GE(lut_val, prev_lut - 1e-18) << "LUT non-monotonic at C=" << c;
        EXPECT_GE(exact_val, prev_exact - 1e-18) << "Exact DP non-monotonic at C=" << c;
        prev_lut = lut_val;
        prev_exact = exact_val;
    }
}

TEST(DelayPenaltyTest, LutMatchesExactDpWithinHalfPercent) {
    const auto table = ecc::DelayPenaltyTable::build(makeSyntheticLibrary());
    ASSERT_TRUE(table.valid());

    constexpr int kSamples = 500;
    const double c_lo = table.cMin() * 1.02;
    const double c_hi = table.cMax() * 0.99;
    const double log_lo = std::log(c_lo);
    const double log_hi = std::log(c_hi);
    double max_rel_err = 0.0;
    for (int i = 0; i <= kSamples; ++i) {
        const double frac = static_cast<double>(i) / static_cast<double>(kSamples);
        const double c = std::exp(log_lo + frac * (log_hi - log_lo));
        const double exact = table.evaluateExact(c);
        const double approx = table.query(c);
        ASSERT_GT(exact, 0.0);
        const double rel_err = std::abs(approx - exact) / exact;
        max_rel_err = std::max(max_rel_err, rel_err);
        EXPECT_LT(rel_err, 0.005)
            << "LUT error >= 0.5% at C=" << c << " exact=" << exact
            << " lut=" << approx;
    }
    EXPECT_LT(max_rel_err, 0.005);
}

TEST(DelayPenaltyTest, MultiStageChainBeatsSingleSmallBufferForLargeLoad) {
    const auto table = ecc::DelayPenaltyTable::build(makeSyntheticLibrary());
    ASSERT_TRUE(table.valid());

    // Driving 500 fF directly with X1_LVT takes ~510 ps + t0; a multi-stage
    // discrete chain (X1 -> X4 -> X16 -> 500 fF) must be much faster.
    const auto x1_lvt = makeSyntheticBuffer("BUF_X1_LVT", 1.0, 0.85);
    const double single_stage_delay =
        x1_lvt.evaluate(500e-15, table.nominalSlew()).first -
        x1_lvt.evaluate(table.cMin(), table.nominalSlew()).first;
    const double dap_delay = table.query(500e-15);
    EXPECT_GT(dap_delay, 0.0);
    EXPECT_LT(dap_delay, single_stage_delay * 0.45);
}

TEST(DelayPenaltyTest, PreventsOversizedMaxDriverBlowup) {
    const auto table = ecc::DelayPenaltyTable::build(makeSyntheticLibrary());
    ASSERT_TRUE(table.valid());

    // Moderate net load of 40 fF driven by a combinational gate family X1..X32.
    // Without DAP, pure stage delay always picks X32.
    // With DAP (delay penalty + alpha=1.0 ps/um^2), an intermediate drive
    // strength strictly beats both X1 and X32.
    const double net_load_f = 40.0e-15;
    const double in_slew_s = table.nominalSlew();
    const double alpha_ps_per_um2 = 1.0;

    std::vector<double> strengths = {1.0, 2.0, 4.0, 8.0, 16.0, 32.0};
    const auto orig = makeSyntheticBuffer("GATE_X1", 1.0, 1.0);

    double best_raw_delay = std::numeric_limits<double>::infinity();
    double best_raw_strength = 0.0;
    double best_dap_cost = std::numeric_limits<double>::infinity();
    double best_dap_strength = 0.0;

    for (double s : strengths) {
        const auto cand = makeSyntheticBuffer("GATE_X" + std::to_string(int(s)), s, 1.0);
        const double stage_delay = cand.evaluate(net_load_f, in_slew_s).first;
        if (stage_delay < best_raw_delay) {
            best_raw_delay = stage_delay;
            best_raw_strength = s;
        }
        const double dap_penalty = table.penaltyDelta(
            cand.input_cap, orig.input_cap, cand.area_um2, orig.area_um2,
            alpha_ps_per_um2);
        const double total_cost = stage_delay + dap_penalty;
        if (total_cost < best_dap_cost) {
            best_dap_cost = total_cost;
            best_dap_strength = s;
        }
    }

    EXPECT_DOUBLE_EQ(best_raw_strength, 32.0);
    EXPECT_GT(best_dap_strength, 1.0);
    EXPECT_LT(best_dap_strength, 32.0);
}

TEST(DelayPenaltyTest, ParetoPruningAndPenaltyDeltaSign) {
    std::vector<ecc::DapState> states = {
        {10e-12, 50e-12},
        {12e-12, 60e-12}, // dominated by {10, 50}
        {12e-12, 40e-12}, // Pareto optimal (higher delay, better slew)
        {15e-12, 40e-12}, // dominated by {12, 40}
        {20e-12, 25e-12}, // Pareto optimal
    };
    ecc::DelayPenaltyTable::prunePareto(states);
    ASSERT_EQ(states.size(), 3u);
    EXPECT_DOUBLE_EQ(states[0].delay, 10e-12);
    EXPECT_DOUBLE_EQ(states[1].delay, 12e-12);
    EXPECT_DOUBLE_EQ(states[2].delay, 20e-12);

    const auto table = ecc::DelayPenaltyTable::build(makeSyntheticLibrary());
    // Same-size VT swap (identical C_in and Area) has zero DAP penalty.
    EXPECT_DOUBLE_EQ(table.penaltyDelta(4e-15, 4e-15, 2.0, 2.0, 1.0), 0.0);
    // Joint penalty adds buffer area cost alpha * extra_buffer_area_um2.
    const double base = table.penaltyDelta(4e-15, 2e-15, 2.0, 1.0, 1.5);
    const double joint =
        table.jointPenaltyDelta(4e-15, 2e-15, 2.0, 1.0, 3.0, 1.5);
    EXPECT_NEAR(joint - base, 3.0 * 1.5e-12, 1e-18);
}

TEST(DelayPenaltyTest, EmptyLibraryDegradesGracefully) {
    const auto table = ecc::DelayPenaltyTable::build({});
    EXPECT_FALSE(table.valid());
    EXPECT_DOUBLE_EQ(table.query(10e-15), 0.0);
    EXPECT_DOUBLE_EQ(table.evaluateExact(10e-15), 0.0);
    // Area penalty still applies even without buffers.
    EXPECT_NEAR(table.penaltyDelta(10e-15, 2e-15, 5.0, 1.0, 2.0), 8.0e-12, 1e-18);
}

TEST(DelayPenaltyTest, FiltersDelayCellsByNameAndOutlierDelay) {
    EXPECT_TRUE(ecc::isDelayCellName("DLY1X6H7R"));
    EXPECT_TRUE(ecc::isDelayCellName("DLY4X2H7L"));
    EXPECT_TRUE(ecc::isDelayCellName("DEL_X1"));
    EXPECT_TRUE(ecc::isDelayCellName("CLK_DELAY_X2"));
    EXPECT_FALSE(ecc::isDelayCellName("BUFX0P5H7L"));
    EXPECT_FALSE(ecc::isDelayCellName("BUF_X1"));

    auto lib = makeSyntheticLibrary();
    const auto baseline = ecc::DelayPenaltyTable::build(lib);
    ASSERT_TRUE(baseline.valid());

    // Add both named hold-delay cells (with tiny input cap!) and an unnamed
    // 10x slower hold-delay cell; neither should corrupt cMin() or D(C_L).
    auto named_dly = makeSyntheticBuffer("DLY1X6H7R", 0.5, 10.0);
    auto unnamed_dly = makeSyntheticBuffer("SPECIAL_BUF_X0P5", 0.5, 10.0);
    lib.push_back(named_dly);
    lib.push_back(unnamed_dly);
    const auto filtered = ecc::DelayPenaltyTable::build(lib);
    ASSERT_TRUE(filtered.valid());
    EXPECT_DOUBLE_EQ(filtered.cMin(), baseline.cMin());
    EXPECT_EQ(filtered.bufferCount(), baseline.bufferCount());
    EXPECT_NEAR(filtered.query(20e-15), baseline.query(20e-15), 1e-18);
}
