// SPDX-License-Identifier: Apache-2.0
#pragma once

#include <vector>

#include "odb/db.h"

namespace ecc {
class DesignSession;
class IncrementalAbacus;

struct UsefulSkewSettings {
    // Enable post-CTS dual-corner useful skew optimization before hold repair.
    bool enabled = true;
    // Maximum cumulative clock push per flip-flop as a fraction of clock period.
    double max_push_period_ratio = 0.22;
    // Maximum cumulative clock push per flip-flop in FO4 delay units (d_fo4).
    double max_push_fo4 = 10.0;
    // Hold margin to preserve across active scenes (seconds, from CLI/config).
    double hold_margin_s = 0.0;
    // Extra hold constraint safety guard in FO4 delay units (d_fo4).
    double hold_guard_fo4 = 0.30;
    // Maximum closed-loop solve -> insert -> STA verification rounds.
    unsigned max_rounds = 2;
    // Maximum FFs sharing a single inserted clock delay buffer chain.
    unsigned max_cluster_fanout = 8;
    // Maximum spatial HPWL of a shared cluster in standard-cell row heights.
    double max_cluster_hpwl_rows = 24.0;
    // Hard cap on inserted clock delay buffers across all rounds.
    unsigned max_buffers = 800;
};

struct UsefulSkewResult {
    unsigned rounds_accepted = 0;
    unsigned ffs_pushed = 0;
    unsigned buffers_inserted = 0;
    double setup_wns_before_s = 0.0;
    double setup_wns_after_s = 0.0;
    double setup_tns_before_s = 0.0;
    double setup_tns_after_s = 0.0;
    double hold_wns_before_s = 0.0;
    double hold_wns_after_s = 0.0;
    bool placement_legalized = false;
};

// Dual-corner post-CTS useful clock skew optimizer:
//   1. Calibrates technology anchors (d_fo4, clock slew, wire cap, row height)
//      directly from the loaded Liberty, LEF/OpenDB, and parasitics estimator.
//   2. Extracts exact pruned reg-to-reg setup (typ/max) and hold (typ+min)
//      difference constraints on the WNS critical band of propagated-clock FFs.
//   3. Solves minimum-perturbation clock pushes via binary search + SPFA.
//   4. Clusters nearby same-net FFs into shared load-calibrated clock delay
//      buffers legalized by IncrementalAbacus inside an EcoTransaction,
//      committing only when exact dual-corner OpenSTA confirms high-ROI WNS
//      gain without violating hold or DRV guardrails.
UsefulSkewResult runDualCornerUsefulSkew(
    DesignSession& session, const UsefulSkewSettings& settings,
    IncrementalAbacus* abacus,
    const std::vector<odb::dbInst*>& protected_instances,
    bool gr_mode);

struct ZeroDispPolishResult {
    unsigned swapped = 0;
    unsigned drv_fixed = 0;
    double setup_wns_before_s = 0.0;
    double setup_wns_after_s = 0.0;
    double setup_tns_before_s = 0.0;
    double setup_tns_after_s = 0.0;
    double hold_wns_before_s = 0.0;
    double hold_wns_after_s = 0.0;
    unsigned slew_before = 0;
    unsigned cap_before = 0;
    unsigned slew_after = 0;
    unsigned cap_after = 0;
    double elapsed_s = 0.0;
};

// Strictly zero-displacement (same/smaller width, same height, no buffers,
// no cell moves, no GR reroutes) dual-corner VT + drive polish on fresh
// post-setup GR parasitics before useful-skew and hold repair.
ZeroDispPolishResult runZeroDispSameFootprintPolish(
    DesignSession& session, double hold_margin_s,
    const std::vector<odb::dbInst*>& protected_instances);

} // namespace ecc
