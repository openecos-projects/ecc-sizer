// SPDX-FileCopyrightText: 2026 ICT, CAS
// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "design_analysis.h"

#include <functional>
#include <optional>
#include <string>

namespace ecc {

struct SensitivitySetupOptions {
    RepairCommonOptions common;
    // Phase A: Forward levelized slew/cap repair via in-place sizing (no buffers).
    bool run_fwd_fix_slew = true;
    unsigned fwd_slew_max_passes = 4;
    unsigned fwd_slew_batch_size = 64;
    // Enable Phase B timing tiers (false runs only Phase A FwdFixSlew).
    bool run_timing_tiers = true;
    // Phase B Tier 1: Dedicated zero-area same-drive faster-VT wave FIRST
    // (zero area growth, zero DreamPlace displacement, identical drive/input cap),
    // with its OWN trial budget so Tier 1 can never starve Tier-2 Drive upsizing.
    bool run_zero_area_vt = true;
    unsigned vt_max_passes = 8;
    unsigned vt_batch_size = 512;
    unsigned vt_max_trials = 24;
    unsigned vt_max_rejections_per_pass = 6;
    // Phase B Tier 2: Targeted sensitivity-guided Drive / joint (Drive+VT)
    // upsizing + slack-rich side-load downsize.
    unsigned max_passes = 16;
    unsigned max_candidates = 256;
    unsigned batch_size = 32;
    double batch_backoff = 0.5;
    // Dedicated Tier-2 Drive trial budget (Tier-1 VT has its own vt_max_trials).
    std::optional<unsigned> max_trials = 140;
    // Maximum single-candidate probe rejections within a single pass
    // (batch-halving steps are tracked separately so halving never starves probes).
    unsigned max_rejections_per_pass = 16;
    // Maximum single-wave drive-strength rank jump (0 = unlimited, rely purely on
    // 2-stage upstream delay penalty). Prevents reckless X0P5 -> X16 jumps.
    unsigned max_drive_step = 4;
    // Only consider area-growing drive upsizes on drivers with slack <=
    // drive_upsize_slack_fraction * WNS (in [0, 1]; 0 allows all negative-slack
    // drivers). Avoids widening lightly-violating cells that bloat displacement.
    float drive_upsize_slack_fraction = 0.45f;
    // Optional cap on total area-growing drive upsizes (zero-area VT swaps and
    // area-shrinking side-load downsizes are uncapped).
    std::optional<unsigned> max_drive_upsizes = 400;
    // Unlocked by default (std::nullopt = unlimited area growth) for Post-CTS setup.
    std::optional<double> max_area_growth;
    float min_improvement = 1e-13f;
    // Practical WNS noise guard (seconds) allowed when a wave delivers strong
    // TNS improvement, preventing false rejection from sub-ps noise.
    float wns_noise_tolerance = 2e-12f;
    // Minimum slack for side-load downsize eligibility on violating/critical nets.
    float side_load_slack_margin = 0.0f;
    // If true and runtime.prepare is set, run ONE final legalization + refresh at
    // the end of the stage (committed unconditionally, no whole-stage rollback).
    bool final_legalize = true;

    void validate() const;
};

struct SensitivitySetupResult {
    bool ok = false;
    bool converged = false;
    std::string message;
    unsigned fwd_slew_passes = 0;
    unsigned fwd_slew_resized = 0;
    unsigned fwd_slew_downsized_loads = 0;
    unsigned fwd_slew_vt_swaps = 0;
    unsigned accepted_batches = 0;
    unsigned rejected_batches = 0;
    unsigned attempted_batches = 0;
    unsigned refreshes = 0;
    unsigned rollback_refreshes = 0;
    unsigned resized_cells = 0;
    unsigned downsized_loads = 0;
    unsigned vt_swaps = 0;
    bool final_legalized = false;
    double fwd_slew_ms = 0.0;
    double candidate_ms = 0.0;
    double refresh_ms = 0.0;
    double measure_ms = 0.0;
    double final_prepare_ms = 0.0;
    double elapsed_ms = 0.0;
    DesignMetrics before;
    DesignMetrics after;
};

// OpenSTA-exact sensitivity-guided gate/FF sizing engine (no buffer insertion):
// Phase A (FwdFixSlew): forward levelized slew/cap repair via joint (Drive, VT)
// upsize + slack-rich side-load downsize.
// Phase B (Sensitivity Sizing): path-criticality weighted 2-stage net delay gain
// (delta_d_cur - delta_d_prev) wave sizing with OpenSTA exact incremental timing,
// no per-trial legalization, and one unconditional final legalization when requested.
class SensitivitySetupRepairer {
  public:
    static SensitivitySetupResult run(odb::dbBlock* block, sta::dbSta* sta,
                                      const std::function<void()>& refresh,
                                      const SensitivitySetupOptions& options = {},
                                      const RepairRuntime& runtime = {});
};

struct SensitivityPowerOptions {
    RepairCommonOptions common;
    unsigned max_passes = 8;
    unsigned max_candidates = 256;
    unsigned batch_size = 32;
    double batch_backoff = 0.5;
    std::optional<unsigned> max_trials = 64;
    unsigned max_rejections_per_pass = 8;
    // Positive-slack floor required on a driver output to be eligible for recovery.
    float slack_margin = 0.0f;
    double min_relative_improvement = 1e-6;
    double min_absolute_improvement = 0.0;
    // Run ONE final legalization + refresh at the end if edits were committed.
    bool final_legalize = true;

    void validate() const;
};

struct SensitivityPowerMetrics {
    DesignMetrics design;
    double leakage = 0.0;
    double internal = 0.0;
    double switching = 0.0;
    double total = 0.0;
};

struct SensitivityPowerResult {
    bool ok = false;
    std::string message;
    unsigned accepted_batches = 0;
    unsigned rejected_batches = 0;
    unsigned attempted_batches = 0;
    unsigned refreshes = 0;
    unsigned rollback_refreshes = 0;
    unsigned downsized_cells = 0;
    unsigned vt_swaps = 0;
    bool final_legalized = false;
    double elapsed_ms = 0.0;
    SensitivityPowerMetrics before;
    SensitivityPowerMetrics after;
};

// Leakage power recovery over positive-slack combinational and sequential cells
// using joint downsize / higher-VT (VtGroups) swaps. Enforces strictly zero Setup
// WNS/TNS regression (and respects check_hold/check_drv tolerances), rolling back
// any wave that degrades Setup.
class SensitivityPowerRepairer {
  public:
    static SensitivityPowerResult run(odb::dbBlock* block, sta::dbSta* sta,
                                      const std::function<void()>& refresh,
                                      const SensitivityPowerOptions& options = {},
                                      const RepairRuntime& runtime = {});
};

namespace detail {
class CellCandidates;
class LoadDownsizePlanner;

enum class SizingOpKind : uint8_t {
    ZeroAreaVt = 0,
    SideLoadDownsize = 1,
    DriverResize = 2
};

struct DriverSizingMove {
    SizingOpKind kind = SizingOpKind::DriverResize;
    odb::dbInst* inst = nullptr;
    odb::dbMaster* master = nullptr;
    double active_slack_gain = 0.0;
    double added_area = 0.0;
    double added_leakage = 0.0;
    bool zero_displacement = false;
    bool is_vt = false;
    std::vector<std::pair<odb::dbNet*, float>> upstream_cap_deltas;
    std::vector<std::pair<odb::dbInst*, odb::dbMaster*>> companion_swaps;
};

std::vector<DriverSizingMove> probeDriverSizingMoves(
    DesignAnalysis& analysis, CellCandidates& cells,
    LoadDownsizePlanner* load_planner, sta::dbSta* sta, const NetState& state,
    const std::unordered_map<odb::dbNet*, const NetState*>& net_to_state,
    const std::unordered_map<odb::dbInst*, const NetState*>& driven_by_inst,
    const RepairCommonOptions& common, float side_load_slack_margin,
    unsigned max_drive_step, bool zero_displacement_only,
    bool require_load_check);
} // namespace detail

} // namespace ecc
