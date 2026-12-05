// SPDX-FileCopyrightText: 2026 ICT, CAS
// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "design_analysis.h"
#include "repair/runtime.h"

#include <cstdint>
#include <functional>
#include <optional>
#include <string>
#include <unordered_set>

namespace est {
class EstimateParasitics;
} // namespace est
namespace odb {
class dbNet;
} // namespace odb
namespace rsz {
class Resizer;
} // namespace rsz

namespace ecc {

struct ConeOptSettings {
    // Multi-phase cone-guided setup scheduling:
    //   0. Zero-displacement pre-pass (same-footprint VT/sizing/pinswap/FF)
    //   1. Wide-band pass   (wide-cone multi-operator ROI annealing)
    //   2. TNS-band pass    (medium slack bands + stalled-window endpoint skip)
    //   3. WNS-focus pass   (over-target margin + narrow bands + all operators)
    //   3.5 Detour recovery (optional post-legalize congestion-detour pass)
    //   4. Polish           (post-legalize zero-displacement cushion polish)
    bool run_zero_disp_prepass = true;
    bool run_wide_band = true;
    bool run_tns_band = true;
    bool run_wns_focus = true;
    bool run_detour_opt = false;
    bool run_area_recovery = true;
    bool run_post_legalize_polish = true;
    bool final_legalize = true;
    bool rollback_on_legalize_blowup = true;

    std::optional<double> max_area_growth;
    std::optional<unsigned> max_inserted_buffers;
    // Optional total trial cap across all phases (nullopt uses dedicated
    // per-phase budgets so early passes never starve WNS-focus or polish).
    std::optional<unsigned> max_trials;
    unsigned zero_disp_max_trials = 35;
    unsigned wide_band_max_trials = 130;
    unsigned tns_band_max_trials = 115;
    unsigned wns_focus_max_trials = 135;
    bool wns_vg_hold_roi = false;
    unsigned detour_max_trials = 55;
    unsigned polish_max_trials = 40;

    unsigned swap_batch_size = 56;
    unsigned buffer_batch_size = 4;
    unsigned max_drive_step = 8;
    double cap_ledger_ratio = 0.22;
    double wns_over_target_d_std = 0.75;
    double dap_area_weight = 0.65;
    float side_load_slack_margin = 0.0f;
    float min_improvement = 0.0f;
    // Auto-derived from TechDesignScale when < 0.
    float wns_noise_tolerance = -1.0f;

    void validate() const;
};

struct ConeOptOptions : ConeOptSettings {
    RepairCommonOptions common;
    void validate() const;
};

struct ConeOptRuntime : RepairRuntime {
    // Fast STA-only update used when incremental parasitics are not active.
    std::function<void()> fast_refresh;
    // Granular incremental refresh: (update_arrivals, update_requireds, check_supplies).
    // Allows speculative trials to skip full-chip findRequireds() and supply scans,
    // and immediate-retry rollbacks to sync parasitics/GR without recomputing STA!
    std::function<void(bool, bool, bool)> incremental_refresh;
    // Reconnect supply pins for newly committed instances.
    std::function<void()> reconnect_supplies;
    // Optional sub-timer breakdown string for ConeOpt summary logging.
    std::function<std::string()> refresh_profile_summary;
    // Authoritative parasitic + STA update (e.g. full global routing) invoked
    // after full-chip DreamPlace legalization.
    std::function<void()> authoritative_refresh;
    // Congestion-aware full global routing refresh with explicit minimum
    // rip-up/reroute congestion iterations (e.g. 30..50 matching signoff GR).
    std::function<void(int)> congestion_refresh;
    // Invoked immediately before full-chip DreamPlace legalization so GR move
    // observers never collide with bulk placement updates.
    std::function<void()> suspend_incremental_gr;
    std::function<void()> resume_incremental_gr;
    // Fast local transactional evaluation hooks (suppresses GR dirty-net
    // callbacks during speculative local Steiner-RC trials, and marks only
    // accepted winner nets dirty before incremental GR commit).
    est::EstimateParasitics* parasitics_estimator = nullptr;
    std::function<void(bool)> set_local_eval_paused;
    std::function<void(const std::vector<odb::dbNet*>&, bool)>
        mark_nets_dirty_for_gr;
    // Drain all OpenDB/GR-observed dirty net & inst IDs (including Abacus
    // bystander moves and undoEco rollbacks) into DesignAnalysis incremental
    // invalidation sets.
    std::function<void(std::unordered_set<uint32_t>&,
                       std::unordered_set<uint32_t>&)>
        drain_dirty_analysis_ids;
    // Right-side site padding propagated to IncrementalAbacus so live ECO
    // legalization preserves the same inter-cell spacing as DreamPlace.
    unsigned dp_padding = 0;
};

struct ConeOptResult {
    bool ok = false;
    bool converged = false;
    bool final_legalized = false;
    unsigned final_legalized_pad_sites = 0;
    bool legalize_rolled_back = false;
    std::string message;

    unsigned attempted_batches = 0;
    unsigned accepted_batches = 0;
    unsigned rejected_batches = 0;
    unsigned refreshes = 0;
    unsigned fast_refreshes = 0;
    unsigned rollback_refreshes = 0;

    // Operator breakdown across accepted commits:
    unsigned vt_swaps = 0;
    unsigned pin_swaps = 0;
    unsigned endpoint_ff_swaps = 0;
    unsigned side_load_downsizes = 0;
    unsigned driver_resizes = 0;
    unsigned compound_resizes = 0;
    unsigned chain_resizes = 0;
    unsigned unbuffered_nets = 0;
    unsigned tree_rebuffers = 0;
    unsigned inverter_pairs = 0;
    unsigned cloned_gates = 0;
    unsigned logic_restructures = 0;
    unsigned gate_moves = 0;
    int net_buffer_delta = 0;
    unsigned inserted_buffers = 0;
    unsigned joint_dap_commits = 0;

    // Phase commit breakdown:
    unsigned zero_disp_commits = 0;
    unsigned wide_band_commits = 0;
    unsigned tns_band_commits = 0;
    unsigned wns_focus_commits = 0;
    unsigned detour_commits = 0;
    unsigned polish_commits = 0;
    unsigned area_recovery_overdrive = 0;
    unsigned area_recovery_resized = 0;
    unsigned area_recovery_deleted_bufs = 0;
    double area_recovery_ms = 0.0;
    unsigned skipped_endpoints_peak = 0;

    double cone_ms = 0.0;
    double probe_ms = 0.0;
    double refresh_ms = 0.0;
    double measure_ms = 0.0;
    double legalize_ms = 0.0;
    double elapsed_ms = 0.0;

    DesignMetrics before;
    DesignMetrics after;
};

// Unified Critical-Cone Multi-Operator Setup Optimizer.
class ConeOptRepairer {
  public:
    static ConeOptResult run(odb::dbBlock* block, sta::dbSta* sta,
                             const std::function<void()>& refresh,
                             rsz::Resizer* resizer = nullptr,
                             const ConeOptOptions& options = {},
                             const ConeOptRuntime& runtime = {});
};

} // namespace ecc
