// SPDX-FileCopyrightText: 2026 ICT, CAS
// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "actions/netlist.h"
#include "repair/local_cone_evaluator.h"

#include <functional>
#include <optional>
#include <vector>

namespace odb {
class dbBTerm;
class dbInst;
class dbITerm;
class dbNet;
} // namespace odb

namespace sta {
class dbSta;
} // namespace sta

namespace ecc {

struct RepeaterTreeOptOptions {
    float slack_cutoff = 0.0f;
    unsigned max_trees = 48;
    unsigned max_commits = 24;
    unsigned min_depth = 2;
    unsigned min_internal_repeaters = 2;
    unsigned max_depth = 16;
    unsigned max_leaves = 1024;
    unsigned max_internal_repeaters = 256;
    // 0 => automatically derive from DesignAnalysis::techScale().repeaterFanoutCap().
    unsigned max_fanout_per_repeater = 0;
    // < 0 => automatically derived from DesignAnalysis::techScale() (d_fo4 & noiseFloor).
    float crit_leaf_band = -1.0f;
    float min_tree_delay = 0.0f;
    float min_local_gain = -1.0f;
    float min_local_gain_gr_mode = -1.0f;
    float min_gr_gain = -1.0f;
    unsigned max_gr_rollbacks = 4;
    int max_net_buffer_growth_per_tree = 12;
    int max_net_buffer_growth_depth1 = 8;
    int max_net_buffer_growth_depth2 = 8;
    // < 0 => physically governed by local placement density & gain/ROI gates
    // (no arbitrary global repeater-count quota).
    int max_total_net_buffer_growth = -1;
    // Deterministic stagnation stop after sweeping the primary WNS band
    // (0 => disabled; wall-clock budgets are disabled by default for 100%
    // load-independent reproducibility).
    unsigned max_consecutive_misses = 28;
    double time_budget_sec = 0.0;
    bool enable_dissolve = true;
    bool enable_inplace_polarity_swap = true;
    bool enable_parallel_single = true;
    bool enable_balanced_inv_tree = true;
    bool enable_balanced_buf_tree = true;
    bool enable_dual_polarity_vg = true;
    bool enable_hierarchical_super_sink_dp = true;
    bool enable_critical_branch_bypass = true;
    // When true, only allow topologies with net_repeater_delta <= 0
    // (ideal for post-rebuffer cleanup of redundant over-buffered repeaters).
    bool dissolve_only = false;
    // Also evaluate DualPolarityVgDp on critical unbuffered medium-fanout nets.
    bool include_unbuffered_medium_nets = false;
    bool check_hold = true;
    bool check_drv = true;
};

struct ExtractedRepeaterTree {
    struct Leaf {
        odb::dbITerm* iterm = nullptr;
        int x = 0;
        int y = 0;
        float slack = 0.0f;
        float slack_rise = 0.0f;
        float slack_fall = 0.0f;
        float capacitance = 0.0f;
        bool inverted = false;
        unsigned depth = 0;
    };

    odb::dbNet* root_net = nullptr;
    odb::dbITerm* root_driver_iterm = nullptr;
    odb::dbBTerm* root_driver_bterm = nullptr;
    odb::dbInst* root_inst = nullptr;
    int root_x = 0;
    int root_y = 0;
    unsigned root_direct_bterm_loads = 0;

    std::vector<odb::dbInst*> internal_repeaters;
    std::vector<odb::dbNet*> internal_nets;
    std::vector<Leaf> leaves;

    unsigned max_depth = 0;
    unsigned inv_count = 0;
    float worst_leaf_slack = 0.0f;
    float estimated_tree_delay = 0.0f;
};

struct RepeaterTreeOptResult {
    unsigned trees_extracted = 0;
    unsigned trees_attempted = 0;
    unsigned trees_committed = 0;
    unsigned gr_rollbacks = 0;
    unsigned dissolved_wins = 0;
    unsigned inplace_polarity_wins = 0;
    unsigned parallel_single_wins = 0;
    unsigned balanced_inv_wins = 0;
    unsigned balanced_buf_wins = 0;
    unsigned dual_pol_vg_wins = 0;
    unsigned super_sink_dp_wins = 0;
    unsigned critical_bypass_wins = 0;
    int net_repeater_delta = 0;
    unsigned inserted_repeaters = 0;
    unsigned removed_repeaters = 0;
    double elapsed_ms = 0.0;
};

// Polarity-aware multi-stage BUF/INV repeater tree optimizer.
//
// Extracts complete single-source BUF/INV repeater trees from critical nets,
// atomically dissolves redundant serial chains inside LocalConeEvaluator,
// evaluates a portfolio of clean-room topologies (direct dissolution, parallel
// 1-stage split, slack-stratified spatially-clustered balanced INV->INV and
// BUF->BUF trees with hybrid depth-2/3 overflow, and Lillis-Cheng-Lin
// 2-polarity Van Ginneken DP), co-tunes the local neighborhood via exact
// live OpenSTA, verifies exact boolean polarity on every leaf, and confirms
// only the single best winner per tree against authoritative global routing.
class RepeaterTreeOpt {
  public:
    static std::optional<ExtractedRepeaterTree>
    extractTree(odb::dbNet* seed_net, sta::dbSta* sta,
                const detail::DesignAnalysis& analysis,
                const DesignConstraints& constraints,
                const RepeaterTreeOptOptions& opts = {});

    static RepeaterTreeOptResult
    run(LocalConeEvaluator& evaluator, const DesignConstraints& constraints,
        const std::function<void()>& authoritative_gr_refresh,
        const std::function<void(const std::vector<odb::dbNet*>&)>&
            on_commit_dirty_nets = {},
        const RepeaterTreeOptOptions& opts = {});
};

} // namespace ecc
