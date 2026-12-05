// SPDX-FileCopyrightText: 2026 ICT, CAS
// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "actions/incremental_abacus.h"
#include "actions/netlist.h"
#include "algorithms/cell_candidates.h"
#include "design_analysis.h"

#include <cstdint>
#include <functional>
#include <limits>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace est {
class EstimateParasitics;
} // namespace est

namespace odb {
class dbBlock;
class dbBTerm;
class dbInst;
class dbITerm;
class dbNet;
} // namespace odb

namespace sta {
class dbSta;
class Edge;
class Net;
class TimingArc;
class Vertex;
} // namespace sta

namespace ecc {

struct LocalConeMetrics {
    float global_wns = 0.0f;
    float global_tns = 0.0f;
    float global_hold_wns = 0.0f;
    float global_hold_tns = 0.0f;
    float cone_worst_slack = std::numeric_limits<float>::infinity();
    float cone_tns = 0.0f;
    std::vector<float> hold_at_boundary;
    unsigned local_slew_vios = 0;
    unsigned local_cap_vios = 0;
    unsigned local_fanout_vios = 0;
    float worst_slew_ratio = 0.0f;
    float worst_cap_ratio = 0.0f;
    float worst_fanout_ratio = 0.0f;

    unsigned totalLocalDrv() const {
        return local_slew_vios + local_cap_vios + local_fanout_vios;
    }
};

// Frozen 2-hop cone boundary required-time snapshot:
// Captures pre-trial setup & hold required times at the invariant downstream
// boundary of a cone (1-hop combinational sink outputs + sequential/port
// endpoints) so speculative trials can evaluate exact 2-hop NLDM slew-to-delay
// slack & DRV in <0.4ms via incremental forward findArrivals(level) WITHOUT
// triggering O(N_chip) full-graph findRequireds() traversals.
struct FrozenConeBoundary {
    struct OutArcRef {
        sta::Vertex* to_vertex = nullptr;
        int in_rf_idx = -1;
        int out_rf_idx = -1;
        size_t ap_index = 0;
        float orig_delay = 0.0f;
    };
    struct PinReq {
        sta::Vertex* vertex = nullptr;
        float orig_slk_max_r = std::numeric_limits<float>::infinity();
        float orig_slk_max_f = std::numeric_limits<float>::infinity();
        float orig_arr_max_r = 0.0f;
        float orig_arr_max_f = 0.0f;
        float orig_slk_min_r = std::numeric_limits<float>::infinity();
        float orig_slk_min_f = std::numeric_limits<float>::infinity();
        float orig_arr_min_r = 0.0f;
        float orig_arr_min_f = 0.0f;
        OutArcRef crit_out_r{};
        OutArcRef crit_out_f{};
    };
    std::vector<PinReq> pins;
    std::vector<PinReq> fanin_guards;
    float ref_global_wns = 0.0f;
    float ref_global_tns = 0.0f;
    float ref_global_hold_wns = 0.0f;
};

struct LocalTuneOptions {
    unsigned max_rounds = 2;
    unsigned max_insts = 12;
    unsigned max_candidates_per_inst = 3;
    float slew_repair_ratio = 0.74f;
    float cap_repair_ratio = 0.86f;
    // < 0 => auto-derived from DesignAnalysis::techScale() (1.67 * d_fo4 / 0.5 * noiseFloor).
    float sibling_downsize_margin = -1.0f;
    float min_slack_gain = -1.0f;
    bool allow_downsize = true;
    bool allow_sequential = true;
    bool check_hold = true;
    bool zero_displacement_only = false;
};

struct LocalTuneStats {
    unsigned drv_fixes = 0;
    unsigned upsizes = 0;
    unsigned downsizes = 0;
    unsigned evaluated_candidates = 0;
};

// Native transactional local evaluation engine for heavyweight multi-cell
// setup optimizations.
//
// Evaluates speculative netlist / sizing / repeater-tree trials directly on
// OpenDB inside a nested EcoTransaction + IncrementalAbacus transaction while
// pausing global-router dirty-net callbacks, updating ONLY touched local nets
// via fast FLUTE Steiner RC + live incremental OpenSTA, and performing exact
// 1-hop coordinate sizing before either:
//   - rolling back with exact GR-RC restoration (zero FastRoute hysteresis), or
//   - committing and marking only the accepted winner's nets dirty for GR.
class LocalConeEvaluator {
  public:
    class TrialScope;

    LocalConeEvaluator(
        odb::dbBlock* block, sta::dbSta* sta, detail::DesignAnalysis* analysis,
        detail::CellCandidates* cells, IncrementalAbacus* abacus,
        est::EstimateParasitics* estimator, const RepairCommonOptions* common,
        std::function<void()> fallback_refresh = {},
        std::function<void(bool)> set_local_eval_paused = {},
        std::function<void(const std::vector<odb::dbNet*>&, bool)>
            mark_nets_dirty_for_gr = {});

    bool canUseLocalSteinerRc() const;
    bool hasGrRoutes() const;

    // Update FLUTE Steiner parasitics on ONLY the supplied live nets and run
    // live incremental OpenSTA (falls back to fallback_refresh_ when no
    // EstimateParasitics instance is attached).
    void refreshLocalNets(const std::vector<odb::dbNet*>& nets,
                          bool topology_changed = true,
                          bool update_requireds = true,
                          bool run_find_all_arrivals = true) const;

    // Fast sizing-only incremental update: re-estimates Steiner RC ONLY on
    // geometry-changed nets (when width changed or neighbors shifted), marks
    // pin-cap-only nets delay-invalid in O(1), skips Network::clear(), and
    // optionally skips backward required propagation and full-chip
    // findAllArrivals() when callers evaluate lazily against a FrozenConeBoundary.
    void refreshLocalSizing(const std::vector<odb::dbNet*>& geom_changed_nets,
                            const std::vector<odb::dbNet*>& pin_cap_only_nets,
                            bool update_requireds = true,
                            bool run_find_all_arrivals = true) const;

    // Restore original GR (or Steiner) parasitics on the supplied live nets
    // and run live incremental OpenSTA.
    void restoreOriginalNets(const std::vector<odb::dbNet*>& nets,
                             bool update_requireds = true,
                             bool run_find_all_arrivals = true,
                             bool topology_changed = true) const;

    // Measure live global + local cone setup/hold timing and local DRV ratios.
    LocalConeMetrics
    measureCone(const std::vector<odb::dbITerm*>& watched_iterms,
                const std::vector<odb::dbBTerm*>& watched_bterms,
                const std::vector<odb::dbNet*>& local_nets) const;

    // Snapshot invariant 2-hop cone boundary required times while STA requireds
    // are clean (advances combinational input pins 1 hop to their gate outputs,
    // and excludes root_exclude_inst when guarding upstream fanin siblings).
    FrozenConeBoundary
    snapshotConeBoundary(const std::vector<odb::dbITerm*>& watched_iterms,
                         const std::vector<odb::dbBTerm*>& watched_bterms,
                         const std::vector<odb::dbNet*>& fanin_orig_nets = {},
                         bool ensure_requireds = true,
                         odb::dbInst* root_exclude_inst = nullptr) const;

    // Fast O(cone) forward-arrival + local-DRV measurement against a frozen
    // boundary snapshot (never calls full-chip findRequireds()).
    LocalConeMetrics measureFrozenCone(const FrozenConeBoundary& boundary,
                                       const std::vector<odb::dbNet*>& local_nets,
                                       bool collect_hold = false) const;

    // Helper: delete OpenSTA parasitic network & reduced PiElmore for a net.
    void deleteNetParasitics(odb::dbNet* net) const;

    // Notify global-routing incremental tracker that the supplied nets changed.
    void markNetsDirtyForGr(const std::vector<odb::dbNet*>& nets,
                            bool created_insts = false) const;

    odb::dbBlock* block() const { return block_; }
    sta::dbSta* sta() const { return sta_; }
    detail::DesignAnalysis* analysis() const { return analysis_; }
    detail::CellCandidates* cells() const { return cells_; }
    IncrementalAbacus* abacus() const { return abacus_; }
    est::EstimateParasitics* estimator() const { return estimator_; }
    const RepairCommonOptions* common() const { return common_; }

  private:
    friend class TrialScope;

    void clearNetworkDriverCache() const;
    void evictNetworkDriverCache(const std::vector<odb::dbNet*>& nets) const;
    void evictNetworkDriverCache(
        const std::unordered_set<const sta::Net*>& sta_nets) const;
    bool isManagedSignalNet(odb::dbNet* net) const;

    odb::dbBlock* block_ = nullptr;
    sta::dbSta* sta_ = nullptr;
    detail::DesignAnalysis* analysis_ = nullptr;
    detail::CellCandidates* cells_ = nullptr;
    IncrementalAbacus* abacus_ = nullptr;
    est::EstimateParasitics* estimator_ = nullptr;
    const RepairCommonOptions* common_ = nullptr;
    std::function<void()> fallback_refresh_;
    std::function<void(bool)> set_local_eval_paused_;
    std::function<void(const std::vector<odb::dbNet*>&, bool)>
        mark_nets_dirty_for_gr_;
};

class LocalConeEvaluator::TrialScope {
  public:
    explicit TrialScope(LocalConeEvaluator& eval,
                        const std::vector<odb::dbNet*>& initial_orig_nets = {},
                        bool pause_gr_observers = true);
    ~TrialScope();

    TrialScope(const TrialScope&) = delete;
    TrialScope& operator=(const TrialScope&) = delete;
    TrialScope(TrialScope&&) = delete;
    TrialScope& operator=(TrialScope&&) = delete;

    // Track a pre-existing net before mutating/destroying it so rollback
    // restores its exact original GR/Steiner RC and commit marks it dirty.
    void trackOriginalNet(odb::dbNet* net);
    void trackOriginalNets(const std::vector<odb::dbNet*>& nets);
    void trackIncidentOriginalNets(odb::dbInst* inst);

    // Track a newly created net/instance during this trial so rollback cleans
    // up its OpenSTA parasitics before EcoTransaction destroys it, and commit
    // marks it dirty and triggers supply reconnection.
    void trackCreatedNet(odb::dbNet* net);
    void trackCreatedInst(odb::dbInst* inst);

    // Flush IncrementalAbacus pending cell moves into OpenDB inside this trial
    // and track all moved instances' incident nets. Returns false if Abacus
    // reported an overflow failure.
    bool legalizePending();

    // Legalize pending moves and refresh Steiner RC + live STA on all tracked
    // nets plus any extra_nets.
    void refreshLocal(const std::vector<odb::dbNet*>& extra_nets = {},
                      bool update_requireds = true,
                      bool run_find_all_arrivals = true,
                      bool topology_changed = true);

    // Measure live cone metrics across watched pins and all live tracked nets.
    LocalConeMetrics
    measure(const std::vector<odb::dbITerm*>& watched_iterms,
            const std::vector<odb::dbBTerm*>& watched_bterms,
            const std::vector<odb::dbNet*>& extra_nets = {}) const;

    // Fast O(cone) measurement against a frozen 2-hop boundary snapshot.
    LocalConeMetrics measureFrozen(const FrozenConeBoundary& boundary,
                                   const std::vector<odb::dbNet*>& extra_nets = {},
                                   bool collect_hold = false) const;

    // Run 2-pass exact-STA 1-hop coordinate sizing (Pass 1: local DRV/slew
    // clearance; Pass 2: iterative upsize/VT/sibling-downsize timing polish)
    // directly inside this live speculative trial.
    LocalTuneStats
    tuneNeighborhood(const std::vector<odb::dbInst*>& focus_insts,
                     const std::vector<odb::dbITerm*>& watched_iterms,
                     const std::vector<odb::dbBTerm*>& watched_bterms,
                     const LocalTuneOptions& opts = {});

    // Zero-findRequireds() 1-hop coordinate sizing polish evaluated strictly
    // against a frozen 2-hop boundary snapshot (~1-2ms/candidate).
    // Optionally populates `out_applied_swaps` with every (inst, final_master)
    // whose master changed relative to entry.
    LocalTuneStats polishFrozenCone(
        const std::vector<odb::dbInst*>& focus_insts,
        const FrozenConeBoundary& boundary,
        const LocalTuneOptions& opts = {},
        std::vector<std::pair<odb::dbInst*, odb::dbMaster*>>*
            out_applied_swaps = nullptr);

    // Commit this trial into OpenDB + IncrementalAbacus, unpause GR observers,
    // and mark all live dirty nets for incremental global routing.
    // Returns all live nets touched by this trial (for incremental analysis).
    std::vector<odb::dbNet*> commit();

    // Atomically undo all OpenDB + Abacus edits, delete temporary created-net
    // parasitics, restore original GR/Steiner RC on pre-existing nets, refresh
    // live STA back to the exact pre-trial state, and unpause GR observers.
    void rollback(bool update_requireds = true,
                  bool run_find_all_arrivals = true,
                  bool topology_changed = true);

    bool active() const { return active_; }

  private:
    std::vector<odb::dbNet*> collectLiveTrackedNets(
        const std::vector<odb::dbNet*>& extra_nets = {}) const;

    LocalConeEvaluator& eval_;
    EcoTransaction tx_;
    bool abacus_tx_active_ = false;
    bool paused_ = false;
    bool active_ = true;
    bool created_any_inst_ = false;
    std::unordered_set<uint32_t> orig_net_ids_;
    std::unordered_set<uint32_t> created_net_ids_;
    std::unordered_set<const sta::Net*> touched_sta_nets_;
};

} // namespace ecc
