// SPDX-FileCopyrightText: 2026 ICT, CAS
// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "algorithms/vt_groups.h"
#include "repair/config.h"
#include "repair/runtime.h"
#include "odb/db.h"
#include <deque>
#include <map>
#include <optional>
#include <memory>

#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <unordered_set>
#include <unordered_map>

namespace sta {
class dbSta;
class Vertex;
class dbNetwork;
class LibertyCell;
class LibertyLibrary;
class LibertyPort;
class TableModel;
class GateTimingModel;
class Pvt;
class Instance;
} // namespace sta
namespace ecc {
struct DesignMetrics {
    unsigned fanout_nets = 0;
    unsigned capacitance_nets = 0;
    unsigned slew_nets = 0;
    unsigned skipped_nets = 0;
    double severity = 0.0;
    double area = 0.0;      // OpenDB area units (DBU squared).
    float setup_wns = 0.0f; // STA internal seconds.
    float hold_wns = 0.0f;
    float setup_tns = 0.0f;
    float hold_tns = 0.0f;
    unsigned total_slew_violations = 0;
    unsigned total_cap_violations = 0;
    unsigned total_fanout_violations = 0;
};

// Changes since the last electrical inspection, including rejected ECOs and
// their rollback. IDs of destroyed objects are never dereferenced.
struct AnalysisChanges {
    std::unordered_set<odb::dbNet*> nets;
    std::unordered_set<odb::dbInst*> instances;
    std::unordered_set<unsigned> removed_nets, removed_instances;
    bool ports = false;
};

// Process- and design-derived physical anchors calibrated automatically from
// Liberty timing/electrical models, LEF/row geometry, and SDC clock periods.
// All downstream timing, capacitance, resistance, wire-step, and fanout
// thresholds are expressed as dimensionless multiples of these anchors.
struct TechDesignScale {
    // Timing anchors (seconds), self-consistently calibrated from FO4 repeaters.
    float d_fo4 = 0.0f;    // Median converged non-delay repeater FO4 delay (s)
    float slew_typ = 0.0f; // Median converged FO4 output slew (s)

    // Electrical anchors (SI: Farads, Ohms).
    float c_typ = 0.0f;       // Median standard-cell non-clock input cap (F)
    float c_buf_typ = 0.0f;   // Median repeater input pin cap (F)
    float r_typ = 0.0f;       // Median repeater / cell output drive res (Ohm)
    float max_cap_typ = 0.0f; // Median repeater max capacitance limit (F)
    float c_wire_base = 0.0f; // Reference wire cap of 20 * row_h interconnect (F)
    float r_wire_base = 0.0f; // Reference wire res of 20 * row_h interconnect (Ohm)

    // Geometry, area, and leakage anchors.
    int dbu_per_micron = 1000;
    int row_h_dbu = 1000;
    double a_typ_dbu2 = 1.0; // Median movable core cell area (DBU^2)
    double l_typ_w = 1e-9;   // Median movable core cell leakage (W)

    // Design constraint anchor (seconds); 0 when unconstrained.
    float clk_period = 0.0f;

    float noiseFloor() const {
        const float fo4_eps = d_fo4 / 60.0f;
        const float clk_eps =
            (clk_period > 0.0f) ? (1.0e-4f * clk_period) : 0.0f;
        return std::max(fo4_eps, clk_eps);
    }

    // Slew linearity ceiling (5 * d_fo4): beyond this transition time NLDM
    // delay/slew tables enter steep nonlinear degradation and require full
    // table evaluation rather than linear sensitivity approximations.
    float slewLinearCeil() const {
        return 5.0f * d_fo4;
    }

    // Minimum downstream load capacitance required to justify inserting a
    // repeater of input capacitance buf_in_cap (prevents trivial fragmentation
    // of light branches without any process-specific fF constant).
    float minBufferLoadCap(float buf_in_cap, float min_factor = 1.20f) const {
        const float wire_ref =
            (c_wire_base > 0.0f) ? (0.25f * c_wire_base) : (1.25f * c_typ);
        const float add_floor = std::max(0.50f * c_typ, wire_ref);
        return std::max(buf_in_cap + add_floor, min_factor * buf_in_cap);
    }

    // Physical stage-overload predicate: identifies unbuffered or lightly
    // buffered nets whose RC load or transition time significantly degrades
    // stage + downstream NLDM delay even when below hard DRV limits.
    bool isElectricallyOverloaded(float drv_res, float load_cap,
                                  float out_slew) const {
        if (d_fo4 > 0.0f && drv_res > 0.0f && load_cap > 0.0f &&
            drv_res * load_cap >= 1.10f * d_fo4) {
            return true;
        }
        if (slew_typ > 0.0f && out_slew >= 1.80f * slew_typ) {
            return true;
        }
        const float ref_load =
            c_buf_typ + std::max(c_wire_base, 2.50f * c_typ);
        return ref_load > 0.0f && load_cap >= 3.20f * ref_load;
    }

    // Utilization-adaptive minimum gain multiplier: linearly tightens minimum
    // required gain once core utilization exceeds 70%.
    float utilizationScaledGain(double chip_util, float base_mult = 0.75f,
                                float dense_mult = 1.00f) const {
        const double u_excess = std::clamp((chip_util - 0.70) / 0.30, 0.0, 1.0);
        const float mult =
            base_mult + static_cast<float>(u_excess) * (dense_mult - base_mult);
        return mult * d_fo4;
    }

    // Calibrate starting and floor ROI cutoffs (seconds per normalized cost)
    // using synthetic standard-cell probes anchored on d_fo4 and typical cell
    // area/leakage weights.
    std::pair<double, double> syntheticRoiBounds(double area_weight,
                                                 double leak_weight) const {
        const double unit_cost =
            std::max(1e-3, area_weight + leak_weight);
        const double start_probe_gain = 0.25 * double(d_fo4);
        const double floor_probe_gain = 0.036 * double(d_fo4);
        const double roi_start = start_probe_gain / (1.0 + 0.85 * unit_cost);
        const double roi_floor = floor_probe_gain / (1.0 + 3.20 * unit_cost);
        return {roi_start, std::min(roi_floor, 0.25 * roi_start)};
    }

    // Progressive repeater-tree depth bound (+1 level beyond current critical
    // leaf depth, clamped to max_depth).
    static unsigned targetTreeDepth(unsigned cur_crit_depth,
                                    unsigned max_depth = 8u) {
        return std::min(max_depth, std::max(2u, cur_crit_depth) + 1u);
    }

    // Power-law depth envelope g(d) = 10 / (1 + sqrt(max(d - 3, 0))) shrinking
    // candidate slack retention bands on deep repeater trees (d > 3).
    static double depthBandFactor(unsigned depth) {
        const double excess = (depth > 3u) ? double(depth - 3u) : 0.0;
        return 10.0 / (1.0 + std::sqrt(excess));
    }

    // Bakoglu optimal repeater spacing L_opt = sqrt(2 * R_buf * C_buf / (r_w * c_w))
    // expressed in DBU. Returns 0 when wire RC or electrical anchors are missing.
    double bakogluOptSpacingDbu(double wire_r_per_m,
                                double wire_c_per_m) const {
        if (!(wire_r_per_m > 0.0) || !(wire_c_per_m > 0.0) ||
            !(r_typ > 0.0f) || !(c_buf_typ > 0.0f)) {
            return 0.0;
        }
        const double l_opt_m =
            std::sqrt(2.0 * double(r_typ) * double(c_buf_typ) /
                      (wire_r_per_m * wire_c_per_m));
        if (!std::isfinite(l_opt_m) || l_opt_m <= 0.0) {
            return 0.0;
        }
        return l_opt_m * 1.0e6 * double(std::max(1, dbu_per_micron));
    }

    // Near-driver wire subdivision step: frac_lopt * L_opt bounded by
    // dimensionless multiples [8, 120] of standard-cell row height.
    int wireStepDbu(double wire_r_per_m, double wire_c_per_m,
                    double frac_lopt = 0.18) const {
        const int rh = std::max(1, row_h_dbu);
        const int lo = 8 * rh;
        const int hi = 120 * rh;
        const double l_opt = bakogluOptSpacingDbu(wire_r_per_m, wire_c_per_m);
        if (l_opt > 0.0) {
            return static_cast<int>(
                std::clamp(frac_lopt * l_opt, double(lo), double(hi)));
        }
        return 30 * rh;
    }

    int snapRadiusDbu(double rows = 8.0) const {
        return std::max(
            1, static_cast<int>(std::lround(rows * double(std::max(1, row_h_dbu)))));
    }

    int localDensityRadiusDbu(double rows = 14.0) const {
        return std::max(
            1, static_cast<int>(std::lround(rows * double(std::max(1, row_h_dbu)))));
    }

    // Derive single-stage repeater fanout cap from electrical capacitance
    // headroom and design max_fanout (no hardcoded fanout constant).
    unsigned repeaterFanoutCap(unsigned design_max_fanout) const {
        unsigned elec_cap = 0u;
        if (max_cap_typ > 0.0f && std::isfinite(max_cap_typ) && c_typ > 0.0f) {
            const double ratio = 0.12 * double(max_cap_typ) / double(c_typ);
            if (std::isfinite(ratio) && ratio >= 4.0) {
                elec_cap = static_cast<unsigned>(std::floor(ratio + 1e-6));
            }
        }
        unsigned cap = (design_max_fanout > 2u) ? (design_max_fanout - 2u)
                                                : design_max_fanout;
        if (elec_cap >= 4u) {
            cap = (cap > 0u) ? std::min(cap, elec_cap) : elec_cap;
        }
        return std::max(4u, cap);
    }

    float slackBand(float fo4_mult, float wns_frac = 0.0f,
                    float worst_slack = 0.0f) const {
        const float base = fo4_mult * d_fo4;
        const float dyn = (worst_slack < 0.0f && wns_frac > 0.0f)
                              ? (wns_frac * std::abs(worst_slack))
                              : 0.0f;
        return std::max(base, dyn);
    }

    float tnsFloor(float fo4_mult, float tns_frac = 0.0f,
                   float baseline_tns = 0.0f) const {
        return std::max(fo4_mult * d_fo4, tns_frac * std::abs(baseline_tns));
    }
};

std::vector<sta::Vertex*> timingCone(sta::dbSta* sta,
                                     const std::unordered_set<odb::dbNet*>& nets);
} // namespace ecc

namespace ecc::detail {
constexpr float kInf = std::numeric_limits<float>::infinity();

struct Load {
    odb::dbObject* term;
    float capacitance;
    int x;
    int y;
};
struct NetState {
    odb::dbNet* net;
    odb::dbITerm* driver = nullptr;
    std::vector<Load> loads;
    float capacitance = 0;
    float cap_ratio = 0;
    float slew_ratio = 0;
    float fanout_ratio = 0;
    float slew_limit = kInf;
    float slew = 0;
    float input_slew = 0;
    bool propagated_slew = false;
    bool violating() const {
        return cap_ratio > 1 || slew_ratio > 1 || fanout_ratio > 1;
    }
};
struct CellModel {
    odb::dbMaster* master;
    sta::LibertyCell* cell;
    sta::LibertyPort* input;
    sta::LibertyPort* output;
    double area;
    float max_cap;
};

double area(odb::dbMaster* master);

class DesignAnalysis {
  public:
    DesignAnalysis(odb::dbBlock* block, sta::dbSta* sta,
                   const RepairCommonOptions& options,
                   const DesignConstraints& constraints = {});
    bool resizeExcluded(odb::dbInst* inst) const;

    const std::vector<CellModel>& cellChoices() const { return cells_; }
    bool hasCells() const { return !cells_.empty(); }
    const std::vector<CellModel>& bufferChoices() const { return buffers_; }

    std::vector<NetState> analyze(DesignMetrics& metrics, bool all_nets = false);

    // Only for a phase with immutable SDC/libraries and complete edit-cone
    // invalidation. Global timing is always queried from the live STA engine.
    std::vector<NetState> analyzeIncremental(DesignMetrics& metrics,
                                             AnalysisChanges changes);
    // In-place incremental update without materializing a full-chip NetState copy.
    void analyzeIncrementalInPlace(DesignMetrics& metrics, AnalysisChanges changes);
    // Drop cached incremental state without performing an extra full-chip scan.
    void invalidateIncrementalCache();
    // Populate AnalysisChanges from seed_nets using exact slew-change-gated
    // forward propagation (stops immediately once rise/fall slews converge).
    void expandSlewConeChanges(const std::unordered_set<odb::dbNet*>& seed_nets,
                               AnalysisChanges& changes);
    const std::unordered_map<odb::dbNet*, const NetState*>& cachedNetToState() const {
        return cached_net_to_state_;
    }
    const std::unordered_map<odb::dbInst*, const NetState*>&
    cachedDrivenByInst() const {
        return cached_driven_by_inst_;
    }
    template <typename Fn> void forEachCachedNetState(Fn&& fn) const {
        for (const auto& slot : analysis_net_slots_) {
            if (slot.present && slot.state) {
                fn(*slot.state);
            }
        }
    }
    struct AnalysisStatistics {
        size_t inspections = 0, full_scans = 0, net_checks = 0, instance_checks = 0;
    };
    const AnalysisStatistics& analysisStatistics() const {
        return analysis_statistics_;
    }

    float predictedSlew(const CellModel& buffer, float cap, float in_slew) const {
        return predict(buffer, cap, in_slew, true);
    }
    float predictedDelay(const CellModel& buffer, float cap, float in_slew) const {
        return predict(buffer, cap, in_slew, false);
    }
    // A snapshot-local evaluator for a downstream gate whose load is fixed.
    // Preserve OpenSTA's interpolation and PVT scaling, but avoid arc lookup,
    // hashing and the unused output-slew table on every candidate/load pair.
    class DelayPrediction {
      public:
        float operator()(float in_slew) const;

      private:
        friend class DesignAnalysis;
        struct Arc {
            const sta::LibertyCell* cell = nullptr;
            const sta::TableModel* table = nullptr;
            const sta::GateTimingModel* fallback = nullptr;
            std::array<float, 3> values{};
            std::array<bool, 3> slew_axis{};
        };
        std::vector<Arc> arcs_;
        const sta::Pvt* pvt_ = nullptr;
        float cap_ = 0;
    };
    DelayPrediction prepareDelayPrediction(const CellModel& buffer, float cap) const;
    CellModel driverModel(const NetState& state) const;
    float predict(const CellModel& buffer, float cap, float in_slew,
                  bool want_slew) const {
        const auto [delay, slew] = predictedTiming(buffer, cap, in_slew);
        return want_slew ? slew : delay;
    }
    void beginTimingPredictionEpoch() {
        ++prediction_epoch_;
        prediction_cache_active_ = true;
    }
    void endTimingPredictionEpoch() {
        prediction_cache_active_ = false;
        // Keep only this candidate snapshot's working set. Reuse exact table
        // queries across successive ECOs without retaining the entire search.
        std::erase_if(predictions_, [&](const auto& entry) {
            return entry.second.epoch != prediction_epoch_;
        });
    }
    // Liberty interpolation returns both values. Path forecasts need both;
    // sharing this evaluation avoids traversing/interpolating each arc twice.
    std::pair<float, float> predictedTiming(const CellModel& buffer, float cap,
                                            float in_slew) const;

    // Exact rise/fall-separated timing evaluation matching OpenROAD
    // per-transition Liberty timing arcs.
    struct RfTiming {
        float delay_r = kInf;
        float slew_r = kInf;
        float delay_f = kInf;
        float slew_f = kInf;
        bool has_r = false;
        bool has_f = false;
    };
    RfTiming predictedTimingRf(const CellModel& buffer, float cap,
                               float in_slew_r, float in_slew_f) const;

    const CellModel* select(float cap, float slew_limit, float in_slew) const;

    static double cellLeakage(const sta::LibertyCell* cell);

    const VtGroups& vtGroups() const { return vt_groups_; }
    bool hasVtGroups() const { return vt_groups_.count > 1; }
    bool hasAutoVt() const { return opts_.vt_suffixes.empty() && vt_groups_.count > 1; }
    int vtRank(const sta::LibertyCell* cell) const;
    int vtRank(odb::dbMaster* master) const;
    std::optional<DriveKey> driveKey(odb::dbMaster* master) const;
    const std::vector<size_t>* equivalentFamilyIndices(odb::dbMaster* master) const;

    // True when two masters belong to compatible libraries under the active VT
    // configuration (same library, explicit vt_suffixes, or auto VtGroups).
    bool isCompatibleVtPair(odb::dbMaster* from, odb::dbMaster* to) const;

    // VT identity: uses explicit vt_suffixes when configured, otherwise falls
    // back to Liberty-derived VtGroups + DriveKey (same drive, different VT,
    // same footprint and characterized PVT).
    bool isVtSwap(odb::dbMaster* from, odb::dbMaster* to) const;

    bool protectedInputs(odb::dbInst* inst, bool allow_clock_input = false) const;

    const TechDesignScale& techScale() const { return tech_scale_; }

  private:
    struct NetSlot {
        std::optional<NetState> state;
        DesignMetrics contrib;
        odb::dbNet* net = nullptr;
        odb::dbInst* driver_inst = nullptr;
        bool present = false;
    };
    struct InstSlot {
        DesignMetrics contrib;
        bool present = false;
    };
    void clearIncrementalCache();
    void updateNetSlot(odb::dbNet* net);
    void eraseNetSlot(unsigned id);
    void updateInstSlot(odb::dbInst* inst);
    void eraseInstSlot(unsigned id);
    void refreshVertexSlewCache();
    std::pair<float, float> vertexMaxSlews(sta::Vertex* v) const;
    std::string vtStem(const std::string& name) const;
    std::optional<NetState> analyzeNet(odb::dbNet* net, DesignMetrics& metrics);
    DesignMetrics pinCounts(const sta::Instance* inst);
    bool analysis_initialized_ = false;
    bool vertex_slew_cache_valid_ = false;
    AnalysisStatistics analysis_statistics_;
    std::deque<NetSlot> analysis_net_slots_;
    std::vector<InstSlot> analysis_inst_slots_;
    std::map<unsigned, double> net_nonzero_severity_;
    std::unordered_map<odb::dbNet*, const NetState*> cached_net_to_state_;
    std::unordered_map<odb::dbInst*, const NetState*> cached_driven_by_inst_;
    std::vector<std::pair<float, float>> cached_vertex_slew_;
    std::vector<uint32_t> cone_visit_gen_;
    uint32_t cone_gen_ = 0;
    unsigned inst_slew_viol_sum_ = 0;
    unsigned inst_cap_viol_sum_ = 0;
    unsigned inst_fanout_viol_sum_ = 0;
    double inst_area_sum_ = 0.0;
    unsigned net_skipped_sum_ = 0;
    unsigned net_fanout_sum_ = 0;
    unsigned net_cap_sum_ = 0;
    unsigned net_slew_sum_ = 0;
    DesignMetrics analysis_ports_;
    // Library models are immutable during a repair phase. Exact input bits,
    // model ports, scene and operating condition identify a pure table query;
    // no quantization or estimated timing state is reused.
    struct PredictionKey {
        const void *cell, *input, *output, *scene, *pvt;
        uint32_t cap, slew;
        bool operator==(const PredictionKey&) const = default;
    };
    struct PredictionHash {
        size_t operator()(const PredictionKey& key) const {
            size_t value = 0;
            for (const auto* pointer :
                 {key.cell, key.input, key.output, key.scene, key.pvt}) {
                value = std::rotl(value, 1) ^ std::hash<const void*>{}(pointer);
            }
            return std::rotl(value, 1) ^
                   std::hash<uint64_t>{}((uint64_t(key.cap) << 32) | key.slew);
        }
    };
    struct Prediction {
        std::pair<float, float> value;
        size_t epoch;
    };
    mutable std::unordered_map<PredictionKey, Prediction, PredictionHash> predictions_;
    size_t prediction_epoch_ = 0;
    bool prediction_cache_active_ = false;
    odb::dbBlock* block_;
    sta::dbSta* sta_;
    sta::dbNetwork* network_;
    const RepairCommonOptions& opts_;
    DesignConstraints constraints_;
    std::unordered_set<odb::dbInst*> excluded_;
    std::vector<CellModel> buffers_;
    std::vector<CellModel> cells_;
    VtGroups vt_groups_;
    std::unordered_map<odb::dbMaster*, DriveKey> drive_keys_;
    std::unordered_map<odb::dbMaster*, size_t> family_id_;
    std::vector<std::vector<size_t>> families_;
    TechDesignScale tech_scale_;
};
inline float tnsTolerance(float baseline, const RepairTolerances& tolerances) {
    return std::max(tolerances.tns_absolute,
                    std::abs(baseline) * tolerances.tns_relative);
}
inline bool timingNonRegressing(const DesignMetrics& before, const DesignMetrics& after,
                                const RepairTolerances& tolerances) {
    return after.setup_wns + tolerances.wns_absolute >= before.setup_wns &&
           after.setup_tns + tnsTolerance(before.setup_tns, tolerances) >=
               before.setup_tns &&
           (!tolerances.check_hold ||
            (after.hold_wns + tolerances.wns_absolute >= before.hold_wns &&
             after.hold_tns + tnsTolerance(before.hold_tns, tolerances) >=
                 before.hold_tns));
}
inline bool noNewDrv(const DesignMetrics& before, const DesignMetrics& after) {
    return after.total_slew_violations <= before.total_slew_violations &&
           after.total_cap_violations <= before.total_cap_violations &&
           after.total_fanout_violations <= before.total_fanout_violations;
}
inline bool drvNonRegressing(const DesignMetrics& before, const DesignMetrics& after,
                             const RepairTolerances& tolerances) {
    return !tolerances.check_drv ||
           (noNewDrv(before, after) &&
            after.severity <= before.severity + tolerances.drv_severity);
}
} // namespace ecc::detail
