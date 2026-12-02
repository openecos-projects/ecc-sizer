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
