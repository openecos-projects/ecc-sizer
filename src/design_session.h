// SPDX-License-Identifier: Apache-2.0
#pragma once

#include <cstdint>
#include <initializer_list>
#include <memory>
#include <string>
#include <unordered_set>
#include <vector>

namespace ord {
class Tech;
class Design;
} // namespace ord
namespace odb {
class dbBlock;
class dbInst;
class dbNet;
} // namespace odb
namespace sta {
class dbSta;
class Pin;
class Scene;
} // namespace sta
namespace est {
class EstimateParasitics;
class IncrementalParasiticsGuard;
}
namespace rsz {
class BufferedNet;
using BufferedNetPtr = std::shared_ptr<BufferedNet>;
} // namespace rsz

namespace ecc {
struct DesignInputs {
    std::string script;
    std::string odb;
    std::string def;
    std::vector<std::string> lef;
    std::vector<std::string> liberty;
    std::vector<std::string> min_liberty;
    std::string sdc;
    std::string rc;
    std::string spef;
    std::string gr_guide;
    bool global_routing = false;
    double gr_adjustment = -1.0;
    int gr_congestion_iterations = 10;
    std::string min_route_layer;
    std::string max_route_layer;
    std::string def_out_path;
    std::string verilog_out_path;
    bool write_odb = true;
    double placement_wire_r_ohm_per_um = 0.0;
    double placement_wire_c_pf_per_um = 0.0;
    std::string placement_wire_rc_corner;
};

// Owns the OpenROAD session. OpenDB is the only mutable design model;
// solvers may keep short-lived analysis/candidate data derived from it.
class DesignSession {
  public:
    explicit DesignSession(const DesignInputs& inputs);
    ~DesignSession();
    DesignSession(const DesignSession&) = delete;
    DesignSession& operator=(const DesignSession&) = delete;

    ord::Design& design() const;
    odb::dbBlock* block() const;
    sta::dbSta* timing() const;

    // Arguments go through Tcl objects, so filenames and names are never
    // interpolated as Tcl code. Every Tcl failure becomes an exception.
    std::string command(std::initializer_list<std::string> words) const;
    void initializePlacementRC();
    void initializeParasitics();
    void loadEccGrGuideParasitics();
    bool hasExtractedParasitics() const;
    bool hasSeededGlobalRouting() const { return ecc_gr_seeded_; }
    void placeNewInstance(odb::dbInst* inst);
    rsz::BufferedNetPtr makeBufferedNet(const sta::Pin* drvr_pin,
                                        const sta::Scene* scene = nullptr) const;
    void refresh();
    void refreshIncremental(bool update_arrivals, bool update_requireds,
                            bool check_supplies);
    void resetRefreshProfile();
    std::string formatRefreshProfile() const;
    void refreshTimingOnly();
    void refreshPlacementQuick();
    void refreshFullGlobalRouting(int min_congestion_iters = 0);
    void suspendIncrementalGr();
    void resumeIncrementalGr();
    void setLocalEvalPaused(bool paused);
    est::EstimateParasitics* parasiticsEstimator() const;
    void markInstancesDirtyForIncrementalGr(const std::vector<odb::dbInst*>& insts);
    void markNetsDirtyForIncrementalGr(const std::vector<odb::dbNet*>& nets,
                                       bool created_instances = false);
    std::vector<odb::dbNet*> collectEccGrNetsForInstances(
        const std::vector<odb::dbInst*>& insts) const;
    std::unordered_set<uint32_t> restoreEccGrNets(
        const std::vector<odb::dbNet*>& nets);
    void drainDirtyAnalysisIds(std::unordered_set<uint32_t>& net_ids,
                               std::unordered_set<uint32_t>& inst_ids);
    void markGrClean();
    void setSkipClockNetsInGr(bool skip) { skip_clock_nets_in_gr_ = skip; }
    bool isGrClean() const { return gr_clean_ && gr_initialized_; }
    void prepareForOpenRoadRepair();
    void reconnectSupplies();
    void write(const std::string& prefix) const;

  private:
    void configureRoutingLayers();
    void runFullGlobalRouting(bool attach_incremental_guard,
                              int min_congestion_iters = 0);
    class GrMoveObserver;
    struct EccGrCache;
    std::unique_ptr<ord::Tech> tech_;
    std::unique_ptr<ord::Design> design_;
    std::unique_ptr<GrMoveObserver> gr_move_observer_;
    std::unique_ptr<EccGrCache> ecc_gr_cache_;
    std::unique_ptr<est::IncrementalParasiticsGuard> incremental_gr_guard_;
    std::unordered_set<uint32_t> skipped_clock_net_ids_;
    DesignInputs inputs_;
    bool script_spef_ = false;
    bool ecc_gr_seeded_ = false;
    bool gr_initialized_ = false;
    bool gr_clean_ = false;
    bool opendp_grid_initialized_ = false;
    bool skip_clock_nets_in_gr_ = true;
    unsigned baseline_missing_supplies_ = 0;
    size_t last_supply_inst_count_ = 0;
    struct RefreshProfile {
        double supply_ms = 0.0;
        double sync_geom_ms = 0.0;
        double parasitics_ms = 0.0;
        double arrivals_ms = 0.0;
        double requireds_ms = 0.0;
        unsigned calls_full = 0;
        unsigned calls_arr_only = 0;
        unsigned calls_par_only = 0;
    };
    RefreshProfile refresh_prof_;
};

} // namespace ecc
