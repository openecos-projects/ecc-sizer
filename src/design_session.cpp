// SPDX-License-Identifier: Apache-2.0
#include "design_session.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#include "db_sta/dbNetwork.hh"
#include "db_sta/dbSta.hh"
#include "dpl/Opendp.h"
#include "est/EstimateParasitics.h"
#include "grt/GlobalRouter.h"
#include "lef_layer_rc.h"
#include "odb/db.h"
#include "odb/dbBlockCallBackObj.h"
#include "odb/geom.h"
#include "ord/Design.h"
#include "ord/OpenRoad.hh"
#include "ord/Tech.h"
#include "rsz/Resizer.hh"
#include "spdlog/spdlog.h"
#include "special_net.h"
#include "sta/Clock.hh"
#include "sta/Liberty.hh"
#include "sta/MinMax.hh"
#include "sta/Mode.hh"
#include "sta/Parasitics.hh"
#include "sta/Sdc.hh"
#include "sta/Scene.hh"
#include "tcl.h"

namespace ecc {
class DesignSession::GrMoveObserver : public odb::dbBlockCallBackObj {
  public:
    GrMoveObserver(odb::dbBlock* block, est::EstimateParasitics* estimator,
                   grt::GlobalRouter* grouter,
                   const std::unordered_set<uint32_t>& skipped_clock_net_ids,
                   bool& gr_clean)
        : block_(block), estimator_(estimator), grouter_(grouter),
          skipped_clock_net_ids_(skipped_clock_net_ids), gr_clean_(gr_clean) {
        addOwner(block);
    }
    ~GrMoveObserver() override { removeOwner(); }

    void setPaused(bool paused) { paused_ = paused; }
    void markInstsCreated() {
        gr_clean_ = false;
        insts_created_ = true;
    }

    void inDbInstCreate(odb::dbInst* inst) override {
        if (paused_) {
            return;
        }
        gr_clean_ = false;
        insts_created_ = true;
        if (inst) {
            const auto id = inst->getId();
            watched_ids_.insert(id);
            analysis_dirty_inst_ids_.insert(id);
        }
    }

    void inDbInstDestroy(odb::dbInst* inst) override {
        if (paused_) {
            return;
        }
        gr_clean_ = false;
        if (!inst) {
            return;
        }
        const auto id = inst->getId();
        analysis_dirty_inst_ids_.insert(id);
        for (auto* iterm : inst->getITerms()) {
            recordAnalysisDirtyNet(iterm->getNet());
        }
        watched_ids_.erase(id);
        if (id < placements_.size()) {
            placements_[id].valid = false;
        }
    }

    void inDbNetCreate(odb::dbNet* net) override {
        if (paused_) {
            return;
        }
        recordAnalysisDirtyNet(net);
    }

    void inDbNetDestroy(odb::dbNet* net) override {
        if (paused_) {
            return;
        }
        recordAnalysisDirtyNet(net);
    }

    void inDbNetPostGuideRestore(odb::dbNet* net) override {
        if (paused_) {
            return;
        }
        recordAnalysisDirtyNet(net);
    }

    void inDbBTermPostConnect(odb::dbBTerm* bterm) override {
        if (paused_ || !bterm) {
            return;
        }
        recordAnalysisDirtyNet(bterm->getNet());
    }

    void inDbBTermPostDisConnect(odb::dbBTerm*, odb::dbNet* net) override {
        if (paused_) {
            return;
        }
        recordAnalysisDirtyNet(net);
    }

    void inDbPreMoveInst(odb::dbInst* inst) override {
        if (paused_) {
            return;
        }
        recordBaseline(inst);
    }

    void inDbPostMoveInst(odb::dbInst* inst) override {
        if (paused_) {
            return;
        }
        gr_clean_ = false;
        if (!inst) {
            return;
        }
        const auto id = inst->getId();
        watched_ids_.insert(id);
        analysis_dirty_inst_ids_.insert(id);
        markNetsDirty(inst);
        recordSnapshot(inst);
    }

    void inDbInstSwapMasterBefore(odb::dbInst* inst,
                                  odb::dbMaster* new_master) override {
        if (paused_) {
            return;
        }
        recordBaseline(inst);
        same_geom_swap_ =
            inst && mastersPinGeomIdentical(inst->getMaster(), new_master);
    }

    void inDbInstSwapMasterAfter(odb::dbInst* inst) override {
        if (paused_) {
            return;
        }
        if (!inst) {
            return;
        }
        const auto id = inst->getId();
        watched_ids_.insert(id);
        analysis_dirty_inst_ids_.insert(id);
        // Pure same-footprint identical-pin swaps (e.g. VT swaps) keep every
        // pin GCell coordinate unchanged: re-extract exact 3D GR wire RC from
        // existing dbGuides without invoking expensive FastRoute rip-up/reroute!
        if (same_geom_swap_) {
            markNetsParasiticsOnly(inst);
        } else {
            gr_clean_ = false;
            markNetsDirty(inst);
        }
        same_geom_swap_ = false;
        recordSnapshot(inst);
    }

    void inDbITermPreDisconnect(odb::dbITerm* iterm) override {
        if (paused_) {
            return;
        }
        gr_clean_ = false;
        if (iterm) {
            if (auto* inst = iterm->getInst()) {
                const auto id = inst->getId();
                watched_ids_.insert(id);
                analysis_dirty_inst_ids_.insert(id);
            }
            markNetDirty(iterm->getNet());
        }
    }

    void inDbITermPostConnect(odb::dbITerm* iterm) override {
        if (paused_) {
            return;
        }
        gr_clean_ = false;
        if (iterm) {
            if (auto* inst = iterm->getInst()) {
                const auto id = inst->getId();
                watched_ids_.insert(id);
                analysis_dirty_inst_ids_.insert(id);
            }
            markNetDirty(iterm->getNet());
        }
    }

    // Catch silent orientation/placement/master restores performed by OpenDB
    // undoEco without firing callbacks. Uses getValidInst() so destroyed IDs
    // can never be dereferenced.
    void syncGeometryChanges() {
        if (!block_ || !estimator_->isIncrementalParasiticsEnabled()) {
            return;
        }
        std::vector<uint32_t> stale_ids;
        for (uint32_t id : watched_ids_) {
            auto* inst = odb::dbInst::getValidInst(block_, id);
            if (!inst) {
                stale_ids.push_back(id);
                analysis_dirty_inst_ids_.insert(id);
                if (id < placements_.size()) {
                    placements_[id].valid = false;
                }
                continue;
            }
            int x = 0;
            int y = 0;
            inst->getLocation(x, y);
            const Placement current{x, y, inst->getOrient(), inst->getMaster(),
                                    true};
            if (id >= placements_.size()) {
                placements_.resize(id + 1);
            }
            if (!placements_[id].valid || !(placements_[id] == current)) {
                analysis_dirty_inst_ids_.insert(id);
                if (placements_[id].valid) {
                    const auto& prev = placements_[id];
                    const bool same_pin_geom =
                        prev.x == current.x && prev.y == current.y &&
                        prev.orient == current.orient &&
                        mastersPinGeomIdentical(prev.master, current.master);
                    if (same_pin_geom) {
                        markNetsParasiticsOnly(inst);
                    } else {
                        gr_clean_ = false;
                        markNetsDirty(inst);
                    }
                } else {
                    for (auto* iterm : inst->getITerms()) {
                        recordAnalysisDirtyNet(iterm->getNet());
                    }
                }
                placements_[id] = current;
            }
        }
        for (uint32_t id : stale_ids) {
            watched_ids_.erase(id);
        }
    }

    bool takeInstsCreated() {
        const bool v = insts_created_;
        insts_created_ = false;
        return v;
    }

    std::unordered_set<uint32_t> takeDirtyClockNets() {
        std::unordered_set<uint32_t> out;
        out.swap(dirty_clock_net_ids_);
        return out;
    }

    void recordAnalysisDirtyNet(odb::dbNet* net) {
        if (!net || net->isSpecial() || net->getSigType().isSupply()) {
            return;
        }
        analysis_dirty_net_ids_.insert(net->getId());
    }

    void recordAnalysisDirtyInst(odb::dbInst* inst) {
        if (!inst) {
            return;
        }
        analysis_dirty_inst_ids_.insert(inst->getId());
    }

    void drainAnalysisDirtyIds(std::unordered_set<uint32_t>& net_ids,
                               std::unordered_set<uint32_t>& inst_ids) {
        net_ids.insert(analysis_dirty_net_ids_.begin(),
                       analysis_dirty_net_ids_.end());
        inst_ids.insert(analysis_dirty_inst_ids_.begin(),
                        analysis_dirty_inst_ids_.end());
        analysis_dirty_net_ids_.clear();
        analysis_dirty_inst_ids_.clear();
    }

  private:
    static bool mastersPinGeomIdentical(odb::dbMaster* a, odb::dbMaster* b) {
        if (!a || !b) {
            return false;
        }
        if (a == b) {
            return true;
        }
        if (a->getWidth() != b->getWidth() || a->getHeight() != b->getHeight()) {
            return false;
        }
        unsigned sig_a = 0;
        for (auto* ma : a->getMTerms()) {
            if (ma->getSigType().isSupply()) {
                continue;
            }
            ++sig_a;
            auto* mb = b->findMTerm(ma->getConstName());
            if (!mb || ma->getBBox() != mb->getBBox()) {
                return false;
            }
        }
        unsigned sig_b = 0;
        for (auto* mb : b->getMTerms()) {
            if (!mb->getSigType().isSupply()) {
                ++sig_b;
            }
        }
        return sig_a == sig_b;
    }

    struct Placement {
        int x = 0;
        int y = 0;
        odb::dbOrientType orient;
        odb::dbMaster* master = nullptr;
        bool valid = false;
        bool operator==(const Placement& other) const {
            return x == other.x && y == other.y && orient == other.orient &&
                   master == other.master;
        }
    };

    void recordBaseline(odb::dbInst* inst) {
        if (!inst) {
            return;
        }
        const auto id = inst->getId();
        if (id >= placements_.size()) {
            placements_.resize(id + 1);
        }
        if (!placements_[id].valid) {
            int x = 0;
            int y = 0;
            inst->getLocation(x, y);
            placements_[id] = {x, y, inst->getOrient(), inst->getMaster(), true};
        }
        watched_ids_.insert(id);
    }

    void recordSnapshot(odb::dbInst* inst) {
        if (!inst) {
            return;
        }
        const auto id = inst->getId();
        if (id >= placements_.size()) {
            placements_.resize(id + 1);
        }
        int x = 0;
        int y = 0;
        inst->getLocation(x, y);
        placements_[id] = {x, y, inst->getOrient(), inst->getMaster(), true};
    }

    void markNetParasiticsOnly(odb::dbNet* net) {
        if (!net || net->isSpecial()) {
            return;
        }
        recordAnalysisDirtyNet(net);
        if (!estimator_->isIncrementalParasiticsEnabled()) {
            return;
        }
        if (net->getSigType() == odb::dbSigType::CLOCK ||
            skipped_clock_net_ids_.contains(net->getId())) {
            dirty_clock_net_ids_.insert(net->getId());
            return;
        }
        if (auto* sta_net = estimator_->getDbNetwork()->dbToSta(net);
            estimator_->isSpefNet(sta_net)) {
            estimator_->spefNetMasterSwapped(sta_net);
            return;
        }
        estimator_->parasiticsInvalid(net);
    }

    void markNetsParasiticsOnly(odb::dbInst* inst) {
        if (!inst || !estimator_->isIncrementalParasiticsEnabled()) {
            return;
        }
        for (auto* iterm : inst->getITerms()) {
            markNetParasiticsOnly(iterm->getNet());
        }
    }

    void markNetDirty(odb::dbNet* net) {
        if (!net || net->isSpecial()) {
            return;
        }
        recordAnalysisDirtyNet(net);
        if (!estimator_->isIncrementalParasiticsEnabled()) {
            return;
        }
        if (net->getSigType() == odb::dbSigType::CLOCK ||
            skipped_clock_net_ids_.contains(net->getId())) {
            dirty_clock_net_ids_.insert(net->getId());
            return;
        }
        grouter_->addDirtyNet(net);
        estimator_->parasiticsInvalid(net);
    }

    void markNetsDirty(odb::dbInst* inst) {
        if (!inst || !estimator_->isIncrementalParasiticsEnabled()) {
            return;
        }
        for (auto* iterm : inst->getITerms()) {
            markNetDirty(iterm->getNet());
        }
    }
    odb::dbBlock* block_ = nullptr;
    est::EstimateParasitics* estimator_;
    grt::GlobalRouter* grouter_;
    const std::unordered_set<uint32_t>& skipped_clock_net_ids_;
    bool& gr_clean_;
    bool paused_ = false;
    bool same_geom_swap_ = false;
    bool insts_created_ = false;
    std::unordered_set<uint32_t> watched_ids_;
    std::unordered_set<uint32_t> dirty_clock_net_ids_;
    std::unordered_set<uint32_t> analysis_dirty_net_ids_;
    std::unordered_set<uint32_t> analysis_dirty_inst_ids_;
    std::vector<Placement> placements_;
};

static void requireFile(const std::string& path) {
    if (!std::filesystem::is_regular_file(path)) {
        throw std::invalid_argument("input file does not exist: " + path);
    }
}

static unsigned missingSupplies(odb::dbBlock* block) {
    // Netlists before power planning can legitimately have no supply nets.
    const bool has_supplies =
        std::any_of(block->getNets().begin(), block->getNets().end(),
                    [](auto* net) { return net->getSigType().isSupply(); });
    if (!has_supplies) {
        return 0;
    }
    unsigned count = 0;
    for (auto* inst : block->getInsts()) {
        for (auto* pin : inst->getITerms()) {
            const auto type = pin->getSigType();
            if ((type == odb::dbSigType::POWER || type == odb::dbSigType::GROUND) &&
                (!pin->getNet() || pin->getNet()->getSigType() != type)) {
                ++count;
            }
        }
    }
    return count;
}

DesignSession::DesignSession(const DesignInputs& inputs) : inputs_(inputs) {
    for (const auto& path : inputs.lef) {
        requireFile(path);
    }
    for (const auto& path : inputs.liberty) {
        requireFile(path);
    }
    for (const auto& path : inputs.min_liberty) {
        requireFile(path);
    }
    for (const auto& path : {inputs.script, inputs.odb, inputs.def, inputs.sdc,
                             inputs.rc, inputs.spef, inputs.gr_guide}) {
        if (!path.empty()) {
            requireFile(path);
        }
    }

    tech_ = std::make_unique<ord::Tech>();
    design_ = std::make_unique<ord::Design>(tech_.get());
    // Bind OpenROAD/STA's Tcl context once; subsequent calls check Tcl status.
    design_->evalTclString("");
    // SDC compatibility shim: pre_CTS/post_CTS SDCs may call
    // `remove_propagated_clock [all_clocks]`, whereas OpenSTA names it
    // `unset_propagated_clock`.
    design_->evalTclString(
        "if {[llength [info commands remove_propagated_clock]] == 0} {"
        "  proc remove_propagated_clock {args} { unset_propagated_clock {*}$args }"
        "}");
    if (!inputs.script.empty()) {
        command({"source", inputs.script});
    } else {
        // Load Liberty libraries BEFORE LEFs so dbNetwork::makeCell() links
        // dbMaster/dbMTerm pointers across ALL corners (typ + min), preventing
        // checkLibertyCellsWithoutLef() (ORD-2056) from marking min-corner
        // cells as dont-use.
        if (!inputs.min_liberty.empty()) {
            auto* sta = timing();
            sta->makeScenes({"typ", "min"});
            sta::Scene* typ_scene = sta->findScene("typ");
            sta::Scene* min_scene = sta->findScene("min");
            if (!typ_scene || !min_scene) {
                throw std::runtime_error(
                    "failed to initialize dual-corner OpenSTA scenes (typ/min)");
            }
            sta->setCmdScene(typ_scene);
            for (const auto& path : inputs.liberty) {
                if (!sta->readLiberty(path, typ_scene, sta::MinMaxAll::all(), true)) {
                    throw std::runtime_error("failed to read typ Liberty: " + path);
                }
            }
            for (const auto& path : inputs.min_liberty) {
                if (!sta->readLiberty(path, min_scene, sta::MinMaxAll::all(), true)) {
                    throw std::runtime_error("failed to read min Liberty: " + path);
                }
            }
            spdlog::info(
                "Initialized dual-corner OpenSTA scenes: typ ({} libs) + min ({} libs)",
                inputs.liberty.size(), inputs.min_liberty.size());
        } else {
            for (const auto& path : inputs.liberty) {
                command({"read_liberty", path});
            }
        }
        for (const auto& path : inputs.lef) {
            command({"read_lef", path});
        }
        if (!inputs.odb.empty()) {
            design_->readDb(inputs.odb);
        } else {
            design_->readDef(inputs.def);
        }
    }
    if (!block()) {
        throw std::runtime_error("input did not load an OpenDB design");
    }
    if (!timing()->getDbNetwork()->defaultLibertyLibrary()) {
        throw std::runtime_error(
            "no Liberty library loaded; supply --lib or read_liberty in the "
            "input script");
    }
    if (!inputs.sdc.empty()) {
        command({"read_sdc", inputs.sdc});
    }
    if (!inputs.rc.empty()) {
        command({"source", inputs.rc});
    }
    // OpenSTA read_spef does not register its networks with the placement
    // estimator. Detect those loaded by input Tcl before any refresh can
    // replace them. Explicitly estimated placement/GR RC is not SPEF.
    auto* estimator = design_->getOpenRoad()->getEstimateParasitics();
    if (estimator->getParasiticsSrc() == est::ParasiticsSrc::kNone) {
        for (auto* scene : timing()->scenes()) {
            auto* parasitics = scene->parasitics(sta::MinMax::max());
            script_spef_ |= parasitics && parasitics->haveParasitics();
        }
    }
    markExternalPadOnlyNetsDontTouch(block());
    if (!block()->getGlobalConnects().empty()) {
        block()->globalConnect(false, false);
    }
    connectMissingWildcardSpecialNetPins(block());
    baseline_missing_supplies_ = missingSupplies(block());
    last_supply_inst_count_ = block()->getInsts().size();
    design_->getResizer()->initBlock();
    design_->getResizer()->setBlockageAwareSteiner(true);
}

DesignSession::~DesignSession() = default;
ord::Design& DesignSession::design() const {
    return *design_;
}
odb::dbBlock* DesignSession::block() const {
    return design_->getBlock();
}
sta::dbSta* DesignSession::timing() const {
    return tech_->getSta();
}

std::string DesignSession::command(std::initializer_list<std::string> words) const {
    auto* interp = design_->getOpenRoad()->tclInterp();
    struct Arguments {
        std::vector<Tcl_Obj*> values;
        ~Arguments() {
            for (auto* obj : values) {
                Tcl_DecrRefCount(obj);
            }
        }
    } args;
    args.values.reserve(words.size());
    for (const auto& word : words) {
        auto* obj = Tcl_NewStringObj(word.data(), static_cast<int>(word.size()));
        Tcl_IncrRefCount(obj);
        args.values.push_back(obj);
    }
    const int code = Tcl_EvalObjv(interp, static_cast<int>(args.values.size()),
                                  args.values.data(), TCL_EVAL_GLOBAL);
    const std::string result = Tcl_GetStringResult(interp);
    if (code != TCL_OK) {
        throw std::runtime_error((words.size() ? *words.begin() : "Tcl") + ": " +
                                 result);
    }
    return result;
}

void DesignSession::configureRoutingLayers() {
    auto* tech = tech_->getTech();
    if (!tech) {
        throw std::runtime_error("no technology loaded");
    }
    auto* router = design_->getGlobalRouter();
    int low = router->getMinRoutingLayer();
    int high = router->getMaxRoutingLayer();
    if (!inputs_.min_route_layer.empty()) {
        auto* layer = tech->findLayer(inputs_.min_route_layer.c_str());
        if (!layer || layer->getType() != odb::dbTechLayerType::ROUTING ||
            layer->getRoutingLevel() <= 0) {
            throw std::invalid_argument("invalid min_route_layer: " +
                                        inputs_.min_route_layer);
        }
        low = layer->getRoutingLevel();
    } else if (low <= 0) {
        low = 1;
    }
    if (!inputs_.max_route_layer.empty()) {
        auto* layer = tech->findLayer(inputs_.max_route_layer.c_str());
        if (!layer || layer->getType() != odb::dbTechLayerType::ROUTING ||
            layer->getRoutingLevel() <= 0) {
            throw std::invalid_argument("invalid max_route_layer: " +
                                        inputs_.max_route_layer);
        }
        high = layer->getRoutingLevel();
    } else if (high < low) {
        high = tech->getRoutingLayerCount();
    }
    if (high < low) {
        throw std::invalid_argument(
            "invalid routing-layer range: min_route_layer > max_route_layer");
    }
    auto* min_layer = tech->findRoutingLayer(low);
    auto* max_layer = tech->findRoutingLayer(high);
    if (!min_layer || !max_layer) {
        throw std::runtime_error("no routing layers");
    }
    router->setMinRoutingLayer(low);
    router->setMaxRoutingLayer(high);
    if (!inputs_.min_route_layer.empty()) {
        router->setMinLayerForClock(low);
    }
    if (!inputs_.max_route_layer.empty()) {
        router->setMaxLayerForClock(high);
    }
}

void DesignSession::initializePlacementRC() {
    auto* estimator = design_->getOpenRoad()->getEstimateParasitics();
    auto* tech = tech_->getTech();
    if (!tech) {
        throw std::runtime_error("no technology loaded");
    }

    const double override_r = inputs_.placement_wire_r_ohm_per_um;
    const double override_c = inputs_.placement_wire_c_pf_per_um;
    if (!std::isfinite(override_r) || !std::isfinite(override_c) ||
        override_r < 0.0 || override_c < 0.0) {
        throw std::invalid_argument("invalid placement wire RC override");
    }
    if ((override_r > 0.0) != (override_c > 0.0)) {
        throw std::invalid_argument(
            "incomplete placement wire RC override; supply both resistance and "
            "capacitance");
    }
    const bool has_override =
        override_r > 0.0 && override_c > 0.0 && !inputs_.global_routing;
    const sta::Scene* override_scene = nullptr;
    if (has_override) {
        if (!inputs_.placement_wire_rc_corner.empty()) {
            override_scene =
                timing()->findScene(inputs_.placement_wire_rc_corner);
        }
        if (!override_scene && !inputs_.min_liberty.empty()) {
            override_scene = timing()->findScene("min");
        }
    }

    // Keep explicitly configured RC. Otherwise apply per-corner override or
    // derive signal RC from min_route_layer / lowest routing layer in the LEF.
    for (auto* scene : timing()->scenes()) {
        if (has_override &&
            (override_scene == nullptr || scene == override_scene)) {
            const double r_ohm_per_m = override_r * 1e6;
            const double c_f_per_m = override_c * 1e-6;
            estimator->setHWireSignalRC(scene, r_ohm_per_m, c_f_per_m);
            estimator->setVWireSignalRC(scene, r_ohm_per_m, c_f_per_m);
            estimator->setHWireClkRC(scene, r_ohm_per_m, c_f_per_m);
            estimator->setVWireClkRC(scene, r_ohm_per_m, c_f_per_m);
            spdlog::info(
                "Placement wire RC override corner={} R={} ohm/um C={} pF/um "
                "source={}",
                scene->name(), override_r, override_c,
                inputs_.placement_wire_rc_corner.empty()
                    ? "cli"
                    : inputs_.placement_wire_rc_corner);
            continue;
        }
        const double resistance = estimator->wireSignalResistance(scene);
        const double capacitance = estimator->wireSignalCapacitance(scene);
        if (std::isfinite(resistance) && std::isfinite(capacitance) && resistance > 0 &&
            capacitance > 0) {
            continue;
        }
        if (resistance != 0 || capacitance != 0) {
            throw std::runtime_error(
                "incomplete or invalid signal RC; configure set_wire_rc in "
                "--rc or the input script");
        }
        odb::dbTechLayer* selected = nullptr;
        std::optional<LefLayerRC> selected_rc;
        if (!inputs_.min_route_layer.empty()) {
            if (auto* preferred = tech->findLayer(inputs_.min_route_layer.c_str());
                preferred &&
                preferred->getType() == odb::dbTechLayerType::ROUTING) {
                double layer_r = 0.0;
                double layer_c = 0.0;
                estimator->layerRC(preferred, scene, layer_r, layer_c);
                if (std::isfinite(layer_r) && std::isfinite(layer_c) &&
                    layer_r > 0.0 && layer_c > 0.0) {
                    selected = preferred;
                    selected_rc = LefLayerRC{layer_r, layer_c};
                } else {
                    const auto rc = lefLayerRC(
                        double(preferred->getWidth()) / tech->getDbUnitsPerMicron(),
                        preferred->getResistance(), preferred->getCapacitance(),
                        preferred->getEdgeCapacitance());
                    if (rc && rc->resistance_per_meter > 0 &&
                        rc->capacitance_per_meter > 0) {
                        selected = preferred;
                        selected_rc = rc;
                    }
                }
            }
        }
        if (!selected_rc) {
            // Prefer the lowest routing layer at level >= 2 (e.g. MET2) when
            // min_route_layer is not explicitly specified; level 1 (MET1) is
            // primarily cell pin access and typically has lower wire cap than
            // actual signal routing layers. Fall back to level 1 only if no
            // upper routing layer provides valid RC.
            odb::dbTechLayer* fallback_m1 = nullptr;
            std::optional<LefLayerRC> fallback_m1_rc;
            for (auto* layer : tech->getLayers()) {
                if (layer->getType() != odb::dbTechLayerType::ROUTING) {
                    continue;
                }
                double layer_r = 0.0;
                double layer_c = 0.0;
                estimator->layerRC(layer, scene, layer_r, layer_c);
                std::optional<LefLayerRC> rc;
                if (std::isfinite(layer_r) && std::isfinite(layer_c) &&
                    layer_r > 0.0 && layer_c > 0.0) {
                    rc = LefLayerRC{layer_r, layer_c};
                } else {
                    rc = lefLayerRC(
                        double(layer->getWidth()) / tech->getDbUnitsPerMicron(),
                        layer->getResistance(), layer->getCapacitance(),
                        layer->getEdgeCapacitance());
                }
                if (!rc || rc->resistance_per_meter <= 0 ||
                    rc->capacitance_per_meter <= 0) {
                    continue;
                }
                if (layer->getRoutingLevel() >= 2) {
                    if (!selected ||
                        layer->getRoutingLevel() < selected->getRoutingLevel()) {
                        selected = layer;
                        selected_rc = rc;
                    }
                } else if (!fallback_m1 ||
                           layer->getRoutingLevel() <
                               fallback_m1->getRoutingLevel()) {
                    fallback_m1 = layer;
                    fallback_m1_rc = rc;
                }
            }
            if (!selected_rc && fallback_m1_rc) {
                selected = fallback_m1;
                selected_rc = fallback_m1_rc;
            }
        }
        if (!selected_rc) {
            throw std::runtime_error(
                "LEF has no usable wire RC; provide --rc with set_wire_rc");
        }
        estimator->setHWireSignalRC(scene, selected_rc->resistance_per_meter,
                                    selected_rc->capacitance_per_meter);
        estimator->setVWireSignalRC(scene, selected_rc->resistance_per_meter,
                                    selected_rc->capacitance_per_meter);
        if (estimator->wireClkResistance(scene) == 0.0 &&
            estimator->wireClkCapacitance(scene) == 0.0) {
            estimator->setHWireClkRC(scene, selected_rc->resistance_per_meter,
                                     selected_rc->capacitance_per_meter);
            estimator->setVWireClkRC(scene, selected_rc->resistance_per_meter,
                                     selected_rc->capacitance_per_meter);
        }
        spdlog::info("Placement RC from LEF layer {}", selected->getName());
    }
}

struct DesignSession::EccGrCache {
    struct GuidePin {
        int gx = 0;
        int gy = 0;
        double rx_um = 0.0;
        double ry_um = 0.0;
        int layer = 1;
        bool driven = false;
        std::string name;
    };
    struct GuideWire {
        int gx1 = 0;
        int gy1 = 0;
        int gx2 = 0;
        int gy2 = 0;
        double rx1_um = 0.0;
        double ry1_um = 0.0;
        double rx2_um = 0.0;
        double ry2_um = 0.0;
        double len_um = 0.0;
        int layer = 1;
    };
    struct GuideVia {
        int gx = 0;
        int gy = 0;
        int layer1 = 1;
        int layer2 = 2;
    };
    struct NetRecord {
        std::vector<GuidePin> pins;
        std::vector<GuideWire> wires;
        std::vector<GuideVia> vias;
        grt::GRoute segments;
    };
    std::unordered_map<uint32_t, NetRecord> nets;
};

void DesignSession::loadEccGrGuideParasitics() {
    using Clock = std::chrono::steady_clock;
    const auto t0 = Clock::now();

    std::ifstream fin(inputs_.gr_guide);
    if (!fin.is_open()) {
        throw std::runtime_error("cannot open GR guide file: " +
                                 inputs_.gr_guide);
    }

    auto* sta = timing();
    auto* db_network = sta->getDbNetwork();
    auto* blk = block();
    auto* tech = tech_->getTech();
    auto* estimator = design_->getOpenRoad()->getEstimateParasitics();

    // Ensure concrete Parasitics objects exist for every scene before populating.
    sta->deleteParasitics();
    for (sta::Scene* scene : sta->scenes()) {
        sta::Parasitics* p = sta->makeConcreteParasitics(scene->name(), "");
        scene->setParasitics(p, sta::MinMaxAll::minMax());
    }

    auto findDbNet = [&](const std::string& raw_name) -> odb::dbNet* {
        if (odb::dbNet* n = blk->findNet(raw_name.c_str())) {
            return n;
        }
        std::string escaped;
        escaped.reserve(raw_name.size() + 8);
        for (char ch : raw_name) {
            if (ch == '[' || ch == ']') {
                escaped.push_back('\\');
            }
            escaped.push_back(ch);
        }
        return blk->findNet(escaped.c_str());
    };

    auto findStaPin = [&](const std::string& pin_name) -> const sta::Pin* {
        if (odb::dbBTerm* bterm = blk->findBTerm(pin_name.c_str())) {
            return db_network->dbToSta(bterm);
        }
        const size_t colon = pin_name.rfind(':');
        if (colon != std::string::npos && colon > 0 &&
            colon + 1 < pin_name.size()) {
            const std::string inst_name = pin_name.substr(0, colon);
            const std::string port_name = pin_name.substr(colon + 1);
            odb::dbInst* inst = blk->findInst(inst_name.c_str());
            if (!inst) {
                std::string esc;
                esc.reserve(inst_name.size() + 8);
                for (char ch : inst_name) {
                    if (ch == '[' || ch == ']') {
                        esc.push_back('\\');
                    }
                    esc.push_back(ch);
                }
                inst = blk->findInst(esc.c_str());
            }
            if (inst) {
                if (odb::dbITerm* iterm = inst->findITerm(port_name.c_str())) {
                    return db_network->dbToSta(iterm);
                }
            }
        }
        return nullptr;
    };

    using GuidePin = EccGrCache::GuidePin;
    using GuideWire = EccGrCache::GuideWire;
    using GuideVia = EccGrCache::GuideVia;
    struct NodeKey {
        int gx;
        int gy;
        int layer;
        bool operator==(const NodeKey& o) const {
            return gx == o.gx && gy == o.gy && layer == o.layer;
        }
    };
    struct NodeKeyHash {
        size_t operator()(const NodeKey& k) const {
            size_t h = std::hash<int>{}(k.gx);
            h ^= std::hash<int>{}(k.gy) + 0x9e3779b9 + (h << 6) + (h >> 2);
            h ^= std::hash<int>{}(k.layer) + 0x9e3779b9 + (h << 6) + (h >> 2);
            return h;
        }
    };

    std::unordered_map<std::string, odb::dbTechLayer*> layer_by_name;
    std::unordered_map<int, odb::dbTechLayer*> layer_by_level;
    for (auto* layer : tech->getLayers()) {
        if (layer->getType() == odb::dbTechLayerType::ROUTING) {
            layer_by_name[layer->getName()] = layer;
            layer_by_level[layer->getRoutingLevel()] = layer;
        }
    }

    auto resolveLayerLevel = [&](const std::string& lname) -> int {
        auto it = layer_by_name.find(lname);
        return it != layer_by_name.end() ? it->second->getRoutingLevel() : 1;
    };

    std::size_t nets_loaded = 0;
    std::size_t total_wires = 0;
    std::size_t total_vias = 0;
    const bool collect_gr_seed = inputs_.global_routing;
    grt::NetRouteMap ecc_routes;
    ecc_gr_cache_ = std::make_unique<EccGrCache>();
    const double dbu_per_um =
        static_cast<double>(blk->getDbUnitsPerMicron());

    std::string cur_net_name;
    std::vector<GuidePin> cur_pins;
    std::vector<GuideWire> cur_wires;
    std::vector<GuideVia> cur_vias;

    auto flushNet = [&]() {
        if (cur_net_name.empty()) {
            return;
        }
        odb::dbNet* db_net = findDbNet(cur_net_name);
        if (!db_net || db_net->getSigType().isSupply()) {
            cur_net_name.clear();
            cur_pins.clear();
            cur_wires.clear();
            cur_vias.clear();
            return;
        }
        sta::Net* sta_net = db_network->dbToSta(db_net);
        if (!sta_net) {
            cur_net_name.clear();
            cur_pins.clear();
            cur_wires.clear();
            cur_vias.clear();
            return;
        }

        // Resolve pin pointers once across all scenes.
        std::vector<std::pair<const GuidePin*, const sta::Pin*>> matched_pins;
        matched_pins.reserve(cur_pins.size());
        std::unordered_set<const sta::Pin*> matched_set;
        for (const auto& gp : cur_pins) {
            if (const sta::Pin* sp = findStaPin(gp.name)) {
                matched_pins.emplace_back(&gp, sp);
                matched_set.insert(sp);
            }
        }
        // Collect any OpenDB net pins missed by guide naming so no pin dangles.
        std::vector<const sta::Pin*> unmatched_db_pins;
        for (odb::dbITerm* it : db_net->getITerms()) {
            if (const sta::Pin* sp = db_network->dbToSta(it);
                sp && !matched_set.count(sp)) {
                unmatched_db_pins.push_back(sp);
            }
        }
        for (odb::dbBTerm* bt : db_net->getBTerms()) {
            if (const sta::Pin* sp = db_network->dbToSta(bt);
                sp && !matched_set.count(sp)) {
                unmatched_db_pins.push_back(sp);
            }
        }
        if (matched_pins.size() + unmatched_db_pins.size() < 2) {
            cur_net_name.clear();
            cur_pins.clear();
            cur_wires.clear();
            cur_vias.clear();
            return;
        }

        for (sta::Scene* scene : sta->scenes()) {
            sta::Parasitics* parasitics = scene->parasitics(sta::MinMax::max());
            if (!parasitics) {
                continue;
            }
            sta::Parasitic* parasitic =
                parasitics->makeParasiticNetwork(sta_net, false);
            if (!parasitic) {
                continue;
            }

            std::unordered_map<NodeKey, sta::ParasiticNode*, NodeKeyHash>
                grid_nodes;
            uint32_t next_node_id = 1;
            uint32_t next_res_id = 1;
            auto ensureGridNode = [&](int gx, int gy,
                                      int layer) -> sta::ParasiticNode* {
                const NodeKey key{gx, gy, layer};
                auto it = grid_nodes.find(key);
                if (it != grid_nodes.end()) {
                    return it->second;
                }
                sta::ParasiticNode* node = parasitics->ensureParasiticNode(
                    parasitic, sta_net, next_node_id++, db_network);
                grid_nodes.emplace(key, node);
                return node;
            };

            auto getLayerRC = [&](int level, double& r_per_m, double& c_per_m) {
                r_per_m = 0.0;
                c_per_m = 0.0;
                auto it = layer_by_level.find(level);
                if (it != layer_by_level.end()) {
                    estimator->layerRC(it->second, scene, r_per_m, c_per_m);
                }
                if (r_per_m <= 0.0 || c_per_m <= 0.0) {
                    r_per_m = estimator->wireSignalResistance(scene);
                    c_per_m = estimator->wireSignalCapacitance(scene);
                }
            };

            auto getViaRes = [&](int l1, int l2) -> double {
                const int lo = std::min(l1, l2);
                const int hi = std::max(l1, l2);
                double total_r = 0.0;
                for (int lv = lo; lv < hi; ++lv) {
                    double vr = 0.0;
                    double vc = 0.0;
                    auto it = layer_by_level.find(lv);
                    if (it != layer_by_level.end() &&
                        it->second->getUpperLayer()) {
                        estimator->layerRC(it->second->getUpperLayer(), scene,
                                           vr, vc);
                    }
                    total_r += (vr > 0.0) ? vr : 2.0;
                }
                return total_r > 0.0 ? total_r : 2.0;
            };

            for (const auto& w : cur_wires) {
                double r_per_m = 0.0;
                double c_per_m = 0.0;
                getLayerRC(w.layer, r_per_m, c_per_m);
                const double len_m = w.len_um * 1e-6;
                const float res =
                    static_cast<float>(std::max(1e-3, len_m * r_per_m));
                const float cap = static_cast<float>(len_m * c_per_m);
                sta::ParasiticNode* n1 = ensureGridNode(w.gx1, w.gy1, w.layer);
                sta::ParasiticNode* n2 = ensureGridNode(w.gx2, w.gy2, w.layer);
                if (cap > 0.0f) {
                    parasitics->incrCap(n1, cap * 0.5f);
                    parasitics->incrCap(n2, cap * 0.5f);
                }
                parasitics->makeResistor(parasitic, next_res_id++, res, n1, n2);
            }

            for (const auto& v : cur_vias) {
                const float vr = static_cast<float>(getViaRes(v.layer1, v.layer2));
                sta::ParasiticNode* n1 = ensureGridNode(v.gx, v.gy, v.layer1);
                sta::ParasiticNode* n2 = ensureGridNode(v.gx, v.gy, v.layer2);
                parasitics->makeResistor(parasitic, next_res_id++, vr, n1, n2);
            }

            if (cur_wires.empty() && matched_pins.size() >= 2) {
                // Same-gcell local net: connect pins directly via Manhattan
                // distance from their exact physical pin coordinates.
                const auto* anchor_gp = matched_pins.front().first;
                const sta::Pin* anchor_pin = matched_pins.front().second;
                for (const auto& [gp, sp] : matched_pins) {
                    if (gp->driven) {
                        anchor_gp = gp;
                        anchor_pin = sp;
                        break;
                    }
                }
                sta::ParasiticNode* n_anchor = parasitics->ensureParasiticNode(
                    parasitic, anchor_pin, db_network);
                double r_per_m = 0.0;
                double c_per_m = 0.0;
                getLayerRC(anchor_gp->layer, r_per_m, c_per_m);
                for (const auto& [gp, sp] : matched_pins) {
                    if (sp == anchor_pin) {
                        continue;
                    }
                    sta::ParasiticNode* n_pin = parasitics->ensureParasiticNode(
                        parasitic, sp, db_network);
                    const double dist_m =
                        (std::abs(gp->rx_um - anchor_gp->rx_um) +
                         std::abs(gp->ry_um - anchor_gp->ry_um)) *
                        1e-6;
                    const float res =
                        static_cast<float>(std::max(1e-3, dist_m * r_per_m));
                    const float cap = static_cast<float>(dist_m * c_per_m);
                    if (cap > 0.0f) {
                        parasitics->incrCap(n_anchor, cap * 0.5f);
                        parasitics->incrCap(n_pin, cap * 0.5f);
                    }
                    parasitics->makeResistor(parasitic, next_res_id++, res,
                                             n_anchor, n_pin);
                }
                for (const sta::Pin* sp : unmatched_db_pins) {
                    sta::ParasiticNode* n_pin = parasitics->ensureParasiticNode(
                        parasitic, sp, db_network);
                    parasitics->makeResistor(parasitic, next_res_id++, 1e-3f,
                                             n_anchor, n_pin);
                }
            } else {
                sta::ParasiticNode* fallback_node = nullptr;
                for (const auto& [gp, sp] : matched_pins) {
                    sta::ParasiticNode* n_grid =
                        ensureGridNode(gp->gx, gp->gy, gp->layer);
                    if (!fallback_node) {
                        fallback_node = n_grid;
                    }
                    sta::ParasiticNode* n_pin =
                        parasitics->ensureParasiticNode(parasitic, sp,
                                                        db_network);
                    parasitics->makeResistor(parasitic, next_res_id++, 1e-3f,
                                             n_pin, n_grid);
                }
                if (!fallback_node && !grid_nodes.empty()) {
                    fallback_node = grid_nodes.begin()->second;
                }
                if (fallback_node) {
                    for (const sta::Pin* sp : unmatched_db_pins) {
                        sta::ParasiticNode* n_pin =
                            parasitics->ensureParasiticNode(parasitic, sp,
                                                            db_network);
                        parasitics->makeResistor(parasitic, next_res_id++,
                                                 1e-3f, n_pin, fallback_node);
                    }
                }
            }
        }

        grt::GRoute cached_segs;
        if (collect_gr_seed && !cur_wires.empty() && !db_net->isSpecial() &&
            !db_net->getSigType().isSupply()) {
            auto& segs = ecc_routes[db_net];
            segs.reserve(cur_wires.size());
            for (const auto& gw : cur_wires) {
                if (gw.layer < 1) {
                    continue;
                }
                const int x1 =
                    static_cast<int>(std::llround(gw.rx1_um * dbu_per_um));
                const int y1 =
                    static_cast<int>(std::llround(gw.ry1_um * dbu_per_um));
                const int x2 =
                    static_cast<int>(std::llround(gw.rx2_um * dbu_per_um));
                const int y2 =
                    static_cast<int>(std::llround(gw.ry2_um * dbu_per_um));
                if (x1 == x2 && y1 == y2) {
                    continue;
                }
                segs.emplace_back(x1, y1, gw.layer, x2, y2, gw.layer);
            }
            if (segs.empty()) {
                ecc_routes.erase(db_net);
            } else {
                cached_segs = segs;
            }
        }
        if (collect_gr_seed && ecc_gr_cache_ && !cached_segs.empty()) {
            EccGrCache::NetRecord rec;
            rec.pins = cur_pins;
            rec.wires = cur_wires;
            rec.vias = cur_vias;
            rec.segments = std::move(cached_segs);
            ecc_gr_cache_->nets[db_net->getId()] = std::move(rec);
        }

        ++nets_loaded;
        total_wires += cur_wires.size();
        total_vias += cur_vias.size();
        cur_net_name.clear();
        cur_pins.clear();
        cur_wires.clear();
        cur_vias.clear();
    };

    std::string line;
    while (std::getline(fin, line)) {
        if (line.empty()) {
            continue;
        }
        if (line.rfind("guide ", 0) == 0) {
            std::string net_name = line.substr(6);
            while (!net_name.empty() &&
                   (net_name.back() == '\r' || net_name.back() == ' ')) {
                net_name.pop_back();
            }
            if (net_name == "net_name") {
                continue;
            }
            flushNet();
            cur_net_name = std::move(net_name);
        } else if (line.rfind("pin ", 0) == 0) {
            if (cur_net_name.empty()) {
                continue;
            }
            std::istringstream iss(line.substr(4));
            GuidePin gp;
            std::string lname, dir;
            if (iss >> gp.gx >> gp.gy >> gp.rx_um >> gp.ry_um >> lname >> dir >>
                gp.name) {
                gp.layer = resolveLayerLevel(lname);
                gp.driven = (dir == "driven");
                cur_pins.push_back(std::move(gp));
            }
        } else if (line.rfind("wire ", 0) == 0) {
            if (cur_net_name.empty()) {
                continue;
            }
            std::istringstream iss(line.substr(5));
            GuideWire gw;
            double rx1 = 0.0, ry1 = 0.0, rx2 = 0.0, ry2 = 0.0;
            std::string lname;
            if (iss >> gw.gx1 >> gw.gy1 >> gw.gx2 >> gw.gy2 >> rx1 >> ry1 >>
                rx2 >> ry2 >> lname) {
                gw.rx1_um = rx1;
                gw.ry1_um = ry1;
                gw.rx2_um = rx2;
                gw.ry2_um = ry2;
                gw.len_um = std::abs(rx2 - rx1) + std::abs(ry2 - ry1);
                gw.layer = resolveLayerLevel(lname);
                cur_wires.push_back(gw);
            }
        } else if (line.rfind("via ", 0) == 0) {
            if (cur_net_name.empty()) {
                continue;
            }
            std::istringstream iss(line.substr(4));
            GuideVia gv;
            double rx = 0.0, ry = 0.0;
            std::string l1, l2;
            if (iss >> gv.gx >> gv.gy >> rx >> ry >> l1 >> l2) {
                gv.layer1 = resolveLayerLevel(l1);
                gv.layer2 = resolveLayerLevel(l2);
                cur_vias.push_back(gv);
            }
        }
    }
    flushNet();

    const double sec =
        std::chrono::duration<double>(Clock::now() - t0).count();
    spdlog::info(
        "Loaded ECC GR guide parasitics on {} nets ({} wires, {} vias) from {} "
        "in {:.2f}s",
        nets_loaded, total_wires, total_vias, inputs_.gr_guide, sec);

    estimator->initSpefParasitics();
    if (!estimator->hasSpefNets()) {
        throw std::runtime_error(
            "GR guide contains no usable design parasitics");
    }

    if (collect_gr_seed && !ecc_routes.empty()) {
        const auto ts0 = Clock::now();
        reconnectSupplies();
        suspendIncrementalGr();
        auto* router = design_->getGlobalRouter();
        router->clear();
        router->clearNetsToRoute();
        skipped_clock_net_ids_.clear();
        configureRoutingLayers();
        if (inputs_.gr_adjustment >= 0.0) {
            command({"set_global_routing_layer_adjustment", "*",
                     std::to_string(inputs_.gr_adjustment)});
        }
        if (skip_clock_nets_in_gr_) {
            for (auto* net : blk->getNets()) {
                if (net->isSpecial() || net->getSigType().isSupply()) {
                    continue;
                }
                const bool is_clk =
                    net->getSigType() == odb::dbSigType::CLOCK ||
                    sta->isClock(db_network->dbToSta(net), sta->cmdMode());
                if (is_clk) {
                    skipped_clock_net_ids_.insert(net->getId());
                    continue;
                }
                router->addNetToRoute(net);
            }
        }
        const size_t seeded =
            router->seedRoutesFromExternal(ecc_routes, /*allow_congestion=*/true);
        estimator->setParasiticsSrc(est::ParasiticsSrc::kGlobalRouting);
        if (!blk->getRows().empty()) {
            design_->getOpendp()->initMacrosAndGrid();
            opendp_grid_initialized_ = true;
        }
        gr_initialized_ = true;
        gr_clean_ = true;
        ecc_gr_seeded_ = true;
        gr_move_observer_ = std::make_unique<GrMoveObserver>(
            blk, estimator, router, skipped_clock_net_ids_, gr_clean_);
        incremental_gr_guard_ =
            std::make_unique<est::IncrementalParasiticsGuard>(estimator);
        design_->getResizer()->invalidateVertexOrdering();
        const double seed_sec =
            std::chrono::duration<double>(Clock::now() - ts0).count();
        spdlog::info(
            "Seeded FastRoute congestion grid from ECC GR on {} nets in "
            "{:.2f}s; incremental GR enabled",
            seeded, seed_sec);
    }
}

void DesignSession::initializeParasitics() {
    initializePlacementRC();
    auto* estimate_parasitics = design_->getOpenRoad()->getEstimateParasitics();
    const bool need_layer_rc_validation =
        inputs_.global_routing || !inputs_.spef.empty() ||
        !inputs_.gr_guide.empty() || hasExtractedParasitics();
    const bool has_explicit_route_layers =
        !inputs_.min_route_layer.empty() || !inputs_.max_route_layer.empty();
    if (need_layer_rc_validation || has_explicit_route_layers) {
        configureRoutingLayers();
    }
    if (need_layer_rc_validation || !inputs_.min_liberty.empty()) {
        auto* tech = tech_->getTech();
        const double dbu_per_micron = tech->getDbUnitsPerMicron();
        auto* router = design_->getGlobalRouter();
        odb::dbTechLayer* min_layer =
            tech->findRoutingLayer(router->getMinRoutingLayer());
        odb::dbTechLayer* max_layer =
            tech->findRoutingLayer(router->getMaxRoutingLayer());
        int initialized_routing_layers = 0;
        int initialized_cut_layers = 0;
        for (auto* layer : tech->getLayers()) {
            const bool routing = layer->getType() == odb::dbTechLayerType::ROUTING;
            const bool cut = layer->getType() == odb::dbTechLayerType::CUT;
            if (!routing && !cut) {
                continue;
            }

            std::optional<ecc::LefLayerRC> lef_rc;
            if (routing && dbu_per_micron > 0.0) {
                lef_rc = ecc::lefLayerRC(
                    layer->getWidth() / dbu_per_micron, layer->getResistance(),
                    layer->getCapacitance(), layer->getEdgeCapacitance());
            }
            std::optional<double> lef_via_resistance;
            bool conflicting_vias = false;
            if (cut && layer->getResistance() <= 0.0) {
                for (auto* via : tech->getVias()) {
                    auto* bottom = via->getBottomLayer();
                    if (!via->isDefault() || !bottom ||
                        bottom->getUpperLayer() != layer ||
                        via->getTopLayer() != layer->getUpperLayer() ||
                        via->getResistance() <= 0.0) {
                        continue;
                    }
                    const double resistance = via->getResistance();
                    if (lef_via_resistance &&
                        std::abs(*lef_via_resistance - resistance) >
                            1e-9 * std::max(1.0, *lef_via_resistance)) {
                        conflicting_vias = true;
                        break;
                    }
                    lef_via_resistance = resistance;
                }
            }
            for (auto* scene : timing()->scenes()) {
                double resistance = 0.0;
                double capacitance = 0.0;
                estimate_parasitics->layerRC(layer, scene, resistance, capacitance);
                if (routing && lef_rc) {
                    const auto filled =
                        ecc::fillMissingLayerRC({resistance, capacitance}, *lef_rc);
                    if (filled.resistance_per_meter != resistance ||
                        filled.capacitance_per_meter != capacitance) {
                        estimate_parasitics->setLayerRC(layer, scene,
                                                        filled.resistance_per_meter,
                                                        filled.capacitance_per_meter);
                        ++initialized_routing_layers;
                    }
                } else if (cut && resistance == 0.0) {
                    const double lef_cut_resistance =
                        layer->getResistance() > 0.0
                            ? layer->getResistance()
                            : (!conflicting_vias && lef_via_resistance
                                   ? *lef_via_resistance
                                   : 0.0);
                    if (lef_cut_resistance > 0.0) {
                        estimate_parasitics->setLayerRC(
                            layer, scene, lef_cut_resistance, capacitance);
                        ++initialized_cut_layers;
                    }
                }

                if (need_layer_rc_validation) {
                    if (cut) {
                        estimate_parasitics->layerRC(layer, scene, resistance,
                                                     capacitance);
                        if (resistance <= 0.0) {
                            spdlog::debug("No unambiguous LEF via RC for {}",
                                          layer->getName());
                        }
                    }
                    if (routing && min_layer && max_layer &&
                        layer->getRoutingLevel() >= min_layer->getRoutingLevel() &&
                        layer->getRoutingLevel() <= max_layer->getRoutingLevel()) {
                        estimate_parasitics->layerRC(layer, scene, resistance,
                                                     capacitance);
                        if (!std::isfinite(resistance) || !std::isfinite(capacitance) ||
                            resistance <= 0.0 || capacitance <= 0.0) {
                            throw std::runtime_error(
                                "invalid routing-layer RC; configure --rc");
                        }
                    }
                }
            }
        }

        spdlog::debug("Initialized RC for {} routing and {} cut layer/scene entries",
                      initialized_routing_layers, initialized_cut_layers);
    }
    if (!inputs_.spef.empty()) {
        command({"read_spef", inputs_.spef});
        estimate_parasitics->initSpefParasitics();
        if (!estimate_parasitics->hasSpefNets()) {
            throw std::runtime_error(
                "SPEF contains no usable design parasitics");
        }
    } else if (!inputs_.gr_guide.empty()) {
        loadEccGrGuideParasitics();
    } else if (script_spef_) {
        estimate_parasitics->initSpefParasitics();
        if (!estimate_parasitics->hasSpefNets()) {
            throw std::runtime_error(
                "SPEF contains no usable design parasitics");
        }
    }
}

bool DesignSession::hasExtractedParasitics() const {
    if (ecc_gr_seeded_) {
        return false;
    }
    return script_spef_ ||
           design_->getOpenRoad()->getEstimateParasitics()->hasSpefNets();
}

void DesignSession::placeNewInstance(odb::dbInst* inst) {
    if (!inst) {
        return;
    }
    auto* blk = block();
    auto* master = inst->getMaster();
    if (!blk || !master) {
        return;
    }
    const odb::Rect core = blk->getCoreArea();
    const bool core_exists = core.xMin() != 0 || core.xMax() != 0 ||
                             core.yMin() != 0 || core.yMax() != 0;
    const odb::Point pt = inst->getLocation();
    odb::Point loc = pt;
    if (core_exists) {
        const int x_max = std::max(
            core.xMin(), core.xMax() - static_cast<int>(master->getWidth()));
        const int y_max = std::max(
            core.yMin(), core.yMax() - static_cast<int>(master->getHeight()));
        loc = {std::clamp(pt.x(), core.xMin(), x_max),
               std::clamp(pt.y(), core.yMin(), y_max)};
    }
    inst->setPlacementStatus(odb::dbPlacementStatus::PLACED);
    inst->setLocation(loc.x(), loc.y());

    auto* estimator = design_->getOpenRoad()->getEstimateParasitics();
    const auto src = estimator->getParasiticsSrc();
    if ((src == est::ParasiticsSrc::kGlobalRouting ||
         src == est::ParasiticsSrc::kDetailedRouting) &&
        !blk->getRows().empty()) {
        if (!opendp_grid_initialized_) {
            design_->getOpendp()->initMacrosAndGrid();
            opendp_grid_initialized_ = true;
        }
        design_->getOpendp()->legalCellPos(inst);
    }
}

rsz::BufferedNetPtr DesignSession::makeBufferedNet(const sta::Pin* drvr_pin,
                                                   const sta::Scene* scene) const {
    if (!drvr_pin) {
        return nullptr;
    }
    auto* resizer = design_->getResizer();
    if (!scene) {
        scene = timing()->cmdScene();
    }
    auto* estimator = design_->getOpenRoad()->getEstimateParasitics();
    const auto src = estimator->getParasiticsSrc();
    const bool gr_mode = src == est::ParasiticsSrc::kGlobalRouting ||
                         src == est::ParasiticsSrc::kDetailedRouting;
    if (!gr_mode) {
        return resizer->makeBufferedNet(drvr_pin, scene);
    }
    try {
        if (auto bnet = resizer->makeBufferedNet(drvr_pin, scene)) {
            return bnet;
        }
    } catch (const std::exception& err) {
        spdlog::warn("makeBufferedNetGroute failed ({}); falling back to Steiner",
                     err.what());
    }
    return resizer->makeBufferedNetSteiner(drvr_pin, scene);
}

void DesignSession::reconnectSupplies() {
    if (!block()->getGlobalConnects().empty()) {
        block()->globalConnect(false, false);
    }
    connectMissingWildcardSpecialNetPins(block());
    if (missingSupplies(block()) > baseline_missing_supplies_) {
        throw std::runtime_error(
            "repair introduced disconnected or mismatched supply pins");
    }
    last_supply_inst_count_ = block()->getInsts().size();
    if (gr_move_observer_) {
        (void)gr_move_observer_->takeInstsCreated();
    }
}

void DesignSession::suspendIncrementalGr() {
    gr_move_observer_.reset();
    incremental_gr_guard_.reset();
    gr_initialized_ = false;
    opendp_grid_initialized_ = false;
}

void DesignSession::resumeIncrementalGr() {
    if (!inputs_.global_routing || hasExtractedParasitics()) {
        return;
    }
    auto* estimator = design_->getOpenRoad()->getEstimateParasitics();
    if (!block()->getRows().empty() && !opendp_grid_initialized_) {
        design_->getOpendp()->initMacrosAndGrid();
        opendp_grid_initialized_ = true;
    }
    gr_initialized_ = true;
    if (!gr_move_observer_) {
        gr_move_observer_ = std::make_unique<GrMoveObserver>(
            block(), estimator, design_->getGlobalRouter(),
            skipped_clock_net_ids_, gr_clean_);
    }
    if (!incremental_gr_guard_) {
        incremental_gr_guard_ =
            std::make_unique<est::IncrementalParasiticsGuard>(estimator);
    }
}

void DesignSession::setLocalEvalPaused(bool paused) {
    if (gr_move_observer_) {
        gr_move_observer_->setPaused(paused);
    }
    if (auto* estimator = design_->getOpenRoad()->getEstimateParasitics()) {
        if (gr_initialized_) {
            estimator->setIncrementalParasiticsEnabled(!paused);
            if (paused) {
                // CRITICAL: detach GlobalRouter's GRouteDbCbk during
                // speculative local trials so destroying/reconnecting nets
                // never erases pre-existing 3D GR routes or dirties grouter_!
                if (auto* incr = estimator->getIncrementalGRT()) {
                    delete incr;
                    estimator->setIncrementalGRT(nullptr);
                }
            } else if (!estimator->getIncrementalGRT()) {
                if (auto* router = design_->getGlobalRouter();
                    router && block()) {
                    estimator->setIncrementalGRT(
                        new grt::IncrementalGRoute(router, block()));
                }
            }
        }
        if (gr_initialized_ || hasExtractedParasitics()) {
            if (paused) {
                estimator->removeDbCbkOwner();
            } else if (auto* blk = block()) {
                estimator->setDbCbkOwner(blk);
            }
        }
    }
}

est::EstimateParasitics* DesignSession::parasiticsEstimator() const {
    return design_ ? design_->getOpenRoad()->getEstimateParasitics() : nullptr;
}

void DesignSession::markNetsDirtyForIncrementalGr(
    const std::vector<odb::dbNet*>& nets, bool created_instances) {
    if (created_instances && gr_move_observer_) {
        gr_move_observer_->markInstsCreated();
    }
    if (!inputs_.global_routing || hasExtractedParasitics() || !gr_initialized_) {
        return;
    }
    auto* estimator = design_->getOpenRoad()->getEstimateParasitics();
    auto* router = design_->getGlobalRouter();
    if (!estimator || !router) {
        return;
    }
    gr_clean_ = false;
    std::unordered_set<odb::dbNet*> seen;
    for (auto* net : nets) {
        if (!net || net->isSpecial() || net->getSigType().isSupply() ||
            net->getSigType() == odb::dbSigType::CLOCK ||
            skipped_clock_net_ids_.contains(net->getId())) {
            continue;
        }
        if (seen.insert(net).second) {
            router->addDirtyNet(net);
            estimator->parasiticsInvalid(net);
            if (gr_move_observer_) {
                gr_move_observer_->recordAnalysisDirtyNet(net);
            }
        }
    }
}

void DesignSession::markInstancesDirtyForIncrementalGr(
    const std::vector<odb::dbInst*>& insts) {
    if (!inputs_.global_routing || hasExtractedParasitics() || !gr_initialized_) {
        return;
    }
    auto* estimator = design_->getOpenRoad()->getEstimateParasitics();
    auto* router = design_->getGlobalRouter();
    if (!estimator || !router || !estimator->isIncrementalParasiticsEnabled()) {
        return;
    }
    std::unordered_set<odb::dbNet*> seen;
    for (auto* inst : insts) {
        if (!inst) {
            continue;
        }
        if (gr_move_observer_) {
            gr_move_observer_->recordAnalysisDirtyInst(inst);
        }
        for (auto* iterm : inst->getITerms()) {
            auto* net = iterm->getNet();
            if (!net || net->isSpecial() || net->getSigType().isSupply() ||
                net->getSigType() == odb::dbSigType::CLOCK ||
                skipped_clock_net_ids_.contains(net->getId())) {
                continue;
            }
            if (seen.insert(net).second) {
                router->addDirtyNet(net);
                estimator->parasiticsInvalid(net);
                if (gr_move_observer_) {
                    gr_move_observer_->recordAnalysisDirtyNet(net);
                }
            }
        }
    }
}

std::vector<odb::dbNet*> DesignSession::collectEccGrNetsForInstances(
    const std::vector<odb::dbInst*>& insts) const {
    std::vector<odb::dbNet*> out;
    if (!ecc_gr_seeded_ || !ecc_gr_cache_ || ecc_gr_cache_->nets.empty()) {
        return out;
    }
    auto* estimator = design_->getOpenRoad()->getEstimateParasitics();
    auto* db_network = timing()->getDbNetwork();
    if (!estimator || !db_network) {
        return out;
    }
    std::unordered_set<odb::dbNet*> seen;
    for (auto* inst : insts) {
        if (!inst) {
            continue;
        }
        for (auto* iterm : inst->getITerms()) {
            auto* net = iterm->getNet();
            if (!net || net->isSpecial() || net->getSigType().isSupply() ||
                net->getSigType() == odb::dbSigType::CLOCK ||
                skipped_clock_net_ids_.contains(net->getId())) {
                continue;
            }
            if (!seen.insert(net).second) {
                continue;
            }
            if (!ecc_gr_cache_->nets.contains(net->getId())) {
                continue;
            }
            if (auto* sta_net = db_network->dbToSta(net);
                estimator->isSpefNet(sta_net)) {
                out.push_back(net);
            }
        }
    }
    return out;
}

std::unordered_set<uint32_t> DesignSession::restoreEccGrNets(
    const std::vector<odb::dbNet*>& nets) {
    std::unordered_set<uint32_t> restored_ids;
    if (!ecc_gr_seeded_ || !ecc_gr_cache_ || nets.empty()) {
        return restored_ids;
    }
    // Flush rolled-back geometry snapshots first so GrMoveObserver will not
    // re-dirty the restored nets during the subsequent refresh().
    if (gr_move_observer_) {
        gr_move_observer_->syncGeometryChanges();
        (void)gr_move_observer_->takeDirtyClockNets();
    }
    auto* sta = timing();
    auto* db_network = sta->getDbNetwork();
    auto* blk = block();
    auto* tech = tech_->getTech();
    auto* estimator = design_->getOpenRoad()->getEstimateParasitics();
    auto* router = design_->getGlobalRouter();
    if (!sta || !db_network || !blk || !tech || !estimator || !router) {
        return restored_ids;
    }

    std::unordered_map<int, odb::dbTechLayer*> layer_by_level;
    for (auto* layer : tech->getLayers()) {
        if (layer->getType() == odb::dbTechLayerType::ROUTING) {
            layer_by_level[layer->getRoutingLevel()] = layer;
        }
    }

    auto findStaPin = [&](const std::string& pin_name) -> const sta::Pin* {
        if (odb::dbBTerm* bterm = blk->findBTerm(pin_name.c_str())) {
            return db_network->dbToSta(bterm);
        }
        const size_t colon = pin_name.rfind(':');
        if (colon != std::string::npos && colon > 0 &&
            colon + 1 < pin_name.size()) {
            const std::string inst_name = pin_name.substr(0, colon);
            const std::string port_name = pin_name.substr(colon + 1);
            odb::dbInst* inst = blk->findInst(inst_name.c_str());
            if (!inst) {
                std::string esc;
                esc.reserve(inst_name.size() + 8);
                for (char ch : inst_name) {
                    if (ch == '[' || ch == ']') {
                        esc.push_back('\\');
                    }
                    esc.push_back(ch);
                }
                inst = blk->findInst(esc.c_str());
            }
            if (inst) {
                if (odb::dbITerm* iterm = inst->findITerm(port_name.c_str())) {
                    return db_network->dbToSta(iterm);
                }
            }
        }
        return nullptr;
    };

    struct NodeKey {
        int gx;
        int gy;
        int layer;
        bool operator==(const NodeKey& o) const {
            return gx == o.gx && gy == o.gy && layer == o.layer;
        }
    };
    struct NodeKeyHash {
        size_t operator()(const NodeKey& k) const {
            size_t h = std::hash<int>{}(k.gx);
            h ^= std::hash<int>{}(k.gy) + 0x9e3779b9 + (h << 6) + (h >> 2);
            h ^= std::hash<int>{}(k.layer) + 0x9e3779b9 + (h << 6) + (h >> 2);
            return h;
        }
    };

    for (auto* db_net : nets) {
        if (!db_net || restored_ids.contains(db_net->getId())) {
            continue;
        }
        auto cit = ecc_gr_cache_->nets.find(db_net->getId());
        if (cit == ecc_gr_cache_->nets.end()) {
            continue;
        }
        sta::Net* sta_net = db_network->dbToSta(db_net);
        if (!sta_net) {
            continue;
        }
        const auto& rec = cit->second;
        if (!router->restoreExternalNetRoute(db_net, rec.segments)) {
            continue;
        }

        std::vector<std::pair<const EccGrCache::GuidePin*, const sta::Pin*>>
            matched_pins;
        matched_pins.reserve(rec.pins.size());
        std::unordered_set<const sta::Pin*> matched_set;
        for (const auto& gp : rec.pins) {
            if (const sta::Pin* sp = findStaPin(gp.name)) {
                matched_pins.emplace_back(&gp, sp);
                matched_set.insert(sp);
            }
        }
        std::vector<const sta::Pin*> unmatched_db_pins;
        for (odb::dbITerm* it : db_net->getITerms()) {
            if (const sta::Pin* sp = db_network->dbToSta(it);
                sp && !matched_set.count(sp)) {
                unmatched_db_pins.push_back(sp);
            }
        }
        for (odb::dbBTerm* bt : db_net->getBTerms()) {
            if (const sta::Pin* sp = db_network->dbToSta(bt);
                sp && !matched_set.count(sp)) {
                unmatched_db_pins.push_back(sp);
            }
        }
        if (matched_pins.size() + unmatched_db_pins.size() < 2) {
            continue;
        }

        for (sta::Scene* scene : sta->scenes()) {
            sta::Parasitics* parasitics = scene->parasitics(sta::MinMax::max());
            if (!parasitics) {
                continue;
            }
            parasitics->deleteParasitics(sta_net);
            sta::Parasitic* parasitic =
                parasitics->makeParasiticNetwork(sta_net, false);
            if (!parasitic) {
                continue;
            }
            std::unordered_map<NodeKey, sta::ParasiticNode*, NodeKeyHash>
                grid_nodes;
            uint32_t next_node_id = 1;
            uint32_t next_res_id = 1;
            auto ensureGridNode = [&](int gx, int gy,
                                      int layer) -> sta::ParasiticNode* {
                const NodeKey key{gx, gy, layer};
                auto it = grid_nodes.find(key);
                if (it != grid_nodes.end()) {
                    return it->second;
                }
                sta::ParasiticNode* node = parasitics->ensureParasiticNode(
                    parasitic, sta_net, next_node_id++, db_network);
                grid_nodes.emplace(key, node);
                return node;
            };
            auto getLayerRC = [&](int level, double& r_per_m, double& c_per_m) {
                r_per_m = 0.0;
                c_per_m = 0.0;
                auto it = layer_by_level.find(level);
                if (it != layer_by_level.end()) {
                    estimator->layerRC(it->second, scene, r_per_m, c_per_m);
                }
                if (r_per_m <= 0.0 || c_per_m <= 0.0) {
                    r_per_m = estimator->wireSignalResistance(scene);
                    c_per_m = estimator->wireSignalCapacitance(scene);
                }
            };
            auto getViaRes = [&](int l1, int l2) -> double {
                const int lo = std::min(l1, l2);
                const int hi = std::max(l1, l2);
                double total_r = 0.0;
                for (int lv = lo; lv < hi; ++lv) {
                    double vr = 0.0;
                    double vc = 0.0;
                    auto it = layer_by_level.find(lv);
                    if (it != layer_by_level.end()) {
                        if (auto* cut = it->second->getUpperLayer();
                            cut &&
                            cut->getType() == odb::dbTechLayerType::CUT) {
                            estimator->layerRC(cut, scene, vr, vc);
                        }
                    }
                    total_r += (vr > 0.0) ? vr : 1.8;
                }
                return std::max(1e-3, total_r);
            };

            for (const auto& gw : rec.wires) {
                sta::ParasiticNode* n1 =
                    ensureGridNode(gw.gx1, gw.gy1, gw.layer);
                sta::ParasiticNode* n2 =
                    ensureGridNode(gw.gx2, gw.gy2, gw.layer);
                double r_per_m = 0.0;
                double c_per_m = 0.0;
                getLayerRC(gw.layer, r_per_m, c_per_m);
                const double len_m = gw.len_um * 1e-6;
                const float res =
                    static_cast<float>(std::max(1e-3, len_m * r_per_m));
                const float cap = static_cast<float>(len_m * c_per_m);
                if (cap > 0.0f) {
                    parasitics->incrCap(n1, cap * 0.5f);
                    parasitics->incrCap(n2, cap * 0.5f);
                }
                parasitics->makeResistor(parasitic, next_res_id++, res, n1, n2);
            }
            for (const auto& gv : rec.vias) {
                sta::ParasiticNode* n1 =
                    ensureGridNode(gv.gx, gv.gy, gv.layer1);
                sta::ParasiticNode* n2 =
                    ensureGridNode(gv.gx, gv.gy, gv.layer2);
                const float via_r =
                    static_cast<float>(getViaRes(gv.layer1, gv.layer2));
                parasitics->makeResistor(parasitic, next_res_id++, via_r, n1,
                                         n2);
            }
            sta::ParasiticNode* fallback_node = nullptr;
            for (const auto& [gp, sp] : matched_pins) {
                sta::ParasiticNode* n_grid =
                    ensureGridNode(gp->gx, gp->gy, gp->layer);
                if (!fallback_node) {
                    fallback_node = n_grid;
                }
                sta::ParasiticNode* n_pin = parasitics->ensureParasiticNode(
                    parasitic, sp, db_network);
                parasitics->makeResistor(parasitic, next_res_id++, 1e-3f, n_pin,
                                         n_grid);
            }
            if (!fallback_node && !grid_nodes.empty()) {
                fallback_node = grid_nodes.begin()->second;
            }
            if (fallback_node) {
                for (const sta::Pin* sp : unmatched_db_pins) {
                    sta::ParasiticNode* n_pin = parasitics->ensureParasiticNode(
                        parasitic, sp, db_network);
                    parasitics->makeResistor(parasitic, next_res_id++, 1e-3f,
                                             n_pin, fallback_node);
                }
            }
        }
        estimator->markSpefNet(sta_net);
        sta->delaysInvalidFromFanin(sta_net);
        restored_ids.insert(db_net->getId());
    }
    return restored_ids;
}

void DesignSession::drainDirtyAnalysisIds(
    std::unordered_set<uint32_t>& net_ids,
    std::unordered_set<uint32_t>& inst_ids) {
    if (gr_move_observer_) {
        gr_move_observer_->drainAnalysisDirtyIds(net_ids, inst_ids);
    }
}

void DesignSession::markGrClean() {
    if (gr_initialized_) {
        gr_clean_ = true;
    }
}

void DesignSession::runFullGlobalRouting(bool attach_incremental_guard,
                                         int min_congestion_iters) {
    reconnectSupplies();
    suspendIncrementalGr();
    auto* estimator = design_->getOpenRoad()->getEstimateParasitics();
    auto* resizer = design_->getResizer();
    auto* router = design_->getGlobalRouter();
    auto* sta = timing();
    auto* network = sta->getDbNetwork();

    estimator->clearSpefNets();
    command({"estimate_parasitics", "-placement"});
    router->clear();
    router->clearNetsToRoute();
    skipped_clock_net_ids_.clear();
    configureRoutingLayers();
    if (inputs_.gr_adjustment >= 0.0) {
        command({"set_global_routing_layer_adjustment", "*",
                 std::to_string(inputs_.gr_adjustment)});
    }
    if (skip_clock_nets_in_gr_) {
        for (auto* net : block()->getNets()) {
            if (net->isSpecial() || net->getSigType().isSupply()) {
                continue;
            }
            const bool is_clk =
                net->getSigType() == odb::dbSigType::CLOCK ||
                sta->isClock(network->dbToSta(net), sta->cmdMode());
            if (is_clk) {
                skipped_clock_net_ids_.insert(net->getId());
                continue;
            }
            router->addNetToRoute(net);
        }
    }

    const int base_iters =
        inputs_.gr_congestion_iterations > 0 ? inputs_.gr_congestion_iterations : 10;
    const int gr_iters = std::max(base_iters, min_congestion_iters);
    command({"global_route", "-congestion_iterations",
             std::to_string(gr_iters), "-allow_congestion"});
    command({"estimate_parasitics", "-global_routing"});

    gr_clean_ = true;
    if (attach_incremental_guard) {
        if (!block()->getRows().empty()) {
            design_->getOpendp()->initMacrosAndGrid();
            opendp_grid_initialized_ = true;
        }
        gr_initialized_ = true;
        gr_move_observer_ = std::make_unique<GrMoveObserver>(
            block(), estimator, router, skipped_clock_net_ids_, gr_clean_);
        incremental_gr_guard_ =
            std::make_unique<est::IncrementalParasiticsGuard>(estimator);
    }
    resizer->invalidateVertexOrdering();
    timing()->findRequireds();
}

void DesignSession::prepareForOpenRoadRepair() {
    reconnectSupplies();
    if (!inputs_.global_routing || hasExtractedParasitics()) {
        return;
    }
    if (ecc_gr_seeded_) {
        suspendIncrementalGr();
        gr_clean_ = false;
        return;
    }
    const bool already_clean = gr_clean_ && gr_initialized_;
    suspendIncrementalGr();
    if (!already_clean) {
        runFullGlobalRouting(/*attach_incremental_guard=*/false);
    }
    // OpenROAD repair_design / repair_timing will mutate the netlist under its
    // own IncrementalParasiticsGuard; routes will be dirty once it finishes.
    gr_clean_ = false;
}

void DesignSession::refreshTimingOnly() {
    gr_clean_ = false;
    auto* sta = timing();
    sta->updateTiming(false);
    sta->findRequireds();
}

void DesignSession::refreshPlacementQuick() {
    reconnectSupplies();
    suspendIncrementalGr();
    gr_clean_ = false;
    command({"estimate_parasitics", "-placement"});
    design_->getResizer()->invalidateVertexOrdering();
    timing()->findRequireds();
}

void DesignSession::refreshFullGlobalRouting(int min_congestion_iters) {
    if (ecc_gr_seeded_) {
        auto* router = design_->getGlobalRouter();
        if (router && router->haveRoutes()) {
            resumeIncrementalGr();
            refreshIncremental(/*update_arrivals=*/true,
                               /*update_requireds=*/true,
                               /*check_supplies=*/true);
            gr_clean_ = true;
            return;
        }
        ecc_gr_seeded_ = false;
    }
    if (inputs_.global_routing && !hasExtractedParasitics()) {
        runFullGlobalRouting(/*attach_incremental_guard=*/true,
                             min_congestion_iters);
    } else {
        refresh();
    }
}

void DesignSession::resetRefreshProfile() {
    refresh_prof_ = RefreshProfile{};
}

std::string DesignSession::formatRefreshProfile() const {
    char buf[256];
    std::snprintf(
        buf, sizeof(buf),
        "calls=[full=%u arr=%u par=%u] sup=%.2fs geom=%.2fs para=%.2fs "
        "arr=%.2fs req=%.2fs",
        refresh_prof_.calls_full, refresh_prof_.calls_arr_only,
        refresh_prof_.calls_par_only, refresh_prof_.supply_ms / 1000.0,
        refresh_prof_.sync_geom_ms / 1000.0,
        refresh_prof_.parasitics_ms / 1000.0,
        refresh_prof_.arrivals_ms / 1000.0,
        refresh_prof_.requireds_ms / 1000.0);
    return std::string(buf);
}

void DesignSession::refreshIncremental(bool update_arrivals,
                                       bool update_requireds,
                                       bool check_supplies) {
    using Clock = std::chrono::steady_clock;
    auto elapsedMs = [](Clock::time_point t0) {
        return std::chrono::duration<double, std::milli>(Clock::now() - t0)
            .count();
    };

    if (update_requireds) {
        ++refresh_prof_.calls_full;
    } else if (update_arrivals) {
        ++refresh_prof_.calls_arr_only;
    } else {
        ++refresh_prof_.calls_par_only;
    }

    if (check_supplies) {
        const bool need_supplies =
            (gr_move_observer_ && gr_move_observer_->takeInstsCreated()) ||
            (!gr_move_observer_ &&
             block()->getInsts().size() != last_supply_inst_count_);
        if (need_supplies) {
            const auto t0 = Clock::now();
            reconnectSupplies();
            refresh_prof_.supply_ms += elapsedMs(t0);
        }
    }

    auto* estimator = design_->getOpenRoad()->getEstimateParasitics();
    auto* resizer = design_->getResizer();
    if (hasExtractedParasitics()) {
        const auto t0 = Clock::now();
        if (estimator->isIncrementalParasiticsEnabled()) {
            estimator->updateParasitics();
        } else {
            estimator->estimateParasitics(estimator->getParasiticsSrc());
        }
        estimator->refreshNonSpefParasitics(inputs_.global_routing &&
                                             inputs_.gr_guide.empty());
        refresh_prof_.parasitics_ms += elapsedMs(t0);
    } else if (inputs_.global_routing) {
        if (!gr_initialized_) {
            runFullGlobalRouting(/*attach_incremental_guard=*/true);
            return;
        }
        if (gr_move_observer_) {
            const auto tg0 = Clock::now();
            gr_move_observer_->syncGeometryChanges();
            (void)gr_move_observer_->takeDirtyClockNets();
            refresh_prof_.sync_geom_ms += elapsedMs(tg0);
        }
        const auto tp0 = Clock::now();
        if (ecc_gr_seeded_ && !estimator->isIncrementalParasiticsEnabled()) {
            resumeIncrementalGr();
        }
        if (estimator->isIncrementalParasiticsEnabled()) {
            estimator->updateParasitics();
        } else {
            estimator->estimateParasitics(estimator->getParasiticsSrc());
        }
        refresh_prof_.parasitics_ms += elapsedMs(tp0);
    } else {
        const auto tp0 = Clock::now();
        command({"estimate_parasitics", "-placement"});
        refresh_prof_.parasitics_ms += elapsedMs(tp0);
    }

    if (update_requireds) {
        const auto tr0 = Clock::now();
        resizer->invalidateVertexOrdering();
        timing()->findRequireds();
        refresh_prof_.requireds_ms += elapsedMs(tr0);
    } else if (update_arrivals) {
        const auto ta0 = Clock::now();
        timing()->updateTiming(false);
        refresh_prof_.arrivals_ms += elapsedMs(ta0);
    }
}

void DesignSession::refresh() {
    refreshIncremental(/*update_arrivals=*/true, /*update_requireds=*/true,
                       /*check_supplies=*/true);
}

void DesignSession::write(const std::string& prefix) const {
    const std::string def_path = !inputs_.def_out_path.empty()
                                     ? inputs_.def_out_path
                                     : (!prefix.empty() ? prefix + ".def" : "");
    const std::string verilog_path =
        !inputs_.verilog_out_path.empty()
            ? inputs_.verilog_out_path
            : (!prefix.empty() ? prefix + ".v" : "");
    const std::string odb_path =
        (inputs_.write_odb && !prefix.empty()) ? prefix + ".odb" : "";

    const auto ensure_parent = [](const std::string& path) {
        if (path.empty()) {
            return;
        }
        const auto parent = std::filesystem::path(path).parent_path();
        if (!parent.empty()) {
            std::filesystem::create_directories(parent);
        }
    };
    ensure_parent(def_path);
    ensure_parent(verilog_path);
    ensure_parent(odb_path);

    std::vector<std::string> written;
    if (!def_path.empty()) {
        // OpenROAD DefOut uses utl::OutStreamHandler, which transparently
        // compresses .def.gz outputs.
        design_->writeDef(def_path);
        written.push_back(def_path);
    }
    if (!verilog_path.empty()) {
        // OpenSTA VerilogWriter transparently compresses .v.gz outputs.
        command({"write_verilog", verilog_path});
        written.push_back(verilog_path);
    }
    if (!odb_path.empty()) {
        design_->writeDb(odb_path);
        written.push_back(odb_path);
    }
    if (!written.empty()) {
        std::string joined;
        for (size_t i = 0; i < written.size(); ++i) {
            if (i > 0) {
                joined += ", ";
            }
            joined += written[i];
        }
        spdlog::info("Wrote {}", joined);
    }
}
} // namespace ecc
