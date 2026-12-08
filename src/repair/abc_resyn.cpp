// SPDX-FileCopyrightText: 2026 ICT, CAS
// SPDX-License-Identifier: Apache-2.0
#include "repair/abc_resyn.h"

#include "algorithms/vt_groups.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstring>
#include <limits>
#include <mutex>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#include "db_sta/dbNetwork.hh"
#include "db_sta/dbSta.hh"
#include "odb/db.h"
#include "rsz/Resizer.hh"
#include "spdlog/spdlog.h"
#include "sta/Clock.hh"
#include "sta/FuncExpr.hh"
#include "sta/Graph.hh"
#include "sta/GraphDelayCalc.hh"
#include "sta/LeakagePower.hh"
#include "sta/Liberty.hh"
#include "sta/MinMax.hh"
#include "sta/Mode.hh"
#include "sta/Network.hh"
#include "sta/Path.hh"
#include "sta/PathEnd.hh"
#include "sta/PathExpanded.hh"
#include "sta/PortDirection.hh"
#include "sta/Scene.hh"
#include "sta/Sdc.hh"
#include "sta/Search.hh"
#include "sta/TimingArc.hh"
#include "sta/TimingModel.hh"
#include "sta/Units.hh"

// Establish ABC namespace before including ABC / OpenROAD cut headers.
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wunused-parameter"
#pragma GCC diagnostic ignored "-Wunused-variable"
#pragma GCC diagnostic ignored "-Wredundant-decls"
#include "misc/util/abc_namespaces.h"
#include "base/abc/abc.h"
#include "base/main/abcapis.h"
#include "base/main/mainInt.h"
#include "cut/abc_init.h"
#include "cut/abc_library_factory.h"
#include "cut/logic_cut.h"
#include "cut/logic_extractor.h"
#include "map/mio/mio.h"
#include "map/scl/sclLib.h"
#include "map/scl/sclSize.h"
#include "utl/Logger.h"
#include "utl/SuppressStdout.h"
#include "utl/unique_name.h"
#pragma GCC diagnostic pop

namespace abc {
extern int Abc_NtkDarCec(Abc_Ntk_t* pNtk1, Abc_Ntk_t* pNtk2, int nConfLimit,
                         int fPartition, int fVerbose);
extern void Abc_SclInstallGenlib(void* pScl, float Slew, float Gain,
                                 int fUseAll, int nGatesMin);
extern SC_Man* Abc_SclManStart(SC_Lib* pLib, Abc_Ntk_t* pNtk, int fUseWireLoads,
                               int fDept, float DUser, int nTreeCRatio);
} // namespace abc

namespace ecc {

namespace {

std::mutex g_abc_mutex;

struct StackPair {
    unsigned nmos = 0;
    unsigned pmos = 0;
};

// Recursively estimates the pull-down (NMOS) and pull-up (PMOS) series
// transistor stack depth of a static CMOS gate from its Liberty FuncExpr.
StackPair evalStackDepth(const sta::FuncExpr* expr) {
    if (!expr) {
        return {0, 0};
    }
    switch (expr->op()) {
        case sta::FuncExpr::Op::port:
            return {1, 1};
        case sta::FuncExpr::Op::one:
        case sta::FuncExpr::Op::zero:
            return {0, 0};
        case sta::FuncExpr::Op::not_: {
            const StackPair child = evalStackDepth(expr->left());
            // A leading inversion on a single port is an inverted input (or INV);
            // on a compound tree it is the natural CMOS inverting bubble.
            return child;
        }
        case sta::FuncExpr::Op::and_: {
            const StackPair l = evalStackDepth(expr->left());
            const StackPair r = evalStackDepth(expr->right());
            return {l.nmos + r.nmos, std::max(l.pmos, r.pmos)};
        }
        case sta::FuncExpr::Op::or_: {
            const StackPair l = evalStackDepth(expr->left());
            const StackPair r = evalStackDepth(expr->right());
            return {std::max(l.nmos, r.nmos), l.pmos + r.pmos};
        }
        case sta::FuncExpr::Op::xor_: {
            const StackPair l = evalStackDepth(expr->left());
            const StackPair r = evalStackDepth(expr->right());
            return {std::max(l.nmos, r.nmos) + 1, std::max(l.pmos, r.pmos) + 1};
        }
    }
    return {0, 0};
}

bool isCombinationalSingleOutput(const sta::LibertyCell* cell) {
    if (!cell || cell->hasSequentials() || cell->isClockGate() ||
        cell->isPad() || cell->isMacro() || cell->isLevelShifter() ||
        cell->isIsolationCell() || cell->isMemory()) {
        return false;
    }
    unsigned out_cnt = 0;
    sta::LibertyCellPortIterator port_it(const_cast<sta::LibertyCell*>(cell));
    while (port_it.hasNext()) {
        sta::LibertyPort* port = port_it.next();
        if (port->isPwrGnd()) {
            continue;
        }
        if (port->direction()->isOutput()) {
            ++out_cnt;
        } else if (!port->direction()->isInput()) {
            return false;
        }
    }
    return out_cnt == 1;
}

const sta::LibertyPort* singleOutputPort(const sta::LibertyCell* cell) {
    if (!cell) {
        return nullptr;
    }
    const sta::LibertyPort* out = nullptr;
    sta::LibertyCellPortIterator port_it(const_cast<sta::LibertyCell*>(cell));
    while (port_it.hasNext()) {
        sta::LibertyPort* port = port_it.next();
        if (port->isPwrGnd()) {
            continue;
        }
        if (port->direction()->isOutput()) {
            if (out != nullptr) {
                return nullptr;
            }
            out = port;
        }
    }
    return out;
}

bool allInputArcsPositiveUnate(const sta::LibertyCell* cell) {
    if (!cell) {
        return false;
    }
    bool saw_arc = false;
    for (sta::TimingArcSet* arc_set :
         const_cast<sta::LibertyCell*>(cell)->timingArcSets()) {
        if (!arc_set || !arc_set->from() || !arc_set->to()) {
            continue;
        }
        if (!arc_set->from()->direction()->isInput() ||
            !arc_set->to()->direction()->isOutput()) {
            continue;
        }
        saw_arc = true;
        if (arc_set->sense() != sta::TimingSense::positive_unate) {
            return false;
        }
    }
    return saw_arc;
}

// Minimum intrinsic (zero-load / lowest table point) delay in seconds.
double minCellIntrinsicDelay(const sta::LibertyCell* cell) {
    if (!cell) {
        return 0.0;
    }
    double sum = 0.0;
    unsigned count = 0;
    for (sta::TimingArcSet* arc_set :
         const_cast<sta::LibertyCell*>(cell)->timingArcSets()) {
        if (!arc_set || !arc_set->from() || !arc_set->to()) {
            continue;
        }
        if (!arc_set->from()->direction()->isInput() ||
            !arc_set->to()->direction()->isOutput()) {
            continue;
        }
        for (const sta::RiseFall* rf : sta::RiseFall::range()) {
            sta::TimingArc* arc = arc_set->arcTo(rf);
            if (!arc || !arc->model()) {
                continue;
            }
            const auto* gate_model =
                dynamic_cast<const sta::GateTableModel*>(arc->model());
            if (!gate_model || !gate_model->delayModel()) {
                continue;
            }
            const sta::TableModel* dm = gate_model->delayModel();
            if (dm->order() == 2 && dm->axis1() && dm->axis2() &&
                !dm->axis1()->values().empty() &&
                !dm->axis2()->values().empty()) {
                const float val = dm->value(0, 0, 0);
                if (std::isfinite(val) && val > 0.0f) {
                    sum += static_cast<double>(val);
                    ++count;
                }
            }
        }
    }
    return count > 0 ? sum / static_cast<double>(count) : 0.0;
}

VtGroups buildVtGroupsForScene(sta::dbSta* sta, sta::Scene* scene) {
    std::vector<std::pair<std::string, double>> obs;
    const sta::LibertySeq& libs = scene->libertyLibraries(sta::MinMax::max());
    for (sta::LibertyLibrary* lib : libs) {
        sta::LibertyCellIterator it(lib);
        while (it.hasNext()) {
            sta::LibertyCell* cell = it.next();
            if (!isCombinationalSingleOutput(cell)) {
                continue;
            }
            float leakage = 0.0f;
            bool exists = false;
            cell->leakagePower(leakage, exists);
            if (!exists && !cell->leakagePowers().empty()) {
                double sum = 0.0;
                for (const sta::LeakagePower& lp : cell->leakagePowers()) {
                    sum += lp.power();
                }
                leakage = static_cast<float>(sum / cell->leakagePowers().size());
                exists = true;
            }
            if (exists && std::isfinite(leakage) && leakage > 0.0f) {
                obs.emplace_back(lib->name(), static_cast<double>(leakage));
            }
        }
    }
    if (obs.empty()) {
        return {};
    }
    try {
        return derive_vt_groups(obs, 16);
    } catch (const std::exception&) {
        return {};
    }
}

double estimateFo4DelaySeconds(sta::Scene* scene) {
    // Estimate FO4 delay using mid-table delay of combinational inverters in the
    // loaded libraries (falls back to 60ps if Liberty tables are unavailable).
    double sum = 0.0;
    unsigned cnt = 0;
    for (sta::LibertyLibrary* lib : scene->libertyLibraries(sta::MinMax::max())) {
        sta::LibertyCellIterator it(lib);
        while (it.hasNext()) {
            sta::LibertyCell* cell = it.next();
            if (!cell || !cell->isInverter()) {
                continue;
            }
            for (sta::TimingArcSet* arc_set : cell->timingArcSets()) {
                if (!arc_set || !arc_set->from() || !arc_set->to()) {
                    continue;
                }
                for (const sta::RiseFall* rf : sta::RiseFall::range()) {
                    sta::TimingArc* arc = arc_set->arcTo(rf);
                    if (!arc || !arc->model()) {
                        continue;
                    }
                    const auto* gm =
                        dynamic_cast<const sta::GateTableModel*>(arc->model());
                    if (!gm || !gm->delayModel()) {
                        continue;
                    }
                    const sta::TableModel* dm = gm->delayModel();
                    if (dm->order() == 2 && dm->axis1() && dm->axis2() &&
                        !dm->axis1()->values().empty() &&
                        !dm->axis2()->values().empty()) {
                        const size_t i1 = dm->axis1()->values().size() / 3;
                        const size_t i2 = dm->axis2()->values().size() / 3;
                        const float val = dm->value(i1, i2, 0);
                        if (std::isfinite(val) && val > 0.0f) {
                            sum += static_cast<double>(val);
                            ++cnt;
                        }
                    }
                }
            }
        }
    }
    if (cnt == 0) {
        return 60e-12;
    }
    return std::clamp(sum / static_cast<double>(cnt), 5e-12, 500e-12);
}

bool isDelayCell(const sta::LibertyCell* cell, double min_buf_intrinsic) {
    if (!cell || min_buf_intrinsic <= 0.0) {
        return false;
    }
    if (countSignalInputPins(cell) != 1 || !isCombinationalSingleOutput(cell)) {
        return false;
    }
    if (!allInputArcsPositiveUnate(cell)) {
        return false;
    }
    const double d = minCellIntrinsicDelay(cell);
    return d > 2.5 * min_buf_intrinsic;
}

class ResizerDontUseGuard {
  public:
    ResizerDontUseGuard(rsz::Resizer* resizer, sta::Scene* scene)
        : resizer_(resizer) {
        for (sta::LibertyLibrary* lib :
             scene->libertyLibraries(sta::MinMax::max())) {
            sta::LibertyCellIterator it(lib);
            while (it.hasNext()) {
                sta::LibertyCell* cell = it.next();
                saved_.emplace_back(cell, resizer_->dontUse(cell));
            }
        }
    }
    ~ResizerDontUseGuard() {
        for (const auto& [cell, orig] : saved_) {
            resizer_->setDontUse(cell, orig);
        }
    }
    ResizerDontUseGuard(const ResizerDontUseGuard&) = delete;
    ResizerDontUseGuard& operator=(const ResizerDontUseGuard&) = delete;

  private:
    rsz::Resizer* resizer_;
    std::vector<std::pair<sta::LibertyCell*, bool>> saved_;
};

class AbcFrameLibGuard {
  public:
    explicit AbcFrameLibGuard(abc::Abc_Frame_t* frame) : frame_(frame) {
        if (frame_) {
            // Suppress writing abc.history into the caller's working directory.
            orig_batch_mode_ = frame_->fBatchMode;
            frame_->fBatchMode = 1;
        }
    }
    ~AbcFrameLibGuard() {
        if (frame_) {
            // Clear borrowed pointer to cut::AbcLibrary's SC_Lib so ABC never
            // accesses or frees it after cut::AbcLibrary is destroyed.
            frame_->pLibScl = nullptr;
            abc::Abc_FrameSetLibSuper(nullptr);
            frame_->fBatchMode = orig_batch_mode_;
        }
    }
    AbcFrameLibGuard(const AbcFrameLibGuard&) = delete;
    AbcFrameLibGuard& operator=(const AbcFrameLibGuard&) = delete;

  private:
    abc::Abc_Frame_t* frame_;
    int orig_batch_mode_ = 0;
};

double computeStdCellAreaUm2(odb::dbBlock* block) {
    if (!block) {
        return 0.0;
    }
    const double dbu = static_cast<double>(block->getDbUnitsPerMicron());
    if (dbu <= 0.0) {
        return 0.0;
    }
    const double inv_dbu2 = 1.0 / (dbu * dbu);
    double area = 0.0;
    for (odb::dbInst* inst : block->getInsts()) {
        if (!inst || inst->isFixed()) {
            continue;
        }
        odb::dbMaster* master = inst->getMaster();
        if (!master || !master->isCore() || master->isFiller()) {
            continue;
        }
        area += static_cast<double>(master->getWidth()) *
                static_cast<double>(master->getHeight()) * inv_dbu2;
    }
    return area;
}

double computeCoreAreaUm2(odb::dbBlock* block) {
    if (!block) {
        return 0.0;
    }
    const double dbu = static_cast<double>(block->getDbUnitsPerMicron());
    if (dbu <= 0.0) {
        return 0.0;
    }
    const odb::Rect core = block->getCoreArea();
    return (static_cast<double>(core.dx()) / dbu) *
           (static_cast<double>(core.dy()) / dbu);
}

double computePlaceableAreaUm2(odb::dbBlock* block) {
    const double core_area = computeCoreAreaUm2(block);
    if (core_area <= 0.0 || !block) {
        return 0.0;
    }
    const double dbu = static_cast<double>(block->getDbUnitsPerMicron());
    const double inv_dbu2 = 1.0 / (dbu * dbu);
    const odb::Rect core = block->getCoreArea();
    double fixed_area = 0.0;
    for (odb::dbInst* inst : block->getInsts()) {
        if (!inst || !inst->isFixed()) {
            continue;
        }
        odb::dbMaster* master = inst->getMaster();
        if (!master || master->isFiller()) {
            continue;
        }
        const odb::Rect box = inst->getBBox()->getBox();
        if (!box.overlaps(core)) {
            continue;
        }
        const odb::Rect inter = box.intersect(core);
        fixed_area += static_cast<double>(inter.dx()) *
                      static_cast<double>(inter.dy()) * inv_dbu2;
    }
    const double placeable = core_area - fixed_area;
    return placeable > core_area * 0.1 ? placeable : core_area;
}

double measureMappedAbcArea(abc::Abc_Ntk_t* ntk, odb::dbBlock* block) {
    if (!ntk || !abc::Abc_NtkHasMapping(ntk)) {
        return 0.0;
    }
    // Always measure physical LEF cell area from OpenDB dbMaster rather than
    // ABC's Mio_GateReadArea(gate): ABC's `map -D ... -A ...` scales gate area
    // fields in place inside pLibGen, which causes Mio_GateReadArea to severely
    // under-report actual cell area on subsequent Pareto sweep candidates.
    odb::dbDatabase* db = block ? block->getDataBase() : nullptr;
    const double dbu = block ? static_cast<double>(block->getDbUnitsPerMicron()) : 0.0;
    const double inv_dbu2 = (dbu > 0.0) ? (1.0 / (dbu * dbu)) : 0.0;
    double area = 0.0;
    abc::Abc_Obj_t* obj = nullptr;
    int i = 0;
    Abc_NtkForEachNode(ntk, obj, i) {
        auto* gate = static_cast<abc::Mio_Gate_t*>(obj->pData);
        if (!gate) {
            continue;
        }
        if (db && inv_dbu2 > 0.0) {
            const char* gname = abc::Mio_GateReadName(gate);
            odb::dbMaster* master = gname ? db->findMaster(gname) : nullptr;
            if (master) {
                area += static_cast<double>(master->getWidth()) *
                        static_cast<double>(master->getHeight()) * inv_dbu2;
                continue;
            }
        }
        area += static_cast<double>(abc::Mio_GateReadArea(gate));
    }
    return area;
}

double measureSclDelayPs(abc::SC_Lib* scl_lib, abc::Abc_Ntk_t* ntk) {
    if (!scl_lib || !ntk || !ntk->pManFunc || !abc::Abc_NtkHasMapping(ntk) ||
        abc::Abc_NtkNodeNum(ntk) == 0) {
        return 0.0;
    }
    abc::Abc_Ntk_t* dup = abc::Abc_NtkDupDfs(ntk);
    if (!dup) {
        return 0.0;
    }
    dup->pManFunc = ntk->pManFunc;
    abc::SC_Man* man = abc::Abc_SclManStart(scl_lib, dup, 0, 1, 0.0f, 0);
    double delay_ps = 0.0;
    if (man) {
        delay_ps = static_cast<double>(man->MaxDelay);
        abc::Abc_SclManFree(man);
    }
    abc::Abc_NtkDelete(dup);
    return delay_ps;
}

unsigned placeUnplacedInstancesAtCentroids(odb::dbBlock* block) {
    std::vector<odb::dbInst*> unplaced;
    for (odb::dbInst* inst : block->getInsts()) {
        if (inst->getPlacementStatus() == odb::dbPlacementStatus::NONE) {
            unplaced.push_back(inst);
        }
    }
    if (unplaced.empty()) {
        return 0;
    }

    const odb::Rect core = block->getCoreArea();
    const int cx_default = (core.xMin() + core.xMax()) / 2;
    const int cy_default = (core.yMin() + core.yMax()) / 2;

    std::unordered_set<odb::dbInst*> new_set(unplaced.begin(), unplaced.end());

    // Multi-pass Gauss-Seidel centroid placement propagates anchor positions
    // inward from placed FF/PI/PO boundary pins across new combinational logic.
    constexpr int kPasses = 5;
    for (int pass = 0; pass < kPasses; ++pass) {
        for (odb::dbInst* inst : unplaced) {
            double sx = 0.0;
            double sy = 0.0;
            unsigned cnt = 0;
            for (odb::dbITerm* iterm : inst->getITerms()) {
                if (iterm->getSigType().isSupply()) {
                    continue;
                }
                odb::dbNet* net = iterm->getNet();
                if (!net) {
                    continue;
                }
                for (odb::dbITerm* other_it : net->getITerms()) {
                    odb::dbInst* oinst = other_it->getInst();
                    if (oinst == inst ||
                        oinst->getPlacementStatus() ==
                            odb::dbPlacementStatus::NONE) {
                        continue;
                    }
                    const odb::Rect bbox = oinst->getBBox()->getBox();
                    sx += 0.5 * (bbox.xMin() + bbox.xMax());
                    sy += 0.5 * (bbox.yMin() + bbox.yMax());
                    ++cnt;
                }
                for (odb::dbBTerm* bterm : net->getBTerms()) {
                    int bx = 0;
                    int by = 0;
                    if (bterm->getFirstPinLocation(bx, by)) {
                        sx += bx;
                        sy += by;
                        ++cnt;
                    }
                }
            }

            if (cnt > 0) {
                const int w = inst->getMaster()->getWidth();
                const int h = inst->getMaster()->getHeight();
                const int x_lo = core.xMin();
                const int x_hi = std::max(core.xMin(), core.xMax() - w);
                const int y_lo = core.yMin();
                const int y_hi = std::max(core.yMin(), core.yMax() - h);
                const int x =
                    std::clamp(static_cast<int>(std::llround(sx / cnt)), x_lo, x_hi);
                const int y =
                    std::clamp(static_cast<int>(std::llround(sy / cnt)), y_lo, y_hi);
                inst->setOrient(odb::dbOrientType::R0);
                inst->setLocation(x, y);
                inst->setPlacementStatus(odb::dbPlacementStatus::PLACED);
            } else if (pass == kPasses - 1 &&
                       inst->getPlacementStatus() ==
                           odb::dbPlacementStatus::NONE) {
                inst->setOrient(odb::dbOrientType::R0);
                inst->setLocation(cx_default, cy_default);
                inst->setPlacementStatus(odb::dbPlacementStatus::PLACED);
            }
        }
    }
    return static_cast<unsigned>(unplaced.size());
}

std::vector<sta::Vertex*> collectCriticalEndpoints(sta::dbSta* sta,
                                                   rsz::Resizer* resizer,
                                                   float slack_threshold) {
    std::vector<sta::Vertex*> endpoints;
    sta::dbNetwork* network = sta->getDbNetwork();
    sta::VertexSet& sta_endpoints = sta->search()->endpoints();
    for (sta::Vertex* v : sta_endpoints) {
        if (!v || !v->pin()) {
            continue;
        }
        const sta::Pin* pin = v->pin();
        if (network->isTopLevelPort(pin)) {
            // Skip unconstrained or port endpoints if clock-only.
        }
        sta::Instance* inst = network->instance(pin);
        if (inst && resizer && resizer->dontTouch(inst)) {
            continue;
        }
        const sta::Slack slack = sta->slack(v, sta::MinMax::max());
        if (std::isfinite(slack) && slack < slack_threshold) {
            endpoints.push_back(v);
        }
    }
    return endpoints;
}

} // namespace

unsigned countSignalInputPins(const sta::LibertyCell* cell) {
    if (!cell) {
        return 0;
    }
    unsigned cnt = 0;
    sta::LibertyCellPortIterator port_it(const_cast<sta::LibertyCell*>(cell));
    while (port_it.hasNext()) {
        sta::LibertyPort* port = port_it.next();
        if (!port->isPwrGnd() && port->direction()->isInput()) {
            ++cnt;
        }
    }
    return cnt;
}

unsigned cmosSeriesStackDepth(const sta::LibertyCell* cell) {
    if (!isCombinationalSingleOutput(cell)) {
        return 0;
    }
    const sta::LibertyPort* out = singleOutputPort(cell);
    if (!out || !out->function()) {
        return 0;
    }
    const StackPair sp = evalStackDepth(out->function());
    return std::max(sp.nmos, sp.pmos);
}

bool isHighStackComplexCell(const sta::LibertyCell* cell) {
    if (!isCombinationalSingleOutput(cell)) {
        return false;
    }
    const unsigned n_in = countSignalInputPins(cell);
    if (n_in >= 5) {
        return true;
    }
    if (n_in == 4) {
        const unsigned stack = cmosSeriesStackDepth(cell);
        // Keep fast 2-stack symmetric 4-input inverting cells (AOI22 / OAI22).
        // Forbid >= 3-stack cells (NAND4, NOR4, AOI211, OAI211, AOI31, OAI31,
        // OAOI211) and non-inverting 2-stage 4-input cells (AND4, OR4, AO22, OA22).
        if (stack >= 3 || allInputArcsPositiveUnate(cell)) {
            return true;
        }
    }
    return false;
}

bool isDiagnosticComplexCell(const sta::LibertyCell* cell) {
    if (isHighStackComplexCell(cell)) {
        return true;
    }
    if (!isCombinationalSingleOutput(cell)) {
        return false;
    }
    const unsigned n_in = countSignalInputPins(cell);
    if (n_in == 3 && allInputArcsPositiveUnate(cell)) {
        return true;
    }
    return false;
}

ResynDiagnostics AbcResynRepairer::diagnose(odb::dbBlock* /*block*/,
                                            sta::dbSta* sta,
                                            const ResynSettings& options) {
    ResynDiagnostics diag;
    if (!sta) {
        diag.reason = "null sta";
        return diag;
    }
    sta->ensureGraph();
    sta->ensureLevelized();
    sta->searchPreamble();

    sta::Scene* scene = sta->scenes().empty() ? nullptr : sta->scenes()[0];
    if (!scene) {
        diag.reason = "no active STA scene";
        return diag;
    }

    const VtGroups vt_groups = buildVtGroupsForScene(sta, scene);
    const int fastest_vt = std::max(0, vt_groups.count - 1);
    diag.d_fo4 = estimateFo4DelaySeconds(scene);
    diag.wns = static_cast<float>(sta->worstSlack(sta::MinMax::max()));
    diag.tns = static_cast<float>(sta->totalNegativeSlack(sta::MinMax::max()));

    // Count violating endpoints.
    for (sta::Vertex* v : sta->search()->endpoints()) {
        if (!v) {
            continue;
        }
        const sta::Slack slk = sta->slack(v, sta::MinMax::max());
        if (std::isfinite(slk) && slk < options.slack_threshold) {
            ++diag.violating_endpoints;
        }
    }

    if (diag.violating_endpoints == 0 || diag.wns >= options.slack_threshold) {
        diag.reason = "no setup violations below threshold";
        return diag;
    }

    // Inspect top-20 worst max paths to quantify topology vs wire dominance.
    sta::StringSeq empty_groups;
    sta::PathEndSeq path_ends = sta->findPathEnds(
        /*from=*/nullptr, /*thrus=*/nullptr, /*to=*/nullptr,
        /*unconstrained=*/false, sta->scenes(), sta::MinMaxAll::max(),
        /*group_path_count=*/20, /*endpoint_path_count=*/1,
        /*unique_pins=*/false, /*unique_edges=*/false,
        /*slack_min=*/-sta::INF, /*slack_max=*/options.slack_threshold,
        /*sort_by_slack=*/true, /*group_names=*/empty_groups,
        /*setup=*/true, /*hold=*/false,
        /*recovery=*/false, /*removal=*/false,
        /*clk_gating_setup=*/false, /*clk_gating_hold=*/false);

    sta::dbNetwork* network = sta->getDbNetwork();
    unsigned total_stages = 0;
    unsigned lvt_stages = 0;
    unsigned complex_stages = 0;
    double total_cell_delay = 0.0;
    double total_wire_delay = 0.0;
    double complex_cell_delay = 0.0;
    double clock_period_sum = 0.0;
    unsigned clock_period_cnt = 0;

    for (sta::PathEnd* pe : path_ends) {
        if (!pe || !pe->path()) {
            continue;
        }
        ++diag.analyzed_paths;
        if (const sta::Clock* clk = pe->targetClk(sta)) {
            const float period = clk->period();
            if (std::isfinite(period) && period > 0.0f) {
                clock_period_sum += period;
                ++clock_period_cnt;
            }
        }

        sta::PathExpanded expanded(pe->path(), sta);
        const size_t start_idx = expanded.startIndex();
        double prev_arrival = 0.0;
        bool have_prev = false;

        for (size_t i = start_idx; i < expanded.size(); ++i) {
            const sta::Path* p = expanded.path(i);
            const sta::Pin* pin = p->pin(sta);
            const double arr = static_cast<double>(p->arrival());
            const double incr = have_prev ? std::max(0.0, arr - prev_arrival) : 0.0;
            prev_arrival = arr;
            have_prev = true;

            if (!pin || i == start_idx) {
                continue;
            }
            const sta::Instance* inst = network->instance(pin);
            const sta::LibertyCell* cell =
                inst ? network->libertyCell(inst) : nullptr;
            if (!cell || cell->hasSequentials() || cell->isClockGate()) {
                continue;
            }
            const sta::PortDirection* dir = network->direction(pin);
            if (dir->isInput()) {
                total_wire_delay += incr;
            } else if (dir->isOutput()) {
                ++total_stages;
                total_cell_delay += incr;
                if (vt_groups.count <= 1 ||
                    vt_groups.vt_of(cell->libertyLibrary()->name()) ==
                        fastest_vt) {
                    ++lvt_stages;
                }
                if (isDiagnosticComplexCell(cell)) {
                    ++complex_stages;
                    complex_cell_delay += incr;
                }
            }
        }
    }

    if (diag.analyzed_paths == 0 || total_stages == 0) {
        diag.reason = "no combinational stages on violating paths";
        return diag;
    }

    diag.avg_stages =
        static_cast<double>(total_stages) / static_cast<double>(diag.analyzed_paths);
    diag.lvt_ratio =
        static_cast<double>(lvt_stages) / static_cast<double>(total_stages);
    const double total_delay = total_cell_delay + total_wire_delay;
    diag.wire_delay_ratio =
        total_delay > 0.0 ? total_wire_delay / total_delay : 0.0;
    diag.complex_gate_ratio =
        static_cast<double>(complex_stages) / static_cast<double>(total_stages);
    diag.complex_delay_ratio =
        total_cell_delay > 0.0 ? complex_cell_delay / total_cell_delay : 0.0;
    diag.clock_period =
        clock_period_cnt > 0
            ? clock_period_sum / static_cast<double>(clock_period_cnt)
            : 0.0;
    diag.depth_clock_ratio =
        diag.clock_period > 0.0 ? (diag.avg_stages * diag.d_fo4) / diag.clock_period
                                : 0.0;

    const bool nontrivial_violation =
        (diag.d_fo4 > 0.0 &&
         static_cast<double>(-diag.wns) >= 2.5 * diag.d_fo4) ||
        (diag.clock_period > 0.0 &&
         static_cast<double>(-diag.wns) >= 0.05 * diag.clock_period);
    const bool sizing_saturated =
        nontrivial_violation &&
        diag.lvt_ratio >= options.diag_min_lvt_ratio &&
        diag.wire_delay_ratio <= options.diag_max_wire_ratio;
    const bool topology_bound =
        diag.complex_delay_ratio >= options.diag_min_complex_delay_ratio ||
        diag.depth_clock_ratio >= options.diag_min_depth_clock_ratio;

    diag.triggered = sizing_saturated && topology_bound;
    if (diag.triggered) {
        diag.reason = "logic-topology/complex-gate bound";
    } else if (!sizing_saturated) {
        diag.reason = "not sizing/wire saturated";
    } else {
        diag.reason = "shallow low-complexity logic";
    }
    return diag;
}

ResynResult AbcResynRepairer::run(odb::dbBlock* block, sta::dbSta* sta,
                                  rsz::Resizer* resizer, utl::Logger* logger,
                                  const ResynSettings& options) {
    const auto t_start = std::chrono::steady_clock::now();
    ResynResult result;
    options.validate();

    if (!block || !sta || !resizer || !logger) {
        result.message = "missing required OpenROAD handles";
        return result;
    }

    sta::Scene* scene = sta->scenes().empty() ? nullptr : sta->scenes()[0];
    if (!scene) {
        result.message = "no active STA scene";
        return result;
    }

    result.diagnostics = diagnose(block, sta, options);
    const auto& d = result.diagnostics;
    spdlog::info(
        "resyn-diag: WNS={:.3f}ns viol_ep={} paths={} avg_stages={:.1f} "
        "LVT={:.1f}% wire={:.1f}% complex_delay={:.1f}% depth/clk={:.1f}% "
        "-> {}{}",
        d.wns * 1e9, d.violating_endpoints, d.analyzed_paths, d.avg_stages,
        d.lvt_ratio * 100.0, d.wire_delay_ratio * 100.0,
        d.complex_delay_ratio * 100.0, d.depth_clock_ratio * 100.0,
        (options.force || d.triggered) ? "TRIGGER" : "SKIP",
        options.force && !d.triggered ? " (forced)" : "");

    if (!options.force && (!options.enable || !d.triggered)) {
        result.message = "skipped by diagnostic gate (" + d.reason + ")";
        result.elapsed_seconds =
            std::chrono::duration<double>(std::chrono::steady_clock::now() -
                                          t_start)
                .count();
        return result;
    }

    sta->ensureGraph();
    sta->ensureLevelized();
    sta->searchPreamble();
    for (auto* mode : sta->modes()) {
        sta->ensureClkNetwork(mode);
    }

    std::vector<sta::Vertex*> endpoints =
        collectCriticalEndpoints(sta, resizer, options.slack_threshold);
    result.cut_endpoints = static_cast<unsigned>(endpoints.size());
    if (endpoints.empty()) {
        result.message = "no negative-slack endpoints to resynthesize";
        result.elapsed_seconds =
            std::chrono::duration<double>(std::chrono::steady_clock::now() -
                                          t_start)
                .count();
        return result;
    }

    result.attempted = true;
    cut::abcInit();

    // 1. Build extraction library containing ALL single-output combinational
    //    cells across all VT libraries so LogicExtractorFactory never stops
    //    prematurely on existing higher-VT or complex gates.
    cut::AbcLibraryFactory extract_factory(logger);
    extract_factory.AddDbSta(sta);
    extract_factory.SetCorner(scene);
    cut::AbcLibrary extract_lib = extract_factory.Build();

    // 2. Build mapping library restricted to fast LVT + non-delay + low-stack
    //    cells (restoring original Resizer dontUse immediately via RAII).
    const VtGroups vt_groups = buildVtGroupsForScene(sta, scene);
    const int fastest_vt = std::max(0, vt_groups.count - 1);

    // Find minimum normal buffer intrinsic delay in the fastest VT to detect
    // delay cells (DLY*) purely from Liberty without name matching.
    double min_buf_delay = std::numeric_limits<double>::infinity();
    bool fastest_vt_has_tie0 = false;
    bool fastest_vt_has_tie1 = false;
    unsigned fastest_vt_basic_gates = 0;

    for (sta::LibertyLibrary* lib : scene->libertyLibraries(sta::MinMax::max())) {
        const bool is_fast_lib =
            vt_groups.count <= 1 || vt_groups.vt_of(lib->name()) == fastest_vt;
        sta::LibertyCellIterator it(lib);
        while (it.hasNext()) {
            sta::LibertyCell* cell = it.next();
            if (!isCombinationalSingleOutput(cell)) {
                continue;
            }
            const unsigned n_in = countSignalInputPins(cell);
            if (is_fast_lib && n_in == 0) {
                const sta::LibertyPort* out = singleOutputPort(cell);
                if (out && out->function()) {
                    if (out->function()->op() == sta::FuncExpr::Op::zero) {
                        fastest_vt_has_tie0 = true;
                    } else if (out->function()->op() == sta::FuncExpr::Op::one) {
                        fastest_vt_has_tie1 = true;
                    }
                }
                continue;
            }
            if (resizer->dontUse(cell)) {
                continue;
            }
            if (is_fast_lib && n_in == 1 && allInputArcsPositiveUnate(cell)) {
                const double intr = minCellIntrinsicDelay(cell);
                if (intr > 0.0 && intr < min_buf_delay) {
                    min_buf_delay = intr;
                }
            }
            if (is_fast_lib && n_in >= 1 && n_in <= 2) {
                ++fastest_vt_basic_gates;
            }
        }
    }
    if (!std::isfinite(min_buf_delay)) {
        min_buf_delay = 0.0;
    }

    const bool restrict_lvt =
        options.lvt_only_map && vt_groups.count > 1 &&
        fastest_vt_basic_gates >= 8;
    const bool restrict_lvt_ties =
        restrict_lvt && fastest_vt_has_tie0 && fastest_vt_has_tie1;

    unsigned excluded_complex = 0;
    unsigned excluded_delay = 0;
    unsigned excluded_vt = 0;

    auto buildMapLib = [&]() -> cut::AbcLibrary {
        ResizerDontUseGuard guard(resizer, scene);
        for (sta::LibertyLibrary* lib :
             scene->libertyLibraries(sta::MinMax::max())) {
            const bool is_fast_lib =
                vt_groups.count <= 1 ||
                vt_groups.vt_of(lib->name()) == fastest_vt;
            sta::LibertyCellIterator it(lib);
            while (it.hasNext()) {
                sta::LibertyCell* cell = it.next();
                if (!isCombinationalSingleOutput(cell)) {
                    continue;
                }
                const unsigned n_in = countSignalInputPins(cell);
                // Always keep tie cells enabled in map_lib (some PDKs mark
                // LOGIC0/LOGIC1 as dont_use in Liberty or only provide tie
                // cells in one VT, which would break MapConstantCells).
                if (n_in == 0) {
                    resizer->setDontUse(cell,
                                        restrict_lvt_ties && !is_fast_lib);
                    continue;
                }
                if (resizer->dontUse(cell)) {
                    continue;
                }
                if (restrict_lvt && !is_fast_lib) {
                    resizer->setDontUse(cell, true);
                    ++excluded_vt;
                    continue;
                }
                if (isDelayCell(cell, min_buf_delay)) {
                    resizer->setDontUse(cell, true);
                    ++excluded_delay;
                    continue;
                }
                if (options.forbid_complex_gates &&
                    isHighStackComplexCell(cell)) {
                    resizer->setDontUse(cell, true);
                    ++excluded_complex;
                    continue;
                }
            }
        }
        cut::AbcLibraryFactory map_factory(logger);
        map_factory.AddDbSta(sta);
        map_factory.AddResizer(resizer);
        map_factory.SetCorner(scene);
        return map_factory.Build();
    };

    cut::AbcLibrary map_lib = buildMapLib();

    // 3. Extract the critical combinational cone.
    sta::dbNetwork* network = sta->getDbNetwork();
    cut::LogicExtractorFactory extractor(sta, logger);
    for (sta::Vertex* ep : endpoints) {
        extractor.AppendEndpoint(ep);
    }
    cut::LogicCut logic_cut = extractor.BuildLogicCut(extract_lib);
    result.cut_instances_before =
        static_cast<unsigned>(logic_cut.cut_instances().size());
    if (logic_cut.IsEmpty() || result.cut_instances_before < 4) {
        result.message = "extracted logic cut too small";
        result.elapsed_seconds =
            std::chrono::duration<double>(std::chrono::steady_clock::now() -
                                          t_start)
                .count();
        return result;
    }

    spdlog::info(
        "resyn: extracted cone ep={} insts={} PIs={} POs={} "
        "(map_lib excluded: vt={} delay={} complex={})",
        result.cut_endpoints, result.cut_instances_before,
        logic_cut.primary_inputs().size(), logic_cut.primary_outputs().size(),
        excluded_vt, excluded_delay, excluded_complex);

    // 4. Build mapped ABC network and run timing resynthesis in memory.
    utl::UniquePtrWithDeleter<abc::Abc_Ntk_t> mapped_in =
        logic_cut.BuildMappedAbcNetwork(extract_lib, network, logger);

    {
        std::lock_guard<std::mutex> lock(g_abc_mutex);
        utl::SuppressStdout suppress_abc(logger);

        abc::Abc_Frame_t* frame = abc::Abc_FrameGetGlobalFrame();
        AbcFrameLibGuard frame_guard(frame);

        utl::UniquePtrWithDeleter<abc::Abc_Ntk_t> before_logic(
            abc::Abc_NtkToLogic(mapped_in.get()), &abc::Abc_NtkDelete);
        if (!before_logic) {
            result.message = "ABC Abc_NtkToLogic failed";
            spdlog::warn("resyn: aborted ({})", result.message);
            return result;
        }
        // Abc_NtkToLogic does not propagate pManFunc from mapped netlists.
        before_logic->pManFunc = mapped_in->pManFunc;
        // Abc_NtkStrash on a mapped logic network asserts pManFunc == pLibGen.
        abc::Abc_FrameSetLibGen(before_logic->pManFunc);

        // Measure baseline SCL delay and topological level before optimization.
        result.abc_delay_before_ps =
            measureSclDelayPs(extract_lib.abc_library(), before_logic.get());
        result.abc_levels_before = abc::Abc_NtkLevel(before_logic.get());

        // Keep strashed reference AIG for in-memory formal equivalence check.
        utl::UniquePtrWithDeleter<abc::Abc_Ntk_t> before_aig(
            abc::Abc_NtkStrash(before_logic.get(), 0, 1, 0),
            &abc::Abc_NtkDelete);
        if (!before_aig) {
            result.message = "ABC baseline strash failed";
            spdlog::warn("resyn: aborted ({})", result.message);
            return result;
        }

        // Clear borrowed extract_lib Mio pointer before Abc_SclInstallGenlib
        // replaces frame->pLibGen (so ABC does not free extract_lib's Mio lib).
        abc::Abc_FrameSetLibGen(nullptr);

        // Install map_lib SCL & Genlib into ABC global frame.
        frame->pLibScl = map_lib.abc_library();
        abc::Abc_FrameSetLibSuper(nullptr);
        abc::Abc_SclInstallGenlib(frame->pLibScl, 0.0f, 0.0f, 0, 0);

        // Hand a duplicate of before_aig to ABC frame (frame owns it).
        abc::Abc_FrameReplaceCurrentNetwork(
            frame, abc::Abc_NtkDup(before_aig.get()));

        // Stage A: Technology-independent AIG depth & SOP balancing.
        const char* aig_commands[] = {
            "balance; rewrite; refactor; balance; rewrite; rewrite -z; "
            "balance; refactor -z; rewrite -z; balance",
            "if -g -K 6",
            "strash",
            "balance",
            "if -g -K 6",
            "strash",
        };
        for (const char* cmd : aig_commands) {
            if (abc::Cmd_CommandExecute(frame, cmd) != 0) {
                result.message = std::string("ABC AIG command failed: ") + cmd;
                spdlog::warn("resyn: aborted ({})", result.message);
                return result;
            }
        }

        // Keep balanced AIG snapshot so we can retry with area-aware delay
        // relaxation if aggressive timing mapping exceeds max_utilization.
        utl::UniquePtrWithDeleter<abc::Abc_Ntk_t> balanced_aig(
            abc::Abc_NtkDup(abc::Abc_FrameReadNtk(frame)), &abc::Abc_NtkDelete);

        // Stage B: Area-delay Pareto technology mapping + selective buffering/sizing.
        // Evaluate a compact multi-point sweep from balanced_aig without `-A`:
        // ABC's `-A` scales gate areas by fanin^A and mutates pLibGen in place,
        // penalizing compact multi-input complex gates and corrupting areas.
        // Instead, pair delay-oriented vs relaxed-target structural mapping with
        // targeted SCL upsizing to form a clean area-delay Pareto curve:
        //   c0 (min-delay):  map -D 1.0 -M 0.0         + buffer -c + upsize
        //   c1 (bal-6%):     map -D 1.0 -M 0.0         + buffer -c + upsize -D 1.06*Dmin
        //   c2 (bal-12%):    map -D 1.12*Dmin -M 0.0   + buffer -c + upsize -D 1.12*Dmin
        //   c3 (bal-22%):    map -D 1.22*Dmin -M 0.0   + buffer -c + upsize -D 1.22*Dmin
        //   c4 (area-only):  map -a -M 0.0             + buffer -c  (fallback if c0..c3 exceed util)
        // Intentionally omit zero-wireload `dnsize` so gates are not shrunk to
        // sub-1x minimum drive before Phase-2 placement spreads wireloads.
        const double core_area_um2 = computePlaceableAreaUm2(block);
        const double existing_area_um2 = computeStdCellAreaUm2(block);
        const double dbu_cut = static_cast<double>(block->getDbUnitsPerMicron());
        const double inv_dbu2_cut =
            dbu_cut > 0.0 ? (1.0 / (dbu_cut * dbu_cut)) : 0.0;
        double cut_before_area = 0.0;
        for (const sta::Instance* inst : logic_cut.cut_instances()) {
            odb::dbInst* db_inst = network->staToDb(inst);
            odb::dbMaster* master = db_inst ? db_inst->getMaster() : nullptr;
            if (master && inv_dbu2_cut > 0.0) {
                cut_before_area += static_cast<double>(master->getWidth()) *
                                   static_cast<double>(master->getHeight()) *
                                   inv_dbu2_cut;
            } else if (sta::LibertyCell* lcell = network->libertyCell(inst)) {
                cut_before_area += static_cast<double>(lcell->area());
            }
        }
        if (core_area_um2 > 0.0) {
            result.util_before = existing_area_um2 / core_area_um2;
        }

        struct ParetoCandidate {
            std::string label;
            utl::UniquePtrWithDeleter<abc::Abc_Ntk_t> ntk{
                nullptr, &abc::Abc_NtkDelete};
            double delay_ps = 0.0;
            unsigned levels = 0;
            unsigned insts = 0;
            double util_after = 0.0;
            double util_delta = 0.0;
            double gain_pct = 0.0;
            double score = -1e18;
            bool gain_ok = false;
            bool util_cap_ok = false;
            bool util_delta_ok = false;
            bool feasible = false;
        };

        auto evalCandidate = [&](const std::string& label,
                                 const std::string& map_cmd,
                                 const std::string& upsize_cmd,
                                 bool restore_aig) -> std::optional<ParetoCandidate> {
            if (restore_aig) {
                if (!balanced_aig) {
                    return std::nullopt;
                }
                abc::Abc_FrameReplaceCurrentNetwork(
                    frame, abc::Abc_NtkDup(balanced_aig.get()));
            }
            // Best-effort dch -f (may skip/fail on rare huge choice graphs).
            (void)abc::Cmd_CommandExecute(frame, "dch -f");
            if (abc::Cmd_CommandExecute(frame, map_cmd.c_str()) != 0) {
                if (result.message.empty()) {
                    result.message = "ABC map failed: " + map_cmd;
                }
                return std::nullopt;
            }
            abc::Abc_Ntk_t* mapped_cur = abc::Abc_FrameReadNtk(frame);
            if (!mapped_cur || !abc::Abc_NtkHasMapping(mapped_cur)) {
                if (result.message.empty()) {
                    result.message = "ABC map produced unmapped network";
                }
                return std::nullopt;
            }
            utl::UniquePtrWithDeleter<abc::Abc_Ntk_t> mapped_backup(
                abc::Abc_NtkDup(mapped_cur), &abc::Abc_NtkDelete);
            if (mapped_backup) {
                mapped_backup->pManFunc = mapped_cur->pManFunc;
            }
            // Abc_SclCheckNtk inside buffer/upsize requires strict topological order.
            bool scl_ok =
                abc::Cmd_CommandExecute(frame, "topo") == 0 &&
                abc::Cmd_CommandExecute(frame, "buffer -c") == 0;
            if (scl_ok && !upsize_cmd.empty()) {
                scl_ok = abc::Cmd_CommandExecute(frame, upsize_cmd.c_str()) == 0;
            }
            if (scl_ok) {
                scl_ok = abc::Cmd_CommandExecute(frame, "topo") == 0;
            }
            abc::Abc_Ntk_t* after_scl = abc::Abc_FrameReadNtk(frame);
            if (!scl_ok || !after_scl || !abc::Abc_NtkHasMapping(after_scl)) {
                if (mapped_backup) {
                    abc::Abc_FrameReplaceCurrentNetwork(
                        frame, mapped_backup.release());
                    (void)abc::Cmd_CommandExecute(frame, "topo");
                    after_scl = abc::Abc_FrameReadNtk(frame);
                }
            }
            if (!after_scl || !abc::Abc_NtkHasMapping(after_scl)) {
                return std::nullopt;
            }

            ParetoCandidate cand;
            cand.label = label;
            cand.ntk.reset(abc::Abc_NtkDup(after_scl));
            if (!cand.ntk) {
                return std::nullopt;
            }
            cand.ntk->pManFunc = after_scl->pManFunc;
            cand.delay_ps = measureSclDelayPs(map_lib.abc_library(), cand.ntk.get());
            cand.levels = static_cast<unsigned>(abc::Abc_NtkLevel(cand.ntk.get()));
            cand.insts = static_cast<unsigned>(abc::Abc_NtkNodeNum(cand.ntk.get()));
            const double cut_after_area = measureMappedAbcArea(cand.ntk.get(), block);
            if (core_area_um2 > 0.0) {
                cand.util_after =
                    std::max(0.0, existing_area_um2 +
                                      (cut_after_area - cut_before_area)) /
                    core_area_um2;
                cand.util_delta = cand.util_after - result.util_before;
            }
            cand.gain_pct =
                result.abc_delay_before_ps > 0.0
                    ? 100.0 * (result.abc_delay_before_ps - cand.delay_ps) /
                          result.abc_delay_before_ps
                    : 0.0;
            cand.gain_ok =
                options.force || result.abc_delay_before_ps <= 0.0 ||
                cand.gain_pct >= options.min_delay_gain_pct;
            cand.util_cap_ok =
                options.force || core_area_um2 <= 0.0 ||
                cand.util_after <= options.max_utilization ||
                cand.util_after <= result.util_before + 0.005;
            cand.util_delta_ok =
                options.force || core_area_um2 <= 0.0 ||
                cand.util_delta <= options.max_util_delta;
            cand.feasible = cand.gain_ok && cand.util_cap_ok && cand.util_delta_ok;
            const double util_growth_pct = std::max(0.0, 100.0 * cand.util_delta);
            cand.score =
                cand.gain_pct - options.area_delay_weight * util_growth_pct;
            return cand;
        };

        std::vector<ParetoCandidate> candidates;
        if (auto c0 = evalCandidate("min-delay", "map -D 1.0 -M 0.0", "upsize",
                                    /*restore_aig=*/false)) {
            candidates.push_back(std::move(*c0));
        } else {
            if (result.message.empty()) {
                result.message = "ABC produced unmapped or empty network";
            }
            spdlog::warn("resyn: aborted ({})", result.message);
            return result;
        }

        const double min_delay_ps = candidates.front().delay_ps;
        const bool run_pareto =
            balanced_aig && min_delay_ps > 0.0 &&
            (options.area_delay_weight > 0.0 || !candidates.front().feasible);
        if (run_pareto) {
            struct SweepPoint {
                const char* label;
                bool use_min_depth_map;
                double delay_mult;
                bool run_targeted_upsize;
            };
            const SweepPoint sweep_points[] = {
                {"bal-6%", true, 1.06, true},
                {"bal-12%", false, 1.12, true},
                {"bal-22%", false, 1.22, true},
            };
            for (const auto& sp : sweep_points) {
                const double target_ps = min_delay_ps * sp.delay_mult;
                const std::string map_cmd =
                    sp.use_min_depth_map
                        ? std::string("map -D 1.0 -M 0.0")
                        : ("map -D " + std::to_string(target_ps) + " -M 0.0");
                std::string upsize_cmd;
                if (sp.run_targeted_upsize) {
                    const long target_int = std::lround(target_ps);
                    if (target_int > 0) {
                        upsize_cmd = "upsize -D " + std::to_string(target_int);
                    }
                }
                if (auto c = evalCandidate(sp.label, map_cmd, upsize_cmd,
                                           /*restore_aig=*/true)) {
                    candidates.push_back(std::move(*c));
                }
            }
            const bool any_util_ok = std::any_of(
                candidates.begin(), candidates.end(),
                [](const ParetoCandidate& c) {
                    return c.util_cap_ok && c.util_delta_ok;
                });
            if (!any_util_ok) {
                if (auto c_area = evalCandidate("area-only", "map -a -M 0.0",
                                                "", /*restore_aig=*/true)) {
                    candidates.push_back(std::move(*c_area));
                }
            }
        }

        // Choose the highest-scoring feasible candidate; if none is feasible,
        // pick the most informative candidate for rejection reporting.
        int best_idx = -1;
        for (int i = 0; i < static_cast<int>(candidates.size()); ++i) {
            const auto& c = candidates[i];
            if (!c.feasible) {
                continue;
            }
            if (best_idx < 0 || c.score > candidates[best_idx].score + 1e-9 ||
                (std::abs(c.score - candidates[best_idx].score) <= 1e-9 &&
                 (c.delay_ps < candidates[best_idx].delay_ps ||
                  (c.delay_ps == candidates[best_idx].delay_ps &&
                   c.util_after < candidates[best_idx].util_after)))) {
                best_idx = i;
            }
        }

        if (candidates.size() > 1) {
            std::string summary;
            for (int i = 0; i < static_cast<int>(candidates.size()); ++i) {
                const auto& c = candidates[i];
                if (!summary.empty()) {
                    summary += " | ";
                }
                char buf[160];
                std::snprintf(
                    buf, sizeof(buf),
                    "%s(gain=%+.1f%%,dutil=%+.1f%%,util=%.1f%%,sc=%+.1f%s)",
                    c.label.c_str(), c.gain_pct, 100.0 * c.util_delta,
                    100.0 * c.util_after, c.score, c.feasible ? "" : ",X");
                summary += buf;
            }
            spdlog::info(
                "resyn-pareto: w={:.2f} max_util={:.1f}% max_dutil={:.1f}% "
                "pick={} [{}]",
                options.area_delay_weight, 100.0 * options.max_utilization,
                100.0 * options.max_util_delta,
                best_idx >= 0 ? candidates[best_idx].label : "none", summary);
        }

        int report_idx = best_idx;
        if (report_idx < 0) {
            // Prefer reporting the highest-gain util-feasible candidate (if any)
            // so low_gain vs max_util / max_util_delta reason is accurate.
            for (int i = 0; i < static_cast<int>(candidates.size()); ++i) {
                if (candidates[i].util_cap_ok && candidates[i].util_delta_ok &&
                    (report_idx < 0 ||
                     candidates[i].gain_pct > candidates[report_idx].gain_pct)) {
                    report_idx = i;
                }
            }
            if (report_idx < 0) {
                report_idx = 0;
                for (int i = 1; i < static_cast<int>(candidates.size()); ++i) {
                    if (candidates[i].gain_ok &&
                        (!candidates[report_idx].gain_ok ||
                         candidates[i].util_after <
                             candidates[report_idx].util_after)) {
                        report_idx = i;
                    }
                }
            }
        }

        const auto& chosen = candidates[report_idx];
        result.abc_delay_after_ps = chosen.delay_ps;
        result.abc_levels_after = chosen.levels;
        result.cut_instances_after = chosen.insts;
        result.util_after = chosen.util_after;
        const double gain_pct = chosen.gain_pct;

        if (best_idx < 0) {
            const char* reason = "low_gain";
            if (!chosen.util_cap_ok) {
                reason = "max_util";
                result.message = "projected utilization exceeds max_utilization";
            } else if (!chosen.util_delta_ok) {
                reason = "max_util_delta";
                result.message = "projected utilization growth exceeds max_util_delta";
            } else {
                result.message = "ABC delay gain below threshold";
            }
            result.elapsed_seconds =
                std::chrono::duration<double>(std::chrono::steady_clock::now() -
                                              t_start)
                    .count();
            spdlog::info(
                "resyn-summary: triggered=true committed=false reason={} "
                "insts={}->{} util={:.1f}%->{:.1f}% max_util={:.1f}% "
                "max_dutil={:.1f}% abc_delay={:.1f}->{:.1f}ps gain={:+.1f}% "
                "lev={}->{} cec=skipped elapsed={:.2f}s",
                reason, result.cut_instances_before, result.cut_instances_after,
                100.0 * result.util_before, 100.0 * result.util_after,
                100.0 * options.max_utilization,
                100.0 * options.max_util_delta, result.abc_delay_before_ps,
                result.abc_delay_after_ps, -gain_pct, result.abc_levels_before,
                result.abc_levels_after, result.elapsed_seconds);
            return result;
        }

        abc::Abc_Ntk_t* opt_logic = candidates[best_idx].ntk.get();

        // Formal combinational equivalence verification before mutating OpenDB.
        // Duplicate opt_logic first because Abc_NtkStrash converts mapped logic
        // networks to SOP in place, which would clear ABC_FUNC_MAP.
        if (options.verify_cec) {
            utl::UniquePtrWithDeleter<abc::Abc_Ntk_t> cec_copy(
                abc::Abc_NtkDup(opt_logic), &abc::Abc_NtkDelete);
            if (!cec_copy) {
                result.message = "ABC Abc_NtkDup failed during CEC";
                return result;
            }
            cec_copy->pManFunc = opt_logic->pManFunc;
            utl::UniquePtrWithDeleter<abc::Abc_Ntk_t> after_aig(
                abc::Abc_NtkStrash(cec_copy.get(), 0, 1, 0),
                &abc::Abc_NtkDelete);
            if (!after_aig) {
                result.message = "ABC post-opt strash failed during CEC";
                return result;
            }
            const int cec_rc = abc::Abc_NtkDarCec(
                before_aig.get(), after_aig.get(), 100000, 0, 0);
            if (cec_rc != 1) {
                result.message = "ABC CEC equivalence check failed";
                spdlog::error(
                    "resyn: ABC CEC failed (rc={}); aborting netlist commit",
                    cec_rc);
                result.elapsed_seconds =
                    std::chrono::duration<double>(
                        std::chrono::steady_clock::now() - t_start)
                        .count();
                return result;
            }
            result.cec_passed = true;
        }

        // Convert to ABC netlist and splice into OpenDB while frame->pLibGen is
        // still alive (opt_netlist->pManFunc points to it).
        utl::UniquePtrWithDeleter<abc::Abc_Ntk_t> opt_netlist(
            abc::Abc_NtkToNetlist(opt_logic), &abc::Abc_NtkDelete);
        if (!opt_netlist) {
            result.message = "ABC Abc_NtkToNetlist failed";
            return result;
        }

        // Disable incremental timing while splicing the logic cut.
        sta->graphDelayCalc()->delaysInvalid();
        sta->search()->arrivalsInvalid();
        sta->search()->endpointsInvalid();

        // Advance UniqueName past any pre-existing cut_<N> names in the block so
        // repeated resyn invocations across sessions never collide.
        int64_t max_cut_id = -1;
        auto scanCutPrefix = [&](const char* name) {
            if (!name || std::strncmp(name, "cut_", 4) != 0) {
                return;
            }
            const char* p = name + 4;
            if (*p < '0' || *p > '9') {
                return;
            }
            int64_t val = 0;
            while (*p >= '0' && *p <= '9') {
                val = val * 10 + (*p - '0');
                ++p;
            }
            if (*p == '\0' && val > max_cut_id) {
                max_cut_id = val;
            }
        };
        for (odb::dbInst* inst : block->getInsts()) {
            scanCutPrefix(inst->getConstName());
        }
        for (odb::dbNet* net : block->getNets()) {
            scanCutPrefix(net->getConstName());
        }
        utl::UniqueName name_gen;
        for (int64_t skip = 0; skip <= max_cut_id; ++skip) {
            (void)name_gen.GetUniqueName("cut_");
        }
        logic_cut.InsertMappedAbcNetwork(
            opt_netlist.get(), map_lib, network, name_gen, logger);
        if (core_area_um2 > 0.0) {
            result.util_after = computeStdCellAreaUm2(block) / core_area_um2;
        }
    }

    // 5. Place newly created cut instances at connected-pin centroids.
    result.placed_new_instances = placeUnplacedInstancesAtCentroids(block);
    result.committed = true;
    result.elapsed_seconds =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start)
            .count();

    const double gain_pct =
        result.abc_delay_before_ps > 0.0
            ? 100.0 * (result.abc_delay_before_ps - result.abc_delay_after_ps) /
                  result.abc_delay_before_ps
            : 0.0;
    result.message = "committed critical-cone ABC resynthesis";
    spdlog::info(
        "resyn: committed cone insts {}->{} placed={} ABC delay {:.1f}ps -> "
        "{:.1f}ps ({:+.1f}%) lev {}->{} cec={} ({:.2f}s)",
        result.cut_instances_before, result.cut_instances_after,
        result.placed_new_instances, result.abc_delay_before_ps,
        result.abc_delay_after_ps, -gain_pct, result.abc_levels_before,
        result.abc_levels_after, result.cec_passed ? "pass" : "skipped",
        result.elapsed_seconds);
    spdlog::info(
        "resyn-summary: triggered=true committed=true reason=ok "
        "insts={}->{} util={:.1f}%->{:.1f}% abc_delay={:.1f}->{:.1f}ps "
        "gain={:+.1f}% lev={}->{} cec={} elapsed={:.2f}s",
        result.cut_instances_before, result.cut_instances_after,
        100.0 * result.util_before, 100.0 * result.util_after,
        result.abc_delay_before_ps, result.abc_delay_after_ps, -gain_pct,
        result.abc_levels_before, result.abc_levels_after,
        result.cec_passed ? "pass" : "skipped", result.elapsed_seconds);

    return result;
}

} // namespace ecc
