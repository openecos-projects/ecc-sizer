// SPDX-FileCopyrightText: 2026 ICT, CAS
// SPDX-License-Identifier: Apache-2.0
#include "repair/area_recovery.h"

#include "actions/netlist.h"
#include "actions/placement.h"
#include "algorithms/cell_candidates.h"
#include "repair/setup_ops.h"

#include "db_sta/dbNetwork.hh"
#include "db_sta/dbSta.hh"
#include "odb/db.h"
#include "spdlog/spdlog.h"
#include "sta/Clock.hh"
#include "sta/Graph.hh"
#include "sta/Liberty.hh"
#include "sta/Mode.hh"
#include "sta/Sdc.hh"
#include "sta/Search.hh"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <stdexcept>
#include <unordered_map>
#include <unordered_set>
#include <utility>

namespace ecc {

namespace {

using detail::CellCandidates;
using detail::CellModel;
using detail::DesignAnalysis;
using detail::NetState;

bool isDelayLikeMaster(odb::dbMaster* master) {
    if (!master) {
        return false;
    }
    const std::string name = master->getName();
    return name.rfind("DLY", 0) == 0 || name.rfind("DEL", 0) == 0 ||
           name.find("DELAY") != std::string::npos ||
           name.find("HOLD") != std::string::npos;
}

bool isProtectedRepairBufferName(const std::string& name) {
    // Protect buffers explicitly inserted for slew/cap/fanout/wire/timing
    // repair (OpenROAD repair_design & cone-opt), plus clock/hold buffers.
    return name.rfind("load_slew", 0) == 0 || name.rfind("wire", 0) == 0 ||
           name.rfind("max_cap", 0) == 0 || name.rfind("fanout", 0) == 0 ||
           name.rfind("co_", 0) == 0 || name.rfind("hold", 0) == 0 ||
           name.rfind("cts", 0) == 0 || name.rfind("buffer_coord", 0) == 0;
}

double netHpwlUm(odb::dbBlock* block, odb::dbNet* net,
                 odb::dbNet* extra_net = nullptr,
                 odb::dbInst* skip_inst = nullptr) {
    if (!block || !net) {
        return 0.0;
    }
    int xmin = std::numeric_limits<int>::max();
    int ymin = std::numeric_limits<int>::max();
    int xmax = std::numeric_limits<int>::min();
    int ymax = std::numeric_limits<int>::min();
    int pts = 0;
    auto scan = [&](odb::dbNet* n) {
        if (!n) {
            return;
        }
        for (auto* it : n->getITerms()) {
            if (skip_inst && it->getInst() == skip_inst) {
                continue;
            }
            int x = 0, y = 0;
            if (it->getAvgXY(&x, &y)) {
                xmin = std::min(xmin, x);
                ymin = std::min(ymin, y);
                xmax = std::max(xmax, x);
                ymax = std::max(ymax, y);
                ++pts;
            }
        }
        for (auto* bt : n->getBTerms()) {
            int x = 0, y = 0;
            if (bt->getFirstPinLocation(x, y)) {
                xmin = std::min(xmin, x);
                ymin = std::min(ymin, y);
                xmax = std::max(xmax, x);
                ymax = std::max(ymax, y);
                ++pts;
            }
        }
    };
    scan(net);
    scan(extra_net);
    if (pts < 2 || xmax < xmin || ymax < ymin) {
        return 0.0;
    }
    const double dbu = std::max(1.0, double(block->getDbUnitsPerMicron()));
    return (double(xmax - xmin) + double(ymax - ymin)) / dbu;
}

bool hasHierarchicalPins(odb::dbInst* inst) {
    if (!inst) {
        return false;
    }
    for (auto* it : inst->getITerms()) {
        if (it->getModNet() != nullptr) {
            return true;
        }
    }
    return false;
}

bool hasProtectedPins(sta::dbSta* sta, odb::dbInst* inst,
                      bool allow_clock_input) {
    auto* network = sta->getDbNetwork();
    for (auto* pin : inst->getITerms()) {
        if (pin->getSigType().isSupply()) {
            continue;
        }
        auto* net = pin->getNet();
        if (!net) {
            continue;
        }
        if (net->isSpecial() || net->isDoNotTouch()) {
            return true;
        }
        if (sta->isClock(network->dbToSta(net), sta->cmdMode())) {
            if (!allow_clock_input ||
                pin->getIoType() != odb::dbIoType::INPUT) {
                return true;
            }
            const auto* port = network->libertyPort(network->dbToSta(pin));
            if (!port || !port->isClock()) {
                return true;
            }
        }
    }
    return false;
}

float clockInputSlew(sta::dbSta* sta, odb::dbInst* inst, float fallback) {
    auto* network = sta->getDbNetwork();
    auto* graph = sta->graph();
    if (!graph || !inst) {
        return fallback;
    }
    float best = 0.0f;
    bool found = false;
    for (auto* pin : inst->getITerms()) {
        if (pin->getIoType() != odb::dbIoType::INPUT) {
            continue;
        }
        auto* sp = network->dbToSta(pin);
        const auto* port = network->libertyPort(sp);
        if (!port || !port->isClock()) {
            continue;
        }
        if (auto* v = graph->pinLoadVertex(sp)) {
            const float cs = float(sta->slew(v, sta::RiseFallBoth::riseFall(),
                                             sta->scenes(), sta::MinMax::max()));
            if (std::isfinite(cs) && cs > 0.0f) {
                best = std::max(best, cs);
                found = true;
            }
        }
    }
    return found ? best : fallback;
}

float portMaxCap(const CellModel& model, sta::LibertyPort* port) {
    float limit = detail::kInf;
    bool exists = false;
    if (port) {
        port->capacitanceLimit(sta::MinMax::max(), limit, exists);
    }
    return (exists && std::isfinite(limit) && limit > 0.0f) ? limit
                                                            : model.max_cap;
}

float portMaxSlew(const CellModel& model, sta::LibertyPort* port,
                  float net_limit) {
    float limit = net_limit;
    if (port) {
        float port_lim = detail::kInf;
        bool exists = false;
        port->slewLimit(sta::MinMax::max(), port_lim, exists);
        if (!exists && model.cell && model.cell->libertyLibrary()) {
            model.cell->libertyLibrary()->defaultMaxSlew(port_lim, exists);
        }
        if (exists && std::isfinite(port_lim) && port_lim > 0.0f) {
            limit = std::min(limit, port_lim);
        }
    }
    return limit;
}

float portMaxFanout(sta::dbSta* sta, const CellModel& model,
                    sta::LibertyPort* port) {
    float limit = detail::kInf;
    bool exists = false;
    if (port) {
        port->fanoutLimit(sta::MinMax::max(), limit, exists);
        if (!exists && model.cell && model.cell->libertyLibrary()) {
            model.cell->libertyLibrary()->defaultMaxFanout(limit, exists);
        }
    }
    if (sta) {
        float top_lim = 0.0f;
        bool top_ex = false;
        auto* net = sta->getDbNetwork();
        if (auto* top_cell = net->cell(net->topInstance())) {
            sta->cmdMode()->sdc()->fanoutLimit(top_cell, sta::MinMax::max(),
                                               top_lim, top_ex);
            if (top_ex && std::isfinite(top_lim) && top_lim > 0.0f) {
                limit = exists ? std::min(limit, top_lim) : top_lim;
                exists = true;
            }
        }
    }
    return (exists && std::isfinite(limit) && limit > 0.0f) ? limit
                                                            : detail::kInf;
}

float portFanoutLoad(sta::LibertyPort* port) {
    if (!port) {
        return 1.0f;
    }
    float fl = 0.0f;
    bool ex = false;
    port->fanoutLoad(fl, ex);
    if (!ex && port->libertyCell() && port->libertyCell()->libertyLibrary()) {
        port->libertyCell()->libertyLibrary()->defaultFanoutLoad(fl, ex);
    }
    return ex ? fl : 1.0f;
}

float estimateStdDelay(odb::dbBlock* block, sta::dbSta* sta,
                       DesignAnalysis& analysis) {
    auto* network = sta->getDbNetwork();
    std::vector<float> samples;
    for (auto* lib : block->getDataBase()->getLibs()) {
        for (auto* master : lib->getMasters()) {
            if (!master->isCore() || !master->isFrozen()) {
                continue;
            }
            auto* cell = network->libertyCell(network->dbToSta(master));
            if (!cell || cell->dontUse() || !cell->isInverter()) {
                continue;
            }
            sta::LibertyPort* in_p = nullptr;
            sta::LibertyPort* out_p = nullptr;
            for (auto* mt : master->getMTerms()) {
                if (mt->getSigType().isSupply()) {
                    continue;
                }
                auto* lp = cell->findLibertyPort(mt->getConstName());
                if (!lp) {
                    continue;
                }
                if (mt->getIoType() == odb::dbIoType::INPUT) {
                    in_p = lp;
                } else if (mt->getIoType() == odb::dbIoType::OUTPUT) {
                    out_p = lp;
                }
            }
            if (!in_p || !out_p) {
                continue;
            }
            const float cin = in_p->capacitance(sta::MinMax::max());
            if (!std::isfinite(cin) || cin <= 0.0f) {
                continue;
            }
            CellModel cm;
            cm.master = master;
            cm.cell = cell;
            cm.input = in_p;
            cm.output = out_p;
            const float d = analysis.predictedDelay(cm, 4.0f * cin, 20e-12f);
            if (std::isfinite(d) && d > 2e-12f && d < 500e-12f) {
                samples.push_back(d);
            }
        }
    }
    if (samples.empty()) {
        return 25e-12f;
    }
    std::sort(samples.begin(), samples.end());
    return std::clamp(samples[samples.size() / 4u], 10e-12f, 150e-12f);
}

struct QuickTiming {
    float setup_wns = 0.0f;
    float setup_tns = 0.0f;
    float hold_wns = 0.0f;
    unsigned slew_viols = 0;
    unsigned cap_viols = 0;
    unsigned fanout_viols = 0;
};

QuickTiming readQuickTiming(sta::dbSta* sta) {
    QuickTiming qt;
    qt.setup_wns = float(sta->worstSlack(sta::MinMax::max()));
    qt.setup_tns = float(sta->totalNegativeSlack(sta::MinMax::max()));
    qt.hold_wns = float(sta->worstSlack(sta::MinMax::min()));
    sta->checkSlewsPreamble();
    sta->checkCapacitancesPreamble(sta->scenes());
    sta->checkFanoutPreamble();
    qt.slew_viols = sta->maxSlewViolationCount();
    qt.cap_viols = sta->maxCapacitanceViolationCount();
    qt.fanout_viols =
        sta->fanoutViolationCount(sta::MinMax::max(), sta->modes());
    return qt;
}

struct DownsizeCandidate {
    odb::dbInst* inst = nullptr;
    odb::dbMaster* master = nullptr;
    double area_saving = 0.0;
    double leakage_saving = 0.0;
    double score = 0.0;
    float delay_inc = 0.0f;
    float min_slack = 0.0f;
    bool is_vt = false;
    bool is_overdrive = false;
};

struct UnbufferCandidate {
    std::string buf_name;
    std::string surv_net_name;
    std::string rem_net_name;
    std::string up_inst_name;
    double area_saving = 0.0;
    double score = 0.0;
    uint32_t sort_id = 0;
};

struct ScopedAbacusGuard {
    IncrementalAbacus* ab = nullptr;
    bool open = false;
    explicit ScopedAbacusGuard(IncrementalAbacus* a) : ab(a) {
        if (ab && ab->active()) {
            ab->beginTx();
            open = true;
        }
    }
    ~ScopedAbacusGuard() { rollback(); }
    ScopedAbacusGuard(const ScopedAbacusGuard&) = delete;
    ScopedAbacusGuard& operator=(const ScopedAbacusGuard&) = delete;
    void commit() {
        if (open) {
            ab->commitTx();
            open = false;
        }
    }
    void rollback() {
        if (open) {
            ab->rollbackTx();
            open = false;
        }
    }
};

} // namespace

void AreaRecoveryOptions::validate() const {
    common.validate();
    if (!std::isfinite(slack_floor)) {
        throw std::invalid_argument("area_recovery slack_floor must be finite");
    }
    if (!std::isfinite(drv_cushion) || drv_cushion <= 0.1f ||
        drv_cushion > 1.0f) {
        throw std::invalid_argument(
            "area_recovery drv_cushion must be in (0.1, 1.0]");
    }
    if (resize_batch_size == 0 || unbuffer_batch_size == 0) {
        throw std::invalid_argument(
            "area_recovery batch sizes must be positive");
    }
}

AreaRecoveryResult AreaRecoveryRepairer::run(
    odb::dbBlock* block, sta::dbSta* sta, const AreaRecoveryOptions& options,
    const AreaRecoveryRuntime& runtime) {
    AreaRecoveryResult result;
    const auto wall_start = std::chrono::steady_clock::now();
    try {
        options.validate();
    } catch (const std::exception& err) {
        result.message = err.what();
        return result;
    }
    if (!block || !sta || !runtime.refresh ||
        sta->getDbNetwork()->block() != block || sta->scenes().size() != 1) {
        result.message = "invalid AreaRecovery arguments";
        return result;
    }

    DesignAnalysis analysis(block, sta, options.common,
                            runtime.base.constraints);
    CellCandidates cells(analysis, sta, options.common);
    auto* network = sta->getDbNetwork();
    IncrementalAbacus* abacus =
        (runtime.abacus && runtime.abacus->active()) ? runtime.abacus : nullptr;

    const float d_std = options.std_delay_sec > 0.0f
                            ? options.std_delay_sec
                            : estimateStdDelay(block, sta, analysis);

    const auto doRefresh = [&](bool restoring) {
        ++result.refreshes;
        runtime.refresh(restoring);
    };

    try {
        auto states = analysis.analyze(result.before, /*include_timing=*/true);
        result.after = result.before;
        result.area_before = result.before.area;
        result.area_after = result.before.area;
        result.util_before = abacus ? abacus->averageSubrowUtilization() : 0.0;
        result.util_after = result.util_before;

        const bool trace_rec = (std::getenv("ECC_CONE_OPT_TRACE") != nullptr);
        const QuickTiming init_qt = readQuickTiming(sta);
        float cur_wns = init_qt.setup_wns;
        float cur_tns = init_qt.setup_tns;
        float cur_hold = init_qt.hold_wns;
        unsigned cur_slew_v = init_qt.slew_viols;
        unsigned cur_cap_v = init_qt.cap_viols;
        unsigned cur_fo_v = init_qt.fanout_viols;
        if (trace_rec) {
            spdlog::info(
                "  [REC-TRACE INIT] d_std={:.1f}ps WNS={:.4f}ns TNS={:.2f}ns "
                "hold={:.4f}ns drv=({}/{}/{}) check_hold={}",
                double(d_std) * 1e12, double(cur_wns) * 1e9,
                double(cur_tns) * 1e9, double(cur_hold) * 1e9, cur_slew_v,
                cur_cap_v, cur_fo_v, options.common.tolerances.check_hold);
        }

        auto buildNetMaps =
            [&](std::unordered_map<odb::dbNet*, const NetState*>& net_to_state,
                std::unordered_map<odb::dbInst*, std::vector<const NetState*>>&
                    inst_outputs,
                std::vector<odb::dbInst*>& inst_order) {
                net_to_state.clear();
                inst_outputs.clear();
                inst_order.clear();
                net_to_state.reserve(states.size());
                inst_outputs.reserve(states.size());
                inst_order.reserve(states.size());
                for (const auto& s : states) {
                    if (s.net) {
                        net_to_state.emplace(s.net, &s);
                    }
                    if (!s.driver) {
                        continue;
                    }
                    auto* inst = s.driver->getInst();
                    auto& vec = inst_outputs[inst];
                    if (vec.empty()) {
                        inst_order.push_back(inst);
                    }
                    vec.push_back(&s);
                }
            };

        const auto acceptBatchTiming = [&](const QuickTiming& qt,
                                           const char** rej_reason =
                                               nullptr) -> bool {
            if (qt.slew_viols > cur_slew_v || qt.cap_viols > cur_cap_v ||
                qt.fanout_viols > cur_fo_v) {
                if (rej_reason) {
                    *rej_reason = "drv";
                }
                return false;
            }
            if (cur_wns < 0.0f) {
                if (qt.setup_wns + options.wns_tolerance < cur_wns) {
                    if (rej_reason) {
                        *rej_reason = "wns";
                    }
                    return false;
                }
                if (qt.setup_tns + options.tns_tolerance < cur_tns) {
                    if (rej_reason) {
                        *rej_reason = "tns";
                    }
                    return false;
                }
            } else {
                // Never break a clean setup-met design!
                if (qt.setup_wns < 0.0f || qt.setup_tns < 0.0f) {
                    if (rej_reason) {
                        *rej_reason = "clean_setup";
                    }
                    return false;
                }
            }
            if (options.common.tolerances.check_hold) {
                if (cur_hold < 0.0f) {
                    if (qt.hold_wns + options.common.tolerances.wns_absolute <
                        cur_hold) {
                        if (rej_reason) {
                            *rej_reason = "hold";
                        }
                        return false;
                    }
                } else if (qt.hold_wns < 0.0f) {
                    if (rej_reason) {
                        *rej_reason = "clean_hold";
                    }
                    return false;
                }
            }
            return true;
        };

        // Shared non-overlapping batch executor for AreaDownsize / OverdriveTrim.
        auto executeResizeBatchList =
            [&](const std::vector<DownsizeCandidate>& cands, bool overdrive_mode)
            -> unsigned {
            if (cands.empty()) {
                return 0u;
            }
            if (trace_rec) {
                spdlog::info("  [REC-TRACE CANDS] pass={} total={}",
                             overdrive_mode ? "od" : "rsz", cands.size());
                for (size_t k = 0; k < std::min<size_t>(5u, cands.size()); ++k) {
                    spdlog::info(
                        "    cand[{}]: {} {}->{} slk={:.1f}ps dinc={:.1f}ps "
                        "a_save={:.0f}",
                        k, cands[k].inst->getName(),
                        cands[k].inst->getMaster()->getName(),
                        cands[k].master->getName(),
                        double(cands[k].min_slack) * 1e12,
                        double(cands[k].delay_inc) * 1e12,
                        cands[k].area_saving);
                }
            }
            unsigned total_applied = 0u;
            unsigned rejections = 0u;
            const size_t max_w =
                overdrive_mode
                    ? std::min<size_t>(32u, options.resize_batch_size)
                    : options.resize_batch_size;
            size_t width = std::min<size_t>(max_w, cands.size());
            std::vector<bool> done(cands.size(), false);
            // Persist driver->load chain locks across committed waves in this
            // pass (siblings sharing an input net do NOT conflict!).
            std::unordered_set<odb::dbInst*> pass_locked_insts;
            std::unordered_set<odb::dbNet*> pass_locked_out_nets;

            while (rejections < options.max_rejections_per_pass) {
                // 1-hop parent->child independent set selection:
                // Two cells conflict ONLY if one drives the other (not siblings
                // sharing a broadcast enable/reset input net!).
                std::vector<size_t> selected;
                selected.reserve(width);
                std::unordered_set<odb::dbInst*> locked_insts =
                    pass_locked_insts;
                std::unordered_set<odb::dbNet*> locked_out_nets =
                    pass_locked_out_nets;

                for (size_t i = 0; i < cands.size() && selected.size() < width;
                     ++i) {
                    if (done[i]) {
                        continue;
                    }
                    auto* inst = cands[i].inst;
                    if (!inst || locked_insts.contains(inst)) {
                        continue;
                    }
                    bool conflict = false;
                    for (auto* pin : inst->getITerms()) {
                        if (pin->getSigType().isSupply() || !pin->getNet()) {
                            continue;
                        }
                        if (pin->getIoType() == odb::dbIoType::INPUT &&
                            locked_out_nets.contains(pin->getNet())) {
                            conflict = true;
                            break;
                        }
                    }
                    if (conflict) {
                        continue;
                    }
                    selected.push_back(i);
                    locked_insts.insert(inst);
                    for (auto* pin : inst->getITerms()) {
                        if (pin->getSigType().isSupply() || !pin->getNet()) {
                            continue;
                        }
                        auto* n = pin->getNet();
                        if (pin->getIoType() == odb::dbIoType::OUTPUT) {
                            locked_out_nets.insert(n);
                        } else if (pin->getIoType() == odb::dbIoType::INPUT) {
                            if (auto* drv = n->getFirstOutput()) {
                                if (drv->getInst()) {
                                    locked_insts.insert(drv->getInst());
                                }
                            }
                        }
                    }
                }
                if (selected.empty()) {
                    break;
                }

                EcoTransaction tx(block);
                ScopedAbacusGuard atx(abacus);
                unsigned applied_area = 0u;
                unsigned applied_vt = 0u;
                std::vector<odb::dbInst*> touched_insts;
                touched_insts.reserve(selected.size());

                for (size_t idx : selected) {
                    const auto& c = cands[idx];
                    auto* old_m = c.inst->getMaster();
                    if (old_m == c.master) {
                        continue;
                    }
                    if (replaceCell({c.inst, c.master})) {
                        if (abacus &&
                            old_m->getWidth() != c.master->getWidth()) {
                            abacus->resizeCell(
                                c.inst, static_cast<int>(c.master->getWidth()));
                        }
                        touched_insts.push_back(c.inst);
                        if (runtime.on_inst_modified) {
                            runtime.on_inst_modified(c.inst);
                        }
                        if (c.area_saving > 1e-12) {
                            ++applied_area;
                        } else {
                            ++applied_vt;
                        }
                    }
                }

                if (touched_insts.empty()) {
                    tx.rollback();
                    atx.rollback();
                    for (size_t idx : selected) {
                        done[idx] = true;
                    }
                    continue;
                }
                if (abacus) {
                    abacus->applyPendingToDb();
                }

                // Suspend BEFORE GR refresh so dbGuide updates never enter the ECO journal.
                tx.suspend();
                doRefresh(/*restoring=*/false);
                const QuickTiming qt = readQuickTiming(sta);
                const char* rej_reason = "";
                if (acceptBatchTiming(qt, &rej_reason)) {
                    if (trace_rec) {
                        spdlog::info(
                            "  [REC-TRACE ACC] pass={} sel={} "
                            "dWNS={:+.2f}ps dTNS={:+.2f}ps dHold={:+.2f}ps "
                            "drv=({}/{}/{})",
                            overdrive_mode ? "od" : "rsz", touched_insts.size(),
                            double(qt.setup_wns - cur_wns) * 1e12,
                            double(qt.setup_tns - cur_tns) * 1e12,
                            double(qt.hold_wns - cur_hold) * 1e12,
                            qt.slew_viols, qt.cap_viols, qt.fanout_viols);
                    }
                    atx.commit();
                    tx.commit();
                    ++result.accepted_batches;
                    cur_wns = qt.setup_wns;
                    cur_tns = qt.setup_tns;
                    cur_hold = qt.hold_wns;
                    cur_slew_v = qt.slew_viols;
                    cur_cap_v = qt.cap_viols;
                    cur_fo_v = qt.fanout_viols;
                    if (overdrive_mode) {
                        result.overdrive_resized += applied_area;
                    } else {
                        result.area_resized += applied_area;
                        result.vt_recovered += applied_vt;
                    }
                    total_applied += applied_area + applied_vt;
                    for (size_t idx : selected) {
                        done[idx] = true;
                    }
                    pass_locked_insts = std::move(locked_insts);
                    pass_locked_out_nets = std::move(locked_out_nets);
                    width = max_w;
                } else {
                    if (trace_rec) {
                        spdlog::info(
                            "  [REC-TRACE REJ] pass={} sel={} reason={} "
                            "dWNS={:+.2f}ps dTNS={:+.2f}ps dHold={:+.2f}ps "
                            "drv=({}/{}/{})",
                            overdrive_mode ? "od" : "rsz", touched_insts.size(),
                            rej_reason, double(qt.setup_wns - cur_wns) * 1e12,
                            double(qt.setup_tns - cur_tns) * 1e12,
                            double(qt.hold_wns - cur_hold) * 1e12,
                            qt.slew_viols, qt.cap_viols, qt.fanout_viols);
                    }
                    tx.rollback();
                    atx.rollback();
                    for (auto* ti : touched_insts) {
                        if (runtime.on_inst_modified) {
                            runtime.on_inst_modified(ti);
                        }
                    }
                    doRefresh(/*restoring=*/true);
                    ++result.rejected_batches;
                    ++rejections;
                    if (selected.size() > 16u) {
                        width = std::max<size_t>(4u, selected.size() / 4u);
                    } else if (selected.size() > 4u) {
                        width = std::max<size_t>(2u, selected.size() / 2u);
                    } else {
                        // Skip the small failing slice and resume full batches:
                        for (size_t idx : selected) {
                            done[idx] = true;
                        }
                        width = max_w;
                    }
                }
            }
            return total_applied;
        };

        // =====================================================================
        // Pass 1: OverdriveTrim (strictly faster AND smaller on any path)
        //   Finds oversized gates whose upstream C_in reduction from shrinking
        //   strictly outweighs their own delay increase (2-stage gain >= +0.5ps)
        //   while staying strictly inside DRV cushion!
        // =====================================================================
        if (options.run_overdrive_trim && options.common.actions.resize) {
            for (unsigned pass = 0; pass < options.max_overdrive_passes;
                 ++pass) {
                std::unordered_map<odb::dbNet*, const NetState*> net_to_state;
                std::unordered_map<odb::dbInst*, std::vector<const NetState*>>
                    inst_outputs;
                std::vector<odb::dbInst*> inst_order;
                buildNetMaps(net_to_state, inst_outputs, inst_order);

                std::vector<DownsizeCandidate> od_cands;
                for (odb::dbInst* inst : inst_order) {
                    auto* orig_cell = network->libertyCell(inst);
                    if (!orig_cell || inst->isFixed() || inst->isDoNotTouch() ||
                        analysis.resizeExcluded(inst) ||
                        orig_cell->hasSequentials() ||
                        orig_cell->isClockGate() ||
                        orig_cell->isIsolationCell() ||
                        orig_cell->isLevelShifter() ||
                        isDelayLikeMaster(inst->getMaster()) ||
                        hasProtectedPins(sta, inst, false)) {
                        continue;
                    }
                    const auto& outputs = inst_outputs[inst];
                    if (outputs.size() != 1u) {
                        continue;
                    }
                    const NetState& st = *outputs.front();
                    const auto orig_mod = analysis.driverModel(st);
                    if (!orig_mod.cell || !orig_mod.output) {
                        continue;
                    }
                    const double orig_area = detail::area(inst->getMaster());
                    const int orig_vt = analysis.vtRank(orig_mod.cell);

                    // Collect upstream driver models on signal inputs:
                    struct UpInfo {
                        const NetState* ust = nullptr;
                        CellModel umod;
                        float orig_d = 0.0f;
                        float orig_s = 0.0f;
                        float in_slew = 0.0f;
                        sta::LibertyPort* old_in_port = nullptr;
                        const char* pin_name = nullptr;
                    };
                    std::vector<UpInfo> ups;
                    float worst_in_slk = detail::kInf;
                    for (auto* pin : inst->getITerms()) {
                        if (pin->getIoType() != odb::dbIoType::INPUT ||
                            pin->getSigType().isSupply() || !pin->getNet()) {
                            continue;
                        }
                        auto* up_net = pin->getNet();
                        const auto uit = net_to_state.find(up_net);
                        if (uit == net_to_state.end() || !uit->second ||
                            !uit->second->driver) {
                            continue;
                        }
                        const NetState* ust = uit->second;
                        auto* uinst = ust->driver->getInst();
                        auto* up_cell = network->libertyCell(uinst);
                        if (!up_cell) {
                            continue;
                        }
                        const auto umod = analysis.driverModel(*ust);
                        if (!umod.cell || !umod.output) {
                            continue;
                        }
                        const float u_in_slew =
                            up_cell->hasSequentials()
                                ? clockInputSlew(sta, uinst, ust->input_slew)
                                : ust->input_slew;
                        const auto [ud0, us0] = analysis.predictedTiming(
                            umod, ust->capacitance, u_in_slew);
                        if (!std::isfinite(ud0) || !std::isfinite(us0)) {
                            continue;
                        }
                        auto* lp = network->libertyPort(network->dbToSta(pin));
                        if (!lp) {
                            continue;
                        }
                        const float islk = float(sta->slack(
                            network->dbToSta(pin),
                            sta::RiseFallBoth::riseFall(), sta->scenes(),
                            sta::MinMax::max()));
                        if (std::isfinite(islk)) {
                            worst_in_slk = std::min(worst_in_slk, islk);
                        }
                        ups.push_back({ust, umod, ud0, us0, u_in_slew, lp,
                                       pin->getMTerm()->getConstName()});
                    }
                    if (ups.empty()) {
                        continue;
                    }

                    const auto [d0, s0] = analysis.predictedTiming(
                        orig_mod, st.capacitance, st.input_slew);
                    if (!std::isfinite(d0) || !std::isfinite(s0)) {
                        continue;
                    }
                    const float out_slk = float(sta->slack(
                        network->dbToSta(st.driver),
                        sta::RiseFallBoth::riseFall(), sta->scenes(),
                        sta::MinMax::max()));
                    if (!std::isfinite(out_slk) || out_slk >= sta::INF) {
                        continue;
                    }
                    // Never shrink a negative-slack gate driving a long wire
                    // whose GR-50 wire RC exceeds internal GR-25!
                    const double out_hpwl = netHpwlUm(block, st.net);
                    if (out_slk < 0.0f &&
                        out_hpwl > options.max_resize_hpwl_um) {
                        continue;
                    }
                    float cur_fo = 0.0f, cur_fo_lim = 0.0f, cur_fo_slk = 0.0f;
                    sta->checkFanout(network->dbToSta(st.driver),
                                     sta->cmdMode(), sta::MinMax::max(), cur_fo,
                                     cur_fo_lim, cur_fo_slk);
                    const float min_gain_req =
                        (out_slk < 0.0f || worst_in_slk < 0.0f) ? 5.0e-12f
                                                                : 2.0e-12f;

                    const double row_util =
                        abacus ? abacus->subrowUtilization(inst) : 0.0;
                    const double dens_mult =
                        1.0 + 3.0 * std::max(0.0, row_util - 0.70);

                    const CellModel* best_cm = nullptr;
                    double best_sc = 0.0;
                    float best_dinc = 0.0f;
                    for (const auto* cm :
                         cells.jointResize(st, /*allow_downsize=*/true,
                                           /*check_load=*/false)) {
                        if (!cm || !cm->master || !cm->cell ||
                            cm->master == inst->getMaster() ||
                            isDelayLikeMaster(cm->master) ||
                            cm->area >= orig_area - 1e-12 ||
                            cm->master->getHeight() !=
                                inst->getMaster()->getHeight() ||
                            cm->master->getSite() !=
                                inst->getMaster()->getSite()) {
                            continue;
                        }
                        // Never downgrade VT on negative-slack overdrive trim:
                        if (out_slk < 0.0f && analysis.hasVtGroups() &&
                            analysis.vtRank(cm->cell) < orig_vt) {
                            continue;
                        }
                        CellModel em = *cm;
                        em.output = cm->cell->findLibertyPort(
                            st.driver->getMTerm()->getConstName());
                        if (!em.output) {
                            continue;
                        }
                        const float c_lim = portMaxCap(em, em.output);
                        const float s_lim =
                            portMaxSlew(em, em.output, st.slew_limit);
                        const float f_lim = portMaxFanout(sta, em, em.output);
                        if ((std::isfinite(c_lim) && c_lim > 0.0f &&
                             st.capacitance > c_lim * options.drv_cushion) ||
                            (std::isfinite(f_lim) && f_lim > 0.0f &&
                             cur_fo > f_lim * 0.95f)) {
                            continue;
                        }
                        // Worst-case upstream gain across inputs (conservative):
                        float min_up_gain = detail::kInf;
                        float worst_up_ds = 0.0f;
                        bool up_ok = true;
                        for (const auto& u : ups) {
                            auto* new_in = cm->cell->findLibertyPort(u.pin_name);
                            if (!new_in) {
                                up_ok = false;
                                break;
                            }
                            const float dc =
                                new_in->capacitance(sta::MinMax::max()) -
                                u.old_in_port->capacitance(sta::MinMax::max());
                            if (dc >= 0.0f) {
                                min_up_gain = std::min(min_up_gain, 0.0f);
                                continue;
                            }
                            const float new_ucap =
                                std::max(0.0f, u.ust->capacitance + dc);
                            const auto [ud1, us1] = analysis.predictedTiming(
                                u.umod, new_ucap, u.in_slew);
                            if (!std::isfinite(ud1) || !std::isfinite(us1)) {
                                up_ok = false;
                                break;
                            }
                            min_up_gain = std::min(min_up_gain, u.orig_d - ud1);
                            worst_up_ds = std::max(worst_up_ds, us1 - u.orig_s);
                        }
                        if (!up_ok || !std::isfinite(min_up_gain) ||
                            min_up_gain <= 0.0f) {
                            continue;
                        }
                        const float eff_in_slew =
                            std::max(1e-12f, st.input_slew + worst_up_ds);
                        const auto [d1, s1] = analysis.predictedTiming(
                            em, st.capacitance, eff_in_slew);
                        if (!std::isfinite(d1) || !std::isfinite(s1)) {
                            continue;
                        }
                        if (std::isfinite(s_lim) && s_lim > 0.0f &&
                            s1 > s_lim * options.drv_cushion) {
                            continue;
                        }
                        // Also ensure output slew doesn't degrade significantly
                        // (which would slow down downstream gates!):
                        const float ds_out = std::max(0.0f, s1 - s0);
                        if (out_slk < 0.0f && ds_out > 15e-12f) {
                            continue;
                        }
                        const float fo_weight = std::min<float>(
                            4.0f, std::max<float>(1.0f, float(st.loads.size())));
                        const float net_2stage_gain =
                            min_up_gain - (d1 - d0) -
                            0.35f * ds_out * (out_slk < 0.0f ? fo_weight : 1.0f);
                        if (net_2stage_gain < min_gain_req) {
                            continue;
                        }
                        const double a_save = orig_area - cm->area;
                        // Prioritize strongest 2-stage timing gain first so the
                        // top overdrive batch commits cleanly on congested dies.
                        const double sc =
                            double(net_2stage_gain) * 1e12 * dens_mult +
                            1e-3 * a_save;
                        if (sc > best_sc) {
                            best_sc = sc;
                            best_cm = cm;
                            best_dinc = d1 - d0;
                        }
                    }
                    if (best_cm) {
                        od_cands.push_back(
                            {inst, best_cm->master, orig_area - best_cm->area,
                             0.0, best_sc, best_dinc, out_slk, false, true});
                    }
                }

                std::sort(od_cands.begin(), od_cands.end(),
                          [](const DownsizeCandidate& a,
                             const DownsizeCandidate& b) {
                              if (a.score != b.score) {
                                  return a.score > b.score;
                              }
                              return a.inst->getId() < b.inst->getId();
                          });
                const unsigned n_od =
                    executeResizeBatchList(od_cands, /*overdrive_mode=*/true);
                if (n_od == 0u) {
                    break;
                }
                states = analysis.analyze(result.after, /*include_timing=*/true);
            }
        }

        // =====================================================================
        // Pass 2: AreaDownsize (positive-slack area & density-weighted downsizing)
        //   Positive-slack area & subrow-density weighted downsizing across
        //   all combinational and sequential cells with strict DRV cushion!
        // =====================================================================
        if (options.run_positive_resize && options.common.actions.resize) {
            for (unsigned pass = 0; pass < options.max_resize_passes; ++pass) {
                std::unordered_map<odb::dbNet*, const NetState*> net_to_state;
                std::unordered_map<odb::dbInst*, std::vector<const NetState*>>
                    inst_outputs;
                std::vector<odb::dbInst*> inst_order;
                buildNetMaps(net_to_state, inst_outputs, inst_order);

                std::vector<DownsizeCandidate> r_cands;
                const double ar_phys_util =
                    computePhysicalRowUtilization(block).util;
                double min_clk_period_s = 20.0 * double(d_std);
                {
                    double mc = std::numeric_limits<double>::infinity();
                    for (sta::Mode* m : sta->modes()) {
                        if (!m || !m->sdc()) {
                            continue;
                        }
                        for (sta::Clock* clk : m->sdc()->clocks()) {
                            if (!clk || clk->isVirtual()) {
                                continue;
                            }
                            const double p = double(clk->period());
                            if (std::isfinite(p) && p > 0.0) {
                                mc = std::min(mc, p);
                            }
                        }
                    }
                    if (std::isfinite(mc) && mc > 0.0) {
                        min_clk_period_s = mc;
                    }
                }
                // On high-density designs (>=85% physical util), keep a 7.5%
                // clock-period buffer above 0 slack so post-route RC detours
                // never turn downsized near-critical gates into setup bombs,
                // while reclaiming meaningful whitespace for dense WNS cones.
                const float slack_floor = std::max(
                    std::max(0.0f, options.slack_floor),
                    (ar_phys_util >= 0.85)
                        ? float(0.075 * min_clk_period_s)
                        : 0.0f);

                for (odb::dbInst* inst : inst_order) {
                    auto* orig_cell = network->libertyCell(inst);
                    if (!orig_cell || inst->isFixed() || inst->isDoNotTouch() ||
                        analysis.resizeExcluded(inst) ||
                        orig_cell->isClockGate() ||
                        orig_cell->isIsolationCell() ||
                        orig_cell->isLevelShifter() ||
                        isDelayLikeMaster(inst->getMaster())) {
                        continue;
                    }
                    const bool sequential = orig_cell->hasSequentials();
                    // Never shrink sequential cells during post-CTS area
                    // recovery: changing a DFF's CLK pin capacitance alters
                    // propagated clock-leaf skew for critical sibling DFFs!
                    if (sequential) {
                        continue;
                    }
                    if (hasProtectedPins(sta, inst, false)) {
                        continue;
                    }

                    // Worst output setup slack across all signal outputs:
                    float min_slack = detail::kInf;
                    bool has_out = false;
                    for (auto* pin : inst->getITerms()) {
                        if (pin->getSigType() != odb::dbSigType::SIGNAL ||
                            pin->getIoType() != odb::dbIoType::OUTPUT ||
                            !pin->getNet()) {
                            continue;
                        }
                        const float s = float(sta->slack(
                            network->dbToSta(pin),
                            sta::RiseFallBoth::riseFall(), sta->scenes(),
                            sta::MinMax::max()));
                        if (!std::isfinite(s) || s >= sta::INF) {
                            has_out = false;
                            break;
                        }
                        min_slack = std::min(min_slack, s);
                        has_out = true;
                    }
                    if (!has_out || min_slack <= slack_floor + 5e-12f) {
                        continue;
                    }

                    const auto& outputs = inst_outputs[inst];
                    const NetState& primary = *outputs.front();
                    const double orig_area = detail::area(inst->getMaster());
                    const double orig_leak =
                        DesignAnalysis::cellLeakage(orig_cell);
                    const float seq_clk_slew =
                        sequential
                            ? clockInputSlew(sta, inst, primary.input_slew)
                            : 0.0f;

                    std::vector<float> orig_delays(outputs.size(), 0.0f);
                    std::vector<float> orig_slews(outputs.size(), 0.0f);
                    std::vector<float> orig_fanouts(outputs.size(), 0.0f);
                    bool orig_valid = true;
                    for (size_t k = 0; k < outputs.size(); ++k) {
                        const NetState* os = outputs[k];
                        if (netHpwlUm(block, os->net) >
                            options.max_resize_hpwl_um) {
                            orig_valid = false;
                            break;
                        }
                        const CellModel om = analysis.driverModel(*os);
                        const float in_s =
                            sequential ? seq_clk_slew : os->input_slew;
                        const auto [d, sw] = analysis.predictedTiming(
                            om, os->capacitance, in_s);
                        if (!std::isfinite(d) || !std::isfinite(sw)) {
                            orig_valid = false;
                            break;
                        }
                        orig_delays[k] = d;
                        orig_slews[k] = sw;
                        float fo = 0.0f, fl = 0.0f, fs = 0.0f;
                        sta->checkFanout(network->dbToSta(os->driver),
                                         sta->cmdMode(), sta::MinMax::max(), fo,
                                         fl, fs);
                        orig_fanouts[k] = fo;
                    }
                    if (!orig_valid) {
                        continue;
                    }

                    // Protect tight paths through this gate and WNS-critical
                    // shared input nets (avoid GR rerouting top-WNS nets!).
                    // Side-loads on non-WNS negative-slack nets ARE allowed
                    // provided shrinking does NOT increase C_in on that pin!
                    bool unsafe_input = false;
                    std::vector<std::pair<const char*, float>> neg_in_pin_caps;
                    for (auto* pin : inst->getITerms()) {
                        if (pin->getIoType() != odb::dbIoType::INPUT ||
                            pin->getSigType().isSupply() || !pin->getNet()) {
                            continue;
                        }
                        const auto* lp =
                            network->libertyPort(network->dbToSta(pin));
                        if (lp && lp->isClock()) {
                            continue;
                        }
                        const float p_slk = float(sta->slack(
                            network->dbToSta(pin),
                            sta::RiseFallBoth::riseFall(), sta->scenes(),
                            sta::MinMax::max()));
                        if (std::isfinite(p_slk) && p_slk < sta::INF &&
                            p_slk < slack_floor) {
                            unsafe_input = true;
                            break;
                        }
                        if (auto* drv = pin->getNet()->getFirstOutput()) {
                            const float ds = float(sta->slack(
                                network->dbToSta(drv),
                                sta::RiseFallBoth::riseFall(), sta->scenes(),
                                sta::MinMax::max()));
                            if (std::isfinite(ds) && ds < 15e-12f) {
                                // Never perturb nets within 40ps of WNS:
                                if (cur_wns < 0.0f &&
                                    ds < cur_wns + 40e-12f) {
                                    unsafe_input = true;
                                    break;
                                }
                                if (lp) {
                                    neg_in_pin_caps.emplace_back(
                                        pin->getMTerm()->getConstName(),
                                        lp->capacitance(sta::MinMax::max()));
                                }
                            }
                        }
                    }
                    if (unsafe_input) {
                        continue;
                    }

                    // Slew-merge pollution guard (critical STA subtlety!):
                    // STA propagates max output slew across ALL input arcs at a
                    // multi-input merge gate regardless of arrival time. If a
                    // positive-slack cell drives a side-input of a negative-slack
                    // gate (or a tight DFF D-pin), inflating its output slew
                    // pollutes the critical path's downstream slew / t_setup!
                    std::vector<bool> out_feeds_neg_merge(outputs.size(), false);
                    auto instHasTightOutput = [&](odb::dbInst* g) -> bool {
                        auto* gc = network->libertyCell(g);
                        const bool is_seq = gc && gc->hasSequentials();
                        for (auto* lpin : g->getITerms()) {
                            if (lpin->getSigType().isSupply() ||
                                !lpin->getNet()) {
                                continue;
                            }
                            const bool check_pin =
                                (lpin->getIoType() == odb::dbIoType::OUTPUT) ||
                                (is_seq &&
                                 lpin->getIoType() == odb::dbIoType::INPUT);
                            if (!check_pin) {
                                continue;
                            }
                            const auto* llp =
                                network->libertyPort(network->dbToSta(lpin));
                            if (llp && llp->isClock()) {
                                continue;
                            }
                            const float ls = float(sta->slack(
                                network->dbToSta(lpin),
                                sta::RiseFallBoth::riseFall(), sta->scenes(),
                                sta::MinMax::max()));
                            if (std::isfinite(ls) && ls < 20e-12f) {
                                return true;
                            }
                        }
                        return false;
                    };
                    for (size_t k = 0; k < outputs.size(); ++k) {
                        const NetState* os = outputs[k];
                        for (auto* it : os->net->getITerms()) {
                            if (it->getInst() == inst ||
                                it->getIoType() != odb::dbIoType::INPUT) {
                                continue;
                            }
                            auto* ld_inst = it->getInst();
                            if (instHasTightOutput(ld_inst)) {
                                out_feeds_neg_merge[k] = true;
                                break;
                            }
                            // 2-hop lookahead through single-stage buf/inv
                            // (e.g. Cntr -> buffer_coord -> AOI211(neg)!):
                            auto* ld_cell = network->libertyCell(ld_inst);
                            if (ld_cell && (ld_cell->isBuffer() ||
                                            ld_cell->isInverter())) {
                                for (auto* lpin : ld_inst->getITerms()) {
                                    if (lpin->getIoType() !=
                                            odb::dbIoType::OUTPUT ||
                                        lpin->getSigType().isSupply() ||
                                        !lpin->getNet()) {
                                        continue;
                                    }
                                    for (auto* it2 :
                                         lpin->getNet()->getITerms()) {
                                        if (it2->getInst() != ld_inst &&
                                            it2->getIoType() ==
                                                odb::dbIoType::INPUT &&
                                            instHasTightOutput(
                                                it2->getInst())) {
                                            out_feeds_neg_merge[k] = true;
                                            break;
                                        }
                                    }
                                    if (out_feeds_neg_merge[k]) {
                                        break;
                                    }
                                }
                                if (out_feeds_neg_merge[k]) {
                                    break;
                                }
                            }
                        }
                    }

                    const double row_util =
                        abacus ? abacus->subrowUtilization(inst) : 0.0;
                    const double dens_mult =
                        1.0 + 3.0 * std::max(0.0, row_util - 0.70);
                    const double neg_bonus = 1.0;

                    // Budget for single-pass delay increase (conservative 0.45x
                    // of headroom so multi-stage slew propagation stays safe).
                    const float max_dinc_budget =
                        std::min(4.0f * d_std,
                                 0.45f * (min_slack - slack_floor));

                    const CellModel* best_cm = nullptr;
                    double best_sc = 0.0;
                    double best_a_save = 0.0;
                    double best_l_save = 0.0;
                    float best_dinc = 0.0f;

                    for (const auto* cm :
                         cells.jointResize(primary, /*allow_downsize=*/true,
                                           /*check_load=*/false)) {
                        if (!cm || !cm->master || !cm->cell ||
                            cm->master == inst->getMaster() ||
                            isDelayLikeMaster(cm->master) ||
                            cm->master->getHeight() !=
                                inst->getMaster()->getHeight() ||
                            cm->master->getSite() !=
                                inst->getMaster()->getSite() ||
                            cm->area > orig_area + 1e-12) {
                            continue;
                        }
                        const double a_save =
                            std::max(0.0, orig_area - cm->area);
                        const double cand_leak =
                            DesignAnalysis::cellLeakage(cm->cell);
                        const double l_save =
                            std::max(0.0, orig_leak - cand_leak);
                        if (a_save <= 1e-12 &&
                            (!options.recover_vt_leakage || l_save <= 0.0)) {
                            continue;
                        }
                        // If any input net is negative-slack, NEVER increase
                        // its pin capacitance!
                        bool neg_cin_ok = true;
                        for (const auto& [pname, orig_c] : neg_in_pin_caps) {
                            auto* nlp = cm->cell->findLibertyPort(pname);
                            if (!nlp ||
                                nlp->capacitance(sta::MinMax::max()) >
                                    orig_c + 1e-18f) {
                                neg_cin_ok = false;
                                break;
                            }
                        }
                        if (!neg_cin_ok) {
                            continue;
                        }

                        float max_dinc = 0.0f;
                        bool ok = true;
                        for (size_t k = 0; k < outputs.size(); ++k) {
                            const NetState* os = outputs[k];
                            CellModel em = *cm;
                            em.output = cm->cell->findLibertyPort(
                                os->driver->getMTerm()->getConstName());
                            if (!em.output) {
                                ok = false;
                                break;
                            }
                            const float in_s =
                                sequential ? seq_clk_slew : os->input_slew;
                            const auto [dn, sn] = analysis.predictedTiming(
                                em, os->capacitance, in_s);
                            if (!std::isfinite(dn) || !std::isfinite(sn)) {
                                ok = false;
                                break;
                            }
                            const float c_lim = portMaxCap(em, em.output);
                            const float s_lim =
                                portMaxSlew(em, em.output, os->slew_limit);
                            const float f_lim =
                                portMaxFanout(sta, em, em.output);
                            if ((std::isfinite(c_lim) && c_lim > 0.0f &&
                                 os->capacitance >
                                     c_lim * options.drv_cushion) ||
                                (std::isfinite(s_lim) && s_lim > 0.0f &&
                                 sn > s_lim * options.drv_cushion) ||
                                (std::isfinite(f_lim) && f_lim > 0.0f &&
                                 orig_fanouts[k] > f_lim * 0.95f)) {
                                ok = false;
                                break;
                            }
                            const float dinc =
                                std::max(0.0f, dn - orig_delays[k]);
                            const float ds_out =
                                std::max(0.0f, sn - orig_slews[k]);
                            // Anti-detour weak-driver guard on dense dies:
                            // never downsize a near-critical (<25% T) gate
                            // driving significant load into a much higher
                            // output-resistance master whose 1.6x post-route
                            // detour RC stage delay would exceed 8% of clock.
                            if (ar_phys_util >= 0.80 &&
                                double(min_slack) < 0.25 * min_clk_period_s) {
                                const CellModel om_k =
                                    analysis.driverModel(*os);
                                const double orig_r =
                                    om_k.output
                                        ? double(om_k.output->driveResistance())
                                        : 0.0;
                                const double cand_r =
                                    em.output
                                        ? double(em.output->driveResistance())
                                        : 0.0;
                                if (orig_r > 0.0 && cand_r > 1.5 * orig_r &&
                                    cand_r * (1.6 * double(os->capacitance)) >
                                        0.08 * min_clk_period_s) {
                                    ok = false;
                                    break;
                                }
                            }
                            // Never pollute slew into a tight/negative merge gate,
                            // and avoid single-step slew cliffs (> 2*d_std).
                            if (out_feeds_neg_merge[k] && ds_out > 1e-12f) {
                                ok = false;
                                break;
                            }
                            if (ds_out > 2.0f * d_std) {
                                ok = false;
                                break;
                            }
                            const float eff_dinc = dinc + 0.40f * ds_out;
                            // Stage-delay growth guard and positive-slack floor:
                            if (dinc > 5.0f * d_std ||
                                eff_dinc > max_dinc_budget ||
                                min_slack - 1.35f * eff_dinc < slack_floor) {
                                ok = false;
                                break;
                            }
                            max_dinc = std::max(max_dinc, eff_dinc);
                        }
                        if (!ok) {
                            continue;
                        }

                        // Area-first score weighted by local subrow density;
                        // pure VT leakage recovery gets small secondary weight.
                        const double sc =
                            a_save > 1e-12
                                ? (a_save * dens_mult * neg_bonus)
                                : (1e-6 * l_save / std::max(1e-12, orig_leak));
                        if (sc > best_sc ||
                            (std::abs(sc - best_sc) <= 1e-15 &&
                             max_dinc < best_dinc)) {
                            best_sc = sc;
                            best_cm = cm;
                            best_a_save = a_save;
                            best_l_save = l_save;
                            best_dinc = max_dinc;
                        }
                    }

                    if (best_cm) {
                        r_cands.push_back(
                            {inst, best_cm->master, best_a_save, best_l_save,
                             best_sc, best_dinc, min_slack,
                             analysis.isVtSwap(inst->getMaster(),
                                               best_cm->master),
                             false});
                    }
                }

                std::sort(r_cands.begin(), r_cands.end(),
                          [](const DownsizeCandidate& a,
                             const DownsizeCandidate& b) {
                              if (a.score != b.score) {
                                  return a.score > b.score;
                              }
                              if (a.min_slack != b.min_slack) {
                                  return a.min_slack > b.min_slack;
                              }
                              return a.inst->getId() < b.inst->getId();
                          });

                const unsigned n_rsz =
                    executeResizeBatchList(r_cands, /*overdrive_mode=*/false);
                if (n_rsz == 0u) {
                    break;
                }
                states = analysis.analyze(result.after, /*include_timing=*/true);
            }
        }

        // =====================================================================
        // Pass 3: BufferPrune (positive-slack redundant buffer removal)
        //   Delete redundant single-stage buffers on slack-rich non-critical
        //   paths when merging in_net + out_net stays strictly inside DRV,
        //   fanout, setup floor, and hold margin!
        // =====================================================================
        if (options.run_delete_buffer && options.common.actions.buffer) {
            const float ub_slack_floor =
                std::max(options.slack_floor, 300e-12f);
            const float ub_drv_cushion = std::min(options.drv_cushion, 0.45f);
            for (unsigned pass = 0; pass < options.max_unbuffer_passes;
                 ++pass) {
                std::unordered_map<odb::dbNet*, const NetState*> net_to_state;
                std::unordered_map<odb::dbInst*, std::vector<const NetState*>>
                    inst_outputs;
                std::vector<odb::dbInst*> inst_order;
                buildNetMaps(net_to_state, inst_outputs, inst_order);

                std::vector<UnbufferCandidate> ub_cands;
                for (const auto& out_st : states) {
                    if (!out_st.driver || !out_st.net ||
                        out_st.net->isSpecial() || out_st.net->isDoNotTouch() ||
                        !out_st.net->getBTerms().empty()) {
                        continue;
                    }
                    auto* buf = out_st.driver->getInst();
                    if (!buf || buf->isFixed() || buf->isDoNotTouch() ||
                        analysis.resizeExcluded(buf) ||
                        hasHierarchicalPins(buf) ||
                        isDelayLikeMaster(buf->getMaster()) ||
                        isProtectedRepairBufferName(buf->getName()) ||
                        hasProtectedPins(sta, buf, false)) {
                        continue;
                    }
                    auto* buf_cell = network->libertyCell(buf);
                    if (!buf_cell || !buf_cell->isBuffer() ||
                        buf_cell->isClockGate() ||
                        buf_cell->isIsolationCell() ||
                        buf_cell->isLevelShifter()) {
                        continue;
                    }
                    odb::dbITerm* in_pin = nullptr;
                    odb::dbITerm* out_pin = nullptr;
                    int sig_in = 0, sig_out = 0;
                    for (auto* it : buf->getITerms()) {
                        if (it->getSigType().isSupply()) {
                            continue;
                        }
                        if (it->getIoType() == odb::dbIoType::INPUT) {
                            in_pin = it;
                            ++sig_in;
                        } else if (it->getIoType() == odb::dbIoType::OUTPUT) {
                            out_pin = it;
                            ++sig_out;
                        }
                    }
                    if (sig_in != 1 || sig_out != 1 || !in_pin || !out_pin ||
                        !in_pin->getNet() || in_pin->getNet() == out_st.net) {
                        continue;
                    }
                    auto* in_net = in_pin->getNet();
                    if (in_net->isSpecial() || in_net->isDoNotTouch() ||
                        sta->isClock(network->dbToSta(in_net), sta->cmdMode()) ||
                        sta->isClock(network->dbToSta(out_st.net),
                                     sta->cmdMode())) {
                        continue;
                    }
                    auto* sdc = sta->cmdMode()->sdc();
                    if (sdc &&
                        (sdc->isConstrained(network->dbToSta(buf)) ||
                         sdc->isConstrained(network->dbToSta(in_pin)) ||
                         sdc->isConstrained(network->dbToSta(out_pin)) ||
                         sdc->isConstrained(network->dbToSta(out_st.net)))) {
                        continue;
                    }
                    // Verify no hierarchical pins on removed_net:
                    bool hier_load = false;
                    for (auto* it : out_st.net->getITerms()) {
                        if (it->getInst() != buf &&
                            it->getModNet() != nullptr) {
                            hier_load = true;
                            break;
                        }
                    }
                    if (hier_load) {
                        continue;
                    }

                    const auto iit = net_to_state.find(in_net);
                    if (iit == net_to_state.end() || !iit->second ||
                        !iit->second->driver) {
                        continue;
                    }
                    const NetState& in_st = *iit->second;
                    auto* up_inst = in_st.driver->getInst();
                    if (!up_inst) {
                        continue;
                    }
                    const auto up_mod = analysis.driverModel(in_st);
                    if (!up_mod.cell || !up_mod.output) {
                        continue;
                    }

                    // Never delete a repeater on a long wire (would explode
                    // wire RC & slew under GR-50 signoff congestion!):
                    if (netHpwlUm(block, in_net, out_st.net, buf) >
                        options.max_unbuffer_hpwl_um) {
                        continue;
                    }

                    // Fanout check after merging loads (both count & exact STA
                    // fanout_load vs Liberty/SDC fanoutLimit!):
                    const unsigned merged_fo =
                        static_cast<unsigned>(
                            std::max<int>(0, int(in_st.loads.size()) - 1)) +
                        static_cast<unsigned>(out_st.loads.size());
                    if (options.common.max_fanout > 0u &&
                        merged_fo > options.common.max_fanout) {
                        continue;
                    }
                    auto* buf_in_lp =
                        network->libertyPort(network->dbToSta(in_pin));
                    float up_fo = 0.0f, up_fo_lim = 0.0f, up_fo_slk = 0.0f;
                    sta->checkFanout(network->dbToSta(in_st.driver),
                                     sta->cmdMode(), sta::MinMax::max(), up_fo,
                                     up_fo_lim, up_fo_slk);
                    float buf_fo = 0.0f, buf_fo_lim = 0.0f, buf_fo_slk = 0.0f;
                    sta->checkFanout(network->dbToSta(out_pin), sta->cmdMode(),
                                     sta::MinMax::max(), buf_fo, buf_fo_lim,
                                     buf_fo_slk);
                    const float merged_sta_fo =
                        std::max(0.0f, up_fo - portFanoutLoad(buf_in_lp)) +
                        buf_fo;
                    const float eff_fo_lim =
                        (std::isfinite(up_fo_lim) && up_fo_lim > 0.0f)
                            ? up_fo_lim
                            : portMaxFanout(sta, up_mod, up_mod.output);
                    if (std::isfinite(eff_fo_lim) && eff_fo_lim > 0.0f &&
                        merged_sta_fo > eff_fo_lim * 0.95f) {
                        continue;
                    }

                    // Setup slack check on buffer output & upstream driver:
                    // Require BOTH buffer output and upstream net to be
                    // positive-slack so GR never reroutes a critical net!
                    const float out_slk = float(sta->slack(
                        network->dbToSta(out_pin),
                        sta::RiseFallBoth::riseFall(), sta->scenes(),
                        sta::MinMax::max()));
                    const float up_slk = float(sta->slack(
                        network->dbToSta(in_st.driver),
                        sta::RiseFallBoth::riseFall(), sta->scenes(),
                        sta::MinMax::max()));
                    if (!std::isfinite(out_slk) || out_slk >= sta::INF ||
                        out_slk <= ub_slack_floor ||
                        !std::isfinite(up_slk) || up_slk >= sta::INF ||
                        up_slk <= ub_slack_floor) {
                        continue;
                    }

                    // Hold protection: use actual STA min-delay across the
                    // buffer so we protect hold paths without rejecting safe
                    // deletions on fast standard-cell libraries.
                    const auto buf_mod = analysis.driverModel(out_st);
                    const float orig_buf_d =
                        (buf_mod.cell && buf_mod.output)
                            ? analysis.predictedDelay(
                                  buf_mod, out_st.capacitance,
                                  out_st.input_slew)
                            : 35e-12f;
                    float buf_min_d = orig_buf_d;
                    if (auto* graph = sta->graph()) {
                        auto* iv = graph->pinLoadVertex(network->dbToSta(in_pin));
                        auto* ov =
                            graph->pinDrvrVertex(network->dbToSta(out_pin));
                        if (iv && ov) {
                            const float ai = float(sta->arrival(
                                iv, sta::RiseFallBoth::riseFall(),
                                sta->scenes(), sta::MinMax::min()));
                            const float ao = float(sta->arrival(
                                ov, sta::RiseFallBoth::riseFall(),
                                sta->scenes(), sta::MinMax::min()));
                            if (std::isfinite(ai) && std::isfinite(ao) &&
                                ao > ai) {
                                buf_min_d = ao - ai;
                            }
                        }
                    }
                    const float hold_slk = float(sta->slack(
                        network->dbToSta(out_pin),
                        sta::RiseFallBoth::riseFall(), sta->scenes(),
                        sta::MinMax::min()));
                    if (options.common.tolerances.check_hold &&
                        std::isfinite(hold_slk) && hold_slk < sta::INF &&
                        hold_slk <= buf_min_d + 5e-12f) {
                        continue;
                    }

                    // Merged net capacitance with 1.15x detour safety margin:
                    const float buf_cin =
                        buf_in_lp ? buf_in_lp->capacitance(sta::MinMax::max())
                                  : 0.0f;
                    const float merged_cap =
                        std::max(0.0f, in_st.capacitance - buf_cin +
                                           out_st.capacitance) *
                        1.15f;
                    const float up_in_slew =
                        up_mod.cell->hasSequentials()
                            ? clockInputSlew(sta, up_inst, in_st.input_slew)
                            : in_st.input_slew;
                    const auto [ud0, us0] = analysis.predictedTiming(
                        up_mod, in_st.capacitance, up_in_slew);
                    const auto [ud1, us1] = analysis.predictedTiming(
                        up_mod, merged_cap, up_in_slew);
                    if (!std::isfinite(ud0) || !std::isfinite(ud1) ||
                        !std::isfinite(us1)) {
                        continue;
                    }

                    const float c_lim = portMaxCap(up_mod, up_mod.output);
                    const float s_lim =
                        portMaxSlew(up_mod, up_mod.output, in_st.slew_limit);
                    if ((std::isfinite(c_lim) && c_lim > 0.0f &&
                         merged_cap > c_lim * ub_drv_cushion) ||
                        (std::isfinite(s_lim) && s_lim > 0.0f &&
                         us1 > s_lim * ub_drv_cushion)) {
                        continue;
                    }

                    const float delta_up_d = ud1 - ud0;
                    // If upstream feeds a negative-slack branch, only delete
                    // if merging doesn't add ANY delay to upstream!
                    if (up_slk < ub_slack_floor && delta_up_d > -1e-12f) {
                        continue;
                    }
                    if (up_slk - 1.35f * std::max(0.0f, delta_up_d) <
                        ub_slack_floor &&
                        delta_up_d > 0.0f) {
                        continue;
                    }
                    if (out_slk + orig_buf_d -
                            1.35f * std::max(0.0f, delta_up_d) <
                        ub_slack_floor) {
                        continue;
                    }

                    const double a_save = detail::area(buf->getMaster());
                    const double row_util =
                        abacus ? abacus->subrowUtilization(buf) : 0.0;
                    const double sc =
                        a_save * (1.0 + 3.0 * std::max(0.0, row_util - 0.70));

                    ub_cands.push_back({buf->getName(), in_net->getName(),
                                        out_st.net->getName(),
                                        up_inst->getName(), a_save, sc,
                                        buf->getId()});
                }

                if (ub_cands.empty()) {
                    if (trace_rec) {
                        spdlog::info("  [REC-TRACE CANDS] pass=ub total=0");
                    }
                    break;
                }
                if (trace_rec) {
                    spdlog::info("  [REC-TRACE CANDS] pass=ub total={}",
                                 ub_cands.size());
                }
                std::sort(ub_cands.begin(), ub_cands.end(),
                          [](const UnbufferCandidate& a,
                             const UnbufferCandidate& b) {
                              if (a.score != b.score) {
                                  return a.score > b.score;
                              }
                              return a.sort_id < b.sort_id;
                          });

                unsigned pass_deleted = 0u;
                unsigned rejections = 0u;
                const size_t max_ub_w = options.unbuffer_batch_size;
                size_t width = std::min<size_t>(max_ub_w, ub_cands.size());
                std::vector<bool> done(ub_cands.size(), false);
                while (rejections < options.max_rejections_per_pass) {
                    struct ResolvedUnbuf {
                        size_t idx = 0;
                        setup_ops::UnbufferPlan plan;
                    };
                    std::vector<ResolvedUnbuf> selected;
                    std::unordered_set<odb::dbInst*> locked_insts;
                    std::unordered_set<odb::dbNet*> locked_nets;
                    for (size_t i = 0;
                         i < ub_cands.size() && selected.size() < width; ++i) {
                        if (done[i]) {
                            continue;
                        }
                        const auto& c = ub_cands[i];
                        auto* b_inst = block->findInst(c.buf_name.c_str());
                        auto* u_inst = block->findInst(c.up_inst_name.c_str());
                        auto* s_net = block->findNet(c.surv_net_name.c_str());
                        auto* r_net = block->findNet(c.rem_net_name.c_str());
                        if (!b_inst || !u_inst || !s_net || !r_net ||
                            s_net == r_net) {
                            done[i] = true;
                            continue;
                        }
                        if (locked_insts.contains(b_inst) ||
                            locked_insts.contains(u_inst) ||
                            locked_nets.contains(s_net) ||
                            locked_nets.contains(r_net)) {
                            continue;
                        }
                        setup_ops::UnbufferPlan plan;
                        plan.buffer_inst = b_inst;
                        plan.survivor_net = s_net;
                        plan.removed_net = r_net;
                        selected.push_back({i, plan});
                        locked_insts.insert(b_inst);
                        locked_insts.insert(u_inst);
                        locked_nets.insert(s_net);
                        locked_nets.insert(r_net);
                    }
                    if (selected.empty()) {
                        break;
                    }

                    EcoTransaction tx(block);
                    ScopedAbacusGuard atx(abacus);
                    unsigned del_cnt = 0u;
                    std::vector<std::string> surv_net_names;
                    for (const auto& item : selected) {
                        auto* del_buf = item.plan.buffer_inst;
                        if (setup_ops::applyUnbuffer(sta, item.plan)) {
                            if (abacus) {
                                abacus->removeCell(del_buf);
                            }
                            surv_net_names.push_back(
                                ub_cands[item.idx].surv_net_name);
                            if (runtime.on_net_modified) {
                                runtime.on_net_modified(item.plan.survivor_net);
                            }
                            ++del_cnt;
                        }
                    }
                    if (del_cnt == 0u) {
                        tx.rollback();
                        atx.rollback();
                        for (const auto& item : selected) {
                            done[item.idx] = true;
                        }
                        continue;
                    }
                    // Suspend BEFORE GR refresh so dbGuide updates never enter the ECO journal.
                    tx.suspend();
                    doRefresh(/*restoring=*/false);
                    const QuickTiming qt = readQuickTiming(sta);
                    const char* rej_reason = "";
                    if (acceptBatchTiming(qt, &rej_reason)) {
                        if (trace_rec) {
                            spdlog::info(
                                "  [REC-TRACE ACC] pass=ub sel={} "
                                "dWNS={:+.2f}ps dTNS={:+.2f}ps dHold={:+.2f}ps "
                                "drv=({}/{}/{})",
                                del_cnt, double(qt.setup_wns - cur_wns) * 1e12,
                                double(qt.setup_tns - cur_tns) * 1e12,
                                double(qt.hold_wns - cur_hold) * 1e12,
                                qt.slew_viols, qt.cap_viols, qt.fanout_viols);
                        }
                        atx.commit();
                        tx.commit();
                        ++result.accepted_batches;
                        cur_wns = qt.setup_wns;
                        cur_tns = qt.setup_tns;
                        cur_hold = qt.hold_wns;
                        cur_slew_v = qt.slew_viols;
                        cur_cap_v = qt.cap_viols;
                        cur_fo_v = qt.fanout_viols;
                        result.deleted_buffers += del_cnt;
                        pass_deleted += del_cnt;
                        for (const auto& item : selected) {
                            done[item.idx] = true;
                        }
                        width = max_ub_w;
                    } else {
                        if (trace_rec) {
                            spdlog::info(
                                "  [REC-TRACE REJ] pass=ub sel={} reason={} "
                                "dWNS={:+.2f}ps dTNS={:+.2f}ps dHold={:+.2f}ps "
                                "drv=({}/{}/{})",
                                del_cnt, rej_reason,
                                double(qt.setup_wns - cur_wns) * 1e12,
                                double(qt.setup_tns - cur_tns) * 1e12,
                                double(qt.hold_wns - cur_hold) * 1e12,
                                qt.slew_viols, qt.cap_viols, qt.fanout_viols);
                        }
                        tx.rollback();
                        atx.rollback();
                        for (const auto& sname : surv_net_names) {
                            if (auto* sn = block->findNet(sname.c_str());
                                sn && runtime.on_net_modified) {
                                runtime.on_net_modified(sn);
                            }
                        }
                        doRefresh(/*restoring=*/true);
                        ++result.rejected_batches;
                        ++rejections;
                        if (selected.size() > 8u) {
                            width = std::max<size_t>(2u, selected.size() / 4u);
                        } else if (selected.size() > 2u) {
                            width = std::max<size_t>(1u, selected.size() / 2u);
                        } else {
                            for (const auto& item : selected) {
                                done[item.idx] = true;
                            }
                            width = max_ub_w;
                        }
                    }
                }
                if (pass_deleted == 0u) {
                    break;
                }
                states = analysis.analyze(result.after, /*include_timing=*/true);
            }
        }

        // Final metric snapshot:
        analysis.analyze(result.after, /*include_timing=*/true);
        result.area_after = result.after.area;
        result.util_after = abacus ? abacus->averageSubrowUtilization() : 0.0;
        result.ok = true;
        result.message = "AreaRecovery completed";
    } catch (const std::exception& err) {
        result.message = err.what();
        result.ok = false;
    }

    result.elapsed_ms = std::chrono::duration<double, std::milli>(
                            std::chrono::steady_clock::now() - wall_start)
                            .count();
    return result;
}

} // namespace ecc
