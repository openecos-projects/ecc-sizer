// SPDX-FileCopyrightText: 2026 ICT, CAS
// SPDX-License-Identifier: Apache-2.0
#include "repair/sensitivity.h"

#include "actions/netlist.h"
#include "algorithms/cell_candidates.h"
#include "db_sta/dbNetwork.hh"
#include "db_sta/dbSta.hh"
#include "design_analysis.h"
#include "odb/db.h"
#include "power/Power.hh"
#include "spdlog/spdlog.h"
#include "sta/Graph.hh"
#include "sta/Liberty.hh"
#include "sta/Path.hh"
#include "sta/PathEnd.hh"
#include "sta/PathExpanded.hh"
#include "sta/PowerClass.hh"
#include "sta/Mode.hh"
#include "sta/Scene.hh"
#include "sta/Sdc.hh"
#include "sta/TimingArc.hh"
#include "sta/TimingModel.hh"
#include "sta/TimingRole.hh"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>
#include <set>
#include <stdexcept>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

namespace ecc {
namespace {

using detail::CellModel;
using detail::DesignAnalysis;
using detail::NetState;

struct PhaseTimer {
    double& elapsed_ms;
    std::chrono::steady_clock::time_point start = std::chrono::steady_clock::now();
    ~PhaseTimer() {
        elapsed_ms += std::chrono::duration<double, std::milli>(
                          std::chrono::steady_clock::now() - start)
                          .count();
    }
};

struct PredictionEpochGuard {
    DesignAnalysis& analysis;
    explicit PredictionEpochGuard(DesignAnalysis& a) : analysis(a) {
        analysis.beginTimingPredictionEpoch();
    }
    ~PredictionEpochGuard() { analysis.endTimingPredictionEpoch(); }
};

bool isDelayMaster(const odb::dbMaster* master) {
    if (!master) {
        return false;
    }
    const char* name = master->getConstName();
    if (!name || !name[0] || !name[1] || !name[2]) {
        return false;
    }
    auto upper = [](char c) {
        return (c >= 'a' && c <= 'z') ? static_cast<char>(c - 'a' + 'A') : c;
    };
    const char c0 = upper(name[0]);
    const char c1 = upper(name[1]);
    const char c2 = upper(name[2]);
    return (c0 == 'D' && c1 == 'L' && c2 == 'Y') ||
           (c0 == 'D' && c1 == 'E' && c2 == 'L');
}

bool hasVtOrdering(const DesignAnalysis& analysis) {
    return analysis.vtGroups().count > 1;
}

bool isVtChange(const DesignAnalysis& analysis, odb::dbMaster* from,
                odb::dbMaster* to) {
    if (!from || !to || from == to) {
        return false;
    }
    if (analysis.isVtSwap(from, to)) {
        return true;
    }
    return hasVtOrdering(analysis) && analysis.vtRank(from) != analysis.vtRank(to);
}

void checkFiniteNonNegative(const char* name, double value) {
    if (!std::isfinite(value) || value < 0.0) {
        throw std::invalid_argument(std::string(name) +
                                    " must be finite and non-negative");
    }
}

void checkBackoff(const char* name, double value) {
    if (!std::isfinite(value) || value <= 0.0 || value >= 1.0) {
        throw std::invalid_argument(std::string(name) + " must be in (0, 1)");
    }
}

float portMaxCap(const CellModel& model, sta::LibertyPort* out_port) {
    if (out_port) {
        float max_cap = 0.0f;
        bool exists = false;
        out_port->capacitanceLimit(sta::MinMax::max(), max_cap, exists);
        if (!exists && model.cell && model.cell->libertyLibrary()) {
            model.cell->libertyLibrary()->defaultMaxCapacitance(max_cap, exists);
        }
        if (exists) {
            return max_cap;
        }
        return detail::kInf;
    }
    return model.max_cap;
}

float portMaxSlew(const CellModel& model, sta::LibertyPort* out_port,
                  float state_slew_limit) {
    float limit = state_slew_limit;
    if (out_port) {
        float local_limit = 0.0f;
        bool exists = false;
        out_port->slewLimit(sta::MinMax::max(), local_limit, exists);
        if (!exists && model.cell && model.cell->libertyLibrary()) {
            model.cell->libertyLibrary()->defaultMaxSlew(local_limit, exists);
        }
        if (exists) {
            limit = std::min(limit, local_limit);
        }
    }
    return limit;
}

// Check whether an instance has protected/clock/special nets on its pins.
// Unconnected OUTPUT pins (such as an unused QN pin on a DFF) are permitted;
// unconnected INPUT pins and INOUT pins are treated as protected.
bool hasProtectedPins(sta::dbSta* sta, odb::dbInst* inst, bool allow_clock_input) {
    auto* network = sta->getDbNetwork();
    for (auto* pin : inst->getITerms()) {
        if (pin->getSigType() == odb::dbSigType::POWER ||
            pin->getSigType() == odb::dbSigType::GROUND) {
            continue;
        }
        if (pin->getIoType() == odb::dbIoType::INOUT) {
            return true;
        }
        auto* net = pin->getNet();
        if (!net) {
            if (pin->getIoType() == odb::dbIoType::OUTPUT) {
                continue; // Unused output (e.g. DFF QN) is safe to resize.
            }
            return true;
        }
        if (net->isDoNotTouch() || net->isSpecial()) {
            return true;
        }
        if (sta->isClock(network->dbToSta(net), sta->cmdMode())) {
            const auto* port = network->libertyPort(network->dbToSta(pin));
            if (!(allow_clock_input && pin->getIoType() == odb::dbIoType::INPUT &&
                  port && port->isClock())) {
                return true;
            }
        }
    }
    return false;
}

float clockInputSlew(sta::dbSta* sta, odb::dbInst* inst, float fallback) {
    auto* network = sta->getDbNetwork();
    auto* graph = sta->graph();
    if (!graph) {
        return fallback;
    }
    float best = 0.0f;
    bool found = false;
    for (auto* pin : inst->getITerms()) {
        if (pin->getIoType() != odb::dbIoType::INPUT) {
            continue;
        }
        auto* sta_pin = network->dbToSta(pin);
        const auto* port = network->libertyPort(sta_pin);
        if (!port || !port->isClock()) {
            continue;
        }
        if (auto* vertex = graph->pinLoadVertex(sta_pin)) {
            const float slew = float(sta->slew(vertex, sta::RiseFallBoth::riseFall(),
                                               sta->scenes(), sta::MinMax::max()));
            if (std::isfinite(slew) && slew > 0.0f) {
                best = std::max(best, slew);
                found = true;
            }
        }
    }
    return found ? best : fallback;
}

// Evaluate 2-stage net delay gain:
//   net_gain = delta_d_cur - delta_d_prev
// Explicitly penalizes increased input capacitance on the upstream driver(s)
// (both upstream gate delay delta_d_prev AND upstream output slew propagation
// into the resized cell's own input slew). Prevents reckless X0P5 -> X16 jumps
// that crush the upstream stage.
float evaluateTwoStageDelayGain(
    const DesignAnalysis& analysis, sta::dbSta* sta, const NetState& state,
    const CellModel& original, const CellModel& candidate,
    const std::unordered_map<odb::dbNet*, const NetState*>& net_to_state) {
    if (!state.driver || !original.cell || !candidate.cell) {
        return -detail::kInf;
    }
    auto* inst = state.driver->getInst();
    auto* network = sta->getDbNetwork();
    auto* graph = sta->graph();
    const char* driver_port_name = state.driver->getMTerm()->getConstName();

    CellModel orig_eval = original;
    CellModel cand_eval = candidate;
    if (auto* port = candidate.cell->findLibertyPort(driver_port_name)) {
        cand_eval.output = port;
    }
    if (!orig_eval.output || !cand_eval.output) {
        return -detail::kInf;
    }

    const bool sequential = original.cell->hasSequentials();

    // Group signal input capacitance deltas by upstream net so tied inputs on
    // the same net are summed once. Also capture actual Elmore wire delay to
    // inst's input pins so R_wire * delta_C_in and upstream sibling WNS/TNS
    // impact are modeled accurately per rise/fall transition!
    struct UpstreamImpact {
        float delta_cap = 0.0f;
        float max_elmore = 0.0f;
        float delta_delay = 0.0f;
        float delta_slew = 0.0f;
        float dd_r = 0.0f;
        float dd_f = 0.0f;
        float ds_r = 0.0f;
        float ds_f = 0.0f;
        float driver_slack = detail::kInf;
        float sib_min_slack = detail::kInf;
        unsigned fanout = 0;
        unsigned neg_siblings = 0;
        bool valid = true;
    };
    std::unordered_map<odb::dbNet*, UpstreamImpact> upstream_by_net;
    for (auto* pin : inst->getITerms()) {
        if (pin->getIoType() != odb::dbIoType::INPUT ||
            pin->getSigType() == odb::dbSigType::POWER ||
            pin->getSigType() == odb::dbSigType::GROUND) {
            continue;
        }
        auto* in_net = pin->getNet();
        if (!in_net) {
            continue;
        }
        const auto* old_port = network->libertyPort(network->dbToSta(pin));
        const auto* new_port =
            candidate.cell->findLibertyPort(pin->getMTerm()->getConstName());
        if (!old_port || !new_port) {
            return -detail::kInf;
        }
        if (sequential && old_port->isClock()) {
            continue;
        }
        const float delta_c = new_port->capacitance(sta::MinMax::max()) -
                              old_port->capacitance(sta::MinMax::max());
        auto& imp = upstream_by_net[in_net];
        imp.delta_cap += delta_c;
        if (delta_c > 0.0f) {
            if (const auto fnd = net_to_state.find(in_net);
                fnd != net_to_state.end() && fnd->second && fnd->second->driver) {
                auto* drv_sta = network->dbToSta(fnd->second->driver);
                auto* pin_sta = network->dbToSta(pin);
                for (const auto* rf :
                     {sta::RiseFall::rise(), sta::RiseFall::fall()}) {
                    float wd = 0.0f;
                    bool exists = false;
                    sta->findElmore(drv_sta, pin_sta, rf, sta::MinMax::max(),
                                    wd, exists);
                    if (exists && std::isfinite(wd) && wd > imp.max_elmore) {
                        imp.max_elmore = wd;
                    }
                }
            }
        }
    }

    for (auto& [in_net, impact] : upstream_by_net) {
        if (impact.delta_cap == 0.0f) {
            continue;
        }
        const auto found = net_to_state.find(in_net);
        if (found == net_to_state.end() || !found->second || !found->second->driver) {
            continue; // Primary input or non-analyzed net.
        }
        const NetState& prev_state = *found->second;
        const CellModel prev_model = analysis.driverModel(prev_state);
        if (!prev_model.cell || !prev_model.output) {
            continue;
        }
        const float prev_in_slew =
            prev_model.cell->hasSequentials()
                ? clockInputSlew(sta, prev_state.driver->getInst(),
                                 prev_state.input_slew)
                : prev_state.input_slew;
        const float new_prev_cap =
            std::max(0.0f, prev_state.capacitance + impact.delta_cap);
        const auto prf0 = analysis.predictedTimingRf(
            prev_model, prev_state.capacitance, prev_in_slew, prev_in_slew);
        const auto prf1 = analysis.predictedTimingRf(
            prev_model, new_prev_cap, prev_in_slew, prev_in_slew);
        if (!prf0.has_r && !prf0.has_f) {
            impact.valid = false;
            return -detail::kInf;
        }
        // Include incremental Elmore wire delay (R_path * delta_C_in) and wire
        // RC slew degradation (20-80% Elmore factor 1.39).
        const float wire_dd =
            (impact.delta_cap > 0.0f && impact.max_elmore > 0.0f &&
             prev_state.capacitance > 0.0f)
                ? (impact.max_elmore *
                   (impact.delta_cap / prev_state.capacitance))
                : 0.0f;
        const float wire_ds = wire_dd > 0.0f ? 1.39f * wire_dd : 0.0f;
        impact.dd_r = (prf0.has_r && prf1.has_r ? (prf1.delay_r - prf0.delay_r) : 0.0f) + wire_dd;
        impact.dd_f = (prf0.has_f && prf1.has_f ? (prf1.delay_f - prf0.delay_f) : 0.0f) + wire_dd;
        impact.ds_r = (prf0.has_r && prf1.has_r ? (prf1.slew_r - prf0.slew_r) : 0.0f) + wire_ds;
        impact.ds_f = (prf0.has_f && prf1.has_f ? (prf1.slew_f - prf0.slew_f) : 0.0f) + wire_ds;
        impact.delta_delay = std::max(impact.dd_r, impact.dd_f);
        impact.delta_slew = std::max(impact.ds_r, impact.ds_f);
        impact.fanout = static_cast<unsigned>(prev_state.loads.size());
        impact.driver_slack = float(sta->slack(
            network->dbToSta(prev_state.driver), sta::RiseFallBoth::riseFall(),
            sta->scenes(), sta::MinMax::max()));
        if (impact.delta_cap > 0.0f && prev_state.loads.size() >= 2u) {
            if (prev_state.loads.size() <= 64u) {
                for (const auto& sl : prev_state.loads) {
                    if (sl.term->getObjectType() == odb::dbITermObj &&
                        static_cast<odb::dbITerm*>(sl.term)->getInst() == inst) {
                        continue;
                    }
                    const float ss = float(sta->slack(
                        network->dbToSta(sl.term),
                        sta::RiseFallBoth::riseFall(), sta->scenes(),
                        sta::MinMax::max()));
                    if (std::isfinite(ss) && ss < sta::INF) {
                        impact.sib_min_slack = std::min(impact.sib_min_slack, ss);
                        if (ss < 0.0f) {
                            ++impact.neg_siblings;
                        }
                    }
                }
            } else {
                impact.sib_min_slack = impact.driver_slack;
                if (std::isfinite(impact.driver_slack) &&
                    impact.driver_slack < 0.0f) {
                    impact.neg_siblings = impact.fanout - 1u;
                }
            }
        }
    }

    if (sequential) {
        const float clk_slew = clockInputSlew(sta, inst, state.input_slew);
        const auto srf0 =
            analysis.predictedTimingRf(orig_eval, state.capacitance, clk_slew, clk_slew);
        const auto srf1 =
            analysis.predictedTimingRf(cand_eval, state.capacitance, clk_slew, clk_slew);
        if ((!srf0.has_r && !srf0.has_f) || (!srf1.has_r && !srf1.has_f)) {
            return -detail::kInf;
        }
        auto* drv_sta = network->dbToSta(state.driver);
        const float q_slk_r = float(sta->slack(
            drv_sta, sta::RiseFallBoth::rise(), sta->scenes(), sta::MinMax::max()));
        const float q_slk_f = float(sta->slack(
            drv_sta, sta::RiseFallBoth::fall(), sta->scenes(), sta::MinMax::max()));
        const float q_slack = std::min(q_slk_r, q_slk_f);
        float self_gain = detail::kInf;
        if (srf0.has_r && srf1.has_r && std::isfinite(q_slk_r) &&
            q_slk_r < sta::INF) {
            const float c_r =
                std::isfinite(q_slack) ? std::max(0.0f, q_slk_r - q_slack) : 0.0f;
            self_gain = std::min(self_gain, c_r + (srf0.delay_r - srf1.delay_r));
        }
        if (srf0.has_f && srf1.has_f && std::isfinite(q_slk_f) &&
            q_slk_f < sta::INF) {
            const float c_f =
                std::isfinite(q_slack) ? std::max(0.0f, q_slk_f - q_slack) : 0.0f;
            self_gain = std::min(self_gain, c_f + (srf0.delay_f - srf1.delay_f));
        }
        if (!std::isfinite(self_gain)) {
            return -detail::kInf;
        }
        float d_penalty = 0.0f;
        for (auto* pin : inst->getITerms()) {
            if (pin->getIoType() != odb::dbIoType::INPUT || !pin->getNet()) {
                continue;
            }
            const auto* port = network->libertyPort(network->dbToSta(pin));
            if (!port || port->isClock()) {
                continue;
            }
            const auto it = upstream_by_net.find(pin->getNet());
            if (it == upstream_by_net.end() || it->second.delta_delay <= 0.0f) {
                continue;
            }
            float d_slack = float(sta->slack(
                network->dbToSta(pin), sta::RiseFallBoth::riseFall(), sta->scenes(),
                sta::MinMax::max()));
            if (std::isfinite(it->second.driver_slack) &&
                it->second.driver_slack < d_slack) {
                d_slack = it->second.driver_slack;
            }
            if (!std::isfinite(d_slack) || d_slack >= sta::INF) {
                continue;
            }
            const float dd = it->second.delta_delay;
            if (std::isfinite(q_slack) && d_slack < q_slack - 2e-12f &&
                dd > 0.5e-12f) {
                return -detail::kInf;
            }
            float pen = 0.0f;
            if (d_slack >= 0.0f) {
                pen = std::max(0.0f, dd - d_slack);
            } else if (std::isfinite(q_slack) && q_slack < d_slack) {
                const float wns_cross =
                    std::max(0.0f, (q_slack + 10e-12f) - (d_slack - dd));
                pen = wns_cross + 0.15f * dd;
            } else {
                pen = dd;
            }
            d_penalty = std::max(d_penalty, pen);
        }
        return self_gain - d_penalty;
    }

    // Combinational cell: evaluate exact per-(input_pin, from_rf, to_rf) arc
    // 2-stage slack shift AND guard against hammering a more-critical sibling!
    auto* drv_sta = network->dbToSta(state.driver);
    const float out_slk_r = float(sta->slack(
        drv_sta, sta::RiseFallBoth::rise(), sta->scenes(), sta::MinMax::max()));
    const float out_slk_f = float(sta->slack(
        drv_sta, sta::RiseFallBoth::fall(), sta->scenes(), sta::MinMax::max()));
    const float out_slack = std::min(out_slk_r, out_slk_f);
    const bool have_out_slack = std::isfinite(out_slack) && out_slack < sta::INF;

    // Guard upstream sibling WNS/TNS before evaluating self-gain:
    float sibling_tns_pen = 0.0f;
    float worst_fork_dd = 0.0f;
    if (have_out_slack) {
        for (const auto& [in_net, impact] : upstream_by_net) {
            (void)in_net;
            const float sib_dd_eff =
                impact.delta_delay + 0.35f * std::max(0.0f, impact.delta_slew);
            if (sib_dd_eff <= 0.5e-12f || impact.fanout < 2u ||
                !std::isfinite(impact.sib_min_slack) ||
                impact.sib_min_slack >= sta::INF) {
                continue;
            }
            // Never slow down a strictly more-critical sibling branch:
            if (impact.sib_min_slack < out_slack - 2e-12f) {
                return -detail::kInf;
            }
            // Guard upstream sibling WNS/TNS before evaluating self-gain:
            const float d_fo4 = analysis.techScale().d_fo4;
            const float fork_dd_cap = 0.05f * d_fo4;
            // On an equally-critical parallel fork (sib_min_slack within
            // sib_dd_eff of out_slack), block heavy upstream loading that hurts
            // the sibling without speeding it up!
            if (impact.sib_min_slack <= out_slack + sib_dd_eff) {
                if (sib_dd_eff > fork_dd_cap) {
                    return -detail::kInf;
                }
                worst_fork_dd = std::max(worst_fork_dd, sib_dd_eff);
            }
            if (impact.neg_siblings >= 2u) {
                sibling_tns_pen +=
                    0.22f * std::log2(float(impact.neg_siblings)) * sib_dd_eff;
            }
        }
    }

    const auto* pvt =
        sta->cmdMode()->sdc()->operatingConditions(sta::MinMax::max());
    const auto* scene = sta->cmdScene();
    float worst_net_gain = detail::kInf;
    bool evaluated_pin = false;
    for (auto* pin : inst->getITerms()) {
        if (pin->getIoType() != odb::dbIoType::INPUT ||
            pin->getSigType() == odb::dbSigType::POWER ||
            pin->getSigType() == odb::dbSigType::GROUND) {
            continue;
        }
        auto* in_net = pin->getNet();
        if (!in_net) {
            continue;
        }
        auto* sta_pin = network->dbToSta(pin);
        auto* old_port = network->libertyPort(sta_pin);
        auto* new_port =
            candidate.cell->findLibertyPort(pin->getMTerm()->getConstName());
        if (!old_port || !new_port) {
            continue;
        }
        float pin_slew_r = state.input_slew;
        float pin_slew_f = state.input_slew;
        if (graph) {
            if (auto* v = graph->pinLoadVertex(sta_pin)) {
                const float sr = float(sta->slew(
                    v, sta::RiseFallBoth::rise(), sta->scenes(), sta::MinMax::max()));
                const float sf = float(sta->slew(
                    v, sta::RiseFallBoth::fall(), sta->scenes(), sta::MinMax::max()));
                if (std::isfinite(sr) && sr > 0.0f) pin_slew_r = sr;
                if (std::isfinite(sf) && sf > 0.0f) pin_slew_f = sf;
            }
        }
        float dd_prev_r = 0.0f, dd_prev_f = 0.0f;
        float ds_prev_r = 0.0f, ds_prev_f = 0.0f;
        if (const auto it = upstream_by_net.find(in_net); it != upstream_by_net.end()) {
            dd_prev_r = it->second.dd_r;
            dd_prev_f = it->second.dd_f;
            ds_prev_r = it->second.ds_r;
            ds_prev_f = it->second.ds_f;
        }
        const float in_slk_r = float(sta->slack(
            sta_pin, sta::RiseFallBoth::rise(), sta->scenes(), sta::MinMax::max()));
        const float in_slk_f = float(sta->slack(
            sta_pin, sta::RiseFallBoth::fall(), sta->scenes(), sta::MinMax::max()));

        // Collect worst orig & cand delay per (from_rf, to_rf) pair:
        float d0_mat[2][2] = {{-1.0f, -1.0f}, {-1.0f, -1.0f}};
        float d1_mat[2][2] = {{-1.0f, -1.0f}, {-1.0f, -1.0f}};
        for (auto* set : orig_eval.cell->timingArcSets()) {
            if (set->from() != old_port || set->to() != orig_eval.output) {
                continue;
            }
            for (auto* arc : set->arcs()) {
                auto* gm = arc->gateModel(scene, sta::MinMax::max());
                const auto* frf = arc->fromEdge()->asRiseFall();
                const auto* trf = arc->toEdge()->asRiseFall();
                if (!gm || !frf || !trf) continue;
                const int fi = frf->index(), ti = trf->index();
                const float islw = (fi == sta::RiseFall::riseIndex())
                                       ? pin_slew_r
                                       : pin_slew_f;
                float d = 0.0f, s = 0.0f;
                gm->gateDelay(pvt, islw, state.capacitance, d, s);
                if (std::isfinite(d)) {
                    d0_mat[fi][ti] = std::max(d0_mat[fi][ti], d);
                }
            }
        }
        for (auto* set : cand_eval.cell->timingArcSets()) {
            if (set->from() != new_port || set->to() != cand_eval.output) {
                continue;
            }
            for (auto* arc : set->arcs()) {
                auto* gm = arc->gateModel(scene, sta::MinMax::max());
                const auto* frf = arc->fromEdge()->asRiseFall();
                const auto* trf = arc->toEdge()->asRiseFall();
                if (!gm || !frf || !trf) continue;
                const int fi = frf->index(), ti = trf->index();
                const float islw = std::max(
                    0.0f, (fi == sta::RiseFall::riseIndex())
                              ? (pin_slew_r + ds_prev_r)
                              : (pin_slew_f + ds_prev_f));
                float d = 0.0f, s = 0.0f;
                gm->gateDelay(pvt, islw, state.capacitance, d, s);
                if (std::isfinite(d)) {
                    d1_mat[fi][ti] = std::max(d1_mat[fi][ti], d);
                }
            }
        }

        for (int fi = 0; fi < 2; ++fi) {
            for (int ti = 0; ti < 2; ++ti) {
                if (d0_mat[fi][ti] < 0.0f || d1_mat[fi][ti] < 0.0f) {
                    continue;
                }
                const float dd_prev =
                    (fi == sta::RiseFall::riseIndex()) ? dd_prev_r : dd_prev_f;
                const float dd_cur = d1_mat[fi][ti] - d0_mat[fi][ti];
                float slack_cushion = 0.0f;
                if (have_out_slack) {
                    const float in_s = (fi == sta::RiseFall::riseIndex())
                                           ? in_slk_r
                                           : in_slk_f;
                    const float out_s = (ti == sta::RiseFall::riseIndex())
                                            ? out_slk_r
                                            : out_slk_f;
                    float arc_slk = out_slack;
                    if (std::isfinite(in_s) && in_s < sta::INF &&
                        std::isfinite(out_s) && out_s < sta::INF) {
                        arc_slk = std::max(in_s, out_s);
                    } else if (std::isfinite(out_s) && out_s < sta::INF) {
                        arc_slk = out_s;
                    } else if (std::isfinite(in_s) && in_s < sta::INF) {
                        arc_slk = in_s;
                    }
                    slack_cushion = std::max(0.0f, arc_slk - out_slack);
                }
                const float arc_gain = slack_cushion - dd_prev - dd_cur;
                worst_net_gain = std::min(worst_net_gain, arc_gain);
                evaluated_pin = true;
            }
        }
    }

    if (evaluated_pin) {
        if (worst_fork_dd > 0.0f && worst_net_gain < 6.0f * worst_fork_dd) {
            return -detail::kInf;
        }
        return worst_net_gain - sibling_tns_pen;
    }

    // Fallback when no per-pin arc matched.
    float max_dd_prev = 0.0f;
    float max_ds_prev = 0.0f;
    for (const auto& [net, impact] : upstream_by_net) {
        max_dd_prev = std::max(max_dd_prev, impact.delta_delay);
        max_ds_prev = std::max(max_ds_prev, impact.delta_slew);
    }
    const float d0 =
        analysis.predictedDelay(orig_eval, state.capacitance, state.input_slew);
    const float d1 = analysis.predictedDelay(
        cand_eval, state.capacitance, std::max(0.0f, state.input_slew + max_ds_prev));
    if (!std::isfinite(d0) || !std::isfinite(d1)) {
        return -detail::kInf;
    }
    return (d0 - d1) - max_dd_prev;
}

// Compute distinct DriveKey rank index of a master among its equivalence family
// so we can bound single-wave drive step jumps cleanly (pure VT swaps have step 0).
unsigned driveStepDistance(const DesignAnalysis& analysis, odb::dbMaster* orig_master,
                           odb::dbMaster* cand_master,
                           const std::vector<const CellModel*>& candidates) {
    const auto orig_key = analysis.driveKey(orig_master);
    const auto cand_key = analysis.driveKey(cand_master);
    if (orig_key && cand_key) {
        if (*cand_key <= *orig_key) {
            return 0;
        }
        std::vector<DriveKey> keys;
        keys.reserve(candidates.size() + 1);
        keys.push_back(*orig_key);
        for (const auto* c : candidates) {
            if (const auto k = analysis.driveKey(c->master)) {
                keys.push_back(*k);
            }
        }
        std::sort(keys.begin(), keys.end());
        keys.erase(std::unique(keys.begin(), keys.end()), keys.end());
        const auto it_orig = std::lower_bound(keys.begin(), keys.end(), *orig_key);
        const auto it_cand = std::lower_bound(keys.begin(), keys.end(), *cand_key);
        return static_cast<unsigned>(std::max<std::ptrdiff_t>(0, it_cand - it_orig));
    }
    const double orig_area = detail::area(orig_master);
    const double cand_area = detail::area(cand_master);
    if (cand_area <= orig_area) {
        return 0;
    }
    std::vector<double> areas;
    areas.reserve(candidates.size() + 1);
    areas.push_back(orig_area);
    for (const auto* c : candidates) {
        areas.push_back(c->area);
    }
    std::sort(areas.begin(), areas.end());
    areas.erase(std::unique(areas.begin(), areas.end()), areas.end());
    const auto it_orig = std::lower_bound(areas.begin(), areas.end(), orig_area);
    const auto it_cand = std::lower_bound(areas.begin(), areas.end(), cand_area);
    return static_cast<unsigned>(std::max<std::ptrdiff_t>(0, it_cand - it_orig));
}

// Compute CountNPaths-inspired criticality weight per driver vertex on
// negative-slack paths using OpenSTA's levelized driver vertices.
std::unordered_map<odb::dbNet*, double>
computeCriticalityWeights(sta::dbSta* sta, float worst_setup_wns) {
    std::unordered_map<odb::dbNet*, double> weights;
    auto* graph = sta->graph();
    auto* network = sta->getDbNetwork();
    if (!graph || !network) {
        return weights;
    }
    const auto& drivers = sta->levelizedDrvrVertices();
    if (drivers.empty()) {
        return weights;
    }

    constexpr double kMaxPathCount = 1e9;
    std::unordered_map<sta::Vertex*, float> v_slack;
    v_slack.reserve(drivers.size());
    std::unordered_map<sta::Vertex*, double> n_from;
    std::unordered_map<sta::Vertex*, double> n_to;

    auto isNegative = [&](sta::Vertex* v, float& out_slack) -> bool {
        if (!v) {
            return false;
        }
        auto [it, fresh] = v_slack.try_emplace(v, 0.0f);
        if (fresh) {
            it->second = float(sta->slack(v, sta::MinMax::max()));
        }
        out_slack = it->second;
        return std::isfinite(out_slack) && out_slack < 0.0f;
    };

    // Forward pass (source -> sink): count negative-slack paths from startpoints.
    for (sta::Vertex* v : drivers) {
        float s = 0.0f;
        if (!isNegative(v, s)) {
            continue;
        }
        const sta::Pin* pin = v->pin();
        if (!pin) {
            continue;
        }
        bool is_start = network->isTopLevelPort(pin);
        if (!is_start) {
            if (const auto* inst = network->instance(pin)) {
                const auto* cell = network->libertyCell(inst);
                if (cell && cell->hasSequentials()) {
                    is_start = true;
                }
            }
        }
        if (is_start) {
            n_from[v] = 1.0;
            continue;
        }
        double acc = 0.0;
        sta::VertexInEdgeIterator cell_in(v, graph);
        while (cell_in.hasNext()) {
            sta::Edge* edge = cell_in.next();
            if (edge->isWire()) {
                continue;
            }
            sta::Vertex* load_v = edge->from(graph);
            float load_s = 0.0f;
            if (!isNegative(load_v, load_s)) {
                continue;
            }
            sta::VertexInEdgeIterator net_in(load_v, graph);
            while (net_in.hasNext()) {
                sta::Edge* net_edge = net_in.next();
                if (!net_edge->isWire()) {
                    continue;
                }
                sta::Vertex* prev_drvr = net_edge->from(graph);
                if (const auto it = n_from.find(prev_drvr); it != n_from.end()) {
                    acc = std::min(kMaxPathCount, acc + it->second);
                }
            }
        }
        n_from[v] = std::max(1.0, acc);
    }

    // Reverse pass (sink -> source): count negative-slack paths to endpoints.
    for (size_t idx = drivers.size(); idx-- > 0;) {
        sta::Vertex* v = drivers[idx];
        float s = 0.0f;
        if (!isNegative(v, s)) {
            continue;
        }
        double acc = 0.0;
        sta::VertexOutEdgeIterator net_out(v, graph);
        while (net_out.hasNext()) {
            sta::Edge* net_edge = net_out.next();
            if (!net_edge->isWire()) {
                continue;
            }
            sta::Vertex* load_v = net_edge->to(graph);
            float load_s = 0.0f;
            if (!isNegative(load_v, load_s)) {
                continue;
            }
            const sta::Pin* load_pin = load_v->pin();
            if (!load_pin) {
                continue;
            }
            bool is_end = network->isTopLevelPort(load_pin);
            if (!is_end) {
                if (const auto* inst = network->instance(load_pin)) {
                    const auto* cell = network->libertyCell(inst);
                    if (cell && cell->hasSequentials()) {
                        is_end = true;
                    }
                }
            }
            if (is_end) {
                acc = std::min(kMaxPathCount, acc + 1.0);
                continue;
            }
            sta::VertexOutEdgeIterator cell_out(load_v, graph);
            while (cell_out.hasNext()) {
                sta::Edge* cell_edge = cell_out.next();
                if (cell_edge->isWire() || cell_edge->role()->isTimingCheck()) {
                    continue;
                }
                sta::Vertex* next_drvr = cell_edge->to(graph);
                if (const auto it = n_to.find(next_drvr); it != n_to.end()) {
                    acc = std::min(kMaxPathCount, acc + it->second);
                }
            }
        }
        n_to[v] = std::max(1.0, acc);
    }

    const double wns_denom = std::min(double(worst_setup_wns), -1e-12);
    for (sta::Vertex* v : drivers) {
        const auto it_s = v_slack.find(v);
        if (it_s == v_slack.end() || !std::isfinite(it_s->second) ||
            it_s->second >= 0.0f) {
            continue;
        }
        auto* obj = network->staToDb(v->pin());
        if (!obj || obj->getObjectType() != odb::dbITermObj) {
            continue;
        }
        auto* driver = static_cast<odb::dbITerm*>(obj);
        auto* net = driver->getNet();
        if (!net) {
            continue;
        }
        const double nf = n_from.contains(v) ? n_from[v] : 1.0;
        const double nt = n_to.contains(v) ? n_to[v] : 1.0;
        const double n_paths = std::sqrt(nf * nt);
        const double slack_ratio =
            std::clamp(double(it_s->second) / wns_denom, 0.0, 1.0);
        // Strongly prioritize WNS-critical paths while weighting shared TNS bottlenecks.
        const double slack_term = 0.05 + 0.95 * std::pow(slack_ratio, 4.0);
        const double wns_boost = (slack_ratio >= 0.85) ? 4.0 : 1.0;
        const double path_term = 1.0 + 0.5 * std::log(1.0 + n_paths);
        const double w = wns_boost * path_term * slack_term;
        auto [it_w, inserted] = weights.try_emplace(net, w);
        if (!inserted) {
            it_w->second = std::max(it_w->second, w);
        }
    }
    return weights;
}

float rankCellLeakage(const sta::LibertyCell* cell) {
    if (!cell) {
        return -1.0f;
    }
    if (!cell->leakagePowers().empty()) {
        std::unordered_map<const sta::LibertyPort*, float> peaks;
        for (const auto& entry : cell->leakagePowers()) {
            if (!std::isfinite(entry.power()) || entry.power() < 0.0f) {
                return -1.0f;
            }
            auto& peak = peaks[entry.relatedPgPort()];
            peak = std::max(peak, entry.power());
        }
        float sum = 0.0f;
        for (const auto& entry : peaks) {
            sum += entry.second;
        }
        return sum;
    }
    float value = 0.0f;
    bool exists = false;
    cell->leakagePower(value, exists);
    return exists && std::isfinite(value) && value >= 0.0f ? value : -1.0f;
}

struct CellSwapEdit {
    odb::dbInst* inst = nullptr;
    odb::dbMaster* master = nullptr;
    double added_area = 0.0;
    bool is_vt = false;
    bool is_load_downsize = false;
};

struct TimingQuickMetrics {
    float setup_wns = 0.0f;
    float setup_tns = 0.0f;
    float hold_wns = 0.0f;
    float hold_tns = 0.0f;
};

TimingQuickMetrics queryQuickTiming(sta::dbSta* sta) {
    sta->findRequireds();
    TimingQuickMetrics m;
    m.setup_wns = std::min(0.0f, float(sta->worstSlack(sta::MinMax::max())));
    m.setup_tns = float(sta->totalNegativeSlack(sta::MinMax::max()));
    m.hold_wns = std::min(0.0f, float(sta->worstSlack(sta::MinMax::min())));
    m.hold_tns = float(sta->totalNegativeSlack(sta::MinMax::min()));
    return m;
}

bool setupWaveImproved(float before_wns, float before_tns, float before_hold_wns,
                       float before_hold_tns, float after_wns, float after_tns,
                       float after_hold_wns, float after_hold_tns,
                       float min_improvement, float wns_noise_tolerance,
                       const RepairTolerances& tolerances) {
    if (tolerances.check_hold) {
        const float hold_tns_tol = detail::tnsTolerance(before_hold_tns, tolerances);
        if (after_hold_wns + tolerances.wns_absolute < before_hold_wns ||
            after_hold_tns + hold_tns_tol < before_hold_tns) {
            return false;
        }
    }
    const float tns_tol = detail::tnsTolerance(before_tns, tolerances);
    const float wns_guard = std::max(tolerances.wns_absolute, wns_noise_tolerance);
    const bool wns_improved =
        after_wns > before_wns + min_improvement && after_tns + tns_tol >= before_tns;
    const bool tns_improved =
        after_tns > before_tns + std::max(min_improvement, tns_tol) &&
        after_wns + wns_guard >= before_wns;
    return wns_improved || tns_improved;
}

bool quickSetupImproved(const DesignMetrics& before, const TimingQuickMetrics& after,
                        float min_improvement, float wns_noise_tolerance,
                        const RepairTolerances& tolerances) {
    return setupWaveImproved(before.setup_wns, before.setup_tns, before.hold_wns,
                             before.hold_tns, after.setup_wns, after.setup_tns,
                             after.hold_wns, after.hold_tns, min_improvement,
                             wns_noise_tolerance, tolerances);
}

// Phase A: Forward levelized slew/cap repair via in-place sizing (NO buffers).
void runFwdFixSlewPhase(odb::dbBlock* block, sta::dbSta* sta,
                        DesignAnalysis& analysis, detail::CellCandidates& cells,
                        std::vector<NetState>& states, double area_limit,
                        const SensitivitySetupOptions& options,
                        const std::function<void(bool)>& update,
                        const std::function<std::vector<NetState>(DesignMetrics&)>& inspect,
                        bool& needs_refresh, SensitivitySetupResult& result) {
    PhaseTimer phase_timer{result.fwd_slew_ms};
    auto* network = sta->getDbNetwork();

    for (unsigned pass = 0; pass < options.fwd_slew_max_passes; ++pass) {
        if (result.after.slew_nets == 0 && result.after.capacitance_nets == 0 &&
            result.after.total_slew_violations == 0 &&
            result.after.total_cap_violations == 0) {
            break;
        }

        std::unordered_map<odb::dbNet*, const NetState*> by_net;
        by_net.reserve(states.size());
        for (const auto& s : states) {
            by_net.emplace(s.net, &s);
        }

        const auto& drivers = sta->levelizedDrvrVertices();
        std::unordered_set<odb::dbNet*> processed_nets;
        bool pass_progress = false;

        while (true) {
            // Rebuild lookup and LoadDownsizePlanner on current committed states.
            by_net.clear();
            for (const auto& s : states) {
                by_net.emplace(s.net, &s);
            }
            detail::LoadDownsizePlanner load_planner(analysis, sta, states,
                                                     options.common);

            std::vector<CellSwapEdit> wave;
            std::unordered_set<odb::dbInst*> touched_insts;
            std::unordered_set<odb::dbNet*> wave_source_nets;
            double planned_area = 0.0;

            {
                PredictionEpochGuard epoch(analysis);
                // Forward levelized traversal: source -> sink (0 .. drivers.size()-1).
                for (size_t idx = 0;
                     idx < drivers.size() && wave.size() < options.fwd_slew_batch_size;
                     ++idx) {
                    sta::Vertex* vertex = drivers[idx];
                    if (!vertex || !vertex->pin()) {
                        continue;
                    }
                    auto* obj = network->staToDb(vertex->pin());
                    if (!obj || obj->getObjectType() != odb::dbITermObj) {
                        continue;
                    }
                    auto* driver_term = static_cast<odb::dbITerm*>(obj);
                    auto* net = driver_term->getNet();
                    const auto found = by_net.find(net);
                    if (found == by_net.end() || processed_nets.contains(net)) {
                        continue;
                    }
                    const NetState& state = *found->second;
                    if (state.slew_ratio <= 1.0f && state.cap_ratio <= 1.0f) {
                        continue;
                    }

                    auto* driver_inst = state.driver->getInst();
                    // Defer downstream nets whose violating upstream driver is already
                    // queued in this wave so we see the upstream slew fix first.
                    bool upstream_in_wave = false;
                    for (auto* in_pin : driver_inst->getITerms()) {
                        if (in_pin->getIoType() == odb::dbIoType::INPUT &&
                            in_pin->getNet() &&
                            wave_source_nets.contains(in_pin->getNet())) {
                            upstream_in_wave = true;
                            break;
                        }
                    }
                    if (upstream_in_wave) {
                        continue;
                    }

                    processed_nets.insert(net);

                    const CellModel original = analysis.driverModel(state);
                    const bool sequential =
                        original.cell && original.cell->hasSequentials();
                    const bool allow_clock_input =
                        sequential && options.common.allow_sequential_resize;
                    const float orig_max_cap =
                        portMaxCap(original, original.output);
                    const float orig_slew_limit =
                        portMaxSlew(original, original.output, state.slew_limit);

                    // 1. Try slack-rich side-load downsize first to relieve load cap.
                    float reduced_cap = state.capacitance;
                    std::unordered_set<odb::dbObject*> critical_loads;
                    for (const auto& load : state.loads) {
                        const float l_slack = float(sta->slack(
                            network->dbToSta(load.term), sta::RiseFallBoth::riseFall(),
                            sta->scenes(), sta::MinMax::max()));
                        if (std::isfinite(l_slack) &&
                            l_slack < options.side_load_slack_margin) {
                            critical_loads.insert(load.term);
                        }
                    }
                    if (options.common.actions.load_downsize) {
                        for (const auto& lc :
                             load_planner.candidates(state, critical_loads)) {
                            if (wave.size() >= options.fwd_slew_batch_size) {
                                break;
                            }
                            if (touched_insts.contains(lc.inst) ||
                                result.after.area + planned_area + lc.added_area >
                                    area_limit) {
                                continue;
                            }
                            if (lc.cap_reduction <= 0.0f) {
                                continue;
                            }
                            wave.push_back({lc.inst, lc.master, lc.added_area,
                                            analysis.isVtSwap(lc.inst->getMaster(),
                                                              lc.master),
                                            true});
                            touched_insts.insert(lc.inst);
                            planned_area += lc.added_area;
                            reduced_cap = std::max(0.0f, reduced_cap - lc.cap_reduction);
                            wave_source_nets.insert(net);
                            const float s_after_ld = analysis.predictedSlew(
                                original, reduced_cap, state.input_slew);
                            if (std::isfinite(s_after_ld) &&
                                s_after_ld <= orig_slew_limit * (1.0f - options.common.margin) &&
                                reduced_cap <= orig_max_cap * (1.0f - options.common.margin)) {
                                break;
                            }
                        }
                    }

                    // Check if side-load downsize alone resolves the slew/cap violation.
                    const float slew_after_ld = analysis.predictedSlew(
                        original, reduced_cap, state.input_slew);
                    const bool fixed_by_ld =
                        reduced_cap < state.capacitance &&
                        std::isfinite(slew_after_ld) &&
                        slew_after_ld <=
                            orig_slew_limit * (1.0f - options.common.margin) &&
                        reduced_cap <= orig_max_cap * (1.0f - options.common.margin);
                    if (fixed_by_ld) {
                        continue;
                    }

                    // 2. Upsize / faster-VT the driver in-place via CellCandidates::jointResize
                    // (NO buffer insertion).
                    if (!options.common.actions.resize || !original.cell ||
                        touched_insts.contains(driver_inst) ||
                        driver_inst->isFixed() || driver_inst->isDoNotTouch() ||
                        analysis.resizeExcluded(driver_inst) ||
                        (sequential && !options.common.allow_sequential_resize) ||
                        original.cell->isClockGate() ||
                        original.cell->isIsolationCell() ||
                        original.cell->isLevelShifter() ||
                        hasProtectedPins(sta, driver_inst, allow_clock_input)) {
                        continue;
                    }

                    NetState eff_state = state;
                    eff_state.capacitance = reduced_cap;
                    const char* driver_port_name =
                        state.driver->getMTerm()->getConstName();
                    const float net_slack = float(sta->slack(
                        network->dbToSta(state.driver), sta::RiseFallBoth::riseFall(),
                        sta->scenes(), sta::MinMax::max()));
                    const bool setup_critical =
                        std::isfinite(net_slack) && net_slack < 0.0f;
                    const int orig_vt_rank = analysis.vtRank(original.cell);

                    const CellModel* chosen = nullptr;
                    // First try candidates passing full margin load check; pick
                    // smallest area (prefer faster VT on negative-slack nets,
                    // lower leakage VT on positive-slack nets).
                    auto feasible = cells.jointResize(eff_state, /*allow_downsize=*/false,
                                                      /*check_load=*/true);
                    if (!feasible.empty()) {
                        for (const auto* cand : feasible) {
                            if (isDelayMaster(cand->master)) {
                                continue;
                            }
                            if (setup_critical && hasVtOrdering(analysis) &&
                                analysis.vtRank(cand->cell) < orig_vt_rank) {
                                continue;
                            }
                            const double add_area = cand->area - original.area;
                            if (result.after.area + planned_area + add_area >
                                area_limit) {
                                continue;
                            }
                            const bool better_vt =
                                chosen &&
                                (setup_critical
                                     ? analysis.vtRank(cand->cell) >
                                           analysis.vtRank(chosen->cell)
                                     : analysis.vtRank(cand->cell) <
                                           analysis.vtRank(chosen->cell));
                            if (!chosen || cand->area < chosen->area ||
                                (cand->area == chosen->area && better_vt)) {
                                chosen = cand;
                            }
                        }
                    } else {
                        // Partial-fix fallback: pick smallest candidate that clears the
                        // raw limit, or reduces slew/cap violation meaningfully without
                        // unnecessary bloat.
                        auto all_cands = cells.jointResize(
                            eff_state, /*allow_downsize=*/false, /*check_load=*/false);
                        const float base_slew_in =
                            sequential ? clockInputSlew(sta, driver_inst, state.input_slew)
                                       : state.input_slew;
                        const float orig_slew_pred = analysis.predictedSlew(
                            original, reduced_cap, base_slew_in);
                        const float orig_s_ratio =
                            (std::isfinite(orig_slew_pred) && orig_slew_limit > 0.0f &&
                             std::isfinite(orig_slew_limit))
                                ? (orig_slew_pred / orig_slew_limit)
                                : state.slew_ratio;
                        const float orig_c_ratio =
                            (orig_max_cap > 0.0f && std::isfinite(orig_max_cap))
                                ? (reduced_cap / orig_max_cap)
                                : state.cap_ratio;
                        const float orig_vio =
                            std::max(0.0f, orig_s_ratio - 1.0f) +
                            std::max(0.0f, orig_c_ratio - 1.0f);

                        const CellModel* best_clear = nullptr;
                        const CellModel* best_partial = nullptr;
                        float best_reduction = 0.02f;
                        for (const auto* cand : all_cands) {
                            if (isDelayMaster(cand->master)) {
                                continue;
                            }
                            if (setup_critical && hasVtOrdering(analysis) &&
                                analysis.vtRank(cand->cell) < orig_vt_rank) {
                                continue;
                            }
                            const double add_area = cand->area - original.area;
                            if (result.after.area + planned_area + add_area >
                                area_limit) {
                                continue;
                            }
                            CellModel eval = *cand;
                            if (auto* p = cand->cell->findLibertyPort(driver_port_name)) {
                                eval.output = p;
                            }
                            const float c_max_cap = portMaxCap(eval, eval.output);
                            const float c_slew_lim =
                                portMaxSlew(eval, eval.output, state.slew_limit);
                            const float c_slew =
                                analysis.predictedSlew(eval, reduced_cap, base_slew_in);
                            if (!std::isfinite(c_slew)) {
                                continue;
                            }
                            const float s_ratio =
                                (c_slew_lim > 0.0f && std::isfinite(c_slew_lim))
                                    ? (c_slew / c_slew_lim)
                                    : 0.0f;
                            const float c_ratio =
                                (c_max_cap > 0.0f && std::isfinite(c_max_cap))
                                    ? (reduced_cap / c_max_cap)
                                    : 0.0f;
                            if (s_ratio <= 1.0f && c_ratio <= 1.0f) {
                                if (!best_clear || cand->area < best_clear->area) {
                                    best_clear = cand;
                                }
                            } else {
                                const float vio = std::max(0.0f, s_ratio - 1.0f) +
                                                  std::max(0.0f, c_ratio - 1.0f);
                                const float reduction = orig_vio - vio;
                                if (reduction > best_reduction + 1e-4f ||
                                    (std::abs(reduction - best_reduction) <= 1e-4f &&
                                     best_partial && cand->area < best_partial->area)) {
                                    best_reduction = reduction;
                                    best_partial = cand;
                                }
                            }
                        }
                        chosen = best_clear ? best_clear : best_partial;
                    }

                    if (chosen && wave.size() < options.fwd_slew_batch_size) {
                        const double add_area = chosen->area - original.area;
                        wave.push_back({driver_inst, chosen->master, add_area,
                                        isVtChange(analysis, driver_inst->getMaster(),
                                                   chosen->master),
                                        false});
                        touched_insts.insert(driver_inst);
                        planned_area += add_area;
                        wave_source_nets.insert(net);
                    }
                }
            }

            if (wave.empty()) {
                break;
            }

            // Verify wave in batches with OpenSTA exact incremental timing (NO
            // per-trial legalization) and bounded binary backoff on rejection.
            size_t cursor = 0;
            size_t width = wave.size();
            unsigned wave_rejections = 0;
            constexpr unsigned kMaxFwdWaveRejections = 8;
            while (cursor < wave.size() && wave_rejections < kMaxFwdWaveRejections) {
                const size_t end = std::min(cursor + width, wave.size());
                EcoTransaction transaction(block);
                unsigned resized = 0, downsized = 0, vt = 0;
                for (size_t i = cursor; i < end; ++i) {
                    const auto& edit = wave[i];
                    if (replaceCell({edit.inst, edit.master})) {
                        ++resized;
                        downsized += edit.is_load_downsize;
                        vt += edit.is_vt;
                    }
                }
                if (resized == 0) {
                    transaction.rollback();
                    cursor = end;
                    width = wave.size() - cursor;
                    continue;
                }
                update(false);
                DesignMetrics after;
                auto next_states = inspect(after);
                const bool hold_ok =
                    !options.common.tolerances.check_hold ||
                    (after.hold_wns + options.common.tolerances.wns_absolute >=
                         result.after.hold_wns &&
                     after.hold_tns +
                             detail::tnsTolerance(result.after.hold_tns,
                                                  options.common.tolerances) >=
                         result.after.hold_tns);
                const bool drv_improved =
                    after.severity < result.after.severity - 1e-9 ||
                    ((after.total_slew_violations + after.total_cap_violations <
                      result.after.total_slew_violations +
                          result.after.total_cap_violations) &&
                     after.severity <= result.after.severity + 1e-9);
                if (after.area <= area_limit && hold_ok && drv_improved) {
                    transaction.commit();
                    result.after = after;
                    states = std::move(next_states);
                    result.fwd_slew_resized += resized;
                    result.fwd_slew_downsized_loads += downsized;
                    result.fwd_slew_vt_swaps += vt;
                    pass_progress = true;
                    cursor = end;
                    width = wave.size() - cursor;
                } else {
                    transaction.rollback();
                    needs_refresh = true;
                    ++wave_rejections;
                    if (width > 1) {
                        width = std::max<size_t>(1, width / 2);
                    } else {
                        ++cursor;
                        width = 1;
                    }
                }
            }
            if (needs_refresh) {
                update(true);
                states = inspect(result.after);
            }
        }

        if (pass_progress) {
            ++result.fwd_slew_passes;
        } else {
            break;
        }
    }
}

struct SensitivityCandidate {
    odb::dbInst* inst = nullptr;
    odb::dbMaster* master = nullptr;
    double added_area = 0.0;
    double score = 0.0;
    float net_gain = 0.0f;
    float slack = 0.0f;
    bool is_vt = false;
    bool is_load_downsize = false;
};

enum class SensitivityTierMode {
    ZeroAreaVt,
    WnsPathDrive,
    GeneralDrive,
};

std::vector<SensitivityCandidate>
buildSensitivityCandidates(DesignAnalysis& analysis, detail::CellCandidates& cells,
                           sta::dbSta* sta, const std::vector<NetState>& states,
                           const DesignMetrics& current_metrics,
                           const SensitivitySetupOptions& options,
                           SensitivityTierMode mode = SensitivityTierMode::GeneralDrive,
                           unsigned wns_path_ends = 128,
                           size_t drive_cand_limit = 0) {
    std::vector<SensitivityCandidate> result;
    auto* network = sta->getDbNetwork();
    const bool vt_only = (mode == SensitivityTierMode::ZeroAreaVt);
    const bool wns_focus = (mode == SensitivityTierMode::WnsPathDrive);

    std::unordered_map<odb::dbNet*, double> weights;
    if (wns_focus) {
        // Collect drivers directly on the worst violating endpoints so WNS
        // critical-path FFs and X0P5/X1 gates across all parallel cones (e.g.
        // 32-bit buses) are upsized first without dilution by non-WNS cones.
        const unsigned max_ends = std::max(1u, wns_path_ends);
        sta::StringSeq groups;
        const auto ends = sta->findPathEnds(
            nullptr, nullptr, nullptr, false, sta->scenes(), sta::MinMaxAll::max(),
            max_ends, 1, true, false, -detail::kInf, 0.0f, true, groups, true,
            false, false, false, false, false);
        struct WnsNetInfo {
            float worst_slack = 0.0f;
            unsigned hits = 0;
        };
        std::unordered_map<odb::dbNet*, WnsNetInfo> wns_nets;
        unsigned used_ends = 0;
        for (auto* end : ends) {
            if (used_ends++ >= max_ends) {
                break;
            }
            const float slack = float(end->slack(sta));
            if (!std::isfinite(slack) || slack >= 0.0f) {
                continue;
            }
            sta::PathExpanded expanded(end->path(), sta);
            std::unordered_set<odb::dbNet*> seen_on_path;
            for (size_t i = expanded.startIndex(); i < expanded.size(); ++i) {
                auto* obj = network->staToDb(expanded.path(i)->pin(sta));
                if (!obj || obj->getObjectType() != odb::dbITermObj) {
                    continue;
                }
                auto* iterm = static_cast<odb::dbITerm*>(obj);
                if (iterm->getIoType() != odb::dbIoType::OUTPUT || !iterm->getNet()) {
                    continue;
                }
                auto* net = iterm->getNet();
                if (!seen_on_path.insert(net).second) {
                    continue;
                }
                auto& info = wns_nets[net];
                info.worst_slack = std::min(info.worst_slack, slack);
                ++info.hits;
            }
        }
        const double wns_denom = std::min(double(current_metrics.setup_wns), -1e-12);
        for (const auto& [net, info] : wns_nets) {
            const double slack_ratio =
                std::clamp(double(info.worst_slack) / wns_denom, 0.0, 1.0);
            weights[net] = (1.0 + 0.5 * std::log(1.0 + double(info.hits))) *
                           (0.5 + 0.5 * slack_ratio * slack_ratio);
        }
    } else {
        weights = computeCriticalityWeights(sta, current_metrics.setup_wns);
    }
    if (weights.empty()) {
        return result;
    }

    std::unordered_map<odb::dbNet*, const NetState*> net_to_state;
    net_to_state.reserve(states.size());
    for (const auto& s : states) {
        net_to_state.emplace(s.net, &s);
    }

    detail::LoadDownsizePlanner load_planner(analysis, sta, states, options.common);
    std::unordered_map<odb::dbInst*, SensitivityCandidate> best_by_inst;

    auto recordBest = [&](const SensitivityCandidate& cand) {
        auto [it, inserted] = best_by_inst.try_emplace(cand.inst, cand);
        if (!inserted) {
            if (cand.score > it->second.score ||
                (cand.score == it->second.score &&
                 cand.net_gain > it->second.net_gain) ||
                (cand.score == it->second.score &&
                 cand.net_gain == it->second.net_gain &&
                 cand.added_area < it->second.added_area)) {
                it->second = cand;
            }
        }
    };

    PredictionEpochGuard epoch(analysis);
    const float drive_slack_cutoff =
        current_metrics.setup_wns * options.drive_upsize_slack_fraction;

    for (const auto& state : states) {
        const auto w_it = weights.find(state.net);
        if (w_it == weights.end()) {
            continue;
        }
        const double weight = w_it->second;
        const float out_slack = float(sta->slack(
            network->dbToSta(state.driver), sta::RiseFallBoth::riseFall(),
            sta->scenes(), sta::MinMax::max()));
        if (!std::isfinite(out_slack) || out_slack >= 0.0f) {
            continue;
        }

        auto* driver_inst = state.driver->getInst();
        auto* orig_master = driver_inst->getMaster();
        const CellModel original = analysis.driverModel(state);
        const bool sequential = original.cell && original.cell->hasSequentials();
        const bool allow_clock_input =
            sequential && options.common.allow_sequential_resize;
        const int orig_vt_rank = analysis.vtRank(original.cell);
        const bool has_vt_order = hasVtOrdering(analysis);
        const auto orig_drive = analysis.driveKey(orig_master);

        // 1. Joint (Drive, VT) driver resize (including FFs when enabled).
        // Pass check_load=false so LVT upgrades and upsizes are NOT blocked on
        // nets with pre-existing slew/cap violations before ord-design; batch
        // acceptance still enforces drvNonRegressing when check_drv is true.
        if (options.common.actions.resize && original.cell &&
            !driver_inst->isFixed() && !driver_inst->isDoNotTouch() &&
            !analysis.resizeExcluded(driver_inst) &&
            (!sequential || options.common.allow_sequential_resize) &&
            !original.cell->isClockGate() && !original.cell->isIsolationCell() &&
            !original.cell->isLevelShifter() &&
            !hasProtectedPins(sta, driver_inst, allow_clock_input)) {
            auto replacements = cells.jointResize(state, /*allow_downsize=*/false,
                                                  /*check_load=*/false);
            const double unit_area = std::max(original.area, 1.0);
            for (const auto* cand : replacements) {
                if (isDelayMaster(cand->master)) {
                    continue;
                }
                const int cand_vt_rank = analysis.vtRank(cand->cell);
                if (has_vt_order && cand_vt_rank < orig_vt_rank) {
                    continue; // Never downgrade VT on a negative-slack driver.
                }
                const double added_area = cand->area - original.area;
                const bool same_footprint =
                    cand->master->getWidth() == orig_master->getWidth() &&
                    cand->master->getHeight() == orig_master->getHeight() &&
                    added_area <= 0.0;
                const auto cand_drive = analysis.driveKey(cand->master);
                const bool same_drive =
                    (orig_drive && cand_drive)
                        ? (*orig_drive == *cand_drive)
                        : analysis.isVtSwap(orig_master, cand->master);
                const bool vt_changed =
                    isVtChange(analysis, orig_master, cand->master);
                // True same-drive same-footprint faster-VT swap: zero area
                // growth, zero DreamPlace displacement, and unchanged drive/cap
                // (never confuses CX55 same-area X0P5->X1 drive upsizes with VT!).
                const bool pure_vt_swap =
                    same_footprint && same_drive &&
                    (has_vt_order ? (cand_vt_rank > orig_vt_rank) : vt_changed);

                if (vt_only) {
                    if (!pure_vt_swap) {
                        continue;
                    }
                } else {
                    // When Tier-1 VT already ran, exclude pure same-drive VT
                    // swaps from Drive tiers so they cannot crowd out real
                    // Drive / joint (Drive+VT) upsizes (including same-area
                    // X0P5 -> X1 drive upsizes!).
                    if (pure_vt_swap && options.run_zero_area_vt) {
                        continue;
                    }
                    if (!wns_focus && added_area > 0.0 &&
                        out_slack > drive_slack_cutoff) {
                        // Avoid widening lightly-violating cells that bloat
                        // DreamPlace displacement and GR congestion.
                        continue;
                    }
                    if (options.max_drive_step > 0) {
                        const unsigned step = driveStepDistance(
                            analysis, orig_master, cand->master, replacements);
                        if (step > options.max_drive_step) {
                            continue;
                        }
                    }
                }

                const float net_gain = evaluateTwoStageDelayGain(
                    analysis, sta, state, original, *cand, net_to_state);
                if (!std::isfinite(net_gain) || net_gain <= options.min_improvement) {
                    continue;
                }
                double area_cost = 1.0;
                if (wns_focus) {
                    // Rank WNS critical-path drivers by raw 2-stage delay gain
                    // (only gentle area tie-breaking so large FF/gate gains win).
                    area_cost = 1.0 + 0.1 * (std::max(0.0, added_area) / unit_area);
                } else {
                    area_cost = pure_vt_swap
                                    ? 0.15
                                    : (1.0 + std::max(0.0, added_area) / unit_area);
                }
                const double score = (weight * double(net_gain)) / area_cost;
                recordBest({driver_inst, cand->master, added_area, score, net_gain,
                            out_slack, vt_changed, false});
            }
        }

        // 2. Slack-rich side-load downsize on critical nets (Drive tiers only).
        if (!vt_only && options.common.actions.load_downsize) {
            std::unordered_set<odb::dbObject*> critical_loads;
            for (const auto& load : state.loads) {
                const float l_slack = float(sta->slack(
                    network->dbToSta(load.term), sta::RiseFallBoth::riseFall(),
                    sta->scenes(), sta::MinMax::max()));
                if (std::isfinite(l_slack) &&
                    l_slack < options.side_load_slack_margin) {
                    critical_loads.insert(load.term);
                }
            }
            for (const auto& lc : load_planner.candidates(state, critical_loads)) {
                if (!std::isfinite(lc.driver_gain) ||
                    lc.driver_gain <= options.min_improvement) {
                    continue;
                }
                const double score = (weight * double(lc.driver_gain)) / 0.5;
                recordBest({lc.inst, lc.master, lc.added_area, score, lc.driver_gain,
                            out_slack,
                            analysis.isVtSwap(lc.inst->getMaster(), lc.master), true});
            }
        }
    }

    result.reserve(best_by_inst.size());
    for (auto& [inst, cand] : best_by_inst) {
        result.push_back(std::move(cand));
    }
    std::sort(result.begin(), result.end(),
              [](const SensitivityCandidate& a, const SensitivityCandidate& b) {
                  if (a.score != b.score) {
                      return a.score > b.score;
                  }
                  if (a.slack != b.slack) {
                      return a.slack < b.slack;
                  }
                  if (a.net_gain != b.net_gain) {
                      return a.net_gain > b.net_gain;
                  }
                  if (a.added_area != b.added_area) {
                      return a.added_area < b.added_area;
                  }
                  if (a.inst->getName() != b.inst->getName()) {
                      return a.inst->getName() < b.inst->getName();
                  }
                  return a.master->getName() < b.master->getName();
              });
    // Tier-1 pure zero-area VT sweeps full negative-slack cones (up to 4096);
    // Drive tiers stay bounded by drive_cand_limit (default options.max_candidates).
    const size_t effective_drive_limit =
        drive_cand_limit > 0 ? drive_cand_limit : size_t(options.max_candidates);
    const size_t cand_limit =
        vt_only ? std::max<size_t>(4096, effective_drive_limit)
                : effective_drive_limit;
    if (result.size() > cand_limit) {
        result.resize(cand_limit);
    }
    return result;
}

std::vector<NetState> measurePowerMetrics(DesignAnalysis& analysis, sta::dbSta* sta,
                                          SensitivityPowerMetrics& metrics) {
    auto states = analysis.analyze(metrics.design, true);
    sta->power()->activitiesInvalid();
    sta::PowerResult total, seq, comb, clock, macro, pad;
    sta->power(*sta->scenes().begin(), total, seq, comb, clock, macro, pad);
    metrics.leakage = total.leakage();
    metrics.internal = total.internal();
    metrics.switching = total.switching();
    metrics.total = total.total();
    for (const double value :
         {metrics.leakage, metrics.internal, metrics.switching, metrics.total}) {
        if (!std::isfinite(value) || value < 0.0) {
            throw std::runtime_error("invalid STA power result");
        }
    }
    return states;
}

double queryTotalLeakage(sta::dbSta* sta) {
    sta->power()->activitiesInvalid();
    sta::PowerResult total, seq, comb, clock, macro, pad;
    sta->power(*sta->scenes().begin(), total, seq, comb, clock, macro, pad);
    const double leak = total.leakage();
    if (!std::isfinite(leak) || leak < 0.0) {
        throw std::runtime_error("invalid STA leakage power result");
    }
    return leak;
}

struct PowerSwapCandidate {
    odb::dbInst* inst = nullptr;
    odb::dbMaster* master = nullptr;
    double leakage_saving = 0.0;
    float slack_after = 0.0f;
    double area_delta = 0.0;
    bool is_vt = false;
};

std::vector<PowerSwapCandidate>
buildPowerCandidates(DesignAnalysis& analysis, detail::CellCandidates& cells,
                     sta::dbSta* sta, const std::vector<NetState>& states,
                     const SensitivityPowerOptions& options) {
    std::vector<PowerSwapCandidate> plans;
    if (!options.common.actions.resize) {
        return plans;
    }
    auto* network = sta->getDbNetwork();

    // Group output NetStates by driving instance (handles multi-output FFs Q/QN).
    std::unordered_map<odb::dbInst*, std::vector<const NetState*>> inst_outputs;
    std::vector<odb::dbInst*> inst_order;
    inst_outputs.reserve(states.size());
    for (const auto& s : states) {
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

    PredictionEpochGuard epoch(analysis);
    const bool check_drv = options.common.tolerances.check_drv;
    const float slack_floor = std::max(0.0f, options.slack_margin);

    for (odb::dbInst* inst : inst_order) {
        auto* orig_cell = network->libertyCell(inst);
        if (!orig_cell || inst->isFixed() || inst->isDoNotTouch() ||
            analysis.resizeExcluded(inst) || orig_cell->isClockGate() ||
            orig_cell->isIsolationCell() || orig_cell->isLevelShifter()) {
            continue;
        }
        const bool sequential = orig_cell->hasSequentials();
        if (sequential && !options.common.allow_sequential_resize) {
            continue;
        }
        if (hasProtectedPins(sta, inst,
                             sequential && options.common.allow_sequential_resize)) {
            continue;
        }
        const float old_leakage = rankCellLeakage(orig_cell);
        if (old_leakage <= 0.0f) {
            continue;
        }

        // Check worst output setup slack across ALL connected signal output pins of inst.
        float min_slack = detail::kInf;
        bool has_constrained_output = false;
        for (auto* pin : inst->getITerms()) {
            if (pin->getSigType() != odb::dbSigType::SIGNAL ||
                pin->getIoType() != odb::dbIoType::OUTPUT || !pin->getNet()) {
                continue;
            }
            const float s = float(sta->slack(network->dbToSta(pin),
                                             sta::RiseFallBoth::riseFall(),
                                             sta->scenes(), sta::MinMax::max()));
            if (!std::isfinite(s) || s >= sta::INF) {
                has_constrained_output = false;
                break;
            }
            min_slack = std::min(min_slack, s);
            has_constrained_output = true;
        }
        if (!has_constrained_output || min_slack <= slack_floor) {
            continue;
        }

        const auto& outputs = inst_outputs[inst];
        const NetState& primary = *outputs.front();
        const double orig_area = detail::area(inst->getMaster());
        const float seq_clk_slew =
            sequential ? clockInputSlew(sta, inst, primary.input_slew) : 0.0f;

        // Precompute original predicted delays across all output nets of inst.
        std::vector<float> orig_delays;
        orig_delays.reserve(outputs.size());
        bool orig_valid = true;
        for (const NetState* os : outputs) {
            const CellModel om = analysis.driverModel(*os);
            const float in_slew = sequential ? seq_clk_slew : os->input_slew;
            const float d = analysis.predictedDelay(om, os->capacitance, in_slew);
            if (!std::isfinite(d)) {
                orig_valid = false;
                break;
            }
            orig_delays.push_back(d);
        }
        if (!orig_valid) {
            continue;
        }

        auto replacements =
            cells.jointResize(primary, /*allow_downsize=*/true, check_drv);
        const PowerSwapCandidate* best_ptr = nullptr;
        PowerSwapCandidate best_cand;

        for (const auto* cand : replacements) {
            if (isDelayMaster(cand->master)) {
                continue;
            }
            if (cand->area > orig_area) {
                continue; // Never grow area during power recovery.
            }
            const float new_leakage = rankCellLeakage(cand->cell);
            if (new_leakage < 0.0f || new_leakage >= old_leakage) {
                continue;
            }
            // Check delay impact (and DRV limits when check_drv is enabled) on
            // all output nets of this instance.
            float max_delay_inc = 0.0f;
            bool ok = true;
            for (size_t k = 0; k < outputs.size(); ++k) {
                const NetState* os = outputs[k];
                const char* port_name = os->driver->getMTerm()->getConstName();
                CellModel eval = *cand;
                if (auto* p = cand->cell->findLibertyPort(port_name)) {
                    eval.output = p;
                }
                if (!eval.output) {
                    ok = false;
                    break;
                }
                const float in_slew = sequential ? seq_clk_slew : os->input_slew;
                const auto [d_new, s_new] =
                    analysis.predictedTiming(eval, os->capacitance, in_slew);
                if (!std::isfinite(d_new) || !std::isfinite(s_new)) {
                    ok = false;
                    break;
                }
                if (check_drv) {
                    const float c_lim = portMaxCap(eval, eval.output);
                    const float s_lim =
                        portMaxSlew(eval, eval.output, os->slew_limit);
                    if (os->capacitance > c_lim * (1.0f - options.common.margin) ||
                        s_new > s_lim * (1.0f - options.common.margin)) {
                        ok = false;
                        break;
                    }
                }
                max_delay_inc = std::max(max_delay_inc, std::max(0.0f, d_new - orig_delays[k]));
            }
            if (!ok) {
                continue;
            }
            const float slack_after = min_slack - max_delay_inc;
            if (slack_after <= slack_floor) {
                continue;
            }
            const double saving = double(old_leakage) - double(new_leakage);
            const double area_delta = cand->area - orig_area;
            if (!best_ptr || saving > best_cand.leakage_saving ||
                (saving == best_cand.leakage_saving &&
                 slack_after > best_cand.slack_after) ||
                (saving == best_cand.leakage_saving &&
                 slack_after == best_cand.slack_after &&
                 area_delta < best_cand.area_delta)) {
                best_cand = {inst, cand->master, saving, slack_after, area_delta,
                             analysis.isVtSwap(inst->getMaster(), cand->master)};
                best_ptr = &best_cand;
            }
        }
        if (best_ptr) {
            plans.push_back(best_cand);
        }
    }

    std::sort(plans.begin(), plans.end(),
              [](const PowerSwapCandidate& a, const PowerSwapCandidate& b) {
                  if (a.leakage_saving != b.leakage_saving) {
                      return a.leakage_saving > b.leakage_saving;
                  }
                  if (a.slack_after != b.slack_after) {
                      return a.slack_after > b.slack_after;
                  }
                  if (a.area_delta != b.area_delta) {
                      return a.area_delta < b.area_delta;
                  }
                  if (a.inst->getName() != b.inst->getName()) {
                      return a.inst->getName() < b.inst->getName();
                  }
                  return a.master->getName() < b.master->getName();
              });
    if (plans.size() > options.max_candidates) {
        plans.resize(options.max_candidates);
    }
    return plans;
}

} // namespace

void SensitivitySetupOptions::validate() const {
    common.validate();
    if (run_fwd_fix_slew && fwd_slew_max_passes > 0 && fwd_slew_batch_size == 0) {
        throw std::invalid_argument("fwd_slew_batch_size must be positive");
    }
    if (run_zero_area_vt && vt_max_passes > 0 && vt_batch_size == 0) {
        throw std::invalid_argument("vt_batch_size must be positive");
    }
    if (max_passes > 0 && batch_size == 0) {
        throw std::invalid_argument("batch_size must be positive");
    }
    checkBackoff("batch_backoff", batch_backoff);
    if (!std::isfinite(drive_upsize_slack_fraction) ||
        drive_upsize_slack_fraction < 0.0f || drive_upsize_slack_fraction > 1.0f) {
        throw std::invalid_argument("drive_upsize_slack_fraction must be in [0, 1]");
    }
    if (max_area_growth) {
        checkFiniteNonNegative("max_area_growth", *max_area_growth);
    }
    checkFiniteNonNegative("min_improvement", min_improvement);
    checkFiniteNonNegative("wns_noise_tolerance", wns_noise_tolerance);
    if (!std::isfinite(side_load_slack_margin)) {
        throw std::invalid_argument("side_load_slack_margin must be finite");
    }
}

void SensitivityPowerOptions::validate() const {
    common.validate();
    if (max_passes > 0 && batch_size == 0) {
        throw std::invalid_argument("batch_size must be positive");
    }
    checkBackoff("batch_backoff", batch_backoff);
    checkFiniteNonNegative("slack_margin", slack_margin);
    checkFiniteNonNegative("min_relative_improvement", min_relative_improvement);
    checkFiniteNonNegative("min_absolute_improvement", min_absolute_improvement);
}

SensitivitySetupResult
SensitivitySetupRepairer::run(odb::dbBlock* block, sta::dbSta* sta,
                              const std::function<void()>& refresh,
                              const SensitivitySetupOptions& options,
                              const RepairRuntime& runtime) {
    SensitivitySetupResult result;
    const auto wall_start = std::chrono::steady_clock::now();
    try {
        options.validate();
    } catch (const std::exception& error) {
        result.message = error.what();
        return result;
    }
    if (!block || !sta || !refresh || sta->getDbNetwork()->block() != block ||
        sta->scenes().size() != 1) {
        result.message = "invalid sensitivity setup analysis (one STA scene required)";
        return result;
    }

    DesignAnalysis analysis(block, sta, options.common, runtime.constraints);
    detail::CellCandidates cells(analysis, sta, options.common);
    bool needs_refresh = false;
    unsigned tier1_accepted = 0, tier1_attempted = 0;
    unsigned tier2a_accepted = 0, tier2a_attempted = 0;
    unsigned tier2b_accepted = 0, tier2b_attempted = 0;

    const auto update = [&](bool restoring) {
        PhaseTimer timer{result.refresh_ms};
        ++result.refreshes;
        if (restoring) {
            ++result.rollback_refreshes;
        }
        refresh();
        needs_refresh = false;
    };
    const auto inspect = [&](DesignMetrics& metrics) {
        PhaseTimer timer{result.measure_ms};
        return analysis.analyze(metrics, true);
    };

    try {
        auto states = inspect(result.before);
        result.after = result.before;
        const double area_limit =
            options.max_area_growth
                ? result.before.area * (1.0 + *options.max_area_growth)
                : std::numeric_limits<double>::infinity();

        // Phase A: Forward levelized slew/cap repair via sizing (NO buffers).
        if (options.run_fwd_fix_slew && options.fwd_slew_max_passes > 0) {
            runFwdFixSlewPhase(block, sta, analysis, cells, states, area_limit, options,
                               update, inspect, needs_refresh, result);
        }

        // Scale drive upsize cap and Tier-2A endpoint coverage proportionally
        // on large designs (>25k movable insts) while leaving <=10k designs unchanged.
        unsigned movable_insts = 0;
        for (auto* inst : block->getInsts()) {
            if (!inst->isFixed() && !inst->isDoNotTouch() &&
                !analysis.resizeExcluded(inst)) {
                ++movable_insts;
            }
        }
        std::optional<unsigned> effective_max_drive_upsizes =
            options.max_drive_upsizes;
        if (effective_max_drive_upsizes && *effective_max_drive_upsizes > 0) {
            const unsigned scaled = std::min(
                2500u, static_cast<unsigned>(double(movable_insts) * 0.04));
            effective_max_drive_upsizes =
                std::max(*effective_max_drive_upsizes, scaled);
        }
        const bool large_design = movable_insts > 25000u;
        const unsigned wns_path_ends = large_design ? 256u : 128u;
        const size_t drive_cand_limit =
            large_design ? std::max<size_t>(512, options.max_candidates)
                         : size_t(options.max_candidates);

        // Phase B: Two-tier sensitivity-guided timing sizing in waves with exact
        // OpenSTA incremental timing and bisection backoff (NO per-trial legalize).
        // Tier 1: Zero-area same-footprint faster-VT wave FIRST (dedicated budget).
        // Tier 2: Targeted Drive / joint (Drive+VT) upsizing + side-load downsize.
        unsigned used_drive_upsizes = 0;

        const auto runTier = [&](unsigned tier_max_passes, unsigned tier_batch_size,
                                 std::optional<unsigned> tier_max_trials,
                                 unsigned tier_max_single_rejections,
                                 unsigned tier_max_halvings,
                                 SensitivityTierMode tier_mode,
                                 unsigned& tier_accepted,
                                 unsigned& tier_attempted) -> bool {
            const bool vt_only = (tier_mode == SensitivityTierMode::ZeroAreaVt);
            const auto tier_trials_available = [&]() {
                return !tier_max_trials || tier_attempted < *tier_max_trials;
            };
            // Persist single-candidate failures across passes of this tier so
            // poisonous instances never re-trigger wave rejections pass after pass.
            std::unordered_set<odb::dbInst*> failed_single_insts;

            for (unsigned pass = 0; pass < tier_max_passes &&
                                    result.after.setup_wns < 0.0f &&
                                    tier_trials_available();
                 ++pass) {
                std::vector<SensitivityCandidate> plans;
                {
                    PhaseTimer timer{result.candidate_ms};
                    plans = buildSensitivityCandidates(
                        analysis, cells, sta, states, result.after, options,
                        tier_mode, wns_path_ends, drive_cand_limit);
                }
                if (!failed_single_insts.empty()) {
                    std::erase_if(plans, [&](const SensitivityCandidate& c) {
                        return failed_single_insts.contains(c.inst);
                    });
                }
                if (plans.empty()) {
                    break;
                }

                std::set<std::vector<size_t>> rejected_edits;
                std::vector<std::pair<size_t, size_t>> worklist;
                const size_t initial_end =
                    std::min(size_t(tier_batch_size), plans.size());
                worklist.emplace_back(0, initial_end);
                size_t next_chunk = initial_end;
                unsigned chunks_tried = 1;
                constexpr unsigned kMaxChunksPerPass = 4;
                size_t next_single_probe = 0;
                unsigned halving_rejections = 0;
                unsigned single_rejections = 0;
                bool accepted = false;

                while (tier_trials_available() &&
                       (tier_max_single_rejections == 0 ||
                        single_rejections < tier_max_single_rejections)) {
                    if (worklist.empty()) {
                        if (next_chunk < plans.size() &&
                            chunks_tried < kMaxChunksPerPass) {
                            const size_t chunk_end = std::min(
                                next_chunk + size_t(tier_batch_size), plans.size());
                            worklist.emplace_back(next_chunk, chunk_end);
                            next_chunk = chunk_end;
                            ++chunks_tried;
                        } else if (next_single_probe < plans.size()) {
                            worklist.emplace_back(next_single_probe,
                                                  next_single_probe + 1);
                            ++next_single_probe;
                        } else {
                            break;
                        }
                    }

                    const auto [lo, hi] = worklist.back();
                    worklist.pop_back();
                    if (lo >= hi || hi > plans.size()) {
                        continue;
                    }

                    std::vector<size_t> selected;
                    std::unordered_set<odb::dbInst*> touched;
                    double planned_area = 0.0;
                    unsigned planned_drive_upsizes = 0;
                    for (size_t i = lo; i < hi; ++i) {
                        const auto& plan = plans[i];
                        const bool is_drive_upsize =
                            !vt_only && plan.added_area > 0.0;
                        if (failed_single_insts.contains(plan.inst) ||
                            touched.contains(plan.inst) ||
                            result.after.area + planned_area + plan.added_area >
                                area_limit) {
                            continue;
                        }
                        if (is_drive_upsize && effective_max_drive_upsizes &&
                            used_drive_upsizes + planned_drive_upsizes >=
                                *effective_max_drive_upsizes) {
                            continue;
                        }
                        selected.push_back(i);
                        touched.insert(plan.inst);
                        planned_area += plan.added_area;
                        planned_drive_upsizes += is_drive_upsize;
                    }
                    if (selected.empty() || rejected_edits.contains(selected)) {
                        continue;
                    }

                    EcoTransaction transaction(block);
                    unsigned resized = 0, downsized = 0, vt_swaps = 0,
                             drive_upsizes = 0;
                    double actual_added_area = 0.0;
                    try {
                        for (const size_t i : selected) {
                            const auto& plan = plans[i];
                            auto* old_master = plan.inst->getMaster();
                            if (!replaceCell({plan.inst, plan.master})) {
                                continue;
                            }
                            const double delta_a =
                                detail::area(plan.master) - detail::area(old_master);
                            actual_added_area += delta_a;
                            ++resized;
                            downsized += plan.is_load_downsize;
                            vt_swaps += plan.is_vt;
                            drive_upsizes += (delta_a > 0.0);
                        }
                        if (resized == 0) {
                            transaction.rollback();
                            continue;
                        }

                        ++result.attempted_batches;
                        ++tier_attempted;
                        update(false);

                        // Fast OpenSTA timing precheck before full net scan.
                        const auto quick = queryQuickTiming(sta);
                        const double new_area = result.after.area + actual_added_area;
                        bool batch_ok =
                            new_area <= area_limit &&
                            quickSetupImproved(result.after, quick,
                                               options.min_improvement,
                                               options.wns_noise_tolerance,
                                               options.common.tolerances);

                        DesignMetrics after;
                        std::vector<NetState> next_states;
                        if (batch_ok) {
                            next_states = inspect(after);
                            batch_ok =
                                after.area <= area_limit &&
                                detail::drvNonRegressing(result.after, after,
                                                         options.common.tolerances) &&
                                setupWaveImproved(
                                    result.after.setup_wns, result.after.setup_tns,
                                    result.after.hold_wns, result.after.hold_tns,
                                    after.setup_wns, after.setup_tns, after.hold_wns,
                                    after.hold_tns, options.min_improvement,
                                    options.wns_noise_tolerance,
                                    options.common.tolerances);
                        }

                        if (batch_ok) {
                            transaction.commit();
                            ++result.accepted_batches;
                            ++tier_accepted;
                            result.resized_cells += resized;
                            result.downsized_loads += downsized;
                            result.vt_swaps += vt_swaps;
                            used_drive_upsizes += drive_upsizes;
                            result.after = after;
                            states = std::move(next_states);
                            accepted = true;
                            break;
                        }

                        transaction.rollback();
                        needs_refresh = true;
                        rejected_edits.insert(selected);
                        ++result.rejected_batches;

                        if (hi - lo > 1) {
                            if (halving_rejections < tier_max_halvings) {
                                ++halving_rejections;
                                const size_t mid = lo + (hi - lo) / 2;
                                // Push [lo, mid) first, then [mid, hi) so the
                                // second half is tried immediately — skipping
                                // poisonous top-prefix candidates without aborting.
                                worklist.emplace_back(lo, mid);
                                worklist.emplace_back(mid, hi);
                            }
                        } else {
                            ++single_rejections;
                            if (selected.size() == 1) {
                                failed_single_insts.insert(plans[selected[0]].inst);
                            }
                        }
                    } catch (const std::exception& error) {
                        result.message = error.what();
                        if (transaction.active()) {
                            transaction.rollback();
                            try {
                                update(true);
                                states = inspect(result.after);
                            } catch (const std::exception& restore_error) {
                                result.message +=
                                    std::string("; timing refresh after rollback failed: ") +
                                    restore_error.what();
                            }
                        }
                        return false;
                    }
                }
                if (!accepted) {
                    break;
                }
            }
            return true;
        };

        const bool allow_drive_trials =
            options.run_timing_tiers && (!options.max_trials || *options.max_trials > 0);
        if (options.run_timing_tiers && options.max_passes > 0 &&
            options.run_zero_area_vt && options.vt_max_passes > 0 &&
            options.vt_max_trials > 0 &&
            (hasVtOrdering(analysis) || !options.common.vt_suffixes.empty())) {
            const unsigned vt_budget = options.vt_max_trials;
            if (!runTier(options.vt_max_passes, options.vt_batch_size, vt_budget,
                         options.vt_max_rejections_per_pass, /*tier_max_halvings=*/6,
                         SensitivityTierMode::ZeroAreaVt, tier1_accepted,
                         tier1_attempted)) {
                result.elapsed_ms = std::chrono::duration<double, std::milli>(
                                        std::chrono::steady_clock::now() - wall_start)
                                        .count();
                return result;
            }
        }
        // Tier 2A: WNS-path Drive Focus — directly upsizes critical FFs and
        // X0P5/X1 gates across the worst violating endpoints ranked by raw
        // 2-stage delay gain (not diluted by VT-only area weights).
        if (allow_drive_trials && options.max_passes > 0 &&
            result.after.setup_wns < 0.0f) {
            const unsigned wns_passes = std::min(options.max_passes, 10u);
            const unsigned wns_batch =
                large_design ? std::min(options.batch_size, 32u)
                             : std::min(options.batch_size, 16u);
            const std::optional<unsigned> wns_budget =
                options.max_trials ? std::optional<unsigned>(
                                         std::min(*options.max_trials, 48u))
                                   : std::optional<unsigned>(48u);
            if (!runTier(wns_passes, wns_batch, wns_budget,
                         std::min(options.max_rejections_per_pass, 10u),
                         /*tier_max_halvings=*/6, SensitivityTierMode::WnsPathDrive,
                         tier2a_accepted, tier2a_attempted)) {
                result.elapsed_ms = std::chrono::duration<double, std::milli>(
                                        std::chrono::steady_clock::now() - wall_start)
                                        .count();
                return result;
            }
        }
        // Tier 2B: Targeted sensitivity-guided Drive / joint (Drive+VT) upsizing
        // + side-load downsize across remaining critical cones.
        if (allow_drive_trials && options.max_passes > 0 &&
            result.after.setup_wns < 0.0f) {
            std::optional<unsigned> t2b_budget = options.max_trials;
            if (t2b_budget) {
                t2b_budget = (*t2b_budget > tier2a_attempted)
                                 ? (*t2b_budget - tier2a_attempted)
                                 : 0u;
            }
            const unsigned t2b_batch =
                large_design ? std::max(options.batch_size, 96u) : options.batch_size;
            if (!t2b_budget || *t2b_budget > 0) {
                if (!runTier(options.max_passes, t2b_batch, t2b_budget,
                             options.max_rejections_per_pass,
                             /*tier_max_halvings=*/10,
                             SensitivityTierMode::GeneralDrive, tier2b_accepted,
                             tier2b_attempted)) {
                    result.elapsed_ms =
                        std::chrono::duration<double, std::milli>(
                            std::chrono::steady_clock::now() - wall_start)
                            .count();
                    return result;
                }
            }
        }

        // Restore current timing if the final wave was rejected.
        if (needs_refresh) {
            update(true);
            states = inspect(result.after);
        }

        // One final DreamPlace legalization + refresh at the end of the stage,
        // committed unconditionally (no whole-stage rollback).
        const unsigned total_edits =
            result.fwd_slew_resized + result.resized_cells;
        if (options.final_legalize && runtime.prepare && total_edits > 0) {
            {
                PhaseTimer timer{result.final_prepare_ms};
                runtime.prepare();
            }
            update(false);
            states = inspect(result.after);
            result.final_legalized = true;
        }

        result.ok = true;
        result.converged = result.after.setup_wns >= 0.0f;
        result.message = result.converged
                             ? "sensitivity setup timing met"
                             : "sensitivity setup sizing finished";
    } catch (const std::exception& error) {
        result.message = error.what();
        result.ok = false;
    }

    result.elapsed_ms = std::chrono::duration<double, std::milli>(
                            std::chrono::steady_clock::now() - wall_start)
                            .count();
    spdlog::debug(
        "SensitivitySetup: fwd_slew={} resized={} downsized={} vt={} "
        "batches={}/{} (t1_vt={}/{} t2a_wns={}/{} t2b_drv={}/{}) "
        "WNS={:.4f}->{:.4f}ns TNS={:.4f}->{:.4f}ns "
        "(total={:.1f}ms fwd={:.1f}ms cand={:.1f}ms ref={:.1f}ms meas={:.1f}ms "
        "prep={:.1f}ms)",
        result.fwd_slew_resized, result.resized_cells,
        result.fwd_slew_downsized_loads + result.downsized_loads,
        result.fwd_slew_vt_swaps + result.vt_swaps, result.accepted_batches,
        result.attempted_batches, tier1_accepted, tier1_attempted, tier2a_accepted,
        tier2a_attempted, tier2b_accepted, tier2b_attempted,
        double(result.before.setup_wns) * 1e9, double(result.after.setup_wns) * 1e9,
        double(result.before.setup_tns) * 1e9, double(result.after.setup_tns) * 1e9,
        result.elapsed_ms, result.fwd_slew_ms, result.candidate_ms, result.refresh_ms,
        result.measure_ms, result.final_prepare_ms);
    return result;
}

SensitivityPowerResult
SensitivityPowerRepairer::run(odb::dbBlock* block, sta::dbSta* sta,
                              const std::function<void()>& refresh,
                              const SensitivityPowerOptions& options,
                              const RepairRuntime& runtime) {
    SensitivityPowerResult result;
    const auto wall_start = std::chrono::steady_clock::now();
    try {
        options.validate();
    } catch (const std::exception& error) {
        result.message = error.what();
        return result;
    }
    if (!block || !sta || !refresh || sta->getDbNetwork()->block() != block ||
        sta->scenes().size() != 1) {
        result.message = "invalid sensitivity power analysis (one STA scene required)";
        return result;
    }

    DesignAnalysis analysis(block, sta, options.common, runtime.constraints);
    detail::CellCandidates cells(analysis, sta, options.common);
    bool needs_refresh = false;

    const auto update = [&](bool restoring) {
        ++result.refreshes;
        if (restoring) {
            ++result.rollback_refreshes;
        }
        refresh();
        needs_refresh = false;
    };

    try {
        auto states = measurePowerMetrics(analysis, sta, result.before);
        result.after = result.before;
        const auto trials_available = [&]() {
            return !options.max_trials || result.attempted_batches < *options.max_trials;
        };

        for (unsigned pass = 0; pass < options.max_passes && trials_available();
             ++pass) {
            const auto plans =
                buildPowerCandidates(analysis, cells, sta, states, options);
            if (plans.empty()) {
                break;
            }

            std::set<std::vector<size_t>> rejected;
            size_t cursor = 0;
            size_t width = std::min(size_t(options.batch_size), plans.size());
            unsigned pass_rejections = 0;
            bool accepted = false;

            const auto backoff = [&]() {
                if (width > 1) {
                    width = std::min(
                        width - 1,
                        std::max<size_t>(1, size_t(std::floor(width * options.batch_backoff))));
                } else {
                    ++cursor;
                    width = 1;
                }
            };

            while (cursor < plans.size() && trials_available() &&
                   (options.max_rejections_per_pass == 0 ||
                    pass_rejections < options.max_rejections_per_pass)) {
                std::vector<size_t> selected;
                std::unordered_set<odb::dbInst*> touched;
                for (size_t i = cursor; i < std::min(cursor + width, plans.size());
                     ++i) {
                    if (touched.insert(plans[i].inst).second) {
                        selected.push_back(i);
                    }
                }
                if (selected.empty()) {
                    cursor += width;
                    width = std::min(width, plans.size() - cursor);
                    continue;
                }
                if (rejected.contains(selected)) {
                    backoff();
                    continue;
                }

                EcoTransaction transaction(block);
                unsigned downsizes = 0, vt_swaps = 0;
                double area_delta = 0.0;
                try {
                    for (const size_t i : selected) {
                        const auto& plan = plans[i];
                        auto* old_master = plan.inst->getMaster();
                        if (!replaceCell({plan.inst, plan.master})) {
                            continue;
                        }
                        area_delta +=
                            detail::area(plan.master) - detail::area(old_master);
                        if (plan.is_vt) {
                            ++vt_swaps;
                        } else {
                            ++downsizes;
                        }
                    }
                    if (downsizes + vt_swaps == 0) {
                        transaction.rollback();
                        cursor += width;
                        width = std::min(width, plans.size() - cursor);
                        continue;
                    }

                    ++result.attempted_batches;
                    update(false);

                    // Strict ZERO Setup WNS/TNS regression check first (microseconds).
                    const auto quick = queryQuickTiming(sta);
                    const auto& tol = options.common.tolerances;
                    const bool setup_zero_regression =
                        quick.setup_wns >= result.after.design.setup_wns &&
                        quick.setup_tns >= result.after.design.setup_tns;
                    const bool hold_ok =
                        !tol.check_hold ||
                        (quick.hold_wns + tol.wns_absolute >=
                             result.after.design.hold_wns &&
                         quick.hold_tns +
                                 detail::tnsTolerance(result.after.design.hold_tns, tol) >=
                             result.after.design.hold_tns);
                    const double min_leak_drop =
                        std::max(options.min_absolute_improvement,
                                 result.after.leakage * options.min_relative_improvement);

                    bool batch_ok = setup_zero_regression && hold_ok &&
                                    (result.after.design.area + area_delta <=
                                     result.after.design.area);
                    if (batch_ok) {
                        const double leak_after = queryTotalLeakage(sta);
                        batch_ok = leak_after < result.after.leakage - min_leak_drop;
                    }

                    SensitivityPowerMetrics after;
                    std::vector<NetState> next_states;
                    if (batch_ok) {
                        next_states = measurePowerMetrics(analysis, sta, after);
                        batch_ok =
                            after.leakage < result.after.leakage - min_leak_drop &&
                            after.design.area <= result.after.design.area &&
                            after.design.setup_wns >= result.after.design.setup_wns &&
                            after.design.setup_tns >= result.after.design.setup_tns &&
                            (!tol.check_hold ||
                             (after.design.hold_wns + tol.wns_absolute >=
                                  result.after.design.hold_wns &&
                              after.design.hold_tns +
                                      detail::tnsTolerance(result.after.design.hold_tns,
                                                           tol) >=
                                  result.after.design.hold_tns)) &&
                            detail::drvNonRegressing(result.after.design, after.design,
                                                     tol);
                    }

                    if (batch_ok) {
                        transaction.commit();
                        result.after = after;
                        states = std::move(next_states);
                        ++result.accepted_batches;
                        result.downsized_cells += downsizes;
                        result.vt_swaps += vt_swaps;
                        accepted = true;
                        break;
                    }

                    transaction.rollback();
                    needs_refresh = true;
                    rejected.insert(selected);
                    ++result.rejected_batches;
                    ++pass_rejections;
                    backoff();
                } catch (const std::exception& error) {
                    result.message = error.what();
                    if (transaction.active()) {
                        transaction.rollback();
                        try {
                            update(true);
                            states = measurePowerMetrics(analysis, sta, result.after);
                        } catch (const std::exception& restore_error) {
                            result.message +=
                                std::string("; rollback refresh failed: ") +
                                restore_error.what();
                        }
                    }
                    result.elapsed_ms =
                        std::chrono::duration<double, std::milli>(
                            std::chrono::steady_clock::now() - wall_start)
                            .count();
                    return result;
                }
            }
            if (!accepted) {
                break;
            }
        }

        if (needs_refresh) {
            update(true);
            states = measurePowerMetrics(analysis, sta, result.after);
        }

        if (options.final_legalize && runtime.prepare &&
            (result.downsized_cells + result.vt_swaps > 0)) {
            runtime.prepare();
            update(false);
            states = measurePowerMetrics(analysis, sta, result.after);
            result.final_legalized = true;
        }

        result.ok = true;
        result.message =
            (result.downsized_cells + result.vt_swaps > 0)
                ? "sensitivity power recovery reduced leakage without setup regression"
                : "no further leakage reduction candidate without setup regression";
    } catch (const std::exception& error) {
        result.message = error.what();
        result.ok = false;
    }

    result.elapsed_ms = std::chrono::duration<double, std::milli>(
                            std::chrono::steady_clock::now() - wall_start)
                            .count();
    spdlog::debug("SensitivityPower: downsized={} vt={} batches={}/{} leakage {:.4e} "
                  "-> {:.4e}W WNS={:.4f}->{:.4f}ns ({:.1f}ms)",
                  result.downsized_cells, result.vt_swaps, result.accepted_batches,
                  result.attempted_batches, result.before.leakage, result.after.leakage,
                  double(result.before.design.setup_wns) * 1e9,
                  double(result.after.design.setup_wns) * 1e9, result.elapsed_ms);
    return result;
}

namespace detail {

std::vector<DriverSizingMove> probeDriverSizingMoves(
    DesignAnalysis& analysis, CellCandidates& cells,
    LoadDownsizePlanner* load_planner, sta::dbSta* sta, const NetState& state,
    const std::unordered_map<odb::dbNet*, const NetState*>& net_to_state,
    const std::unordered_map<odb::dbInst*, const NetState*>& driven_by_inst,
    const RepairCommonOptions& common, float side_load_slack_margin,
    unsigned max_drive_step, bool zero_displacement_only,
    bool require_load_check) {
    std::vector<DriverSizingMove> out;
    if (!state.driver) {
        return out;
    }
    auto* network = sta->getDbNetwork();
    auto* driver_inst = state.driver->getInst();
    auto* orig_master = driver_inst->getMaster();
    const CellModel original = analysis.driverModel(state);
    if (!original.cell || !original.output) {
        return out;
    }
    const bool sequential = original.cell->hasSequentials();
    const bool allow_clock_input = sequential && common.allow_sequential_resize;
    const int orig_vt_rank = analysis.vtRank(original.cell);
    const bool has_vt_order = hasVtOrdering(analysis);
    const auto orig_drive = analysis.driveKey(orig_master);
    const double orig_leak = DesignAnalysis::cellLeakage(original.cell);

    // Identify the actual critical input pin & real pin slew on driver_inst so
    // output-slew delta & downstream slew bonus use the true active arc!
    const char* crit_in_name = nullptr;
    sta::LibertyPort* orig_crit_in_port = nullptr;
    float base_in_slew =
        sequential ? clockInputSlew(sta, driver_inst, state.input_slew)
                   : state.input_slew;
    if (!sequential) {
        float worst_in_s = detail::kInf;
        for (auto* pin : driver_inst->getITerms()) {
            if (pin->getIoType() != odb::dbIoType::INPUT ||
                pin->getSigType().isSupply() || !pin->getNet()) {
                continue;
            }
            auto* sp = network->dbToSta(pin);
            const float islk = float(sta->slack(
                sp, sta::RiseFallBoth::riseFall(), sta->scenes(),
                sta::MinMax::max()));
            if (std::isfinite(islk) && islk < worst_in_s) {
                worst_in_s = islk;
                crit_in_name = pin->getMTerm()->getConstName();
                orig_crit_in_port = network->libertyPort(sp);
                if (sta->graph()) {
                    if (auto* v = sta->graph()->pinLoadVertex(sp)) {
                        const float s = float(sta->slew(
                            v, sta::RiseFallBoth::riseFall(), sta->scenes(),
                            sta::MinMax::max()));
                        if (std::isfinite(s) && s > 0.0f) {
                            base_in_slew = s;
                        }
                    }
                }
            }
        }
    }
    CellModel orig_slew_model = original;
    if (!sequential && orig_crit_in_port) {
        orig_slew_model.input = orig_crit_in_port;
    }
    const float orig_out_slew =
        analysis.predictedSlew(orig_slew_model, state.capacitance, base_in_slew);

    // Identify critical combinational or sequential load response for downstream
    // slew bonus (pinning the exact driven input port & verifying criticality).
    const NetState* crit_load_next_state = nullptr;
    odb::dbITerm* crit_comb_load_iterm = nullptr;
    float crit_comb_old_slew = 0.0f;
    odb::dbITerm* crit_seq_load_iterm = nullptr;
    float crit_seq_old_slew = 0.0f;
    CellModel crit_load_model{};
    DesignAnalysis::DelayPrediction crit_load_pred;
    float crit_load_before_d = 0.0f;
    float worst_load_slack = kInf;
    std::unordered_set<odb::dbObject*> critical_loads;
    for (const auto& load : state.loads) {
        const float l_slack = float(sta->slack(
            network->dbToSta(load.term), sta::RiseFallBoth::riseFall(),
            sta->scenes(), sta::MinMax::max()));
        if (std::isfinite(l_slack) && l_slack < side_load_slack_margin) {
            critical_loads.insert(load.term);
        }
        if (std::isfinite(l_slack) && l_slack < worst_load_slack &&
            load.term->getObjectType() == odb::dbITermObj) {
            auto* sink_iterm = static_cast<odb::dbITerm*>(load.term);
            auto* sink_inst = sink_iterm->getInst();
            auto* sink_cell = network->libertyCell(sink_inst);
            if (!sink_cell || !sink_cell->hasSequentials()) {
                const auto nit = driven_by_inst.find(sink_inst);
                if (nit != driven_by_inst.end() && nit->second) {
                    worst_load_slack = l_slack;
                    crit_load_next_state = nit->second;
                    crit_comb_load_iterm = sink_iterm;
                    crit_seq_load_iterm = nullptr;
                }
            } else if (auto* lv = sta->graph()
                                      ? sta->graph()->pinLoadVertex(
                                            network->dbToSta(sink_iterm))
                                      : nullptr) {
                worst_load_slack = l_slack;
                crit_load_next_state = nullptr;
                crit_comb_load_iterm = nullptr;
                crit_seq_load_iterm = sink_iterm;
                crit_seq_old_slew = float(sta->slew(
                    lv, sta::RiseFallBoth::riseFall(), sta->scenes(),
                    sta::MinMax::max()));
            }
        }
    }
    if (crit_load_next_state && crit_comb_load_iterm &&
        crit_load_next_state->driver) {
        const float next_out_slack = float(sta->slack(
            network->dbToSta(crit_load_next_state->driver),
            sta::RiseFallBoth::riseFall(), sta->scenes(), sta::MinMax::max()));
        // Only credit downstream slew bonus when our pin actually lies on
        // (within 15ps of) the next gate's critical path!
        const bool controls_next =
            std::isfinite(next_out_slack) &&
            worst_load_slack <= next_out_slack + 15e-12f;
        crit_load_model = analysis.driverModel(*crit_load_next_state);
        if (controls_next && crit_load_model.cell && crit_load_model.output) {
            if (auto* lp = crit_load_model.cell->findLibertyPort(
                    crit_comb_load_iterm->getMTerm()->getConstName())) {
                crit_load_model.input = lp;
            }
            crit_comb_old_slew = crit_load_next_state->input_slew;
            if (sta->graph()) {
                if (auto* lv = sta->graph()->pinLoadVertex(
                        network->dbToSta(crit_comb_load_iterm))) {
                    const float s = float(sta->slew(
                        lv, sta::RiseFallBoth::riseFall(), sta->scenes(),
                        sta::MinMax::max()));
                    if (std::isfinite(s) && s > 0.0f) {
                        crit_comb_old_slew = s;
                    }
                }
            }
            crit_load_pred = analysis.prepareDelayPrediction(
                crit_load_model, crit_load_next_state->capacitance);
            crit_load_before_d = crit_load_pred(crit_comb_old_slew);
        } else {
            crit_load_next_state = nullptr;
        }
    }

    auto downstreamSlewBonus = [&](float new_out_slew) -> double {
        if (!std::isfinite(orig_out_slew) || !std::isfinite(new_out_slew)) {
            return 0.0;
        }
        if (crit_load_next_state && std::isfinite(crit_load_before_d)) {
            const float new_in = std::max(
                0.0f, crit_comb_old_slew + new_out_slew - orig_out_slew);
            const float after_d = crit_load_pred(new_in);
            if (!std::isfinite(after_d)) {
                return 0.0;
            }
            return double(crit_load_before_d - after_d);
        }
        if (crit_seq_load_iterm && std::isfinite(crit_seq_old_slew)) {
            auto* port =
                network->libertyPort(network->dbToSta(crit_seq_load_iterm));
            if (!port || !sta->graph()) {
                return 0.0;
            }
            const float new_in =
                std::max(0.0f, crit_seq_old_slew + new_out_slew - orig_out_slew);
            const auto* pvt =
                sta->cmdMode()->sdc()->operatingConditions(sta::MinMax::max());
            float old_chk = -kInf, new_chk = -kInf;
            for (auto* set : port->libertyCell()->timingArcSets()) {
                if (set->to() != port || !set->from() ||
                    (set->role() != sta::TimingRole::setup() &&
                     set->role() != sta::TimingRole::recovery())) {
                    continue;
                }
                auto* clk_it = crit_seq_load_iterm->getInst()->findITerm(
                    set->from()->name().c_str());
                if (!clk_it) {
                    continue;
                }
                auto* clk_v =
                    sta->graph()->pinLoadVertex(network->dbToSta(clk_it));
                if (!clk_v) {
                    continue;
                }
                const float clk_slew = float(sta->slew(
                    clk_v, sta::RiseFallBoth::riseFall(), sta->scenes(),
                    sta::MinMax::max()));
                for (auto* arc : set->arcs()) {
                    auto* model =
                        arc->checkModel(sta->cmdScene(), sta::MinMax::max());
                    if (!model) {
                        continue;
                    }
                    old_chk = std::max(
                        old_chk, float(model->checkDelay(
                                     pvt, clk_slew, crit_seq_old_slew, 0,
                                     sta::MinMax::max(), sta->pocvMode())));
                    new_chk = std::max(
                        new_chk, float(model->checkDelay(
                                     pvt, clk_slew, new_in, 0,
                                     sta::MinMax::max(), sta->pocvMode())));
                }
            }
            if (std::isfinite(old_chk) && std::isfinite(new_chk)) {
                return double(old_chk - new_chk);
            }
        }
        return 0.0;
    };

    // 1. ZeroAreaVt & DriverResize on driver_inst.
    if (common.actions.resize && !driver_inst->isFixed() &&
        !driver_inst->isDoNotTouch() && !analysis.resizeExcluded(driver_inst) &&
        (!sequential || common.allow_sequential_resize) &&
        !original.cell->isClockGate() && !original.cell->isIsolationCell() &&
        !original.cell->isLevelShifter() &&
        !hasProtectedPins(sta, driver_inst, allow_clock_input)) {
        auto replacements = cells.jointResize(state, /*allow_downsize=*/false,
                                              /*check_load=*/require_load_check);
        const char* out_port_name = state.driver->getMTerm()->getConstName();
        for (const auto* cand : replacements) {
            if (isDelayMaster(cand->master)) {
                continue;
            }
            const int cand_vt_rank = analysis.vtRank(cand->cell);
            if (has_vt_order && cand_vt_rank < orig_vt_rank) {
                continue;
            }
            const double added_area = cand->area - original.area;
            const bool same_dims =
                cand->master->getWidth() == orig_master->getWidth() &&
                cand->master->getHeight() == orig_master->getHeight() &&
                cand->master->getSite() == orig_master->getSite() &&
                added_area <= 0.0;
            if (zero_displacement_only && !same_dims) {
                continue;
            }
            const auto cand_drive = analysis.driveKey(cand->master);
            const bool same_drive =
                (orig_drive && cand_drive)
                    ? (*orig_drive == *cand_drive)
                    : analysis.isVtSwap(orig_master, cand->master);
            const bool vt_changed = isVtChange(analysis, orig_master, cand->master);
            const bool pure_vt =
                same_dims && same_drive &&
                (has_vt_order ? (cand_vt_rank > orig_vt_rank) : vt_changed);
            if (!pure_vt && max_drive_step > 0) {
                const unsigned step = driveStepDistance(
                    analysis, orig_master, cand->master, replacements);
                if (step > max_drive_step) {
                    continue;
                }
            }
            const float two_stage_gain = evaluateTwoStageDelayGain(
                analysis, sta, state, original, *cand, net_to_state);
            if (!std::isfinite(two_stage_gain)) {
                continue;
            }
            CellModel cand_eval = *cand;
            cand_eval.input =
                (!sequential && crit_in_name)
                    ? cand->cell->findLibertyPort(crit_in_name)
                    : nullptr;
            if (auto* op = cand->cell->findLibertyPort(out_port_name)) {
                cand_eval.output = op;
            }
            const float cand_out_slew =
                cand_eval.output
                    ? analysis.predictedSlew(cand_eval, state.capacitance,
                                             base_in_slew)
                    : orig_out_slew;
            const double total_gain =
                double(two_stage_gain) + downstreamSlewBonus(cand_out_slew);
            if (total_gain <= 0.0) {
                continue;
            }

            std::unordered_map<odb::dbNet*, float> up_caps;
            for (auto* pin : driver_inst->getITerms()) {
                if (pin->getIoType() != odb::dbIoType::INPUT ||
                    pin->getSigType().isSupply() || !pin->getNet()) {
                    continue;
                }
                auto* old_p = network->libertyPort(network->dbToSta(pin));
                auto* new_p =
                    cand->cell->findLibertyPort(pin->getMTerm()->getConstName());
                if (!old_p || !new_p || (sequential && old_p->isClock())) {
                    continue;
                }
                const float dc = new_p->capacitance(sta::MinMax::max()) -
                                 old_p->capacitance(sta::MinMax::max());
                if (dc > 0.0f) {
                    up_caps[pin->getNet()] += dc;
                }
            }

            DriverSizingMove move;
            move.kind = pure_vt ? SizingOpKind::ZeroAreaVt
                                : SizingOpKind::DriverResize;
            move.inst = driver_inst;
            move.master = cand->master;
            move.active_slack_gain = total_gain;
            move.added_area = added_area;
            move.added_leakage = DesignAnalysis::cellLeakage(cand->cell) - orig_leak;
            move.zero_displacement = same_dims;
            move.is_vt = vt_changed;
            for (const auto& [in_net, dc] : up_caps) {
                move.upstream_cap_deltas.emplace_back(in_net, dc);
            }
            out.push_back(std::move(move));
        }
    }

    // 2. SideLoadDownsize on slack-rich non-critical fanout loads of state.
    //    When side_load_slack_margin >= 0 (prepass / wide-band / TNS / polish),
    //    strictly protect every load with slack < side_load_slack_margin so
    //    downsizing NEVER leaks TNS on negative-slack side paths!
    //    Only when caller explicitly passes side_load_slack_margin < 0 (worst
    //    slack bucket in WNS-focus pass) allow negative-slack headroom trading
    //    (>= 3.33*d_fo4 above WNS) and require >= 0.067*d_fo4 critical-arc gain.
    if (load_planner && common.actions.load_downsize) {
        const TechDesignScale& tscale = analysis.techScale();
        const float d_fo4 = tscale.d_fo4;
        const float noise = tscale.noiseFloor();
        const bool allow_neg_headroom = (side_load_slack_margin < 0.0f);
        float eff_floor = std::max(side_load_slack_margin, 0.50f * d_fo4);
        if (allow_neg_headroom && std::isfinite(worst_load_slack) &&
            worst_load_slack < 0.0f) {
            eff_floor = worst_load_slack + 3.33f * d_fo4;
        }
        std::unordered_set<odb::dbObject*> eff_protected = critical_loads;
        if (allow_neg_headroom) {
            eff_protected.clear();
        }
        for (const auto& load : state.loads) {
            const float l_slack = float(sta->slack(
                network->dbToSta(load.term), sta::RiseFallBoth::riseFall(),
                sta->scenes(), sta::MinMax::max()));
            if (!std::isfinite(l_slack) || l_slack < eff_floor) {
                eff_protected.insert(load.term);
            }
        }
        const auto orig_rf_base = analysis.predictedTimingRf(
            orig_slew_model, state.capacitance, base_in_slew, base_in_slew);
        for (const auto& lc :
             load_planner->candidates(state, eff_protected, eff_floor)) {
            if (!lc.inst || !lc.master || !std::isfinite(lc.driver_gain) ||
                lc.driver_gain <= 0.0f) {
                continue;
            }
            auto* old_m = lc.inst->getMaster();
            const bool zero_disp =
                lc.master->getWidth() <= old_m->getWidth() &&
                lc.master->getHeight() == old_m->getHeight() &&
                lc.master->getSite() == old_m->getSite() &&
                lc.added_area <= 0.0;
            if (zero_displacement_only && !zero_disp) {
                continue;
            }
            const float new_cap =
                std::max(0.0f, state.capacitance - lc.cap_reduction);
            const auto new_rf = analysis.predictedTimingRf(
                orig_slew_model, new_cap, base_in_slew, base_in_slew);
            // Measure conservative critical-arc driver gain across both R/F:
            double crit_arc_gain = double(lc.driver_gain);
            if (orig_rf_base.has_r && new_rf.has_r && orig_rf_base.has_f &&
                new_rf.has_f) {
                crit_arc_gain =
                    std::min(double(orig_rf_base.delay_r - new_rf.delay_r),
                             double(orig_rf_base.delay_f - new_rf.delay_f));
            } else if (orig_rf_base.has_r && new_rf.has_r) {
                crit_arc_gain = double(orig_rf_base.delay_r - new_rf.delay_r);
            } else if (orig_rf_base.has_f && new_rf.has_f) {
                crit_arc_gain = double(orig_rf_base.delay_f - new_rf.delay_f);
            }
            const float new_slew =
                analysis.predictedSlew(orig_slew_model, new_cap, base_in_slew);
            const double total_gain =
                crit_arc_gain + downstreamSlewBonus(new_slew);
            if (total_gain <= 0.5 * double(noise)) {
                continue;
            }
            if (allow_neg_headroom && lc.slack < 0.0f &&
                total_gain < 0.067 * double(d_fo4)) {
                continue;
            }
            auto* old_c = network->libertyCell(lc.inst);
            auto* new_c = network->libertyCell(network->dbToSta(lc.master));
            DriverSizingMove move;
            move.kind = SizingOpKind::SideLoadDownsize;
            move.inst = lc.inst;
            move.master = lc.master;
            move.active_slack_gain = total_gain;
            move.added_area = lc.added_area;
            move.added_leakage =
                DesignAnalysis::cellLeakage(new_c) - DesignAnalysis::cellLeakage(old_c);
            move.zero_displacement = zero_disp;
            move.is_vt = analysis.isVtSwap(old_m, lc.master);
            out.push_back(std::move(move));
        }
    }

    return out;
}

} // namespace detail

} // namespace ecc
