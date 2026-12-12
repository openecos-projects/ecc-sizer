// SPDX-FileCopyrightText: 2026 ICT, CAS
// SPDX-License-Identifier: Apache-2.0
#include "repair/setup_ops.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <set>
#include <sstream>
#include <tuple>
#include <unordered_set>

#include "BufferedNet.hh"
#include "db_sta/dbNetwork.hh"
#include "db_sta/dbSta.hh"
#include "est/EstimateParasitics.h"
#include "odb/db.h"
#include "rsz/Resizer.hh"
#include "sta/ArcDelayCalc.hh"
#include "sta/Delay.hh"
#include "sta/FuncExpr.hh"
#include "sta/Graph.hh"
#include "sta/GraphDelayCalc.hh"
#include "sta/Liberty.hh"
#include "sta/MinMax.hh"
#include "sta/Mode.hh"
#include "sta/Path.hh"
#include "sta/PortDirection.hh"
#include "sta/Scene.hh"
#include "sta/Sdc.hh"
#include "sta/Search.hh"
#include "sta/TimingArc.hh"
#include "sta/TimingModel.hh"
#include "sta/TimingRole.hh"

namespace ecc::setup_ops {

namespace {

using detail::CellCandidates;
using detail::CellModel;
using detail::DesignAnalysis;
using detail::kInf;
using detail::Load;
using detail::NetState;

constexpr std::array<uint64_t, 6> kTruthBasis = {
    0xAAAAAAAAAAAAAAAAULL, 0xCCCCCCCCCCCCCCCCULL, 0xF0F0F0F0F0F0F0F0ULL,
    0xFF00FF00FF00FF00ULL, 0xFFFF0000FFFF0000ULL, 0xFFFFFFFF00000000ULL,
};

bool isDelayMasterName(std::string_view name) {
    return name.find("DLY") != std::string_view::npos ||
           name.find("dly") != std::string_view::npos ||
           name.find("DELAY") != std::string_view::npos ||
           name.find("delay") != std::string_view::npos;
}

uint64_t evalFuncTruth(const sta::FuncExpr* expr,
                       const std::vector<const sta::LibertyPort*>& inputs,
                       const std::array<int, 6>& perm, uint64_t mask,
                       bool& ok) {
    if (!expr || !ok) {
        ok = false;
        return 0;
    }
    switch (expr->op()) {
    case sta::FuncExpr::Op::zero:
        return 0ULL;
    case sta::FuncExpr::Op::one:
        return mask;
    case sta::FuncExpr::Op::port: {
        const auto* p = expr->port();
        for (size_t i = 0; i < inputs.size(); ++i) {
            if (inputs[i] == p) {
                return kTruthBasis[static_cast<size_t>(perm[i])] & mask;
            }
        }
        ok = false;
        return 0;
    }
    case sta::FuncExpr::Op::not_:
        return (~evalFuncTruth(expr->left(), inputs, perm, mask, ok)) & mask;
    case sta::FuncExpr::Op::and_: {
        const uint64_t l = evalFuncTruth(expr->left(), inputs, perm, mask, ok);
        const uint64_t r = evalFuncTruth(expr->right(), inputs, perm, mask, ok);
        return (l & r) & mask;
    }
    case sta::FuncExpr::Op::or_: {
        const uint64_t l = evalFuncTruth(expr->left(), inputs, perm, mask, ok);
        const uint64_t r = evalFuncTruth(expr->right(), inputs, perm, mask, ok);
        return (l | r) & mask;
    }
    case sta::FuncExpr::Op::xor_: {
        const uint64_t l = evalFuncTruth(expr->left(), inputs, perm, mask, ok);
        const uint64_t r = evalFuncTruth(expr->right(), inputs, perm, mask, ok);
        return (l ^ r) & mask;
    }
    }
    ok = false;
    return 0;
}

double manhattanDist(int ax, int ay, int bx, int by) {
    return std::abs(double(ax) - double(bx)) + std::abs(double(ay) - double(by));
}

double effectiveMaxLoads(const NetState& st, unsigned fallback_max) {
    double lim = double(fallback_max) * 0.90;
    if (std::isfinite(st.fanout_ratio) && st.fanout_ratio > 1e-6f &&
        !st.loads.empty()) {
        lim = std::min(lim,
                       0.92 * double(st.loads.size()) / double(st.fanout_ratio));
    }
    return std::max(1.0, lim);
}

float pinMaxSlew(sta::dbSta* sta, odb::dbITerm* iterm, float fallback) {
    if (!sta || !iterm || !sta->graph()) {
        return fallback;
    }
    auto* pin = sta->getDbNetwork()->dbToSta(iterm);
    if (!pin) {
        return fallback;
    }
    auto* v = iterm->getIoType() == odb::dbIoType::OUTPUT
                  ? sta->graph()->pinDrvrVertex(pin)
                  : sta->graph()->pinLoadVertex(pin);
    if (!v) {
        return fallback;
    }
    const float s = float(sta->slew(v, sta::RiseFallBoth::riseFall(),
                                    sta->scenes(), sta::MinMax::max()));
    return (std::isfinite(s) && s > 0.0f) ? s : fallback;
}

float fastVertexMaxSlack(sta::dbSta* sta, sta::Vertex* v) {
    if (!sta || !v) {
        return sta::MinMax::min()->initValue();
    }
    sta::Slack best = sta::MinMax::min()->initValue();
    sta::VertexPathIterator path_iter(v, sta);
    while (path_iter.hasNext()) {
        sta::Path* path = path_iter.next();
        if (path->minMax(sta) != sta::MinMax::max()) {
            continue;
        }
        const sta::Slack ps = path->slack(sta);
        if (sta::delayLess(ps, best, sta)) {
            best = ps;
        }
    }
    return float(best);
}

float fastPinMaxSlack(sta::dbSta* sta, const sta::Pin* pin) {
    if (!sta || !pin) {
        return sta::MinMax::min()->initValue();
    }
    auto* graph = sta->graph();
    if (!graph) {
        return float(sta->slack(pin, sta::RiseFallBoth::riseFall(),
                                sta->scenes(), sta::MinMax::max()));
    }
    sta::Vertex *vertex = nullptr, *bidirect_drvr = nullptr;
    graph->pinVertices(pin, vertex, bidirect_drvr);
    float best = sta::MinMax::min()->initValue();
    if (vertex) {
        best = fastVertexMaxSlack(sta, vertex);
    }
    if (bidirect_drvr) {
        const float s2 = fastVertexMaxSlack(sta, bidirect_drvr);
        if (s2 < best) {
            best = s2;
        }
    }
    return best;
}

float fastVertexMaxArrival(
    sta::dbSta* sta, sta::Vertex* v,
    const sta::RiseFallBoth* rf = sta::RiseFallBoth::riseFall()) {
    if (!sta || !v) {
        return sta::MinMax::max()->initValue();
    }
    sta::Arrival best = sta::MinMax::max()->initValue();
    bool saw_clk = false;
    sta::VertexPathIterator path_iter(v, sta);
    while (path_iter.hasNext()) {
        sta::Path* path = path_iter.next();
        if (path->minMax(sta) != sta::MinMax::max()) {
            continue;
        }
        if (rf != sta::RiseFallBoth::riseFall() &&
            path->transition(sta)->asRiseFallBoth() != rf) {
            continue;
        }
        if (path->isClock(sta)) {
            saw_clk = true;
            break;
        }
        const sta::Arrival& pa = path->arrival();
        if (sta::delayGreater(pa, best, sta::MinMax::max(), sta)) {
            best = pa;
        }
    }
    if (saw_clk) {
        return float(sta->arrival(v, rf, sta->scenes(), sta::MinMax::max()));
    }
    return float(best);
}

float maxSetupOrRecoveryCheck(sta::dbSta* sta, const sta::LibertyCell* cell,
                              const sta::LibertyPort* data_port,
                              odb::dbInst* inst_for_clk, float data_slew) {
    if (!sta || !cell || !data_port || !inst_for_clk || !sta->graph()) {
        return kInf;
    }
    auto* network = sta->getDbNetwork();
    const auto* pvt =
        sta->cmdMode()->sdc()->operatingConditions(sta::MinMax::max());
    float worst = -kInf;
    bool found = false;
    for (auto* set : cell->timingArcSets()) {
        if (set->to() != data_port || !set->from() ||
            (set->role() != sta::TimingRole::setup() &&
             set->role() != sta::TimingRole::recovery())) {
            continue;
        }
        auto* clk_iterm = inst_for_clk->findITerm(set->from()->name().c_str());
        if (!clk_iterm) {
            continue;
        }
        auto* clk_v = sta->graph()->pinLoadVertex(network->dbToSta(clk_iterm));
        if (!clk_v) {
            continue;
        }
        const float clk_slew = float(sta->slew(
            clk_v, sta::RiseFallBoth::riseFall(), sta->scenes(),
            sta::MinMax::max()));
        for (auto* arc : set->arcs()) {
            auto* model = arc->checkModel(sta->cmdScene(), sta::MinMax::max());
            if (!model) {
                continue;
            }
            const float chk = float(model->checkDelay(
                pvt, clk_slew, data_slew, 0.0f, sta::MinMax::max(),
                sta->pocvMode()));
            if (std::isfinite(chk)) {
                worst = std::max(worst, chk);
                found = true;
            }
        }
    }
    return found ? worst : kInf;
}

bool hasHierarchicalPins(odb::dbInst* inst) {
    if (!inst) {
        return true;
    }
    for (auto* it : inst->getITerms()) {
        if (it->getModNet() != nullptr) {
            return true;
        }
    }
    return false;
}

} // namespace

const std::vector<PinSymmetryCache::PinSwapSpec>&
PinSymmetryCache::symmetries(const sta::LibertyCell* cell) {
    static const std::vector<PinSwapSpec> kEmpty;
    if (!cell) {
        return kEmpty;
    }
    if (const auto it = cache_.find(cell); it != cache_.end()) {
        return it->second;
    }
    auto& specs = cache_[cell];
    if (cell->hasSequentials() || cell->isClockGate() ||
        cell->isIsolationCell() || cell->isLevelShifter() ||
        cell->isBuffer() || cell->isInverter()) {
        return specs;
    }

    std::vector<const sta::LibertyPort*> inputs;
    std::vector<const sta::LibertyPort*> outputs;
    sta::LibertyCellPortIterator port_iter(cell);
    while (port_iter.hasNext()) {
        const sta::LibertyPort* port = port_iter.next();
        if (!port || port->isPwrGnd()) {
            continue;
        }
        const auto* dir = port->direction();
        if (!dir) {
            return specs;
        }
        if (dir->isInput()) {
            inputs.push_back(port);
        } else if (dir->isOutput()) {
            if (!port->function() || port->tristateEnable()) {
                return specs;
            }
            outputs.push_back(port);
        } else {
            return specs;
        }
    }
    const size_t n = inputs.size();
    if (n < 2 || n > 6 || outputs.empty()) {
        return specs;
    }

    const uint64_t mask =
        (n == 6) ? ~uint64_t(0) : ((uint64_t(1) << (1u << n)) - 1u);
    std::array<int, 6> id_perm{0, 1, 2, 3, 4, 5};
    std::vector<uint64_t> base_tt;
    base_tt.reserve(outputs.size());
    for (const auto* out_p : outputs) {
        bool ok = true;
        const uint64_t tt =
            evalFuncTruth(out_p->function(), inputs, id_perm, mask, ok);
        if (!ok) {
            specs.clear();
            return specs;
        }
        base_tt.push_back(tt);
    }

    const auto isValidPerm = [&](const std::array<int, 6>& perm) -> bool {
        for (size_t k = 0; k < outputs.size(); ++k) {
            bool ok = true;
            const uint64_t tt =
                evalFuncTruth(outputs[k]->function(), inputs, perm, mask, ok);
            if (!ok || tt != base_tt[k]) {
                return false;
            }
        }
        return true;
    };

    std::array<std::array<bool, 6>, 6> single_sym{};
    for (size_t i = 0; i < n; ++i) {
        for (size_t j = i + 1; j < n; ++j) {
            auto perm = id_perm;
            std::swap(perm[i], perm[j]);
            if (isValidPerm(perm)) {
                single_sym[i][j] = single_sym[j][i] = true;
                PinSwapSpec sp;
                sp.count = 1;
                sp.pairs[0] = {inputs[i], inputs[j]};
                specs.push_back(sp);
            }
        }
    }

    // Check 2-pair group symmetries (e.g. AOI22 / OAI22 / AO22 / OA22 / AOI221):
    if (n >= 4) {
        for (size_t i0 = 0; i0 < n; ++i0) {
            for (size_t i1 = i0 + 1; i1 < n; ++i1) {
                for (size_t j0 = i0 + 1; j0 < n; ++j0) {
                    if (j0 == i1) {
                        continue;
                    }
                    for (size_t j1 = 0; j1 < n; ++j1) {
                        if (j1 == i0 || j1 == i1 || j1 == j0) {
                            continue;
                        }
                        // Avoid duplicate unordered pair-of-pairs when j0 < j1
                        // is handled vs swapped orientation (test both alignments
                        // (i0<->j0, i1<->j1) and (i0<->j1, i1<->j0) via j1 loop!).
                        if (single_sym[i0][j0] && single_sym[i1][j1]) {
                            continue;
                        }
                        auto perm = id_perm;
                        std::swap(perm[i0], perm[j0]);
                        std::swap(perm[i1], perm[j1]);
                        if (isValidPerm(perm)) {
                            PinSwapSpec sp;
                            sp.count = 2;
                            sp.pairs[0] = {inputs[i0], inputs[j0]};
                            sp.pairs[1] = {inputs[i1], inputs[j1]};
                            specs.push_back(sp);
                            if (specs.size() >= 24) {
                                return specs;
                            }
                        }
                    }
                }
            }
        }
    }
    return specs;
}

bool applyPinSwap(sta::dbSta* sta, const PinSwapPlan& plan) {
    if (!sta || !plan.inst || plan.inst->isFixed() || plan.inst->isDoNotTouch() ||
        plan.count == 0 || plan.count > 2) {
        return false;
    }
    auto* db_net = sta->getDbNetwork();
    for (uint8_t k = 0; k < plan.count; ++k) {
        auto [p1, p2] = plan.pin_pairs[k];
        if (!p1 || !p2 || p1 == p2 || p1->getInst() != plan.inst ||
            p2->getInst() != plan.inst) {
            return false;
        }
        auto* n1 = p1->getNet();
        auto* n2 = p2->getNet();
        if (!n1 || !n2 || n1->isDoNotTouch() || n2->isDoNotTouch() ||
            n1->isSpecial() || n2->isSpecial()) {
            return false;
        }
    }
    for (uint8_t k = 0; k < plan.count; ++k) {
        auto [p1, p2] = plan.pin_pairs[k];
        auto* fn1 = p1->getNet();
        auto* mn1 = p1->getModNet();
        auto* fn2 = p2->getNet();
        auto* mn2 = p2->getModNet();
        if (fn1 == fn2 && mn1 == mn2) {
            continue;
        }
        sta::Pin* sp1 = db_net->dbToSta(p1);
        sta::Pin* sp2 = db_net->dbToSta(p2);
        sta->disconnectPin(sp1);
        db_net->connectPin(sp1, db_net->dbToSta(fn2),
                           mn2 ? db_net->dbToSta(mn2) : nullptr, false);
        sta->disconnectPin(sp2);
        db_net->connectPin(sp2, db_net->dbToSta(fn1),
                           mn1 ? db_net->dbToSta(mn1) : nullptr, false);
    }
    return true;
}

std::vector<PinSwapMove> probePinSwapMoves(
    DesignAnalysis& analysis, PinSymmetryCache& sym_cache, sta::dbSta* sta,
    const NetState& state,
    const std::unordered_map<odb::dbNet*, const NetState*>& net_to_state,
    const std::unordered_map<odb::dbInst*, const NetState*>& driven_by_inst) {
    std::vector<PinSwapMove> out;
    if (!state.driver || !sta->graph()) {
        return out;
    }
    auto* inst = state.driver->getInst();
    if (!inst || inst->isFixed() || inst->isDoNotTouch() ||
        analysis.resizeExcluded(inst)) {
        return out;
    }
    auto* network = sta->getDbNetwork();
    const auto* sta_inst = network->dbToSta(inst);
    auto* sdc = sta->cmdMode()->sdc();
    if (sdc->isConstrained(sta_inst)) {
        return out;
    }
    const CellModel orig = analysis.driverModel(state);
    if (!orig.cell || !orig.output || orig.cell->hasSequentials()) {
        return out;
    }
    const auto& specs = sym_cache.symmetries(orig.cell);
    if (specs.empty()) {
        return out;
    }

    const sta::Scene* scene = sta->cmdScene();
    const auto* pvt = sdc->operatingConditions(sta::MinMax::max());
    auto* drvr_sta = network->dbToSta(state.driver);
    auto* drvr_v = sta->graph()->pinDrvrVertex(drvr_sta);
    if (!scene || !drvr_v) {
        return out;
    }
    const float req_y[2] = {
        float(sta->required(drvr_v, sta::RiseFallBoth::rise(), sta->scenes(),
                            sta::MinMax::max())),
        float(sta->required(drvr_v, sta::RiseFallBoth::fall(), sta->scenes(),
                            sta::MinMax::max())),
    };
    const float out_sta_slack = fastPinMaxSlack(sta, drvr_sta);
    const float out_self_cap =
        std::isfinite(orig.output->capacitance()) ? orig.output->capacitance()
                                                  : 0.0f;
    const float eff_out_cap = state.capacitance + out_self_cap;

    // Evaluate exact NLDM delay/slew matrix [from_rf][to_rf] for a port:
    auto evalPortArcs = [&](const sta::LibertyPort* port, const float in_s[2],
                            float d_mat[2][2], float s_mat[2][2]) -> bool {
        bool any = false;
        for (int f = 0; f < 2; ++f) {
            for (int t = 0; t < 2; ++t) {
                d_mat[f][t] = -1.0f;
                s_mat[f][t] = 0.0f;
            }
        }
        for (auto* set : orig.cell->timingArcSets()) {
            if (set->from() != port || set->to() != orig.output) {
                continue;
            }
            for (auto* arc : set->arcs()) {
                auto* gm = arc->gateModel(scene, sta::MinMax::max());
                const auto* frf = arc->fromEdge()->asRiseFall();
                const auto* trf = arc->toEdge()->asRiseFall();
                if (!gm || !frf || !trf) {
                    continue;
                }
                const int fi = frf->index();
                const int ti = trf->index();
                float d = 0.0f, s = 0.0f;
                gm->gateDelay(pvt, std::max(0.0f, in_s[fi]), eff_out_cap, d, s);
                if (!std::isfinite(d) || !std::isfinite(s)) {
                    return false;
                }
                if (d > d_mat[fi][ti]) {
                    d_mat[fi][ti] = d;
                    s_mat[fi][ti] = s;
                }
                any = true;
            }
        }
        return any;
    };

    struct InputEntry {
        const sta::LibertyPort* port = nullptr;
        odb::dbITerm* iterm = nullptr;
        odb::dbNet* net = nullptr;
        float cap = 0.0f;
        float slew_rf[2] = {0.0f, 0.0f};
        float at_rf[2] = {0.0f, 0.0f};
        float orig_d[2][2] = {{-1.0f, -1.0f}, {-1.0f, -1.0f}};
        float orig_s[2][2] = {{0.0f, 0.0f}, {0.0f, 0.0f}};
    };
    std::vector<InputEntry> ins;
    std::unordered_map<const sta::LibertyPort*, size_t> port_to_idx;
    for (auto* pin : inst->getITerms()) {
        if (pin->getIoType() != odb::dbIoType::INPUT ||
            pin->getSigType().isSupply()) {
            continue;
        }
        auto* in_net = pin->getNet();
        if (!in_net || in_net->isSpecial() || in_net->isDoNotTouch()) {
            return out;
        }
        auto* sta_pin = network->dbToSta(pin);
        if (!sta_pin || sta->isClock(sta_pin, sta->cmdMode()) ||
            sdc->isConstrained(sta_pin)) {
            return out;
        }
        const auto* lport = network->libertyPort(sta_pin);
        auto* lv = sta->graph()->pinLoadVertex(sta_pin);
        if (!lport || !lv) {
            return out;
        }
        const float slk = fastPinMaxSlack(sta, sta_pin);
        if (!std::isfinite(slk) || slk >= 0.5f * kInf) {
            return out;
        }
        InputEntry ie;
        ie.port = lport;
        ie.iterm = pin;
        ie.net = in_net;
        ie.cap = lport->capacitance(sta::MinMax::max());
        const float def_slew = pinMaxSlew(sta, pin, state.input_slew);
        const float sr = float(sta->slew(lv, sta::RiseFallBoth::rise(),
                                         sta->scenes(), sta::MinMax::max()));
        const float sf = float(sta->slew(lv, sta::RiseFallBoth::fall(),
                                         sta->scenes(), sta::MinMax::max()));
        ie.slew_rf[sta::RiseFall::riseIndex()] =
            (std::isfinite(sr) && sr > 0.0f) ? sr : def_slew;
        ie.slew_rf[sta::RiseFall::fallIndex()] =
            (std::isfinite(sf) && sf > 0.0f) ? sf : def_slew;
        ie.at_rf[sta::RiseFall::riseIndex()] = fastVertexMaxArrival(sta, lv, sta::RiseFallBoth::rise());
        ie.at_rf[sta::RiseFall::fallIndex()] = fastVertexMaxArrival(sta, lv, sta::RiseFallBoth::fall());
        if (!evalPortArcs(lport, ie.slew_rf, ie.orig_d, ie.orig_s)) {
            return out;
        }
        port_to_idx[lport] = ins.size();
        ins.push_back(ie);
    }
    if (ins.size() < 2) {
        return out;
    }

    float base_min_slack = kInf;
    float orig_crit_out_slew = state.slew;
    for (size_t i = 0; i < ins.size(); ++i) {
        for (int fi = 0; fi < 2; ++fi) {
            if (!std::isfinite(ins[i].at_rf[fi]) ||
                std::abs(ins[i].at_rf[fi]) >= 0.5f * kInf) {
                continue;
            }
            for (int ti = 0; ti < 2; ++ti) {
                if (ins[i].orig_d[fi][ti] < 0.0f || !std::isfinite(req_y[ti]) ||
                    std::abs(req_y[ti]) >= 0.5f * kInf) {
                    continue;
                }
                const float s_arc =
                    req_y[ti] - (ins[i].at_rf[fi] + ins[i].orig_d[fi][ti]);
                if (s_arc < base_min_slack) {
                    base_min_slack = s_arc;
                    orig_crit_out_slew = ins[i].orig_s[fi][ti];
                }
            }
        }
    }
    if (!std::isfinite(base_min_slack)) {
        return out;
    }

    // Optional downstream combinational slew response on critical load (pinning
    // the exact driven input port & verifying it lies on the next gate's
    // critical path!):
    const NetState* crit_next = nullptr;
    odb::dbITerm* crit_next_in_iterm = nullptr;
    float crit_next_old_slew = 0.0f;
    DesignAnalysis::DelayPrediction next_pred;
    float next_before_d = 0.0f;
    float worst_l_slack = kInf;
    for (const auto& load : state.loads) {
        if (load.term->getObjectType() != odb::dbITermObj) {
            continue;
        }
        const float ls = fastPinMaxSlack(sta, network->dbToSta(load.term));
        if (std::isfinite(ls) && ls < worst_l_slack) {
            auto* s_iterm = static_cast<odb::dbITerm*>(load.term);
            auto* s_inst = s_iterm->getInst();
            auto* s_cell = network->libertyCell(s_inst);
            if (!s_cell || !s_cell->hasSequentials()) {
                if (const auto nit = driven_by_inst.find(s_inst);
                    nit != driven_by_inst.end() && nit->second) {
                    worst_l_slack = ls;
                    crit_next = nit->second;
                    crit_next_in_iterm = s_iterm;
                }
            }
        }
    }
    if (crit_next && crit_next_in_iterm && crit_next->driver) {
        const float next_out_s = fastPinMaxSlack(sta, network->dbToSta(crit_next->driver));
        const bool controls_next =
            std::isfinite(next_out_s) && worst_l_slack <= next_out_s + 15e-12f;
        auto nm = analysis.driverModel(*crit_next);
        if (controls_next && nm.cell && nm.output) {
            if (auto* lp = nm.cell->findLibertyPort(
                    crit_next_in_iterm->getMTerm()->getConstName())) {
                nm.input = lp;
            }
            crit_next_old_slew =
                pinMaxSlew(sta, crit_next_in_iterm, crit_next->input_slew);
            next_pred =
                analysis.prepareDelayPrediction(nm, crit_next->capacitance);
            next_before_d = next_pred(crit_next_old_slew);
        } else {
            crit_next = nullptr;
        }
    }

    for (const auto& sp : specs) {
        std::vector<size_t> net_src(ins.size());
        for (size_t i = 0; i < ins.size(); ++i) {
            net_src[i] = i;
        }
        PinSwapPlan plan;
        plan.inst = inst;
        plan.count = sp.count;
        bool valid = true;
        bool touches_diff_net = false;
        for (uint8_t k = 0; k < sp.count; ++k) {
            const auto it_a = port_to_idx.find(sp.pairs[k].first);
            const auto it_b = port_to_idx.find(sp.pairs[k].second);
            if (it_a == port_to_idx.end() || it_b == port_to_idx.end()) {
                valid = false;
                break;
            }
            const size_t ia = it_a->second;
            const size_t ib = it_b->second;
            std::swap(net_src[ia], net_src[ib]);
            plan.pin_pairs[k] = {ins[ia].iterm, ins[ib].iterm};
            if (ins[ia].net != ins[ib].net) {
                touches_diff_net = true;
            }
        }
        if (!valid || !touches_diff_net) {
            continue;
        }

        // Compute upstream net capacitance changes induced by swapping ports:
        std::unordered_map<odb::dbNet*, float> delta_c;
        std::unordered_map<odb::dbNet*, float> net_elmore;
        for (size_t port_i = 0; port_i < ins.size(); ++port_i) {
            const size_t src_i = net_src[port_i];
            const float dc = ins[port_i].cap - ins[src_i].cap;
            if (std::abs(dc) > 1e-18f) {
                delta_c[ins[src_i].net] += dc;
                if (dc > 0.0f) {
                    const auto uit = net_to_state.find(ins[src_i].net);
                    if (uit != net_to_state.end() && uit->second &&
                        uit->second->driver) {
                        auto* d_sta = network->dbToSta(uit->second->driver);
                        auto* p_sta = network->dbToSta(ins[src_i].iterm);
                        for (const auto* rf :
                             {sta::RiseFall::rise(), sta::RiseFall::fall()}) {
                            float wd = 0.0f;
                            bool ex = false;
                            sta->findElmore(d_sta, p_sta, rf,
                                            sta::MinMax::max(), wd, ex);
                            if (ex && std::isfinite(wd)) {
                                net_elmore[ins[src_i].net] =
                                    std::max(net_elmore[ins[src_i].net], wd);
                            }
                        }
                    }
                }
            }
        }

        struct UpShift {
            float dd[2] = {0.0f, 0.0f};
            float ds[2] = {0.0f, 0.0f};
        };
        std::unordered_map<odb::dbNet*, UpShift> up_shift;
        bool sibling_wns_viol = false;
        for (const auto& [u_net, dc] : delta_c) {
            if (std::abs(dc) <= 1e-18f) {
                continue;
            }
            const auto uit = net_to_state.find(u_net);
            if (uit == net_to_state.end() || !uit->second || !uit->second->driver) {
                continue;
            }
            const auto& prev_st = *uit->second;
            const auto prev_mod = analysis.driverModel(prev_st);
            if (!prev_mod.cell || !prev_mod.output) {
                continue;
            }
            const auto prf0 = analysis.predictedTimingRf(
                prev_mod, prev_st.capacitance, prev_st.input_slew,
                prev_st.input_slew);
            const auto prf1 = analysis.predictedTimingRf(
                prev_mod, std::max(0.0f, prev_st.capacitance + dc),
                prev_st.input_slew, prev_st.input_slew);
            if (prf0.has_r || prf0.has_f) {
                const float em = net_elmore.contains(u_net) ? net_elmore[u_net]
                                                            : 0.0f;
                const float wire_dd =
                    (dc > 0.0f && em > 0.0f && prev_st.capacitance > 0.0f)
                        ? (em * (dc / prev_st.capacitance))
                        : 0.0f;
                const float wire_ds = wire_dd > 0.0f ? 1.39f * wire_dd : 0.0f;
                UpShift us;
                const int ri = sta::RiseFall::riseIndex();
                const int fi = sta::RiseFall::fallIndex();
                us.dd[ri] =
                    (prf0.has_r && prf1.has_r ? (prf1.delay_r - prf0.delay_r)
                                              : 0.0f) +
                    wire_dd;
                us.dd[fi] =
                    (prf0.has_f && prf1.has_f ? (prf1.delay_f - prf0.delay_f)
                                              : 0.0f) +
                    wire_dd;
                us.ds[ri] =
                    (prf0.has_r && prf1.has_r ? (prf1.slew_r - prf0.slew_r)
                                              : 0.0f) +
                    wire_ds;
                us.ds[fi] =
                    (prf0.has_f && prf1.has_f ? (prf1.slew_f - prf0.slew_f)
                                              : 0.0f) +
                    wire_ds;
                up_shift[u_net] = us;
                const float max_dd = std::max(us.dd[ri], us.dd[fi]);
                if (max_dd > 0.5e-12f && prev_st.loads.size() >= 2u) {
                    const float prev_s = fastPinMaxSlack(sta, network->dbToSta(prev_st.driver));
                    if (std::isfinite(prev_s) && std::isfinite(out_sta_slack) &&
                        prev_s < out_sta_slack - 2e-12f) {
                        sibling_wns_viol = true;
                        break;
                    }
                }
            }
        }
        if (sibling_wns_viol) {
            continue;
        }

        float new_min_slack = kInf;
        float new_crit_out_slew = orig_crit_out_slew;
        for (size_t port_i = 0; port_i < ins.size(); ++port_i) {
            const size_t src_i = net_src[port_i];
            const auto& src = ins[src_i];
            UpShift us;
            if (const auto sit = up_shift.find(src.net); sit != up_shift.end()) {
                us = sit->second;
            }
            const float new_in_s[2] = {
                std::max(0.0f, src.slew_rf[0] + us.ds[0]),
                std::max(0.0f, src.slew_rf[1] + us.ds[1]),
            };
            float d_new[2][2], s_new[2][2];
            if (!evalPortArcs(ins[port_i].port, new_in_s, d_new, s_new)) {
                valid = false;
                break;
            }
            for (int fi = 0; fi < 2; ++fi) {
                if (!std::isfinite(src.at_rf[fi]) ||
                    std::abs(src.at_rf[fi]) >= 0.5f * kInf) {
                    continue;
                }
                for (int ti = 0; ti < 2; ++ti) {
                    if (d_new[fi][ti] < 0.0f || !std::isfinite(req_y[ti]) ||
                        std::abs(req_y[ti]) >= 0.5f * kInf) {
                        continue;
                    }
                    const float s_arc_after =
                        req_y[ti] - (src.at_rf[fi] + us.dd[fi] + d_new[fi][ti]);
                    if (s_arc_after < new_min_slack) {
                        new_min_slack = s_arc_after;
                        new_crit_out_slew = s_new[fi][ti];
                    }
                }
            }
        }
        if (!valid || !std::isfinite(new_min_slack)) {
            continue;
        }

        const double direct_gain = double(new_min_slack - base_min_slack);
        // Never let a downstream slew heuristic mask a direct per-arc slack
        // regression on the gate itself!
        if (direct_gain < -0.5e-12) {
            continue;
        }
        double slew_bonus = 0.0;
        if (crit_next && std::isfinite(next_before_d) &&
            std::isfinite(orig_crit_out_slew) &&
            std::isfinite(new_crit_out_slew)) {
            const float next_in = std::max(
                0.0f, crit_next_old_slew + new_crit_out_slew -
                          orig_crit_out_slew);
            const float next_after = next_pred(next_in);
            if (std::isfinite(next_after)) {
                slew_bonus = double(next_before_d - next_after);
            }
        }

        const double gain = direct_gain + slew_bonus;
        if (gain < 4e-12) {
            continue;
        }

        std::ostringstream key;
        key << "pinswap:" << inst->getId();
        for (uint8_t k = 0; k < plan.count; ++k) {
            key << ':' << plan.pin_pairs[k].first->getMTerm()->getConstName()
                << "<->" << plan.pin_pairs[k].second->getMTerm()->getConstName();
        }
        PinSwapMove mv;
        mv.plan = plan;
        mv.action_key = key.str();
        mv.active_slack_gain = gain;
        for (const auto& [u_net, dc] : delta_c) {
            if (dc > 0.0f) {
                mv.upstream_cap_deltas.emplace_back(u_net, dc);
            }
        }
        out.push_back(std::move(mv));
    }
    return out;
}

std::vector<EndpointFFMove> probeEndpointFFMoves(
    DesignAnalysis& analysis, CellCandidates& cells, sta::dbSta* sta,
    const std::vector<std::pair<sta::Vertex*, float>>& active_endpoints,
    const std::unordered_map<odb::dbNet*, const NetState*>& net_to_state,
    const RepairCommonOptions& common, float effective_target,
    float wns_guard_floor, bool zero_displacement_only, bool vt_only) {
    std::vector<EndpointFFMove> out;
    if (!common.actions.resize || !common.allow_sequential_resize || !sta->graph()) {
        return out;
    }
    auto* network = sta->getDbNetwork();
    std::unordered_set<odb::dbInst*> visited_insts;

    // Sort endpoints worst-first so each FF is evaluated on its most critical D/RN/SN pin.
    auto sorted_eps = active_endpoints;
    std::sort(sorted_eps.begin(), sorted_eps.end(),
              [](const auto& a, const auto& b) { return a.second < b.second; });

    for (const auto& [ep_v, ep_slack] : sorted_eps) {
        if (!ep_v || ep_slack >= effective_target) {
            continue;
        }
        const sta::Pin* sta_pin = ep_v->pin();
        if (!sta_pin) {
            continue;
        }
        auto* obj = network->staToDb(sta_pin);
        if (!obj || obj->getObjectType() != odb::dbITermObj) {
            continue;
        }
        auto* data_iterm = static_cast<odb::dbITerm*>(obj);
        auto* inst = data_iterm->getInst();
        if (!inst || !visited_insts.insert(inst).second || inst->isFixed() ||
            inst->isDoNotTouch() || analysis.resizeExcluded(inst) ||
            analysis.protectedInputs(inst, /*allow_clock_input=*/true)) {
            continue;
        }
        auto* orig_master = inst->getMaster();
        const auto* orig_cell = network->libertyCell(inst);
        const auto* orig_data_port = network->libertyPort(sta_pin);
        if (!orig_cell || !orig_data_port || !orig_cell->hasSequentials() ||
            orig_cell->isClockGate() || orig_cell->isIsolationCell() ||
            orig_cell->isLevelShifter()) {
            continue;
        }
        auto* data_net = data_iterm->getNet();
        if (!data_net || data_net->isSpecial() || data_net->isDoNotTouch()) {
            continue;
        }

        const float orig_data_slew = pinMaxSlew(sta, data_iterm, 50e-12f);
        const float old_chk = maxSetupOrRecoveryCheck(
            sta, orig_cell, orig_data_port, inst, orig_data_slew);
        if (!std::isfinite(old_chk) || old_chk >= 0.5f * kInf) {
            continue;
        }

        // Locate output Q/QN net state (if any) to enforce launch-side safety:
        odb::dbITerm* q_iterm = nullptr;
        const NetState* q_state = nullptr;
        float q_slack = kInf;
        float clk_slew = 50e-12f;
        for (auto* pin : inst->getITerms()) {
            if (pin->getSigType().isSupply()) {
                continue;
            }
            if (pin->getIoType() == odb::dbIoType::INPUT) {
                const auto* lp = network->libertyPort(network->dbToSta(pin));
                if (lp && lp->isClock()) {
                    clk_slew = pinMaxSlew(sta, pin, clk_slew);
                }
            } else if (pin->getIoType() == odb::dbIoType::OUTPUT && pin->getNet()) {
                const float qs = fastPinMaxSlack(sta, network->dbToSta(pin));
                if (std::isfinite(qs) && qs < q_slack) {
                    q_slack = qs;
                    q_iterm = pin;
                    if (const auto nit = net_to_state.find(pin->getNet());
                        nit != net_to_state.end()) {
                        q_state = nit->second;
                    }
                }
            }
        }

        const auto* fam = analysis.equivalentFamilyIndices(orig_master);
        if (!fam || fam->empty()) {
            continue;
        }
        const int orig_vt = analysis.vtRank(orig_cell);
        const double orig_area = detail::area(orig_master);
        const double orig_leak = DesignAnalysis::cellLeakage(orig_cell);

        const auto prev_it = net_to_state.find(data_net);
        const NetState* prev_st =
            (prev_it != net_to_state.end()) ? prev_it->second : nullptr;
        CellModel prev_mod{};
        float prev_d0 = 0.0f, prev_s0 = 0.0f;
        if (prev_st && prev_st->driver) {
            prev_mod = analysis.driverModel(*prev_st);
            if (prev_mod.cell && prev_mod.output) {
                std::tie(prev_d0, prev_s0) = analysis.predictedTiming(
                    prev_mod, prev_st->capacitance, prev_st->input_slew);
            }
        }

        double best_gain = 0.0;
        std::optional<EndpointFFMove> best_ff;

        for (size_t c_idx : *fam) {
            const CellModel& cand = analysis.cellChoices()[c_idx];
            if (!cand.master || !cand.cell || cand.master == orig_master ||
                isDelayMasterName(cand.master->getName()) ||
                !compatibleCellMasters(orig_master, cand.master) ||
                !analysis.isCompatibleVtPair(orig_master, cand.master)) {
                continue;
            }
            if (analysis.hasVtGroups() && analysis.vtRank(cand.cell) < orig_vt) {
                continue;
            }
            const double add_area = cand.area - orig_area;
            const bool same_dims =
                cand.master->getWidth() == orig_master->getWidth() &&
                cand.master->getHeight() == orig_master->getHeight() &&
                cand.master->getSite() == orig_master->getSite() &&
                add_area <= 0.0;
            const bool is_vt = analysis.isVtSwap(orig_master, cand.master);
            if (vt_only && (!is_vt || !same_dims)) {
                continue;
            }
            if (zero_displacement_only && !same_dims) {
                continue;
            }

            const auto* new_data_port =
                cand.cell->findLibertyPort(data_iterm->getMTerm()->getConstName());
            if (!new_data_port) {
                continue;
            }
            const float dc_data = new_data_port->capacitance(sta::MinMax::max()) -
                                  orig_data_port->capacitance(sta::MinMax::max());
            float dd_prev = 0.0f, ds_prev = 0.0f;
            if (prev_st && prev_mod.cell && prev_mod.output &&
                std::isfinite(prev_d0) && std::isfinite(prev_s0) &&
                std::abs(dc_data) > 1e-18f) {
                const auto [pd1, ps1] = analysis.predictedTiming(
                    prev_mod, std::max(0.0f, prev_st->capacitance + dc_data),
                    prev_st->input_slew);
                if (std::isfinite(pd1) && std::isfinite(ps1)) {
                    dd_prev = pd1 - prev_d0;
                    ds_prev = ps1 - prev_s0;
                }
            }

            const float new_chk = maxSetupOrRecoveryCheck(
                sta, cand.cell, new_data_port, inst,
                std::max(0.0f, orig_data_slew + ds_prev));
            if (!std::isfinite(new_chk) || new_chk >= 0.5f * kInf) {
                continue;
            }

            // Guard Q-output launch timing so next pipeline stage never degrades WNS!
            if (q_iterm && q_state) {
                CellModel q_old{orig_master, const_cast<sta::LibertyCell*>(orig_cell),
                                nullptr,
                                network->libertyPort(network->dbToSta(q_iterm)),
                                orig_area, kInf};
                CellModel q_new = cand;
                q_new.output =
                    cand.cell->findLibertyPort(q_iterm->getMTerm()->getConstName());
                if (q_old.output && q_new.output) {
                    const float qd0 = analysis.predictedDelay(
                        q_old, q_state->capacitance, clk_slew);
                    const float qd1 = analysis.predictedDelay(
                        q_new, q_state->capacitance, clk_slew);
                    if (std::isfinite(qd0) && std::isfinite(qd1) && qd1 > qd0) {
                        const float q_after = q_slack - (qd1 - qd0);
                        const float q_floor = std::min(
                            0.0f, std::max(wns_guard_floor, ep_slack) + 5e-12f);
                        if (q_after < q_floor) {
                            continue;
                        }
                    }
                    float q_cap_lim = kInf;
                    bool q_lim_ok = false;
                    q_new.output->capacitanceLimit(sta::MinMax::max(), q_cap_lim,
                                                   q_lim_ok);
                    if (q_lim_ok && q_cap_lim > 0.0f &&
                        q_state->capacitance > q_cap_lim * 1.05f &&
                        q_state->cap_ratio <= 1.0f) {
                        continue;
                    }
                }
            }

            const double gain = double(old_chk - new_chk) - double(dd_prev);
            if (gain <= 0.5e-12) {
                continue;
            }

            if (gain > best_gain ||
                (std::abs(gain - best_gain) < 1e-12 && best_ff &&
                 add_area < best_ff->added_area)) {
                best_gain = gain;
                EndpointFFMove mv;
                mv.inst = inst;
                mv.master = cand.master;
                mv.data_net = data_net;
                mv.ep_vertex = ep_v;
                mv.orig_slack = ep_slack;
                mv.active_slack_gain = gain;
                mv.added_area = add_area;
                mv.added_leakage =
                    DesignAnalysis::cellLeakage(cand.cell) - orig_leak;
                mv.zero_displacement = same_dims;
                mv.is_vt = analysis.isVtSwap(orig_master, cand.master);
                mv.action_key = "epff:" + std::to_string(inst->getId()) + "->" +
                                cand.master->getName();
                if (dc_data > 0.0f) {
                    mv.upstream_cap_deltas.emplace_back(data_net, dc_data);
                }
                best_ff = std::move(mv);
            }
        }

        if (best_ff) {
            out.push_back(std::move(*best_ff));
        }
    }
    return out;
}

bool applyCompoundPair(const CompoundPairPlan& plan) {
    if (!plan.prev_inst || !plan.prev_master || !plan.cur_inst ||
        !plan.cur_master || plan.prev_inst == plan.cur_inst) {
        return false;
    }
    return replaceCell({plan.prev_inst, plan.prev_master}) &&
           replaceCell({plan.cur_inst, plan.cur_master});
}

std::vector<CompoundPairMove> probeCompoundPairMoves(
    DesignAnalysis& analysis, CellCandidates& cells, sta::dbSta* sta,
    const NetState& state,
    const std::unordered_map<odb::dbNet*, const NetState*>& net_to_state,
    const std::unordered_map<odb::dbInst*, const NetState*>& /*driven_by_inst*/,
    const RepairCommonOptions& common, bool zero_displacement_only,
    bool require_load_check) {
    std::vector<CompoundPairMove> out;
    if (!common.actions.resize || !state.driver || !sta->graph()) {
        return out;
    }
    auto* cur_inst = state.driver->getInst();
    if (!cur_inst || cur_inst->isFixed() || cur_inst->isDoNotTouch() ||
        analysis.resizeExcluded(cur_inst) ||
        analysis.protectedInputs(cur_inst, false)) {
        return out;
    }
    const CellModel cur_orig = analysis.driverModel(state);
    if (!cur_orig.cell || !cur_orig.output || cur_orig.cell->hasSequentials() ||
        cur_orig.cell->isClockGate() || cur_orig.cell->isIsolationCell() ||
        cur_orig.cell->isLevelShifter()) {
        return out;
    }

    auto* network = sta->getDbNetwork();
    // Find the most critical input pin of cur_inst driven by a single-fanout or
    // small-fanout combinational gate prev_inst:
    odb::dbITerm* crit_in_pin = nullptr;
    float crit_in_slack = kInf;
    float out_slack = fastPinMaxSlack(sta, network->dbToSta(state.driver));
    if (!std::isfinite(out_slack) || out_slack >= 0.5f * kInf) {
        return out;
    }
    for (auto* pin : cur_inst->getITerms()) {
        if (pin->getIoType() != odb::dbIoType::INPUT ||
            pin->getSigType().isSupply() || !pin->getNet()) {
            continue;
        }
        const float s = fastPinMaxSlack(sta, network->dbToSta(pin));
        if (std::isfinite(s) && s < crit_in_slack) {
            crit_in_slack = s;
            crit_in_pin = pin;
        }
    }
    if (!crit_in_pin) {
        return out;
    }
    auto* mid_net = crit_in_pin->getNet();
    const auto prev_it = net_to_state.find(mid_net);
    if (prev_it == net_to_state.end() || !prev_it->second ||
        !prev_it->second->driver) {
        return out;
    }
    const NetState& prev_state = *prev_it->second;
    auto* prev_inst = prev_state.driver->getInst();
    if (!prev_inst || prev_inst == cur_inst || prev_inst->isFixed() ||
        prev_inst->isDoNotTouch() || analysis.resizeExcluded(prev_inst) ||
        analysis.protectedInputs(prev_inst, false)) {
        return out;
    }
    const CellModel prev_orig = analysis.driverModel(prev_state);
    if (!prev_orig.cell || !prev_orig.output ||
        prev_orig.cell->hasSequentials() || prev_orig.cell->isClockGate() ||
        prev_orig.cell->isIsolationCell() || prev_orig.cell->isLevelShifter()) {
        return out;
    }

    auto prev_cands =
        cells.jointResize(prev_state, /*allow_downsize=*/false, require_load_check);
    auto cur_cands =
        cells.jointResize(state, /*allow_downsize=*/false, require_load_check);
    if (prev_cands.empty() || cur_cands.empty()) {
        return out;
    }
    if (prev_cands.size() > 5) {
        prev_cands.resize(5);
    }
    if (cur_cands.size() > 6) {
        cur_cands.resize(6);
    }

    const auto* old_crit_port =
        network->libertyPort(network->dbToSta(crit_in_pin));
    if (!old_crit_port) {
        return out;
    }
    const float crit_pin_slew = pinMaxSlew(sta, crit_in_pin, state.input_slew);
    const auto [prev_d0, prev_s0] = analysis.predictedTiming(
        prev_orig, prev_state.capacitance, prev_state.input_slew);
    CellModel cur_orig_arc = cur_orig;
    cur_orig_arc.input = const_cast<sta::LibertyPort*>(old_crit_port);
    const float cur_d0 =
        analysis.predictedDelay(cur_orig_arc, state.capacitance, crit_pin_slew);
    if (!std::isfinite(prev_d0) || !std::isfinite(prev_s0) ||
        !std::isfinite(cur_d0)) {
        return out;
    }

    const double orig_pair_leak = DesignAnalysis::cellLeakage(prev_orig.cell) +
                                  DesignAnalysis::cellLeakage(cur_orig.cell);
    const int prev_vt0 = analysis.vtRank(prev_orig.cell);
    const int cur_vt0 = analysis.vtRank(cur_orig.cell);

    double best_gain = 0.0;
    std::optional<CompoundPairMove> best_pair;

    for (const auto* pc : prev_cands) {
        if (!pc || isDelayMasterName(pc->master->getName()) ||
            (analysis.hasVtGroups() && analysis.vtRank(pc->cell) < prev_vt0)) {
            continue;
        }
        const double pa = pc->area - prev_orig.area;
        const bool p_zero =
            pc->master->getWidth() == prev_inst->getMaster()->getWidth() &&
            pc->master->getHeight() == prev_inst->getMaster()->getHeight() &&
            pa <= 0.0;
        if (zero_displacement_only && !p_zero) {
            continue;
        }

        // Check upstream penalty on prev_inst's inputs:
        std::unordered_map<odb::dbNet*, float> p_up_caps;
        bool p_ok = true;
        for (auto* ppin : prev_inst->getITerms()) {
            if (ppin->getIoType() != odb::dbIoType::INPUT ||
                ppin->getSigType().isSupply() || !ppin->getNet()) {
                continue;
            }
            const auto* op = network->libertyPort(network->dbToSta(ppin));
            const auto* np =
                pc->cell->findLibertyPort(ppin->getMTerm()->getConstName());
            if (!op || !np) {
                p_ok = false;
                break;
            }
            const float dc = np->capacitance(sta::MinMax::max()) -
                             op->capacitance(sta::MinMax::max());
            if (dc > 0.0f) {
                p_up_caps[ppin->getNet()] += dc;
            }
        }
        if (!p_ok) {
            continue;
        }

        float max_dd_prev_prev = 0.0f;
        float max_ds_prev_prev = 0.0f;
        for (const auto& [un, dc] : p_up_caps) {
            const auto uit = net_to_state.find(un);
            if (uit == net_to_state.end() || !uit->second ||
                !uit->second->driver) {
                continue;
            }
            const auto& ust = *uit->second;
            const auto umod = analysis.driverModel(ust);
            if (!umod.cell || !umod.output) {
                continue;
            }
            const auto [ud0, us0] = analysis.predictedTiming(
                umod, ust.capacitance, ust.input_slew);
            const auto [ud1, us1] = analysis.predictedTiming(
                umod, ust.capacitance + dc, ust.input_slew);
            if (std::isfinite(ud0) && std::isfinite(ud1) &&
                std::isfinite(us0) && std::isfinite(us1)) {
                const float udd = ud1 - ud0;
                const float uds = us1 - us0;
                const float eff_sib = udd + 0.35f * std::max(0.0f, uds);
                if (eff_sib > 0.5e-12f && ust.loads.size() >= 2u) {
                    const float up_s = fastPinMaxSlack(sta, network->dbToSta(ust.driver));
                    if (std::isfinite(up_s) &&
                        (up_s < out_slack - 2e-12f ||
                         (up_s <= out_slack + eff_sib &&
                          eff_sib > 3.0e-12f))) {
                        p_ok = false;
                        break;
                    }
                }
                max_dd_prev_prev = std::max(max_dd_prev_prev, udd);
                max_ds_prev_prev = std::max(max_ds_prev_prev, uds);
            }
        }
        if (!p_ok) {
            continue;
        }

        CellModel pc_eval = *pc;
        pc_eval.output = pc->cell->findLibertyPort(
            prev_state.driver->getMTerm()->getConstName());
        if (!pc_eval.output) {
            continue;
        }

        for (const auto* cc : cur_cands) {
            if (!cc || isDelayMasterName(cc->master->getName()) ||
                (analysis.hasVtGroups() && analysis.vtRank(cc->cell) < cur_vt0)) {
                continue;
            }
            const double ca = cc->area - cur_orig.area;
            const bool c_zero =
                cc->master->getWidth() == cur_inst->getMaster()->getWidth() &&
                cc->master->getHeight() == cur_inst->getMaster()->getHeight() &&
                ca <= 0.0;
            if (zero_displacement_only && !c_zero) {
                continue;
            }

            const auto* new_crit_port =
                cc->cell->findLibertyPort(crit_in_pin->getMTerm()->getConstName());
            auto* new_cur_out =
                cc->cell->findLibertyPort(state.driver->getMTerm()->getConstName());
            if (!new_crit_port || !new_cur_out) {
                continue;
            }

            // Compute cap delta on mid_net AND check non-critical side inputs of cur_inst:
            float mid_dc = 0.0f;
            std::unordered_map<odb::dbNet*, float> side_up_caps;
            float worst_side_gain = kInf;
            bool c_ok = true;
            for (auto* cpin : cur_inst->getITerms()) {
                if (cpin->getIoType() != odb::dbIoType::INPUT ||
                    cpin->getSigType().isSupply() || !cpin->getNet()) {
                    continue;
                }
                const auto* op = network->libertyPort(network->dbToSta(cpin));
                const auto* np =
                    cc->cell->findLibertyPort(cpin->getMTerm()->getConstName());
                if (!op || !np) {
                    c_ok = false;
                    break;
                }
                const float dc = np->capacitance(sta::MinMax::max()) -
                                 op->capacitance(sta::MinMax::max());
                if (cpin->getNet() == mid_net) {
                    mid_dc += dc;
                } else {
                    if (dc > 0.0f) {
                        side_up_caps[cpin->getNet()] += dc;
                    }
                    // Guard side input slack cushion:
                    float dd_side_up = 0.0f, ds_side_up = 0.0f;
                    if (dc > 0.0f) {
                        if (const auto sit = net_to_state.find(cpin->getNet());
                            sit != net_to_state.end() && sit->second &&
                            sit->second->driver) {
                            const auto smod = analysis.driverModel(*sit->second);
                            if (smod.cell && smod.output) {
                                const auto [sd0, ss0] = analysis.predictedTiming(
                                    smod, sit->second->capacitance,
                                    sit->second->input_slew);
                                const auto [sd1, ss1] = analysis.predictedTiming(
                                    smod, sit->second->capacitance + dc,
                                    sit->second->input_slew);
                                if (std::isfinite(sd0) && std::isfinite(sd1)) {
                                    dd_side_up = sd1 - sd0;
                                    ds_side_up = ss1 - ss0;
                                }
                            }
                        }
                    }
                    const float s_pin = pinMaxSlew(sta, cpin, state.input_slew);
                    CellModel co = cur_orig, cn = *cc;
                    co.input = const_cast<sta::LibertyPort*>(op);
                    cn.input = const_cast<sta::LibertyPort*>(np);
                    cn.output = new_cur_out;
                    const float sd_cur0 =
                        analysis.predictedDelay(co, state.capacitance, s_pin);
                    const float sd_cur1 = analysis.predictedDelay(
                        cn, state.capacitance, std::max(0.0f, s_pin + ds_side_up));
                    if (std::isfinite(sd_cur0) && std::isfinite(sd_cur1)) {
                        const float in_s = fastPinMaxSlack(sta, network->dbToSta(cpin));
                        const float cushion =
                            std::isfinite(in_s) ? std::max(0.0f, in_s - out_slack)
                                                : 0.0f;
                        worst_side_gain = std::min(
                            worst_side_gain,
                            cushion - dd_side_up - (sd_cur1 - sd_cur0));
                    }
                }
            }
            if (!c_ok) {
                continue;
            }

            const float new_mid_cap =
                std::max(0.0f, prev_state.capacitance + mid_dc);
            const auto [prev_d1, prev_s1] = analysis.predictedTiming(
                pc_eval, new_mid_cap,
                std::max(0.0f, prev_state.input_slew + max_ds_prev_prev));
            if (!std::isfinite(prev_d1) || !std::isfinite(prev_s1)) {
                continue;
            }
            CellModel cc_eval = *cc;
            cc_eval.input = const_cast<sta::LibertyPort*>(new_crit_port);
            cc_eval.output = new_cur_out;
            const float new_crit_slew =
                std::max(0.0f, crit_pin_slew + (prev_s1 - prev_s0));
            const float cur_d1 =
                analysis.predictedDelay(cc_eval, state.capacitance, new_crit_slew);
            if (!std::isfinite(cur_d1)) {
                continue;
            }

            const float main_gain = (prev_d0 - prev_d1) + (cur_d0 - cur_d1) -
                                    max_dd_prev_prev;
            const double net_gain =
                double(std::min(main_gain, worst_side_gain));
            if (net_gain <= 3e-12) {
                continue;
            }

            if (net_gain > best_gain) {
                best_gain = net_gain;
                CompoundPairMove mv;
                mv.plan = {prev_inst, pc->master, cur_inst, cc->master};
                mv.action_key = "pair:" + std::to_string(prev_inst->getId()) +
                                "->" + pc->master->getName() + "+" +
                                std::to_string(cur_inst->getId()) + "->" +
                                cc->master->getName();
                mv.active_slack_gain = net_gain;
                mv.added_area = pa + ca;
                mv.added_leakage = DesignAnalysis::cellLeakage(pc->cell) +
                                   DesignAnalysis::cellLeakage(cc->cell) -
                                   orig_pair_leak;
                mv.zero_displacement = p_zero && c_zero;
                for (const auto& [un, dc] : p_up_caps) {
                    mv.upstream_cap_deltas.emplace_back(un, dc);
                }
                for (const auto& [un, dc] : side_up_caps) {
                    mv.upstream_cap_deltas.emplace_back(un, dc);
                }
                best_pair = std::move(mv);
            }
        }
    }

    if (best_pair) {
        out.push_back(std::move(*best_pair));
    }
    return out;
}

bool applyUnbuffer(sta::dbSta* sta, const UnbufferPlan& plan) {
    if (!sta || !plan.buffer_inst || !plan.survivor_net || !plan.removed_net ||
        plan.survivor_net == plan.removed_net) {
        return false;
    }
    if (plan.buffer_inst->isFixed() || plan.buffer_inst->isDoNotTouch() ||
        plan.survivor_net->isDoNotTouch() || plan.removed_net->isDoNotTouch() ||
        hasHierarchicalPins(plan.buffer_inst)) {
        return false;
    }
    auto* db_net = sta->getDbNetwork();
    sta::Net* surv_sta_net = db_net->dbToSta(plan.survivor_net);

    // Collect all terminals on removed_net except buffer_inst's pins:
    std::vector<odb::dbITerm*> move_iterms;
    for (auto* it : plan.removed_net->getITerms()) {
        if (it->getInst() != plan.buffer_inst) {
            if (it->getModNet() != nullptr) {
                return false;
            }
            move_iterms.push_back(it);
        }
    }
    if (!plan.removed_net->getBTerms().empty()) {
        return false;
    }

    // Disconnect buffer_inst pins:
    for (auto* it : plan.buffer_inst->getITerms()) {
        if (it->getSigType().isSupply() || !it->getNet()) {
            continue;
        }
        sta->disconnectPin(db_net->dbToSta(it));
    }

    // Reconnect loads onto survivor_net:
    for (auto* it : move_iterms) {
        sta::Pin* sp = db_net->dbToSta(it);
        sta::Instance* s_inst = db_net->dbToSta(it->getInst());
        sta::Port* s_port = db_net->port(sp);
        sta->disconnectPin(sp);
        sta->connectPin(s_inst, s_port, surv_sta_net);
    }

    sta->deleteInstance(db_net->dbToSta(plan.buffer_inst));
    if (plan.removed_net->getITerms().empty() &&
        plan.removed_net->getBTerms().empty()) {
        odb::dbNet::destroy(plan.removed_net);
    }

    if (plan.upstream_driver_replacement) {
        if (!replaceCell(*plan.upstream_driver_replacement)) {
            return false;
        }
    }
    return true;
}

// Pre-GR Pass-1 Unbuffer helper (preserves exact Pass-1 behavior before
// mid-flow authoritative GR-25 settles congestion parasitics):
static std::vector<UnbufferMove> probePreGrUnbufferMoves(
    DesignAnalysis& analysis, CellCandidates& cells, sta::dbSta* sta,
    const NetState& buf_out_state,
    const std::unordered_map<odb::dbNet*, const NetState*>& net_to_state,
    const std::function<float(odb::dbObject*, float)>& active_load_slack,
    const RepairCommonOptions& common, float wns_guard_floor) {
    std::vector<UnbufferMove> out;
    if (!common.actions.buffer || !buf_out_state.driver || !sta->graph()) {
        return out;
    }
    auto* buf_inst = buf_out_state.driver->getInst();
    if (!buf_inst || buf_inst->isFixed() || buf_inst->isDoNotTouch() ||
        analysis.resizeExcluded(buf_inst) || hasHierarchicalPins(buf_inst)) {
        return out;
    }
    auto* network = sta->getDbNetwork();
    const auto* buf_cell = network->libertyCell(buf_inst);
    if (!buf_cell || !buf_cell->isBuffer() ||
        isDelayMasterName(buf_inst->getMaster()->getName())) {
        return out;
    }
    sta::LibertyPort *buf_in_p = nullptr, *buf_out_p = nullptr;
    buf_cell->bufferPorts(buf_in_p, buf_out_p);
    if (!buf_in_p || !buf_out_p) {
        return out;
    }
    auto* buf_in_iterm = buf_inst->findITerm(buf_in_p->name().c_str());
    auto* buf_out_iterm = buf_out_state.driver;
    if (!buf_in_iterm || !buf_in_iterm->getNet() || !buf_out_iterm->getNet()) {
        return out;
    }
    odb::dbNet* in_net = buf_in_iterm->getNet();
    odb::dbNet* out_net = buf_out_iterm->getNet();
    if (in_net == out_net || in_net->isDoNotTouch() || out_net->isDoNotTouch() ||
        in_net->isSpecial() || out_net->isSpecial() ||
        !out_net->getBTerms().empty()) {
        return out;
    }
    auto* sdc = sta->cmdMode()->sdc();
    if (sdc->isConstrained(network->dbToSta(buf_inst)) ||
        sdc->isConstrained(network->dbToSta(buf_in_iterm)) ||
        sdc->isConstrained(network->dbToSta(buf_out_iterm)) ||
        sdc->isConstrained(network->dbToSta(out_net))) {
        return out;
    }

    const auto up_it = net_to_state.find(in_net);
    if (up_it == net_to_state.end() || !up_it->second || !up_it->second->driver) {
        return out;
    }
    const NetState& up_state = *up_it->second;
    auto* up_inst = up_state.driver->getInst();
    if (!up_inst) {
        return out;
    }
    CellModel up_orig = analysis.driverModel(up_state);
    if (!up_orig.cell || !up_orig.output) {
        return out;
    }
    const char* up_crit_in_name = nullptr;
    float up_in_slew = up_orig.cell->hasSequentials()
                           ? pinMaxSlew(sta, up_state.driver, up_state.input_slew)
                           : up_state.input_slew;
    if (!up_orig.cell->hasSequentials()) {
        float best_in_s = kInf;
        for (auto* pin : up_inst->getITerms()) {
            if (pin->getIoType() != odb::dbIoType::INPUT ||
                pin->getSigType().isSupply() || !pin->getNet()) {
                continue;
            }
            auto* sp = network->dbToSta(pin);
            const float is = fastPinMaxSlack(sta, sp);
            if (std::isfinite(is) && is < best_in_s) {
                best_in_s = is;
                up_crit_in_name = pin->getMTerm()->getConstName();
                up_orig.input = network->libertyPort(sp);
                up_in_slew = pinMaxSlew(sta, pin, up_state.input_slew);
            }
        }
    }

    auto* up_drvr_v =
        sta->graph()->pinDrvrVertex(network->dbToSta(up_state.driver));
    if (!up_drvr_v) {
        return out;
    }
    const float at_up_out =
        fastVertexMaxArrival(sta, up_drvr_v, sta::RiseFallBoth::riseFall());
    if (!std::isfinite(at_up_out)) {
        return out;
    }

    const float buf_cin = buf_in_p->capacitance(sta::MinMax::max());
    const float merged_cap =
        std::max(0.0f, up_state.capacitance - buf_cin + buf_out_state.capacitance);
    const size_t pre_merged_loads =
        (up_state.loads.empty() ? 0u : (up_state.loads.size() - 1u)) +
        buf_out_state.loads.size();
    const double eff_fanout_lim = effectiveMaxLoads(up_state, common.max_fanout);
    const double unbuf_fanout_lim =
        (up_state.fanout_ratio <= 1.0f &&
         pre_merged_loads <= up_state.loads.size())
            ? double(up_state.loads.size())
            : eff_fanout_lim;
    if (double(pre_merged_loads) > unbuf_fanout_lim) {
        return out;
    }

    const auto up_rf0 = analysis.predictedTimingRf(
        up_orig, up_state.capacitance, up_in_slew, up_in_slew);
    if (!up_rf0.has_r && !up_rf0.has_f) {
        return out;
    }

    int ux = 0, uy = 0, bx = 0, by = 0;
    up_inst->getLocation(ux, uy);
    buf_inst->getLocation(bx, by);
    double r_per_dbu = 0.0;
    {
        float elm = 0.0f;
        bool ex = false;
        sta->findElmore(network->dbToSta(up_state.driver),
                        network->dbToSta(buf_in_iterm), sta::RiseFall::rise(),
                        sta::MinMax::max(), elm, ex);
        const double d_ub = manhattanDist(ux, uy, bx, by);
        if (ex && elm > 0.0f && d_ub > 0.0 && up_state.capacitance > 0.0f) {
            r_per_dbu = double(elm) / (d_ub * double(up_state.capacitance));
        }
    }

    std::vector<const CellModel*> up_choices{&up_orig};
    if (common.actions.resize && !up_inst->isFixed() &&
        !up_inst->isDoNotTouch() && !analysis.resizeExcluded(up_inst) &&
        (!up_orig.cell->hasSequentials() || common.allow_sequential_resize) &&
        !analysis.protectedInputs(up_inst, up_orig.cell->hasSequentials())) {
        NetState virt_up = up_state;
        virt_up.capacitance = merged_cap;
        auto ups = cells.jointResize(virt_up, /*allow_downsize=*/false,
                                     /*check_load=*/false);
        for (size_t i = 0; i < std::min<size_t>(ups.size(), 3); ++i) {
            if (!isDelayMasterName(ups[i]->master->getName())) {
                up_choices.push_back(ups[i]);
            }
        }
    }

    double before_active_min = kInf;
    std::vector<float> out_real_s(buf_out_state.loads.size());
    std::vector<float> out_act_s(buf_out_state.loads.size());
    std::vector<float> out_cur_sub_delay(buf_out_state.loads.size());
    for (size_t i = 0; i < buf_out_state.loads.size(); ++i) {
        auto* lpin = network->dbToSta(buf_out_state.loads[i].term);
        const float rs = fastPinMaxSlack(sta, lpin);
        const float as =
            active_load_slack ? active_load_slack(buf_out_state.loads[i].term, rs)
                              : rs;
        out_real_s[i] = rs;
        out_act_s[i] = as;
        before_active_min = std::min(before_active_min, double(as));
        auto* lv = sta->graph()->pinLoadVertex(lpin);
        const float at_l =
            lv ? fastVertexMaxArrival(sta, lv, sta::RiseFallBoth::riseFall())
               : at_up_out;
        out_cur_sub_delay[i] = std::max(0.0f, at_l - at_up_out);
    }
    struct SibLoad {
        float real_s = 0.0f;
        float act_s = 0.0f;
        float elmore = 0.0f;
        int x = 0, y = 0;
    };
    std::vector<SibLoad> siblings;
    for (const auto& sl : up_state.loads) {
        if (sl.term == buf_in_iterm) {
            continue;
        }
        auto* lpin = network->dbToSta(sl.term);
        const float rs = fastPinMaxSlack(sta, lpin);
        if (!std::isfinite(rs)) {
            continue;
        }
        const float as = active_load_slack ? active_load_slack(sl.term, rs) : rs;
        before_active_min = std::min(before_active_min, double(as));
        float em = 0.0f;
        for (const auto* rf : {sta::RiseFall::rise(), sta::RiseFall::fall()}) {
            float wd = 0.0f;
            bool ex = false;
            sta->findElmore(network->dbToSta(up_state.driver), lpin, rf,
                            sta::MinMax::max(), wd, ex);
            if (ex && std::isfinite(wd)) {
                em = std::max(em, wd);
            }
        }
        siblings.push_back({rs, as, em, sl.x, sl.y});
    }
    if (!std::isfinite(before_active_min)) {
        return out;
    }

    const double buf_area = detail::area(buf_inst->getMaster());
    const double buf_leak = DesignAnalysis::cellLeakage(buf_cell);

    for (const CellModel* uc : up_choices) {
        CellModel u_eval = *uc;
        if (uc != &up_orig) {
            u_eval.output = uc->cell->findLibertyPort(
                up_state.driver->getMTerm()->getConstName());
            if (up_crit_in_name) {
                u_eval.input = uc->cell->findLibertyPort(up_crit_in_name);
            }
            if (!u_eval.output) {
                continue;
            }
        }
        float max_c = kInf;
        bool lim_ok = false;
        u_eval.output->capacitanceLimit(sta::MinMax::max(), max_c, lim_ok);
        if (!lim_ok) {
            u_eval.cell->libertyLibrary()->defaultMaxCapacitance(max_c, lim_ok);
        }
        if (lim_ok && max_c > 0.0f && merged_cap > max_c * 1.02f &&
            up_state.cap_ratio <= 1.0f && buf_out_state.cap_ratio <= 1.0f) {
            continue;
        }

        const auto up_rf1 =
            analysis.predictedTimingRf(u_eval, merged_cap, up_in_slew, up_in_slew);
        if (!up_rf1.has_r && !up_rf1.has_f) {
            continue;
        }
        const float up_s1 = std::max(
            up_rf1.has_r ? up_rf1.slew_r : 0.0f,
            up_rf1.has_f ? up_rf1.slew_f : 0.0f);
        if (std::isfinite(up_state.slew_limit) && up_state.slew_limit > 0.0f &&
            up_s1 > up_state.slew_limit * 1.02f && up_state.slew_ratio <= 1.0f) {
            continue;
        }

        double dd_up_prev = 0.0;
        std::vector<std::pair<odb::dbNet*, float>> up_cap_deltas;
        if (uc != &up_orig && !up_orig.cell->hasSequentials()) {
            for (auto* pin : up_inst->getITerms()) {
                if (pin->getIoType() != odb::dbIoType::INPUT ||
                    pin->getSigType().isSupply() || !pin->getNet()) {
                    continue;
                }
                const auto* op = network->libertyPort(network->dbToSta(pin));
                const auto* np =
                    uc->cell->findLibertyPort(pin->getMTerm()->getConstName());
                if (!op || !np) {
                    continue;
                }
                const float dc = np->capacitance(sta::MinMax::max()) -
                                 op->capacitance(sta::MinMax::max());
                if (dc > 0.0f) {
                    up_cap_deltas.emplace_back(pin->getNet(), dc);
                    if (const auto pit = net_to_state.find(pin->getNet());
                        pit != net_to_state.end() && pit->second &&
                        pit->second->driver) {
                        const auto pmod = analysis.driverModel(*pit->second);
                        if (pmod.cell && pmod.output) {
                            const auto pr0 = analysis.predictedTimingRf(
                                pmod, pit->second->capacitance,
                                pit->second->input_slew, pit->second->input_slew);
                            const auto pr1 = analysis.predictedTimingRf(
                                pmod, pit->second->capacitance + dc,
                                pit->second->input_slew, pit->second->input_slew);
                            double pdd = 0.0;
                            if (pr0.has_r && pr1.has_r) {
                                pdd = std::max(pdd, double(pr1.delay_r - pr0.delay_r));
                            }
                            if (pr0.has_f && pr1.has_f) {
                                pdd = std::max(pdd, double(pr1.delay_f - pr0.delay_f));
                            }
                            dd_up_prev = std::max(dd_up_prev, pdd);
                        }
                    }
                }
            }
        }

        double up_self_dd = -double(kInf);
        if (up_rf0.has_r && up_rf1.has_r) {
            up_self_dd = std::max(up_self_dd, double(up_rf1.delay_r - up_rf0.delay_r));
        }
        if (up_rf0.has_f && up_rf1.has_f) {
            up_self_dd = std::max(up_self_dd, double(up_rf1.delay_f - up_rf0.delay_f));
        }
        if (!std::isfinite(up_self_dd)) {
            continue;
        }
        const double delta_up_gate = up_self_dd + dd_up_prev;
        const double extra_up_cap =
            std::max(0.0, double(merged_cap - up_state.capacitance));

        double after_active_min = kInf;
        double after_real_min = kInf;
        for (const auto& sib : siblings) {
            const double sib_wire_dd =
                (sib.elmore > 0.0f && up_state.capacitance > 0.0f)
                    ? double(sib.elmore) * (extra_up_cap / double(up_state.capacitance))
                    : r_per_dbu * manhattanDist(ux, uy, sib.x, sib.y) * extra_up_cap;
            const double sib_pen = delta_up_gate + sib_wire_dd;
            after_active_min =
                std::min(after_active_min, double(sib.act_s) - sib_pen);
            after_real_min =
                std::min(after_real_min, double(sib.real_s) - sib_pen);
        }
        for (size_t i = 0; i < buf_out_state.loads.size(); ++i) {
            const auto& ld = buf_out_state.loads[i];
            const double new_wire =
                r_per_dbu * manhattanDist(ux, uy, ld.x, ld.y) * double(merged_cap);
            const double g =
                double(out_cur_sub_delay[i]) - new_wire - delta_up_gate;
            after_active_min =
                std::min(after_active_min, double(out_act_s[i]) + g);
            after_real_min =
                std::min(after_real_min, double(out_real_s[i]) + g);
        }
        if (!std::isfinite(after_active_min) ||
            (std::isfinite(wns_guard_floor) &&
             after_real_min < double(wns_guard_floor))) {
            continue;
        }
        const double gain = after_active_min - before_active_min;
        if (gain <= 3e-12) {
            continue;
        }

        UnbufferMove mv;
        mv.plan.buffer_inst = buf_inst;
        mv.plan.survivor_net = in_net;
        mv.plan.removed_net = out_net;
        if (uc != &up_orig) {
            mv.plan.upstream_driver_replacement =
                CellReplacement{up_inst, uc->master};
        }
        mv.action_key = "unbuf:" + std::to_string(buf_inst->getId()) + ":" +
                        (uc != &up_orig ? uc->master->getName() : "keep");
        mv.active_slack_gain = gain;
        mv.real_after_min_slack = after_real_min;
        mv.added_area =
            (uc != &up_orig ? (uc->area - up_orig.area) : 0.0) - buf_area;
        mv.added_leakage =
            (uc != &up_orig
                 ? (DesignAnalysis::cellLeakage(uc->cell) -
                    DesignAnalysis::cellLeakage(up_orig.cell))
                 : 0.0) -
            buf_leak;
        mv.touched_insts = {buf_inst, up_inst};
        mv.touched_nets = {in_net, out_net};
        mv.upstream_cap_deltas = std::move(up_cap_deltas);
        out.push_back(std::move(mv));
    }
    return out;
}

std::vector<UnbufferMove> probeUnbufferMoves(
    DesignAnalysis& analysis, CellCandidates& cells, sta::dbSta* sta,
    const NetState& buf_out_state,
    const std::unordered_map<odb::dbNet*, const NetState*>& net_to_state,
    const std::function<float(odb::dbObject*, float)>& active_load_slack,
    const RepairCommonOptions& common, float wns_guard_floor,
    bool post_gr_focus) {
    if (!post_gr_focus) {
        return probePreGrUnbufferMoves(analysis, cells, sta, buf_out_state,
                                       net_to_state, active_load_slack, common,
                                       wns_guard_floor);
    }
    std::vector<UnbufferMove> out;
    if (!common.actions.buffer || !buf_out_state.driver || !sta->graph()) {
        return out;
    }
    auto* buf_inst = buf_out_state.driver->getInst();
    if (!buf_inst || buf_inst->isFixed() || buf_inst->isDoNotTouch() ||
        analysis.resizeExcluded(buf_inst) || hasHierarchicalPins(buf_inst)) {
        return out;
    }
    auto* network = sta->getDbNetwork();
    const auto* buf_cell = network->libertyCell(buf_inst);
    if (!buf_cell || !buf_cell->isBuffer() ||
        isDelayMasterName(buf_inst->getMaster()->getName())) {
        return out;
    }
    sta::LibertyPort *buf_in_p = nullptr, *buf_out_p = nullptr;
    buf_cell->bufferPorts(buf_in_p, buf_out_p);
    if (!buf_in_p || !buf_out_p) {
        return out;
    }
    auto* buf_in_iterm = buf_inst->findITerm(buf_in_p->name().c_str());
    auto* buf_out_iterm = buf_out_state.driver;
    if (!buf_in_iterm || !buf_in_iterm->getNet() || !buf_out_iterm->getNet()) {
        return out;
    }
    odb::dbNet* in_net = buf_in_iterm->getNet();
    odb::dbNet* out_net = buf_out_iterm->getNet();
    if (in_net == out_net || in_net->isDoNotTouch() || out_net->isDoNotTouch() ||
        in_net->isSpecial() || out_net->isSpecial() ||
        !out_net->getBTerms().empty()) {
        return out;
    }
    auto* sdc = sta->cmdMode()->sdc();
    if (sdc->isConstrained(network->dbToSta(buf_inst)) ||
        sdc->isConstrained(network->dbToSta(buf_in_iterm)) ||
        sdc->isConstrained(network->dbToSta(buf_out_iterm)) ||
        sdc->isConstrained(network->dbToSta(out_net))) {
        return out;
    }

    const auto up_it = net_to_state.find(in_net);
    if (up_it == net_to_state.end() || !up_it->second || !up_it->second->driver) {
        return out;
    }
    const NetState& up_state = *up_it->second;
    auto* up_inst = up_state.driver->getInst();
    if (!up_inst) {
        return out;
    }
    CellModel up_orig = analysis.driverModel(up_state);
    if (!up_orig.cell || !up_orig.output) {
        return out;
    }
    const char* up_crit_in_name = nullptr;
    float up_in_slew = up_state.input_slew;
    if (up_orig.cell->hasSequentials()) {
        for (auto* pin : up_inst->getITerms()) {
            if (pin->getIoType() != odb::dbIoType::INPUT ||
                pin->getSigType().isSupply() || !pin->getNet()) {
                continue;
            }
            auto* lp = network->libertyPort(network->dbToSta(pin));
            if (lp && lp->isClock()) {
                up_crit_in_name = pin->getMTerm()->getConstName();
                up_orig.input = lp;
                up_in_slew = pinMaxSlew(sta, pin, up_state.input_slew);
                break;
            }
        }
    } else {
        float best_in_s = kInf;
        for (auto* pin : up_inst->getITerms()) {
            if (pin->getIoType() != odb::dbIoType::INPUT ||
                pin->getSigType().isSupply() || !pin->getNet()) {
                continue;
            }
            auto* sp = network->dbToSta(pin);
            const float is = fastPinMaxSlack(sta, sp);
            if (std::isfinite(is) && is < best_in_s) {
                best_in_s = is;
                up_crit_in_name = pin->getMTerm()->getConstName();
                up_orig.input = network->libertyPort(sp);
                up_in_slew = pinMaxSlew(sta, pin, up_state.input_slew);
            }
        }
    }

    // Current STA arrival delta from up_state.driver to each load on out_net:
    auto* up_drvr_v =
        sta->graph()->pinDrvrVertex(network->dbToSta(up_state.driver));
    if (!up_drvr_v) {
        return out;
    }
    const float at_up_out = fastVertexMaxArrival(sta, up_drvr_v, sta::RiseFallBoth::riseFall());
    if (!std::isfinite(at_up_out)) {
        return out;
    }

    const size_t merged_load_count =
        (up_state.loads.empty() ? 0u : (up_state.loads.size() - 1u)) +
        buf_out_state.loads.size();
    const double eff_fanout_lim = effectiveMaxLoads(up_state, common.max_fanout);
    const double unbuf_fanout_lim =
        (up_state.fanout_ratio <= 1.0f &&
         merged_load_count <= up_state.loads.size())
            ? double(up_state.loads.size())
            : eff_fanout_lim;
    if (double(merged_load_count) > unbuf_fanout_lim) {
        return out;
    }

    int ux = 0, uy = 0, bx = 0, by = 0;
    up_inst->getLocation(ux, uy);
    buf_inst->getLocation(bx, by);
    const double dbu =
        double(std::max(1, out_net->getBlock()->getDbUnitsPerMicron()));
    const double dbu2 = dbu * dbu;

    // Exact post-merge pin + Steiner-bbox wire capacitance (sheds redundant
    // back-step / overlapping wire corridors when buf_inst detoured off-axis,
    // while preserving live GR congestion multipliers on in_net / out_net):
    const float buf_cin = buf_in_p->capacitance(sta::MinMax::max());
    float sum_up_pin_c = 0.0f;
    int in_x0 = ux, in_x1 = ux, in_y0 = uy, in_y1 = uy;
    int mg_x0 = ux, mg_x1 = ux, mg_y0 = uy, mg_y1 = uy;
    for (const auto& sl : up_state.loads) {
        sum_up_pin_c += sl.capacitance;
        in_x0 = std::min(in_x0, sl.x);
        in_x1 = std::max(in_x1, sl.x);
        in_y0 = std::min(in_y0, sl.y);
        in_y1 = std::max(in_y1, sl.y);
        if (sl.term != buf_in_iterm) {
            mg_x0 = std::min(mg_x0, sl.x);
            mg_x1 = std::max(mg_x1, sl.x);
            mg_y0 = std::min(mg_y0, sl.y);
            mg_y1 = std::max(mg_y1, sl.y);
        }
    }
    for (auto* bt : in_net->getBTerms()) {
        int px = ux, py = uy;
        if (bt->getFirstPinLocation(px, py)) {
            in_x0 = std::min(in_x0, px);
            in_x1 = std::max(in_x1, px);
            in_y0 = std::min(in_y0, py);
            in_y1 = std::max(in_y1, py);
            mg_x0 = std::min(mg_x0, px);
            mg_x1 = std::max(mg_x1, px);
            mg_y0 = std::min(mg_y0, py);
            mg_y1 = std::max(mg_y1, py);
        }
    }
    float sum_out_pin_c = 0.0f;
    int out_x0 = bx, out_x1 = bx, out_y0 = by, out_y1 = by;
    for (const auto& ol : buf_out_state.loads) {
        sum_out_pin_c += ol.capacitance;
        out_x0 = std::min(out_x0, ol.x);
        out_x1 = std::max(out_x1, ol.x);
        out_y0 = std::min(out_y0, ol.y);
        out_y1 = std::max(out_y1, ol.y);
        mg_x0 = std::min(mg_x0, ol.x);
        mg_x1 = std::max(mg_x1, ol.x);
        mg_y0 = std::min(mg_y0, ol.y);
        mg_y1 = std::max(mg_y1, ol.y);
    }
    const float up_wire_c = std::max(0.0f, up_state.capacitance - sum_up_pin_c);
    const float out_wire_c =
        std::max(0.0f, buf_out_state.capacitance - sum_out_pin_c);
    const auto steinerMult = [](size_t n) -> double {
        return 1.0 + 0.08 * std::sqrt(double(n > 1u ? (n - 1u) : 0u));
    };
    const double hpwl_in_raw = double(in_x1 - in_x0) + double(in_y1 - in_y0);
    const double hpwl_mg_raw = double(mg_x1 - mg_x0) + double(mg_y1 - mg_y0);
    // Never unbuffer a long-span repeater shielding a logic gate / DFF from a
    // cross-chip congested route (prevents GR-50 detour slew blowups):
    const double max_mg_hpwl =
        (up_orig.cell->isBuffer() || up_orig.cell->isInverter())
            ? std::max(170.0 * dbu, hpwl_in_raw + 90.0 * dbu)
            : std::max(90.0 * dbu, hpwl_in_raw + 45.0 * dbu);
    if (hpwl_mg_raw > max_mg_hpwl) {
        return out;
    }
    const double len_in =
        hpwl_in_raw * steinerMult(up_state.loads.size());
    const double len_out =
        (double(out_x1 - out_x0) + double(out_y1 - out_y0)) *
        steinerMult(buf_out_state.loads.size());
    const double len_mg =
        hpwl_mg_raw * steinerMult(merged_load_count);
    const double wire_ratio =
        (len_in + len_out > dbu)
            ? std::clamp(len_mg / (len_in + len_out), 0.65, 1.05)
            : 1.0;
    const float new_pin_c =
        std::max(0.0f, sum_up_pin_c - buf_cin) + sum_out_pin_c;
    const float merged_cap =
        std::max(0.0f, new_pin_c + float(double(up_wire_c + out_wire_c) * wire_ratio));

    const auto up_rf0 = analysis.predictedTimingRf(
        up_orig, up_state.capacitance, up_in_slew, up_in_slew);
    if (!up_rf0.has_r && !up_rf0.has_f) {
        return out;
    }
    const float up_s0 = std::max(
        up_rf0.has_r ? up_rf0.slew_r : 0.0f,
        up_rf0.has_f ? up_rf0.slew_f : 0.0f);
    const float buf_s0 = pinMaxSlew(sta, buf_out_iterm, up_s0);

    // Calibrate sheet resistance per DBU only on >=15um spans (so a 1.5um
    // co_buf step with 2 vias never inflates r_per_dbu 20x!) and clamp to
    // physical metal RC bounds [0.38, 1.30] ohm/um:
    double r_per_dbu = 0.65 / dbu;
    {
        double best_span = 0.0;
        double est_r = 0.0;
        const double d_ub = manhattanDist(ux, uy, bx, by);
        if (d_ub >= 15.0 * dbu && up_state.capacitance > 0.0f) {
            float elm = 0.0f;
            bool ex = false;
            sta->findElmore(network->dbToSta(up_state.driver),
                            network->dbToSta(buf_in_iterm), sta::RiseFall::rise(),
                            sta::MinMax::max(), elm, ex);
            if (ex && elm > 0.0f) {
                best_span = d_ub;
                est_r = double(elm) / (d_ub * 0.65 * double(up_state.capacitance));
            }
        }
        for (const auto& ol : buf_out_state.loads) {
            const double d_bo = manhattanDist(bx, by, ol.x, ol.y);
            if (d_bo > best_span && d_bo >= 15.0 * dbu &&
                buf_out_state.capacitance > 0.0f) {
                float elm = 0.0f;
                bool ex = false;
                sta->findElmore(network->dbToSta(buf_out_iterm),
                                network->dbToSta(ol.term), sta::RiseFall::rise(),
                                sta::MinMax::max(), elm, ex);
                if (ex && elm > 0.0f) {
                    best_span = d_bo;
                    est_r = double(elm) /
                            (d_bo * 0.65 * double(buf_out_state.capacitance));
                }
            }
        }
        if (best_span > 0.0 && est_r > 0.0) {
            r_per_dbu = std::clamp(est_r, 0.38 / dbu, 1.30 / dbu);
        }
    }

    const double buf_area = detail::area(buf_inst->getMaster());
    const double buf_leak = DesignAnalysis::cellLeakage(buf_cell);

    // Build full LVT co-upsize ladder for up_inst (never truncating to the
    // first 3 HVT/RVT entries of lookupEquivalents!):
    std::vector<const CellModel*> up_choices{&up_orig};
    if (common.actions.resize && !up_inst->isFixed() &&
        !up_inst->isDoNotTouch() && !analysis.resizeExcluded(up_inst) &&
        !up_orig.cell->isClockGate() && !up_orig.cell->isIsolationCell() &&
        !up_orig.cell->isLevelShifter() &&
        (!up_orig.cell->hasSequentials() || common.allow_sequential_resize) &&
        !analysis.protectedInputs(up_inst, up_orig.cell->hasSequentials())) {
        NetState virt_up = up_state;
        virt_up.capacitance = merged_cap;
        auto ups = cells.jointResize(virt_up, /*allow_downsize=*/false,
                                     /*check_load=*/false);
        int max_up_vt = analysis.vtRank(up_orig.cell);
        for (const auto* cm : ups) {
            if (cm && cm->cell && !isDelayMasterName(cm->master->getName())) {
                max_up_vt = std::max(max_up_vt, analysis.vtRank(cm->cell));
            }
        }
        const bool single_in_or_seq =
            up_orig.cell->isBuffer() || up_orig.cell->isInverter() ||
            up_orig.cell->hasSequentials();
        const double max_up_area =
            single_in_or_seq
                ? kInf
                : std::max(4.0 * up_orig.area, up_orig.area + 2.0 * buf_area);
        std::vector<const CellModel*> lvt_ups;
        for (const auto* cm : ups) {
            if (!cm || !cm->master || !cm->cell ||
                isDelayMasterName(cm->master->getName()) ||
                cm->area > max_up_area) {
                continue;
            }
            if (!analysis.hasVtGroups() ||
                analysis.vtRank(cm->cell) == max_up_vt) {
                lvt_ups.push_back(cm);
            }
        }
        std::sort(lvt_ups.begin(), lvt_ups.end(),
                  [](const CellModel* a, const CellModel* b) {
                      if (a->area != b->area) {
                          return a->area < b->area;
                      }
                      return a->max_cap < b->max_cap;
                  });
        if (lvt_ups.size() <= 6u) {
            for (const auto* cm : lvt_ups) {
                up_choices.push_back(cm);
            }
        } else {
            // Evenly sample up to 6 LVT drive steps from same-size LVT up to top LVT:
            std::unordered_set<odb::dbMaster*> added_m;
            for (size_t k = 0; k < 6u; ++k) {
                const size_t idx = (k * (lvt_ups.size() - 1u)) / 5u;
                if (added_m.insert(lvt_ups[idx]->master).second) {
                    up_choices.push_back(lvt_ups[idx]);
                }
            }
        }
    }

    double out_before_act_min = kInf;
    double local_before_real_min = kInf;
    std::vector<float> out_real_s(buf_out_state.loads.size());
    std::vector<float> out_act_s(buf_out_state.loads.size());
    std::vector<float> out_cur_sub_delay(buf_out_state.loads.size());
    for (size_t i = 0; i < buf_out_state.loads.size(); ++i) {
        auto* lpin = network->dbToSta(buf_out_state.loads[i].term);
        const float rs = fastPinMaxSlack(sta, lpin);
        if (!std::isfinite(rs)) {
            return out;
        }
        const float as =
            active_load_slack ? active_load_slack(buf_out_state.loads[i].term, rs)
                              : rs;
        out_real_s[i] = rs;
        out_act_s[i] = as;
        out_before_act_min = std::min(out_before_act_min, double(as));
        local_before_real_min = std::min(local_before_real_min, double(rs));
        auto* lv = sta->graph()->pinLoadVertex(lpin);
        const float at_l =
            lv ? fastVertexMaxArrival(sta, lv, sta::RiseFallBoth::riseFall())
               : at_up_out;
        out_cur_sub_delay[i] = std::max(0.0f, at_l - at_up_out);
    }
    if (!std::isfinite(out_before_act_min)) {
        return out;
    }

    struct SibLoad {
        float real_s = 0.0f;
        float act_s = 0.0f;
        float elmore = 0.0f;
        int x = 0, y = 0;
    };
    std::vector<SibLoad> siblings;
    for (const auto& sl : up_state.loads) {
        if (sl.term == buf_in_iterm) {
            continue;
        }
        auto* lpin = network->dbToSta(sl.term);
        const float rs = fastPinMaxSlack(sta, lpin);
        if (!std::isfinite(rs)) {
            continue;
        }
        local_before_real_min = std::min(local_before_real_min, double(rs));
        const float as = active_load_slack ? active_load_slack(sl.term, rs) : rs;
        float em = 0.0f;
        for (const auto* rf : {sta::RiseFall::rise(), sta::RiseFall::fall()}) {
            float wd = 0.0f;
            bool ex = false;
            sta->findElmore(network->dbToSta(up_state.driver), lpin, rf,
                            sta::MinMax::max(), wd, ex);
            if (ex && std::isfinite(wd)) {
                em = std::max(em, wd);
            }
        }
        siblings.push_back({rs, as, em, sl.x, sl.y});
    }

    struct ScoredUnbuf {
        UnbufferMove mv;
        double eff_score = -kInf;
    };
    std::vector<ScoredUnbuf> scored;

    for (const CellModel* uc : up_choices) {
        CellModel u_eval = *uc;
        if (uc != &up_orig) {
            u_eval.output = uc->cell->findLibertyPort(
                up_state.driver->getMTerm()->getConstName());
            if (up_crit_in_name) {
                u_eval.input = uc->cell->findLibertyPort(up_crit_in_name);
            }
            if (!u_eval.output || (up_crit_in_name && !u_eval.input)) {
                continue;
            }
        }
        float max_c = kInf;
        bool lim_ok = false;
        u_eval.output->capacitanceLimit(sta::MinMax::max(), max_c, lim_ok);
        if (!lim_ok) {
            u_eval.cell->libertyLibrary()->defaultMaxCapacitance(max_c, lim_ok);
        }
        if (lim_ok && max_c > 0.0f && merged_cap > max_c * 0.96f &&
            up_state.cap_ratio <= 0.96f && buf_out_state.cap_ratio <= 0.96f) {
            continue;
        }

        const auto up_rf1 =
            analysis.predictedTimingRf(u_eval, merged_cap, up_in_slew, up_in_slew);
        if (!up_rf1.has_r && !up_rf1.has_f) {
            continue;
        }
        const float up_s1 = std::max(
            up_rf1.has_r ? up_rf1.slew_r : 0.0f,
            up_rf1.has_f ? up_rf1.slew_f : 0.0f);
        if (std::isfinite(up_state.slew_limit) && up_state.slew_limit > 0.0f) {
            const float new_sr = up_s1 / up_state.slew_limit;
            const float max_sr =
                std::max(0.68f, std::max(up_state.slew_ratio,
                                         buf_out_state.slew_ratio) -
                                    0.03f);
            if (new_sr > max_sr) {
                continue;
            }
        }
        const float abs_slew_cap =
            (up_orig.cell->isBuffer() || up_orig.cell->isInverter())
                ? 0.24e-9f
                : 0.20e-9f;
        if (up_s1 > std::max(abs_slew_cap, std::max(up_s0, buf_s0) * 1.10f)) {
            continue;
        }

        // Upstream input cap & sibling/endpoint protection if up_inst was resized:
        double dd_up_prev = 0.0;
        double up_prev_tns_delta = 0.0;
        double cand_before_real_min = local_before_real_min;
        double after_real_min = kInf;
        bool up_in_blocked = false;
        std::vector<std::pair<odb::dbNet*, float>> up_cap_deltas;
        if (uc != &up_orig) {
            for (auto* pin : up_inst->getITerms()) {
                if (pin->getIoType() != odb::dbIoType::INPUT ||
                    pin->getSigType().isSupply() || !pin->getNet()) {
                    continue;
                }
                auto* sta_pin = network->dbToSta(pin);
                const auto* op = network->libertyPort(sta_pin);
                const auto* np =
                    uc->cell->findLibertyPort(pin->getMTerm()->getConstName());
                if (!op || !np || op->isClock() ||
                    sta->isClock(sta_pin, sta->cmdMode())) {
                    continue;
                }
                const float dc = np->capacitance(sta::MinMax::max()) -
                                 op->capacitance(sta::MinMax::max());
                if (dc <= 0.0f) {
                    continue;
                }
                up_cap_deltas.emplace_back(pin->getNet(), dc);
                double p_pen = 0.0;
                if (const auto pit = net_to_state.find(pin->getNet());
                    pit != net_to_state.end() && pit->second &&
                    pit->second->driver) {
                    const auto pmod = analysis.driverModel(*pit->second);
                    if (pmod.cell && pmod.output) {
                        const auto pr0 = analysis.predictedTimingRf(
                            pmod, pit->second->capacitance,
                            pit->second->input_slew, pit->second->input_slew);
                        const auto pr1 = analysis.predictedTimingRf(
                            pmod, pit->second->capacitance + dc,
                            pit->second->input_slew, pit->second->input_slew);
                        double pdd = 0.0, pds = 0.0;
                        if (pr0.has_r && pr1.has_r) {
                            pdd = std::max(pdd, double(pr1.delay_r - pr0.delay_r));
                            pds = std::max(pds, double(pr1.slew_r - pr0.slew_r));
                        }
                        if (pr0.has_f && pr1.has_f) {
                            pdd = std::max(pdd, double(pr1.delay_f - pr0.delay_f));
                            pds = std::max(pds, double(pr1.slew_f - pr0.slew_f));
                        }
                        p_pen = pdd + 0.30 * std::max(0.0, pds);
                        if (!up_orig.cell->hasSequentials()) {
                            dd_up_prev = std::max(dd_up_prev, p_pen);
                        } else {
                            // Protect launch DFF's D-input setup endpoint!
                            const float d_rs = fastPinMaxSlack(sta, sta_pin);
                            if (std::isfinite(d_rs)) {
                                cand_before_real_min =
                                    std::min(cand_before_real_min, double(d_rs));
                                const double d_new = double(d_rs) - p_pen;
                                after_real_min = std::min(after_real_min, d_new);
                                if (d_rs < 0.0f || d_new < 0.0) {
                                    up_prev_tns_delta +=
                                        std::min(0.0, d_new) -
                                        std::min(0.0, double(d_rs));
                                }
                                if (d_rs < 15e-12f && p_pen > 2.0e-12) {
                                    up_in_blocked = true;
                                    break;
                                }
                            }
                        }
                        // Check upstream siblings on pin->getNet():
                        for (const auto& pld : pit->second->loads) {
                            if (pld.term == pin) {
                                continue;
                            }
                            const float s_rs =
                                fastPinMaxSlack(sta, network->dbToSta(pld.term));
                            if (std::isfinite(s_rs)) {
                                cand_before_real_min =
                                    std::min(cand_before_real_min, double(s_rs));
                                const double s_new = double(s_rs) - p_pen;
                                after_real_min = std::min(after_real_min, s_new);
                                if (s_rs < 0.0f || s_new < 0.0) {
                                    up_prev_tns_delta +=
                                        std::min(0.0, s_new) -
                                        std::min(0.0, double(s_rs));
                                }
                            }
                        }
                    }
                }
            }
        }
        if (up_in_blocked) {
            continue;
        }

        double up_self_dd = -double(kInf);
        if (up_rf0.has_r && up_rf1.has_r) {
            up_self_dd = std::max(up_self_dd, double(up_rf1.delay_r - up_rf0.delay_r));
        }
        if (up_rf0.has_f && up_rf1.has_f) {
            up_self_dd = std::max(up_self_dd, double(up_rf1.delay_f - up_rf0.delay_f));
        }
        if (!std::isfinite(up_self_dd)) {
            continue;
        }
        const double delta_up_gate = up_self_dd + dd_up_prev;
        const double extra_up_cap = double(merged_cap - up_state.capacitance);
        const double sib_slew_pen =
            0.34 * std::max(0.0, double(up_s1 - up_s0));

        double after_active_min = kInf;
        double tns_delta = up_prev_tns_delta;
        bool sib_blocked = false;
        for (const auto& sib : siblings) {
            const double pos_extra = std::max(0.0, extra_up_cap);
            const double sib_wire_dd =
                (sib.elmore > 0.0f && up_state.capacitance > 0.0f)
                    ? double(sib.elmore) * (pos_extra / double(up_state.capacitance))
                    : r_per_dbu * manhattanDist(ux, uy, sib.x, sib.y) * 0.65 * pos_extra;
            const double sib_pen = delta_up_gate + sib_wire_dd + sib_slew_pen;
            const double sib_new_act = double(sib.act_s) - sib_pen;
            const double sib_new_real = double(sib.real_s) - sib_pen;
            after_real_min = std::min(after_real_min, sib_new_real);
            if (sib.real_s < 0.0f || sib_new_real < 0.0) {
                tns_delta +=
                    std::min(0.0, sib_new_real) - std::min(0.0, double(sib.real_s));
            }
            if (double(sib.act_s) <= out_before_act_min + 2.0e-12) {
                // Never delete an isolation buffer if it degrades an equally or
                // more-critical sibling by > 1.5ps (forces co-upsize instead!):
                if (sib_pen > 1.5e-12) {
                    sib_blocked = true;
                    break;
                }
            } else {
                after_active_min = std::min(after_active_min, sib_new_act);
            }
        }
        if (sib_blocked) {
            continue;
        }

        for (size_t i = 0; i < buf_out_state.loads.size(); ++i) {
            const auto& ld = buf_out_state.loads[i];
            const double new_wire =
                r_per_dbu * manhattanDist(ux, uy, ld.x, ld.y) *
                0.65 * double(merged_cap);
            const double ld_s1 = double(up_s1) + 2.0 * new_wire;
            const double ds_load = ld_s1 - double(buf_s0);
            // Downstream cell-delay slew shift: penalize degraded slew at 0.35x,
            // credit sharpened LVT slew conservatively (<= 28ps):
            const double ld_slew_pen =
                (ds_load >= 0.0)
                    ? (0.35 * ds_load)
                    : std::max(-28e-12, 0.20 * ds_load);
            const double g =
                double(out_cur_sub_delay[i]) - new_wire - delta_up_gate - ld_slew_pen;
            const double new_act = double(out_act_s[i]) + g;
            const double new_real = double(out_real_s[i]) + g;
            after_active_min = std::min(after_active_min, new_act);
            after_real_min = std::min(after_real_min, new_real);
            if (out_real_s[i] < 0.0f || new_real < 0.0) {
                tns_delta +=
                    std::min(0.0, new_real) - std::min(0.0, double(out_real_s[i]));
            }
        }
        if (!std::isfinite(after_active_min) || !std::isfinite(after_real_min) ||
            (std::isfinite(wns_guard_floor) &&
             after_real_min < double(wns_guard_floor))) {
            continue;
        }
        const double gain = after_active_min - out_before_act_min;
        if (gain <= 4e-12 || tns_delta < -5e-12) {
            continue;
        }

        UnbufferMove mv;
        mv.plan.buffer_inst = buf_inst;
        mv.plan.survivor_net = in_net;
        mv.plan.removed_net = out_net;
        if (uc != &up_orig) {
            mv.plan.upstream_driver_replacement =
                CellReplacement{up_inst, uc->master};
        }
        mv.action_key = "unbuf:" + std::to_string(buf_inst->getId()) + ":" +
                        (uc != &up_orig ? uc->master->getName() : "keep");
        mv.active_slack_gain = gain;
        mv.real_after_min_slack = after_real_min;
        mv.added_area =
            (uc != &up_orig ? (uc->area - up_orig.area) : 0.0) - buf_area;
        mv.added_leakage =
            (uc != &up_orig
                 ? (DesignAnalysis::cellLeakage(uc->cell) -
                    DesignAnalysis::cellLeakage(up_orig.cell))
                 : 0.0) -
            buf_leak;
        mv.touched_insts = {buf_inst, up_inst};
        mv.touched_nets = {in_net, out_net};
        mv.upstream_cap_deltas = std::move(up_cap_deltas);

        const double net_added_um2 = mv.added_area / dbu2;
        const double eff_score =
            gain + 0.06 * std::clamp(tns_delta, -30e-12, 200e-12) -
            0.6e-12 * std::max(0.0, net_added_um2);
        scored.push_back({std::move(mv), eff_score});
    }

    std::sort(scored.begin(), scored.end(),
              [](const ScoredUnbuf& a, const ScoredUnbuf& b) {
                  return a.eff_score > b.eff_score;
              });
    out.reserve(scored.size());
    for (auto& s : scored) {
        out.push_back(std::move(s.mv));
    }
    return out;
}

BufferTreeEdits applyTreeRebuffer(
    sta::dbSta* sta, const TreeRebufferPlan& plan,
    const BufferInsertionOptions& naming,
    std::vector<odb::dbInst*>* out_extra_removed) {
    if (!sta || !plan.root_net ||
        (plan.removed_buffers.empty() && plan.reconnected_leaf_iterms.empty())) {
        throw std::invalid_argument("invalid tree rebuffer plan");
    }
    auto* db_net = sta->getDbNetwork();
    sta::Net* root_sta_net = db_net->dbToSta(plan.root_net);

    // 1. Disconnect all explicitly removed internal buffer pins first:
    for (auto* b_inst : plan.removed_buffers) {
        if (!b_inst || b_inst->isFixed() || b_inst->isDoNotTouch() ||
            hasHierarchicalPins(b_inst)) {
            throw std::runtime_error("tree rebuffer encountered protected buffer");
        }
        for (auto* it : b_inst->getITerms()) {
            if (it->getSigType().isSupply() || !it->getNet()) {
                continue;
            }
            sta->disconnectPin(db_net->dbToSta(it));
        }
    }

    // Track internal nets whose critical leaves are pulled out (for FastTrackBypass
    // dead-buffer cleanup if an internal leaf buffer loses all its loads):
    odb::dbBlock* block = plan.root_net->getBlock();
    std::unordered_set<uint32_t> vacated_net_ids;
    for (auto* leaf : plan.reconnected_leaf_iterms) {
        if (leaf && leaf->getNet() && leaf->getNet() != plan.root_net) {
            vacated_net_ids.insert(leaf->getNet()->getId());
        }
    }

    // 2. Reconnect selected leaf load iterms onto root_net:
    for (auto* leaf : plan.reconnected_leaf_iterms) {
        if (!leaf || leaf->getModNet() != nullptr) {
            throw std::runtime_error("tree rebuffer encountered hierarchical leaf");
        }
        sta::Pin* sp = db_net->dbToSta(leaf);
        sta::Instance* s_inst = db_net->dbToSta(leaf->getInst());
        sta::Port* s_port = db_net->port(sp);
        if (leaf->getNet()) {
            sta->disconnectPin(sp);
        }
        sta->connectPin(s_inst, s_port, root_sta_net);
    }

    // 3. Destroy removed buffer instances and empty internal nets:
    for (auto* b_inst : plan.removed_buffers) {
        sta->deleteInstance(db_net->dbToSta(b_inst));
    }
    for (auto* r_net : plan.removed_nets) {
        if (r_net && r_net != plan.root_net && r_net->getITerms().empty() &&
            r_net->getBTerms().empty()) {
            odb::dbNet::destroy(r_net);
        }
    }

    // Prune any dangling leaf buffer whose output net lost its last load:
    for (int pass = 0; pass < 6 && !vacated_net_ids.empty(); ++pass) {
        std::unordered_set<uint32_t> next_vacated;
        for (uint32_t vnet_id : vacated_net_ids) {
            odb::dbNet* vnet = odb::dbNet::getValidNet(block, vnet_id);
            if (!vnet || vnet == plan.root_net || !vnet->getBTerms().empty() ||
                vnet->isDoNotTouch()) {
                continue;
            }
            auto viterms = vnet->getITerms();
            auto vit = viterms.begin();
            if (vit != viterms.end() && ++vit == viterms.end()) {
                auto* sole = *viterms.begin();
                if (sole && sole->getIoType() == odb::dbIoType::OUTPUT) {
                    auto* dead_buf = sole->getInst();
                    const auto* lc = db_net->libertyCell(dead_buf);
                    if (dead_buf && lc && lc->isBuffer() &&
                        !dead_buf->isFixed() && !dead_buf->isDoNotTouch() &&
                        !hasHierarchicalPins(dead_buf)) {
                        std::vector<odb::dbITerm*> pins_to_disc;
                        for (auto* bit : dead_buf->getITerms()) {
                            if (bit->getSigType().isSupply() || !bit->getNet()) {
                                continue;
                            }
                            if (bit->getIoType() == odb::dbIoType::INPUT &&
                                bit->getNet() != plan.root_net) {
                                next_vacated.insert(bit->getNet()->getId());
                            }
                            pins_to_disc.push_back(bit);
                        }
                        for (auto* bit : pins_to_disc) {
                            sta->disconnectPin(db_net->dbToSta(bit));
                        }
                        if (out_extra_removed) {
                            out_extra_removed->push_back(dead_buf);
                        }
                        sta->deleteInstance(db_net->dbToSta(dead_buf));
                        if (vnet->getITerms().empty()) {
                            odb::dbNet::destroy(vnet);
                        }
                    }
                }
            }
        }
        vacated_net_ids = std::move(next_vacated);
    }

    // 4. Synthesize the new flat/balanced critical-bypass tree on root_net:
    if (plan.new_tree.nodes.empty()) {
        if (plan.new_tree.driver_replacement) {
            replaceCell(*plan.new_tree.driver_replacement);
        }
        return {};
    }
    if (!plan.new_tree.net || plan.new_tree.net->isDoNotTouch() ||
        plan.new_tree.net->isSpecial() ||
        plan.new_tree.net->getSigType() != odb::dbSigType::SIGNAL ||
        !plan.new_tree.net->getFirstDriverTerm()) {
        return {};
    }
    return applyBufferTree(plan.new_tree, naming);
}

std::vector<TreeRebufferMove> probeTreeRebufferMoves(
    DesignAnalysis& analysis, CellCandidates& cells, sta::dbSta* sta,
    const NetState& root_state,
    const std::unordered_map<odb::dbNet*, const NetState*>& net_to_state,
    const std::unordered_map<odb::dbInst*, const NetState*>& /*driven_by_inst*/,
    const std::function<float(odb::dbObject*, float)>& active_load_slack,
    const RepairCommonOptions& common, float wns_guard_floor,
    bool star_flatten_only, bool zero_displacement_only, bool post_gr_focus) {
    std::vector<TreeRebufferMove> out;
    if (!common.actions.buffer || !root_state.driver || !sta->graph()) {
        return out;
    }
    auto* root_inst = root_state.driver->getInst();
    auto* network = sta->getDbNetwork();
    const auto* root_cell = network->libertyCell(root_inst);
    if (!root_cell) {
        return out;
    }
    if (root_state.net->isDoNotTouch() || root_state.net->isSpecial() ||
        hasHierarchicalPins(root_inst)) {
        return out;
    }
    // Fast pre-check: only inspect nets that actually drive at least one
    // downstream removable buffer (O(fanout) ~10ns reject for normal nets).
    bool has_child_buf = false;
    for (const auto& ld : root_state.loads) {
        if (ld.term->getObjectType() == odb::dbITermObj) {
            auto* b_inst = static_cast<odb::dbITerm*>(ld.term)->getInst();
            const auto* b_cell = b_inst ? network->libertyCell(b_inst) : nullptr;
            if (b_cell && b_cell->isBuffer() && !b_inst->isFixed() &&
                !b_inst->isDoNotTouch()) {
                has_child_buf = true;
                break;
            }
        }
    }
    if (!has_child_buf) {
        return out;
    }
    auto* sdc = sta->cmdMode()->sdc();

    // Pick clean, strong LVT/fast setup buffers sorted by drive capacity:
    std::vector<const CellModel*> fast_bufs;
    for (const auto& b : analysis.bufferChoices()) {
        if (!b.master || !b.cell || !b.input || !b.output ||
            isDelayMasterName(b.master->getName())) {
            continue;
        }
        fast_bufs.push_back(&b);
    }
    if (fast_bufs.empty()) {
        return out;
    }

    // BFS downstream through removable buffers to discover multi-stage daisy chains!
    struct DeepBuf {
        odb::dbInst* inst = nullptr;
        odb::dbITerm* in_iterm = nullptr;
        odb::dbNet* cur_in_net = nullptr;
        odb::dbNet* out_net = nullptr;
        size_t out_load_count = 0;
        float in_cap = 0.0f;
        float in_slew = 0.0f;
        int bx = 0, by = 0;
        double parent_dist = 0.0;
        float in_arrival = 0.0f;
        float min_act_slack = kInf;
        unsigned depth = 0;
        std::vector<int> anc_deep;
    };
    struct LeafSink {
        odb::dbObject* term = nullptr;
        odb::dbITerm* reconnected_iterm = nullptr; // non-null if moved from internal net
        float cap = 0.0f;
        int x = 0, y = 0;
        float real_slack = 0.0f;
        float active_slack = 0.0f;
        float cur_delay_from_root = 0.0f;
        unsigned buf_depth = 0;
        std::vector<int> ancestor_deep_bufs; // ordered shallow -> deep
        std::vector<odb::dbNet*> path_nets;  // root_net -> ... -> leaf's net
    };

    std::vector<DeepBuf> deep_bufs;
    std::vector<odb::dbInst*> rem_bufs;
    std::vector<odb::dbNet*> rem_nets;
    std::vector<odb::dbITerm*> reconn_leaves;
    std::vector<LeafSink> sinks;
    std::unordered_set<odb::dbInst*> seen_bufs;
    std::unordered_set<odb::dbNet*> seen_nets{root_state.net};
    unsigned max_buf_depth = 0;
    double removed_area = 0.0;
    double removed_leak = 0.0;
    bool can_full_teardown = true;

    auto* root_drvr_v =
        sta->graph()->pinDrvrVertex(network->dbToSta(root_state.driver));
    if (!root_drvr_v) {
        return out;
    }
    const float at_root = fastVertexMaxArrival(sta, root_drvr_v, sta::RiseFallBoth::riseFall());
    if (!std::isfinite(at_root)) {
        return out;
    }

    struct QueueNet {
        const NetState* st = nullptr;
        unsigned depth = 0;
        std::vector<int> anc_deep;
        std::vector<odb::dbNet*> path_nets;
    };
    std::vector<QueueNet> q{{&root_state, 0u, {}, {root_state.net}}};
    for (size_t qi = 0; qi < q.size(); ++qi) {
        const NetState* cur_st = q[qi].st;
        const unsigned cur_d = q[qi].depth;
        const std::vector<int> cur_anc = q[qi].anc_deep;
        const std::vector<odb::dbNet*> cur_pnets = q[qi].path_nets;
        for (const auto& ld : cur_st->loads) {
            bool expanded = false;
            if (ld.term->getObjectType() == odb::dbITermObj &&
                rem_bufs.size() < 256 && cur_d < 14) {
                auto* iterm = static_cast<odb::dbITerm*>(ld.term);
                auto* b_inst = iterm->getInst();
                const auto* b_cell = network->libertyCell(b_inst);
                if (b_inst && b_cell && b_cell->isBuffer() &&
                    !isDelayMasterName(b_inst->getMaster()->getName()) &&
                    !b_inst->isFixed() && !b_inst->isDoNotTouch() &&
                    !analysis.resizeExcluded(b_inst) &&
                    !hasHierarchicalPins(b_inst) &&
                    !sdc->isConstrained(network->dbToSta(b_inst)) &&
                    !sdc->isConstrained(network->dbToSta(iterm))) {
                    sta::LibertyPort *bin = nullptr, *bout = nullptr;
                    b_cell->bufferPorts(bin, bout);
                    auto* out_it =
                        bout ? b_inst->findITerm(bout->name().c_str()) : nullptr;
                    auto* out_n = out_it ? out_it->getNet() : nullptr;
                    const auto nit =
                        out_n ? net_to_state.find(out_n) : net_to_state.end();
                    if (out_it && out_n && nit != net_to_state.end() &&
                        nit->second && !out_n->isDoNotTouch() &&
                        !out_n->isSpecial() &&
                        !sdc->isConstrained(network->dbToSta(out_it)) &&
                        !sdc->isConstrained(network->dbToSta(out_n))) {
                        bool has_hier_modnet = false;
                        if (!out_n->getBTerms().empty()) {
                            can_full_teardown = false;
                        }
                        for (const auto& sub_ld : nit->second->loads) {
                            if (sub_ld.term->getObjectType() != odb::dbITermObj) {
                                can_full_teardown = false;
                            } else if (static_cast<odb::dbITerm*>(sub_ld.term)
                                           ->getModNet() != nullptr) {
                                has_hier_modnet = true;
                                break;
                            }
                        }
                        if (!has_hier_modnet &&
                            seen_bufs.insert(b_inst).second &&
                            seen_nets.insert(out_n).second) {
                            rem_bufs.push_back(b_inst);
                            rem_nets.push_back(out_n);
                            removed_area += detail::area(b_inst->getMaster());
                            removed_leak += DesignAnalysis::cellLeakage(b_cell);
                            max_buf_depth = std::max(max_buf_depth, cur_d + 1);

                            std::vector<int> next_anc = cur_anc;
                            if (cur_d >= 1 && iterm->getModNet() == nullptr) {
                                int bx = 0, by = 0, px = 0, py = 0;
                                b_inst->getLocation(bx, by);
                                if (cur_st->driver && cur_st->driver->getInst()) {
                                    cur_st->driver->getInst()->getLocation(px, py);
                                }
                                const double pdist = manhattanDist(px, py, bx, by);
                                auto* lv = sta->graph()->pinLoadVertex(
                                    network->dbToSta(iterm));
                                const float arr_in =
                                    lv ? fastVertexMaxArrival(sta, lv, sta::RiseFallBoth::riseFall())
                                       : at_root;
                                const float slw_in =
                                    pinMaxSlew(sta, iterm, cur_st->input_slew);
                                const int db_idx = static_cast<int>(deep_bufs.size());
                                deep_bufs.push_back(
                                    {b_inst, iterm, cur_st->net, out_n,
                                     nit->second->loads.size(), ld.capacitance,
                                     slw_in, bx, by, pdist, arr_in, kInf,
                                     cur_d + 1, cur_anc});
                                next_anc.push_back(db_idx);
                            }
                            std::vector<odb::dbNet*> next_pnets = cur_pnets;
                            next_pnets.push_back(out_n);
                            q.push_back({nit->second, cur_d + 1,
                                         std::move(next_anc),
                                         std::move(next_pnets)});
                            expanded = true;
                        }
                    }
                }
            }
            if (!expanded) {
                auto* lpin = network->dbToSta(ld.term);
                const float rs = fastPinMaxSlack(sta, lpin);
                const float as =
                    active_load_slack ? active_load_slack(ld.term, rs) : rs;
                auto* lv = sta->graph()->pinLoadVertex(lpin);
                const float atl =
                    lv ? fastVertexMaxArrival(sta, lv, sta::RiseFallBoth::riseFall())
                       : at_root;
                odb::dbITerm* rec_it = nullptr;
                if (cur_d > 0 && ld.term->getObjectType() == odb::dbITermObj) {
                    rec_it = static_cast<odb::dbITerm*>(ld.term);
                    reconn_leaves.push_back(rec_it);
                }
                for (int dbi : cur_anc) {
                    deep_bufs[static_cast<size_t>(dbi)].min_act_slack = std::min(
                        deep_bufs[static_cast<size_t>(dbi)].min_act_slack, as);
                }
                sinks.push_back({ld.term, rec_it, ld.capacitance, ld.x, ld.y,
                                 rs, as, std::max(0.0f, atl - at_root), cur_d,
                                 cur_anc, cur_pnets});
            }
        }
    }

    // Trigger whole-tree rebuffer or surgical FastTrackBypass when there is a
    // >=2-deep serial chain OR an overloaded/slow (>=130ps) existing buffer!
    if (rem_bufs.empty() || sinks.empty() || sinks.size() > 2048) {
        return out;
    }
    float crit_existing_delay = 0.0f;
    double before_active_min = kInf;
    size_t worst_sink_idx = 0;
    for (size_t i = 0; i < sinks.size(); ++i) {
        if (double(sinks[i].active_slack) < before_active_min) {
            before_active_min = double(sinks[i].active_slack);
            worst_sink_idx = i;
        }
    }
    if (!std::isfinite(before_active_min)) {
        return out;
    }
    crit_existing_delay = sinks[worst_sink_idx].cur_delay_from_root;
    if (max_buf_depth < 2 && crit_existing_delay < 130e-12f) {
        return out;
    }

    int rx = 0, ry = 0;
    root_inst->getLocation(rx, ry);
    // Exact SI units: Farads/DBU (~0.19 fF/um) and Ohms/DBU (~0.65 ohm/um):
    const double dbu =
        double(std::max(1, root_state.net->getBlock()->getDbUnitsPerMicron()));
    const double dbu2 = dbu * dbu;
    const double c_per_dbu = 0.00019 * 1e-12 / dbu;
    const double r_per_dbu = 0.65 / dbu;

    CellModel root_orig = analysis.driverModel(root_state);
    if (!root_orig.cell || !root_orig.output) {
        return out;
    }
    const char* root_crit_in_name = nullptr;
    float root_in_slew = root_state.input_slew;
    if (root_orig.cell->hasSequentials()) {
        for (auto* pin : root_inst->getITerms()) {
            if (pin->getIoType() != odb::dbIoType::INPUT ||
                pin->getSigType().isSupply() || !pin->getNet()) {
                continue;
            }
            auto* lp = network->libertyPort(network->dbToSta(pin));
            if (lp && lp->isClock()) {
                if (post_gr_focus) {
                    root_crit_in_name = pin->getMTerm()->getConstName();
                    root_orig.input = lp;
                }
                root_in_slew = pinMaxSlew(sta, pin, root_state.input_slew);
                break;
            }
        }
    } else {
        float worst_rs = kInf;
        for (auto* pin : root_inst->getITerms()) {
            if (pin->getIoType() != odb::dbIoType::INPUT ||
                pin->getSigType().isSupply() || !pin->getNet()) {
                continue;
            }
            auto* sp = network->dbToSta(pin);
            const float is = fastPinMaxSlack(sta, sp);
            if (std::isfinite(is) && is < worst_rs) {
                worst_rs = is;
                root_crit_in_name = pin->getMTerm()->getConstName();
                root_orig.input = network->libertyPort(sp);
                root_in_slew = pinMaxSlew(sta, pin, root_state.input_slew);
            }
        }
    }
    const auto root_rf0 = analysis.predictedTimingRf(
        root_orig, root_state.capacitance, root_in_slew, root_in_slew);
    const float root_d0 = analysis.predictedDelay(
        root_orig, root_state.capacitance, root_in_slew);
    if (!std::isfinite(root_d0) || (!root_rf0.has_r && !root_rf0.has_f)) {
        return out;
    }

    // Pick a strong LVT repeater (e.g. BUFX8..BUFX16 LVT) and a medium side repeater:
    int max_vt = -1;
    for (const auto* b : fast_bufs) {
        max_vt = std::max(max_vt, analysis.vtRank(b->cell));
    }
    std::vector<const CellModel*> lvt_bufs;
    for (const auto* b : fast_bufs) {
        if (!analysis.hasVtGroups() || analysis.vtRank(b->cell) == max_vt) {
            lvt_bufs.push_back(b);
        }
    }
    if (lvt_bufs.empty()) {
        lvt_bufs = fast_bufs;
    }
    std::sort(lvt_bufs.begin(), lvt_bufs.end(),
              [](const CellModel* a, const CellModel* b) {
                  return a->max_cap < b->max_cap;
              });
    const CellModel* med_buf = lvt_bufs[lvt_bufs.size() / 2];
    const CellModel* strong_buf =
        lvt_bufs[std::min(lvt_bufs.size() - 1, (lvt_bufs.size() * 3) / 4)];
    const CellModel* top_buf = lvt_bufs.back();
    const double eff_root_fanout_lim =
        effectiveMaxLoads(root_state, common.max_fanout);

    // -------------------------------------------------------------------------
    // Strategy 0: Daisy-Chain Star-Flatten (with optional atomic root LVT
    // co-upsizing & unloaded intermediate buffer speedup!)
    // Re-roots deep downstream buffers (depth >= 2, including full multi-tap
    // serial chains {b2, b3, b4, b5}!) directly onto root_state.net in parallel:
    // ZERO new buffer cells, ZERO routing congestion, +80..+300ps instant
    // stage-collapse latency reduction!
    // -------------------------------------------------------------------------
    // Pre-GR Pass-1 StarFlatten (preserves exact Pass-1 behavior before
    // mid-flow authoritative GR-25 settles congestion parasitics):
    if (!post_gr_focus) {
        if (!deep_bufs.empty() &&
            double(root_state.loads.size() + 1) <= eff_root_fanout_lim) {
            std::vector<size_t> db_ord;
            db_ord.reserve(deep_bufs.size());
            for (size_t i = 0; i < deep_bufs.size(); ++i) {
                const auto& db = deep_bufs[i];
                const double max_span_dbu =
                    std::max(180.0 * dbu, db.parent_dist + 60.0 * dbu);
                if (!std::isfinite(db.in_arrival) ||
                    db.in_arrival <= at_root + 50e-12f ||
                    manhattanDist(rx, ry, db.bx, db.by) > max_span_dbu) {
                    continue;
                }
                db_ord.push_back(i);
            }
            std::sort(db_ord.begin(), db_ord.end(), [&](size_t a, size_t b) {
                if (deep_bufs[a].min_act_slack != deep_bufs[b].min_act_slack) {
                    return deep_bufs[a].min_act_slack <
                           deep_bufs[b].min_act_slack;
                }
                return deep_bufs[a].depth > deep_bufs[b].depth;
            });

            float root_max_c = kInf;
            bool rlim = false;
            root_orig.output->capacitanceLimit(sta::MinMax::max(), root_max_c,
                                               rlim);
            const size_t free_slots = static_cast<size_t>(std::max(
                0.0, eff_root_fanout_lim - double(root_state.loads.size())));
            const size_t max_m = std::min<size_t>(
                db_ord.size(), std::min<size_t>(6u, free_slots));

            auto isNested = [&](size_t a, size_t b) -> bool {
                for (int anc : deep_bufs[a].anc_deep) {
                    if (static_cast<size_t>(anc) == b) {
                        return true;
                    }
                }
                for (int anc : deep_bufs[b].anc_deep) {
                    if (static_cast<size_t>(anc) == a) {
                        return true;
                    }
                }
                return false;
            };

            std::vector<std::vector<size_t>> cand_sets;
            const size_t single_lim = std::min<size_t>(db_ord.size(), 12u);
            for (size_t j = 0; j < single_lim; ++j) {
                cand_sets.push_back({db_ord[j]});
            }
            if (max_m >= 2u) {
                std::vector<size_t> indep;
                for (size_t dbi : db_ord) {
                    bool conflict = false;
                    for (size_t chosen_i : indep) {
                        if (isNested(dbi, chosen_i)) {
                            conflict = true;
                            break;
                        }
                    }
                    if (!conflict) {
                        indep.push_back(dbi);
                        if (indep.size() >= 2u &&
                            indep.size() <= std::min<size_t>(max_m, 4u)) {
                            cand_sets.push_back(indep);
                        }
                    }
                }
                if (single_lim >= 3u) {
                    for (size_t a = 0; a < std::min<size_t>(single_lim, 6u);
                         ++a) {
                        for (size_t b = a + 1;
                             b < std::min<size_t>(single_lim, 8u); ++b) {
                            if (deep_bufs[db_ord[a]].depth !=
                                deep_bufs[db_ord[b]].depth) {
                                cand_sets.push_back({db_ord[a], db_ord[b]});
                                break;
                            }
                        }
                    }
                }
            }

            std::set<std::string> seen_sf_keys;
            for (const auto& chosen_dbs : cand_sets) {
                if (chosen_dbs.empty() || chosen_dbs.size() > free_slots) {
                    continue;
                }
                std::vector<int> chosen_mask(deep_bufs.size(), 0);
                float extra_c = 0.0f;
                std::vector<odb::dbITerm*> reroot_iterms;
                reroot_iterms.reserve(chosen_dbs.size());
                for (size_t dbi : chosen_dbs) {
                    const auto& db = deep_bufs[dbi];
                    chosen_mask[dbi] = 1;
                    extra_c +=
                        db.in_cap +
                        float(manhattanDist(rx, ry, db.bx, db.by) * c_per_dbu);
                    reroot_iterms.push_back(db.in_iterm);
                }
                const float new_rcap = root_state.capacitance + extra_c;
                if (rlim && root_max_c > 0.0f && new_rcap > root_max_c * 0.85f) {
                    continue;
                }
                const auto root_rf1 = analysis.predictedTimingRf(
                    root_orig, new_rcap, root_in_slew, root_in_slew);
                if (!root_rf1.has_r && !root_rf1.has_f) {
                    continue;
                }
                const float rs1 =
                    std::max(root_rf1.has_r ? root_rf1.slew_r : 0.0f,
                             root_rf1.has_f ? root_rf1.slew_f : 0.0f);
                if (std::isfinite(root_state.slew_limit) &&
                    root_state.slew_limit > 0.0f &&
                    rs1 > root_state.slew_limit * 0.90f) {
                    continue;
                }
                double root_dd = 0.0;
                double root_ds = 0.0;
                if (root_rf0.has_r && root_rf1.has_r) {
                    root_dd = std::max(
                        root_dd, double(root_rf1.delay_r - root_rf0.delay_r));
                    root_ds = std::max(
                        root_ds, double(root_rf1.slew_r - root_rf0.slew_r));
                }
                if (root_rf0.has_f && root_rf1.has_f) {
                    root_dd = std::max(
                        root_dd, double(root_rf1.delay_f - root_rf0.delay_f));
                    root_ds = std::max(
                        root_ds, double(root_rf1.slew_f - root_rf0.slew_f));
                }
                const double root_pen = root_dd + 0.35 * std::max(0.0, root_ds);

                double after_act = kInf;
                double after_real = kInf;
                double tns_gain = 0.0;
                for (const auto& sk : sinks) {
                    int reroot_anc = -1;
                    for (auto it = sk.ancestor_deep_bufs.rbegin();
                         it != sk.ancestor_deep_bufs.rend(); ++it) {
                        if (chosen_mask[static_cast<size_t>(*it)]) {
                            reroot_anc = *it;
                            break;
                        }
                    }
                    double delta = -root_pen;
                    if (reroot_anc >= 0) {
                        const auto& db =
                            deep_bufs[static_cast<size_t>(reroot_anc)];
                        const double saved_up = double(db.in_arrival - at_root);
                        const double new_w =
                            r_per_dbu * manhattanDist(rx, ry, db.bx, db.by) *
                            double(new_rcap);
                        delta = saved_up - new_w - root_pen;
                    }
                    const double new_as = double(sk.active_slack) + delta;
                    const double new_rs = double(sk.real_slack) + delta;
                    after_act = std::min(after_act, new_as);
                    after_real = std::min(after_real, new_rs);
                    if (sk.real_slack < 0.0f || new_rs < 0.0) {
                        tns_gain += std::min(0.0, new_rs) -
                                    std::min(0.0, double(sk.real_slack));
                    }
                }
                if (!std::isfinite(after_act) || !std::isfinite(after_real)) {
                    continue;
                }
                if (std::isfinite(wns_guard_floor) &&
                    after_real < double(wns_guard_floor)) {
                    continue;
                }
                const double wns_gain = after_act - before_active_min;
                if (wns_gain < 15e-12 || tns_gain < -50e-12) {
                    continue;
                }

                std::ostringstream skey;
                skey << "starflatten:" << root_state.net->getId() << ":m"
                     << chosen_dbs.size() << ":"
                     << deep_bufs[chosen_dbs[0]].inst->getId();
                if (!seen_sf_keys.insert(skey.str()).second) {
                    continue;
                }

                TreeRebufferMove mv;
                mv.plan.root_net = root_state.net;
                mv.plan.reconnected_leaf_iterms = std::move(reroot_iterms);
                mv.action_key = skey.str();
                mv.active_slack_gain = wns_gain;
                mv.real_after_min_slack = after_real;
                mv.added_area = 0.0;
                mv.added_leakage = 0.0;
                mv.new_buffer_count = 0u;
                mv.net_buffer_delta = 0;
                mv.locked_insts.push_back(root_inst);
                mv.locked_nets.push_back(root_state.net);
                for (size_t dbi : chosen_dbs) {
                    const auto& db = deep_bufs[dbi];
                    mv.locked_insts.push_back(db.inst);
                    if (db.cur_in_net) {
                        mv.locked_nets.push_back(db.cur_in_net);
                    }
                }
                for (auto* rb : rem_bufs) {
                    mv.locked_insts.push_back(rb);
                }
                out.push_back(std::move(mv));
            }
        }
        if (star_flatten_only) {
            return out;
        }
    }

    // Exact integer-safe fanout ceiling for StarFlatten on strong buffers (e.g.
    // near max_fanout on high-drive buffers) vs conservative 0.90x for weaker gates:
    double sf_root_fanout_lim = eff_root_fanout_lim;
    if (root_orig.cell->isBuffer() || root_orig.cell->isInverter()) {
        double exact_lim = double(common.max_fanout) * 0.96;
        if (std::isfinite(root_state.fanout_ratio) &&
            root_state.fanout_ratio > 1e-6f && !root_state.loads.empty()) {
            exact_lim = std::min(
                exact_lim,
                0.96 * double(root_state.loads.size()) /
                    double(root_state.fanout_ratio));
        }
        sf_root_fanout_lim = std::max(sf_root_fanout_lim, exact_lim);
    }

    // Driver-strength-aware wire span & slew/cap ceilings (prevents DFF /
    // complex logic gates from pulling in 85..160um congested wires that
    // explode under GR-50, while allowing nearby trunk collapse!):
    const bool root_is_buf_inv =
        root_orig.cell->isBuffer() || root_orig.cell->isInverter();
    const bool root_is_seq = root_orig.cell->hasSequentials();
    const auto sfMaxSpanDbu = [&](double parent_d) -> double {
        if (root_is_buf_inv) {
            return std::max(180.0 * dbu, parent_d + 60.0 * dbu);
        }
        if (root_is_seq) {
            return 48.0 * dbu;
        }
        return 30.0 * dbu;
    };
    const float sf_max_c_frac =
        root_is_buf_inv ? 0.78f : (root_is_seq ? 0.68f : 0.55f);
    const float sf_max_sr =
        root_is_buf_inv ? 0.72f : (root_is_seq ? 0.68f : 0.62f);
    const float sf_abs_slew_cap =
        root_is_buf_inv ? 0.22e-9f : (root_is_seq ? 0.18e-9f : 0.16e-9f);
    const float root_s0 = std::max(
        root_rf0.has_r ? root_rf0.slew_r : 0.0f,
        root_rf0.has_f ? root_rf0.slew_f : 0.0f);
    const double c_per_dbu_sf = 0.00028 * 1e-12 / dbu;

    double sf_before_real_min = kInf;
    for (const auto& sk : sinks) {
        if (std::isfinite(sk.real_slack)) {
            sf_before_real_min =
                std::min(sf_before_real_min, double(sk.real_slack));
        }
    }

    if (post_gr_focus && !deep_bufs.empty() &&
        double(root_state.loads.size() + 1) <= sf_root_fanout_lim) {
        std::vector<size_t> db_ord;
        db_ord.reserve(deep_bufs.size());
        for (size_t i = 0; i < deep_bufs.size(); ++i) {
            const auto& db = deep_bufs[i];
            const double max_span_dbu = sfMaxSpanDbu(db.parent_dist);
            if (!std::isfinite(db.in_arrival) ||
                db.in_arrival <= at_root + 40e-12f ||
                manhattanDist(rx, ry, db.bx, db.by) > max_span_dbu) {
                continue;
            }
            db_ord.push_back(i);
        }
        std::sort(db_ord.begin(), db_ord.end(), [&](size_t a, size_t b) {
            if (deep_bufs[a].min_act_slack != deep_bufs[b].min_act_slack) {
                return deep_bufs[a].min_act_slack < deep_bufs[b].min_act_slack;
            }
            return deep_bufs[a].depth > deep_bufs[b].depth;
        });

        const size_t free_slots = static_cast<size_t>(std::max(
            0.0, sf_root_fanout_lim - double(root_state.loads.size())));
        const size_t max_m =
            std::min<size_t>(db_ord.size(), std::min<size_t>(6u, free_slots));

        auto isNested = [&](size_t a, size_t b) -> bool {
            for (int anc : deep_bufs[a].anc_deep) {
                if (static_cast<size_t>(anc) == b) {
                    return true;
                }
            }
            for (int anc : deep_bufs[b].anc_deep) {
                if (static_cast<size_t>(anc) == a) {
                    return true;
                }
            }
            return false;
        };

        // Prune any intermediate buffer in a candidate set whose output net
        // loses 100% of its loads when deeper buffers in the set are detached
        // (applyTreeRebuffer auto-deletes vacated buffers up to 6 hops!).
        auto pruneVacated = [&](std::vector<size_t> raw) -> std::vector<size_t> {
            std::sort(raw.begin(), raw.end(), [&](size_t a, size_t b) {
                if (deep_bufs[a].depth != deep_bufs[b].depth) {
                    return deep_bufs[a].depth > deep_bufs[b].depth;
                }
                return a < b;
            });
            raw.erase(std::unique(raw.begin(), raw.end()), raw.end());
            std::unordered_map<odb::dbNet*, size_t> det_cnt;
            std::vector<size_t> kept;
            kept.reserve(raw.size());
            for (size_t dbi : raw) {
                const auto& db = deep_bufs[dbi];
                const size_t lost = det_cnt[db.out_net];
                if (db.out_load_count > lost) {
                    kept.push_back(dbi);
                }
                if (db.cur_in_net) {
                    det_cnt[db.cur_in_net] += 1u;
                }
            }
            return kept;
        };

        // Build diverse candidate subsets:
        // (1) Individual top-12 critical deep buffers
        // (2) Full multi-tap serial daisy-chain star-cuts {b2, b3, ..., bk}
        //     (collapsing all stages of deep serial buffer chains simultaneously)
        // (3) Independent (non-nested) multi-branch cuts of size 2..4
        std::vector<std::vector<size_t>> cand_sets;
        const size_t single_lim = std::min<size_t>(db_ord.size(), 12u);
        for (size_t j = 0; j < single_lim; ++j) {
            cand_sets.push_back({db_ord[j]});
        }
        if (max_m >= 2u) {
            // (2a) Prefix star-cuts over db_ord (captures multi-tap serial chains!):
            std::vector<size_t> chain_cut;
            for (size_t dbi : db_ord) {
                chain_cut.push_back(dbi);
                auto pruned = pruneVacated(chain_cut);
                if (pruned.size() >= 2u && pruned.size() <= max_m) {
                    cand_sets.push_back(std::move(pruned));
                }
                if (chain_cut.size() >= 8u) {
                    break;
                }
            }
            // (2b) Ancestor-chain closure of the #1 worst deep buffer:
            if (!db_ord.empty() && !deep_bufs[db_ord[0]].anc_deep.empty()) {
                std::vector<size_t> full_anc{db_ord[0]};
                for (int anc : deep_bufs[db_ord[0]].anc_deep) {
                    const size_t ai = static_cast<size_t>(anc);
                    const double max_sp =
                        sfMaxSpanDbu(deep_bufs[ai].parent_dist);
                    if (manhattanDist(rx, ry, deep_bufs[ai].bx,
                                      deep_bufs[ai].by) <= max_sp) {
                        full_anc.push_back(ai);
                    }
                }
                auto pruned = pruneVacated(std::move(full_anc));
                if (pruned.size() >= 2u && pruned.size() <= max_m) {
                    cand_sets.push_back(std::move(pruned));
                }
            }
            // (3) Independent multi-branch cuts:
            std::vector<size_t> indep;
            for (size_t dbi : db_ord) {
                bool conflict = false;
                for (size_t chosen_i : indep) {
                    if (isNested(dbi, chosen_i)) {
                        conflict = true;
                        break;
                    }
                }
                if (!conflict) {
                    indep.push_back(dbi);
                    if (indep.size() >= 2u &&
                        indep.size() <= std::min<size_t>(max_m, 5u)) {
                        cand_sets.push_back(indep);
                    }
                }
            }
        }

        // Build optional LVT root co-upsize choices:
        std::vector<const CellModel*> root_choices{&root_orig};
        if (common.actions.resize && !root_inst->isFixed() &&
            !root_inst->isDoNotTouch() &&
            !analysis.resizeExcluded(root_inst) &&
            !root_orig.cell->isClockGate() &&
            !root_orig.cell->isIsolationCell() &&
            !root_orig.cell->isLevelShifter() &&
            (!root_orig.cell->hasSequentials() ||
             common.allow_sequential_resize) &&
            !analysis.protectedInputs(root_inst,
                                      root_orig.cell->hasSequentials())) {
            auto* orig_rm = root_inst->getMaster();
            auto ups = cells.jointResize(root_state, false, false);
            int max_rvt = analysis.vtRank(root_orig.cell);
            for (const auto* cm : ups) {
                if (cm && cm->cell &&
                    !isDelayMasterName(cm->master->getName())) {
                    max_rvt = std::max(max_rvt, analysis.vtRank(cm->cell));
                }
            }
            const bool r_single_or_seq =
                root_orig.cell->isBuffer() || root_orig.cell->isInverter() ||
                root_orig.cell->hasSequentials();
            const double max_r_area =
                r_single_or_seq ? kInf : (4.0 * root_orig.area);
            std::vector<const CellModel*> lvt_rups;
            for (const auto* cm : ups) {
                if (!cm || !cm->master || !cm->cell ||
                    isDelayMasterName(cm->master->getName()) ||
                    cm->area > max_r_area) {
                    continue;
                }
                if (zero_displacement_only &&
                    (cm->master->getWidth() != orig_rm->getWidth() ||
                     cm->master->getHeight() != orig_rm->getHeight() ||
                     cm->area > root_orig.area)) {
                    continue;
                }
                if (!analysis.hasVtGroups() ||
                    analysis.vtRank(cm->cell) == max_rvt) {
                    lvt_rups.push_back(cm);
                }
            }
            std::sort(lvt_rups.begin(), lvt_rups.end(),
                      [](const CellModel* a, const CellModel* b) {
                          if (a->area != b->area) {
                              return a->area < b->area;
                          }
                          return a->max_cap < b->max_cap;
                      });
            if (!lvt_rups.empty()) {
                root_choices.push_back(lvt_rups[lvt_rups.size() / 2]);
                if (lvt_rups.back() != root_choices.back()) {
                    root_choices.push_back(lvt_rups.back());
                }
            }
        }

        struct ScoredSf {
            TreeRebufferMove mv;
            double eff_score = -kInf;
        };
        std::vector<ScoredSf> sf_scored;
        std::set<std::string> seen_sf_keys;

        for (const auto& chosen_dbs : cand_sets) {
            if (chosen_dbs.empty() || chosen_dbs.size() > free_slots) {
                continue;
            }
            std::vector<int> chosen_mask(deep_bufs.size(), 0);
            float extra_c = 0.0f;
            std::vector<odb::dbITerm*> reroot_iterms;
            reroot_iterms.reserve(chosen_dbs.size());
            std::unordered_map<odb::dbNet*, float> shed_cap_by_net;
            for (size_t dbi : chosen_dbs) {
                const auto& db = deep_bufs[dbi];
                chosen_mask[dbi] = 1;
                extra_c +=
                    db.in_cap +
                    float(manhattanDist(rx, ry, db.bx, db.by) * c_per_dbu_sf);
                reroot_iterms.push_back(db.in_iterm);
                if (db.cur_in_net) {
                    shed_cap_by_net[db.cur_in_net] +=
                        db.in_cap + float(db.parent_dist * c_per_dbu);
                }
            }
            const float new_rcap = root_state.capacitance + extra_c;

            // Precompute unloading speedup on intermediate buffer nets (b1, b2, ...)
            // that shed child buffers when chosen_dbs are re-rooted onto root_net:
            std::unordered_map<odb::dbNet*, double> unload_gain_by_net;
            for (const auto& [snet, sc] : shed_cap_by_net) {
                if (sc <= 0.0f || snet == root_state.net) {
                    continue;
                }
                const auto sit = net_to_state.find(snet);
                if (sit == net_to_state.end() || !sit->second ||
                    !sit->second->driver) {
                    continue;
                }
                const auto smod = analysis.driverModel(*sit->second);
                if (!smod.cell || !smod.output) {
                    continue;
                }
                const float sd0 = analysis.predictedDelay(
                    smod, sit->second->capacitance, sit->second->input_slew);
                const float sd1 = analysis.predictedDelay(
                    smod, std::max(0.0f, sit->second->capacitance - sc),
                    sit->second->input_slew);
                if (std::isfinite(sd0) && std::isfinite(sd1) && sd0 > sd1) {
                    unload_gain_by_net[snet] =
                        std::min(40e-12, double(sd0 - sd1));
                }
            }

            for (const CellModel* rc : root_choices) {
                CellModel r_eval = *rc;
                if (rc != &root_orig) {
                    r_eval.output = rc->cell->findLibertyPort(
                        root_state.driver->getMTerm()->getConstName());
                    if (root_crit_in_name) {
                        r_eval.input =
                            rc->cell->findLibertyPort(root_crit_in_name);
                    }
                    if (!r_eval.output ||
                        (root_crit_in_name && !r_eval.input)) {
                        continue;
                    }
                }
                float r_max_c = kInf;
                bool rlim = false;
                r_eval.output->capacitanceLimit(sta::MinMax::max(), r_max_c, rlim);
                if (rlim && r_max_c > 0.0f &&
                    new_rcap > r_max_c * sf_max_c_frac) {
                    continue;
                }
                const auto root_rf1 = analysis.predictedTimingRf(
                    r_eval, new_rcap, root_in_slew, root_in_slew);
                if (!root_rf1.has_r && !root_rf1.has_f) {
                    continue;
                }
                const float rs1 = std::max(
                    root_rf1.has_r ? root_rf1.slew_r : 0.0f,
                    root_rf1.has_f ? root_rf1.slew_f : 0.0f);
                if (std::isfinite(root_state.slew_limit) &&
                    root_state.slew_limit > 0.0f) {
                    const float max_rs =
                        std::max(sf_max_sr, root_state.slew_ratio - 0.03f);
                    if ((rs1 / root_state.slew_limit) > max_rs) {
                        continue;
                    }
                }
                if (rs1 > std::max(sf_abs_slew_cap, root_s0 * 1.10f)) {
                    continue;
                }

                // Upstream input cap protection if root_inst was co-upsized:
                double dd_root_prev = 0.0;
                double root_up_tns = 0.0;
                double cand_sf_before_real = sf_before_real_min;
                double after_real = kInf;
                bool root_in_blocked = false;
                std::vector<std::pair<odb::dbNet*, float>> up_cap_deltas;
                if (rc != &root_orig) {
                    for (auto* pin : root_inst->getITerms()) {
                        if (pin->getIoType() != odb::dbIoType::INPUT ||
                            pin->getSigType().isSupply() || !pin->getNet()) {
                            continue;
                        }
                        auto* sta_pin = network->dbToSta(pin);
                        const auto* op = network->libertyPort(sta_pin);
                        const auto* np = rc->cell->findLibertyPort(
                            pin->getMTerm()->getConstName());
                        if (!op || !np || op->isClock() ||
                            sta->isClock(sta_pin, sta->cmdMode())) {
                            continue;
                        }
                        const float dc = np->capacitance(sta::MinMax::max()) -
                                         op->capacitance(sta::MinMax::max());
                        if (dc <= 0.0f) {
                            continue;
                        }
                        up_cap_deltas.emplace_back(pin->getNet(), dc);
                        if (const auto pit = net_to_state.find(pin->getNet());
                            pit != net_to_state.end() && pit->second &&
                            pit->second->driver) {
                            const auto pmod = analysis.driverModel(*pit->second);
                            if (pmod.cell && pmod.output) {
                                const auto pr0 = analysis.predictedTimingRf(
                                    pmod, pit->second->capacitance,
                                    pit->second->input_slew,
                                    pit->second->input_slew);
                                const auto pr1 = analysis.predictedTimingRf(
                                    pmod, pit->second->capacitance + dc,
                                    pit->second->input_slew,
                                    pit->second->input_slew);
                                double pdd = 0.0, pds = 0.0;
                                if (pr0.has_r && pr1.has_r) {
                                    pdd = std::max(
                                        pdd, double(pr1.delay_r - pr0.delay_r));
                                    pds = std::max(
                                        pds, double(pr1.slew_r - pr0.slew_r));
                                }
                                if (pr0.has_f && pr1.has_f) {
                                    pdd = std::max(
                                        pdd, double(pr1.delay_f - pr0.delay_f));
                                    pds = std::max(
                                        pds, double(pr1.slew_f - pr0.slew_f));
                                }
                                const double p_pen =
                                    pdd + 0.30 * std::max(0.0, pds);
                                if (!root_orig.cell->hasSequentials()) {
                                    dd_root_prev = std::max(dd_root_prev, p_pen);
                                } else {
                                    const float d_rs =
                                        fastPinMaxSlack(sta, sta_pin);
                                    if (std::isfinite(d_rs)) {
                                        cand_sf_before_real = std::min(
                                            cand_sf_before_real, double(d_rs));
                                        const double d_new =
                                            double(d_rs) - p_pen;
                                        after_real =
                                            std::min(after_real, d_new);
                                        if (d_rs < 0.0f || d_new < 0.0) {
                                            root_up_tns +=
                                                std::min(0.0, d_new) -
                                                std::min(0.0, double(d_rs));
                                        }
                                        if (d_rs < 15e-12f && p_pen > 2.0e-12) {
                                            root_in_blocked = true;
                                            break;
                                        }
                                    }
                                }
                                for (const auto& pld : pit->second->loads) {
                                    if (pld.term == pin) {
                                        continue;
                                    }
                                    const float s_rs = fastPinMaxSlack(
                                        sta, network->dbToSta(pld.term));
                                    if (std::isfinite(s_rs)) {
                                        cand_sf_before_real = std::min(
                                            cand_sf_before_real, double(s_rs));
                                        const double s_new =
                                            double(s_rs) - p_pen;
                                        after_real =
                                            std::min(after_real, s_new);
                                        if (s_rs < 0.0f || s_new < 0.0) {
                                            root_up_tns +=
                                                std::min(0.0, s_new) -
                                                std::min(0.0, double(s_rs));
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
                if (root_in_blocked) {
                    continue;
                }

                double root_dd = -double(kInf);
                double root_ds = -double(kInf);
                if (root_rf0.has_r && root_rf1.has_r) {
                    root_dd = std::max(
                        root_dd, double(root_rf1.delay_r - root_rf0.delay_r));
                    root_ds = std::max(
                        root_ds, double(root_rf1.slew_r - root_rf0.slew_r));
                }
                if (root_rf0.has_f && root_rf1.has_f) {
                    root_dd = std::max(
                        root_dd, double(root_rf1.delay_f - root_rf0.delay_f));
                    root_ds = std::max(
                        root_ds, double(root_rf1.slew_f - root_rf0.slew_f));
                }
                if (!std::isfinite(root_dd)) {
                    continue;
                }
                const double root_pen =
                    root_dd + dd_root_prev + 0.32 * std::max(0.0, root_ds);

                double after_act = kInf;
                double tns_gain = root_up_tns;
                for (const auto& sk : sinks) {
                    // Find the deepest re-rooted ancestor buffer on sk's path:
                    int reroot_anc = -1;
                    for (auto it = sk.ancestor_deep_bufs.rbegin();
                         it != sk.ancestor_deep_bufs.rend(); ++it) {
                        if (chosen_mask[static_cast<size_t>(*it)]) {
                            reroot_anc = *it;
                            break;
                        }
                    }
                    double delta = 0.0;
                    if (reroot_anc < 0) {
                        double unload_sum = 0.0;
                        for (size_t ni = 1; ni < sk.path_nets.size(); ++ni) {
                            if (const auto uit =
                                    unload_gain_by_net.find(sk.path_nets[ni]);
                                uit != unload_gain_by_net.end()) {
                                unload_sum += uit->second;
                            }
                        }
                        delta = unload_sum - root_pen;
                    } else {
                        const auto& db =
                            deep_bufs[static_cast<size_t>(reroot_anc)];
                        const double saved_up = double(db.in_arrival - at_root);
                        const double new_w =
                            r_per_dbu * manhattanDist(rx, ry, db.bx, db.by) *
                            0.65 * double(new_rcap);
                        const double db_s1 = double(rs1) + 2.0 * new_w;
                        const double db_slew_pen =
                            0.30 * std::max(0.0, db_s1 - double(db.in_slew));
                        double down_unload = 0.0;
                        bool seen_db_out = false;
                        for (odb::dbNet* pn : sk.path_nets) {
                            if (pn == db.out_net) {
                                seen_db_out = true;
                            }
                            if (seen_db_out) {
                                if (const auto uit =
                                        unload_gain_by_net.find(pn);
                                    uit != unload_gain_by_net.end()) {
                                    down_unload += uit->second;
                                }
                            }
                        }
                        delta = saved_up + down_unload - new_w - db_slew_pen -
                                root_pen;
                    }
                    const double new_as = double(sk.active_slack) + delta;
                    const double new_rs = double(sk.real_slack) + delta;
                    after_act = std::min(after_act, new_as);
                    after_real = std::min(after_real, new_rs);
                    if (sk.real_slack < 0.0f || new_rs < 0.0) {
                        tns_gain += std::min(0.0, new_rs) -
                                    std::min(0.0, double(sk.real_slack));
                    }
                }
                if (!std::isfinite(after_act) || !std::isfinite(after_real)) {
                    continue;
                }
                if (std::isfinite(wns_guard_floor) &&
                    after_real < double(wns_guard_floor)) {
                    continue;
                }
                const double wns_gain = after_act - before_active_min;
                if (wns_gain < 10e-12 || tns_gain < -5e-12) {
                    continue;
                }

                std::ostringstream skey;
                skey << "starflatten:" << root_state.net->getId() << ":m"
                     << chosen_dbs.size() << ":"
                     << deep_bufs[chosen_dbs[0]].inst->getId() << ":"
                     << (rc != &root_orig ? rc->master->getName() : "keep");
                if (!seen_sf_keys.insert(skey.str()).second) {
                    continue;
                }

                TreeRebufferMove mv;
                mv.plan.root_net = root_state.net;
                mv.plan.reconnected_leaf_iterms = reroot_iterms;
                if (rc != &root_orig) {
                    mv.plan.new_tree.driver_replacement =
                        CellReplacement{root_inst, rc->master};
                }
                mv.action_key = skey.str();
                mv.active_slack_gain = wns_gain;
                mv.real_after_min_slack = after_real;
                mv.added_area =
                    (rc != &root_orig) ? (rc->area - root_orig.area) : 0.0;
                mv.added_leakage =
                    (rc != &root_orig)
                        ? (DesignAnalysis::cellLeakage(rc->cell) -
                           DesignAnalysis::cellLeakage(root_orig.cell))
                        : 0.0;
                mv.new_buffer_count = 0u;
                mv.net_buffer_delta = 0;
                mv.locked_insts.push_back(root_inst);
                mv.locked_nets.push_back(root_state.net);
                for (size_t dbi : chosen_dbs) {
                    const auto& db = deep_bufs[dbi];
                    mv.locked_insts.push_back(db.inst);
                    if (db.cur_in_net) {
                        mv.locked_nets.push_back(db.cur_in_net);
                    }
                }
                for (auto* rb : rem_bufs) {
                    mv.locked_insts.push_back(rb);
                }
                mv.upstream_cap_deltas = std::move(up_cap_deltas);

                const double eff_sf_score =
                    wns_gain +
                    0.05 * std::clamp(tns_gain, -25e-12, 300e-12) -
                    0.6e-12 * std::max(0.0, mv.added_area / dbu2);
                sf_scored.push_back({std::move(mv), eff_sf_score});
            }
        }

        std::sort(sf_scored.begin(), sf_scored.end(),
                  [](const ScoredSf& a, const ScoredSf& b) {
                      return a.eff_score > b.eff_score;
                  });
        for (auto& s : sf_scored) {
            out.push_back(std::move(s.mv));
        }
    }
    if (star_flatten_only) {
        return out;
    }

    // -------------------------------------------------------------------------
    // Strategy A: Surgical Critical Fast-Track Bypass (works up to 2048 sinks!)
    //   - <=14 critical sinks: 1 dedicated fast LVT repeater (or 0-hop direct)
    //   - 15..112 critical sinks: 2-level tapered fast-track fan (1 strong
    //     trunk buffer -> M<=8 spatial leaf clusters), collapsing 5..7-level
    //     serial buffer daisy-chains down to 2 hops.
    // -------------------------------------------------------------------------
    if (max_buf_depth >= 2 &&
        double(root_state.loads.size() + 1) <= eff_root_fanout_lim) {
        for (double crit_win : {35e-12, 85e-12, 160e-12, 280e-12}) {
            std::vector<size_t> bypass_ids;
            for (size_t i = 0; i < sinks.size(); ++i) {
                if (sinks[i].buf_depth >= 2 &&
                    sinks[i].reconnected_iterm != nullptr &&
                    double(sinks[i].active_slack) <= before_active_min + crit_win &&
                    bypass_ids.size() < 768) {
                    bypass_ids.push_back(i);
                }
            }
            if (bypass_ids.empty()) {
                continue;
            }
            double worst_unbypassed_act = kInf;
            double worst_unbypassed_real = kInf;
            std::unordered_set<size_t> bypass_set(bypass_ids.begin(),
                                                  bypass_ids.end());
            for (size_t i = 0; i < sinks.size(); ++i) {
                if (!bypass_set.contains(i)) {
                    worst_unbypassed_act =
                        std::min(worst_unbypassed_act, double(sinks[i].active_slack));
                    worst_unbypassed_real =
                        std::min(worst_unbypassed_real, double(sinks[i].real_slack));
                }
            }

            double sum_x = 0.0, sum_y = 0.0;
            float bypass_pin_c = 0.0f;
            std::vector<odb::dbITerm*> bypass_iterms;
            std::vector<odb::dbObject*> bypass_objs;
            for (size_t si : bypass_ids) {
                sum_x += sinks[si].x;
                sum_y += sinks[si].y;
                bypass_pin_c += sinks[si].cap;
                bypass_iterms.push_back(sinks[si].reconnected_iterm);
                bypass_objs.push_back(sinks[si].term);
            }
            const int cx = static_cast<int>(std::llround(sum_x / bypass_ids.size()));
            const int cy = static_cast<int>(std::llround(sum_y / bypass_ids.size()));

            if (bypass_ids.size() <= 14) {
                for (bool use_fast_buf : {true, false}) {
                    if (!use_fast_buf &&
                        (bypass_ids.size() > 4 ||
                         double(root_state.loads.size() + bypass_ids.size()) >
                             eff_root_fanout_lim)) {
                        continue;
                    }
                    const int fbx =
                        static_cast<int>(std::llround(0.65 * rx + 0.35 * cx));
                    const int fby =
                        static_cast<int>(std::llround(0.65 * ry + 0.35 * cy));

                    float fast_buf_cap = 0.0f;
                    float extra_root_c = 0.0f;
                    BufferTreePlan fplan;
                    fplan.net = root_state.net;
                    double add_area = 0.0, add_leak = 0.0;

                    if (use_fast_buf) {
                        double cwlen = 0.0;
                        for (size_t si : bypass_ids) {
                            cwlen += manhattanDist(fbx, fby, sinks[si].x, sinks[si].y);
                        }
                        fast_buf_cap = bypass_pin_c + float(cwlen * c_per_dbu);
                        if (fast_buf_cap > strong_buf->max_cap * 0.90f) {
                            continue;
                        }
                        extra_root_c =
                            strong_buf->input->capacitance(sta::MinMax::max()) +
                            float(manhattanDist(rx, ry, fbx, fby) * c_per_dbu);
                        BufferTreeNode fnode;
                        fnode.master = strong_buf->master;
                        fnode.location = {fbx, fby};
                        fnode.loads = bypass_objs;
                        fplan.nodes.push_back(std::move(fnode));
                        add_area = strong_buf->area;
                        add_leak = DesignAnalysis::cellLeakage(strong_buf->cell);
                    } else {
                        double dwlen = 0.0;
                        for (size_t si : bypass_ids) {
                            dwlen += manhattanDist(rx, ry, sinks[si].x, sinks[si].y);
                        }
                        extra_root_c = bypass_pin_c + float(dwlen * c_per_dbu);
                    }

                    const float new_rcap = root_state.capacitance + extra_root_c;
                    CellModel eff_root = root_orig;
                    if ((eff_root.max_cap > 0.0f && std::isfinite(eff_root.max_cap) &&
                         new_rcap > eff_root.max_cap * (1.0f - common.margin)) &&
                        common.actions.resize && !root_inst->isFixed() &&
                        !root_inst->isDoNotTouch() &&
                        !analysis.resizeExcluded(root_inst)) {
                        for (const auto* cm :
                             cells.jointResize(root_state, false, false)) {
                            if (!cm || !cm->master || !cm->cell ||
                                isDelayMasterName(cm->master->getName())) {
                                continue;
                            }
                            auto* out_p = cm->cell->findLibertyPort(
                                root_state.driver->getMTerm()->getConstName());
                            if (!out_p) {
                                continue;
                            }
                            float mc = kInf;
                            bool lim_ok = false;
                            out_p->capacitanceLimit(sta::MinMax::max(), mc, lim_ok);
                            if (!lim_ok || mc <= 0.0f || !std::isfinite(mc) ||
                                new_rcap <= mc * (1.0f - common.margin)) {
                                eff_root = *cm;
                                eff_root.input = root_orig.input;
                                eff_root.output = out_p;
                                eff_root.max_cap = lim_ok ? mc : kInf;
                                fplan.driver_replacement =
                                    CellReplacement{root_inst, cm->master};
                                add_area += cm->area - root_orig.area;
                                add_leak += DesignAnalysis::cellLeakage(cm->cell) -
                                            DesignAnalysis::cellLeakage(root_orig.cell);
                                break;
                            }
                        }
                    }
                    if (eff_root.max_cap > 0.0f && std::isfinite(eff_root.max_cap) &&
                        new_rcap > eff_root.max_cap * (1.0f - common.margin)) {
                        continue;
                    }
                    const auto [rd1, rs1] =
                        analysis.predictedTiming(eff_root, new_rcap, root_in_slew);
                    if (!std::isfinite(rd1) || !std::isfinite(rs1)) {
                        continue;
                    }
                    const double root_dd = double(rd1 - root_d0);

                    float fbuf_d = 0.0f;
                    if (use_fast_buf) {
                        const double w0 =
                            r_per_dbu * manhattanDist(rx, ry, fbx, fby) *
                            double(new_rcap);
                        fbuf_d = float(w0) + analysis.predictedDelay(
                                                 *strong_buf, fast_buf_cap, rs1);
                        if (!std::isfinite(fbuf_d)) {
                            continue;
                        }
                    }

                    double after_act = worst_unbypassed_act - root_dd;
                    double after_real = worst_unbypassed_real - root_dd;
                    for (size_t si : bypass_ids) {
                        const double new_d =
                            use_fast_buf
                                ? double(fbuf_d) +
                                      r_per_dbu *
                                          manhattanDist(fbx, fby, sinks[si].x,
                                                        sinks[si].y) *
                                          double(fast_buf_cap)
                                : r_per_dbu *
                                      manhattanDist(rx, ry, sinks[si].x, sinks[si].y) *
                                      double(new_rcap);
                        const double g =
                            double(sinks[si].cur_delay_from_root) - new_d - root_dd;
                        after_act =
                            std::min(after_act, double(sinks[si].active_slack) + g);
                        after_real =
                            std::min(after_real, double(sinks[si].real_slack) + g);
                    }
                    if (!std::isfinite(after_act) ||
                        (std::isfinite(wns_guard_floor) &&
                         after_real < double(wns_guard_floor))) {
                        continue;
                    }
                    const double gain = after_act - before_active_min;
                    if (gain <= 15e-12) {
                        continue;
                    }

                    TreeRebufferMove mv;
                    mv.plan.root_net = root_state.net;
                    mv.plan.reconnected_leaf_iterms = bypass_iterms;
                    mv.plan.new_tree = std::move(fplan);
                    mv.action_key = "fasttrack:" +
                                    std::to_string(root_state.net->getId()) + ":k" +
                                    std::to_string(bypass_ids.size()) +
                                    (use_fast_buf ? ":b1" : ":b0");
                    mv.active_slack_gain = gain;
                    mv.real_after_min_slack = after_real;
                    mv.added_area = add_area;
                    mv.added_leakage = add_leak;
                    mv.new_buffer_count = use_fast_buf ? 1u : 0u;
                    mv.net_buffer_delta = use_fast_buf ? 1 : 0;
                    mv.locked_insts.push_back(root_inst);
                    mv.locked_nets.push_back(root_state.net);
                    for (auto* bit : bypass_iterms) {
                        mv.locked_insts.push_back(bit->getInst());
                        if (bit->getNet()) {
                            mv.locked_nets.push_back(bit->getNet());
                        }
                    }
                    for (auto* rb : rem_bufs) {
                        mv.locked_insts.push_back(rb);
                    }
                    out.push_back(std::move(mv));
                }
            } else if (max_buf_depth >= 3) {
                // Multi-level 2D KD-tree tapered fast-track fan (up to 768 sinks!):
                //   - 15..96 sinks:  2-level (1 trunk top_buf -> M<=8 leaf strong_bufs)
                //   - 97..768 sinks: 3-level (1 trunk top_buf -> G<=8 mid top_bufs ->
                //                             L<=64 2D-tiled leaf strong_bufs)
                int b_min_x = sinks[bypass_ids[0]].x, b_max_x = b_min_x;
                int b_min_y = sinks[bypass_ids[0]].y, b_max_y = b_min_y;
                for (size_t si : bypass_ids) {
                    b_min_x = std::min(b_min_x, sinks[si].x);
                    b_max_x = std::max(b_max_x, sinks[si].x);
                    b_min_y = std::min(b_min_y, sinks[si].y);
                    b_max_y = std::max(b_max_y, sinks[si].y);
                }
                const bool b_sort_x = (b_max_x - b_min_x) >= (b_max_y - b_min_y);
                auto sorted_bp = bypass_ids;
                std::sort(sorted_bp.begin(), sorted_bp.end(),
                          [&](size_t a, size_t b) {
                              return b_sort_x ? sinks[a].x < sinks[b].x
                                              : sinks[a].y < sinks[b].y;
                          });

                constexpr size_t kLeafMax = 12;
                const bool three_level = sorted_bp.size() > 96;
                const int tbx = static_cast<int>(
                    std::llround((three_level ? 0.80 : 0.65) * rx +
                                 (three_level ? 0.20 : 0.35) * cx));
                const int tby = static_cast<int>(
                    std::llround((three_level ? 0.80 : 0.65) * ry +
                                 (three_level ? 0.20 : 0.35) * cy));

                BufferTreePlan fplan;
                fplan.net = root_state.net;
                struct LeafFan {
                    int lx = 0, ly = 0;
                    float lcap = 0.0f;
                    const CellModel* lmod = nullptr;
                    int parent_mid = -1;
                    size_t node_idx = 0;
                    std::vector<size_t> sids;
                };
                struct MidFan {
                    int mx = 0, my = 0;
                    float mcap = 0.0f;
                    std::vector<size_t> child_nodes;
                };
                std::vector<LeafFan> lfans;
                std::vector<MidFan> mfans;
                std::vector<size_t> trunk_children;
                bool fan_ok = true;
                double add_area = top_buf->area;
                double add_leak = DesignAnalysis::cellLeakage(top_buf->cell);

                // Adaptive leaf emitter: promotes strong_buf -> top_buf if wide,
                // and recursively bisects the slice if still > max_cap!
                const auto emitLeafSlice = [&](auto& self, size_t lo, size_t hi,
                                               int ax, int ay,
                                               int parent_mid) -> bool {
                    if (lo >= hi) {
                        return true;
                    }
                    long long lsx = 0, lsy = 0;
                    float lp_cap = 0.0f;
                    std::vector<odb::dbObject*> c_objs;
                    std::vector<size_t> c_sids;
                    for (size_t k = lo; k < hi; ++k) {
                        const size_t si = sorted_bp[k];
                        lsx += sinks[si].x;
                        lsy += sinks[si].y;
                        lp_cap += sinks[si].cap;
                        c_objs.push_back(sinks[si].term);
                        c_sids.push_back(si);
                    }
                    const int lcx = int(lsx / static_cast<long long>(hi - lo));
                    const int lcy = int(lsy / static_cast<long long>(hi - lo));
                    const int lbx =
                        static_cast<int>(std::llround(0.42 * ax + 0.58 * lcx));
                    const int lby =
                        static_cast<int>(std::llround(0.42 * ay + 0.58 * lcy));
                    double lwlen = 0.0;
                    for (size_t si : c_sids) {
                        lwlen += manhattanDist(lbx, lby, sinks[si].x, sinks[si].y);
                    }
                    const float lcap = lp_cap + float(lwlen * c_per_dbu);
                    const CellModel* chosen_leaf = strong_buf;
                    if (lcap > strong_buf->max_cap * 0.90f) {
                        if (lcap <= top_buf->max_cap * 0.92f) {
                            chosen_leaf = top_buf;
                        } else if (hi - lo >= 2) {
                            const size_t mid = lo + (hi - lo) / 2;
                            return self(self, lo, mid, ax, ay, parent_mid) &&
                                   self(self, mid, hi, ax, ay, parent_mid);
                        } else {
                            return false;
                        }
                    }
                    BufferTreeNode lnode;
                    lnode.master = chosen_leaf->master;
                    lnode.location = {lbx, lby};
                    lnode.loads = std::move(c_objs);
                    const size_t nidx = fplan.nodes.size();
                    fplan.nodes.push_back(std::move(lnode));
                    add_area += chosen_leaf->area;
                    add_leak += DesignAnalysis::cellLeakage(chosen_leaf->cell);
                    if (parent_mid >= 0) {
                        mfans[static_cast<size_t>(parent_mid)].child_nodes.push_back(
                            nidx);
                    } else {
                        trunk_children.push_back(nidx);
                    }
                    lfans.push_back({lbx, lby, lcap, chosen_leaf, parent_mid,
                                     nidx, std::move(c_sids)});
                    return true;
                };

                if (!three_level) {
                    const size_t m_leaves =
                        (sorted_bp.size() + kLeafMax - 1) / kLeafMax;
                    for (size_t c = 0; c < m_leaves; ++c) {
                        const size_t lo = c * kLeafMax;
                        const size_t hi = std::min(sorted_bp.size(), lo + kLeafMax);
                        if (!emitLeafSlice(emitLeafSlice, lo, hi, tbx, tby, -1)) {
                            fan_ok = false;
                            break;
                        }
                    }
                } else {
                    const size_t tot_leaves =
                        (sorted_bp.size() + kLeafMax - 1) / kLeafMax;
                    const size_t g_mids = (tot_leaves + 7) / 8;
                    const size_t sinks_per_mid =
                        (sorted_bp.size() + g_mids - 1) / g_mids;
                    mfans.resize(g_mids);

                    for (size_t g = 0; g < g_mids && fan_ok; ++g) {
                        const size_t glo = g * sinks_per_mid;
                        const size_t ghi =
                            std::min(sorted_bp.size(), glo + sinks_per_mid);
                        if (glo >= ghi) {
                            break;
                        }
                        std::sort(sorted_bp.begin() + static_cast<ptrdiff_t>(glo),
                                  sorted_bp.begin() + static_cast<ptrdiff_t>(ghi),
                                  [&](size_t a, size_t b) {
                                      return b_sort_x ? sinks[a].y < sinks[b].y
                                                      : sinks[a].x < sinks[b].x;
                                  });
                        long long msx = 0, msy = 0;
                        for (size_t k = glo; k < ghi; ++k) {
                            msx += sinks[sorted_bp[k]].x;
                            msy += sinks[sorted_bp[k]].y;
                        }
                        const int mcx =
                            int(msx / static_cast<long long>(ghi - glo));
                        const int mcy =
                            int(msy / static_cast<long long>(ghi - glo));
                        mfans[g].mx =
                            static_cast<int>(std::llround(0.50 * tbx + 0.50 * mcx));
                        mfans[g].my =
                            static_cast<int>(std::llround(0.50 * tby + 0.50 * mcy));

                        const size_t sub_leaves =
                            ((ghi - glo) + kLeafMax - 1) / kLeafMax;
                        for (size_t c = 0; c < sub_leaves; ++c) {
                            const size_t lo = glo + c * kLeafMax;
                            const size_t hi = std::min(ghi, lo + kLeafMax);
                            if (!emitLeafSlice(emitLeafSlice, lo, hi,
                                               mfans[g].mx, mfans[g].my,
                                               static_cast<int>(g))) {
                                fan_ok = false;
                                break;
                            }
                        }
                    }
                    // Emit mid nodes AFTER all leaf nodes (strict post-order!):
                    if (fan_ok) {
                        for (size_t g = 0; g < mfans.size(); ++g) {
                            if (mfans[g].child_nodes.empty()) {
                                continue;
                            }
                            double mwlen = 0.0;
                            float mcin_sum = 0.0f;
                            for (const auto& lf : lfans) {
                                if (lf.parent_mid == static_cast<int>(g)) {
                                    mwlen += manhattanDist(mfans[g].mx, mfans[g].my,
                                                           lf.lx, lf.ly);
                                    mcin_sum += lf.lmod->input->capacitance(
                                        sta::MinMax::max());
                                }
                            }
                            mfans[g].mcap =
                                mcin_sum + float(mwlen * c_per_dbu);
                            if (mfans[g].mcap > top_buf->max_cap * 0.92f) {
                                fan_ok = false;
                                break;
                            }
                            BufferTreeNode mnode;
                            mnode.master = top_buf->master;
                            mnode.location = {mfans[g].mx, mfans[g].my};
                            mnode.children = mfans[g].child_nodes;
                            trunk_children.push_back(fplan.nodes.size());
                            fplan.nodes.push_back(std::move(mnode));
                            add_area += top_buf->area;
                            add_leak += DesignAnalysis::cellLeakage(top_buf->cell);
                        }
                    }
                }

                if (fan_ok && !trunk_children.empty() &&
                    double(trunk_children.size()) <= eff_root_fanout_lim) {
                    double trunk_wlen = 0.0;
                    float child_cin_sum = 0.0f;
                    if (!three_level) {
                        for (const auto& lf : lfans) {
                            trunk_wlen += manhattanDist(tbx, tby, lf.lx, lf.ly);
                            child_cin_sum +=
                                lf.lmod->input->capacitance(sta::MinMax::max());
                        }
                    } else {
                        for (const auto& mf : mfans) {
                            if (!mf.child_nodes.empty()) {
                                trunk_wlen += manhattanDist(tbx, tby, mf.mx, mf.my);
                                child_cin_sum +=
                                    top_buf->input->capacitance(sta::MinMax::max());
                            }
                        }
                    }
                    const float trunk_cap =
                        child_cin_sum + float(trunk_wlen * c_per_dbu);
                    const float extra_rc =
                        top_buf->input->capacitance(sta::MinMax::max()) +
                        float(manhattanDist(rx, ry, tbx, tby) * c_per_dbu);
                    // If 100% of reconnected leaves are bypassed, root_state.net
                    // loses its dead old buffer branches too!
                    const bool all_tree_vacated =
                        can_full_teardown &&
                        bypass_ids.size() == reconn_leaves.size() &&
                        bypass_ids.size() == sinks.size();
                    const float new_rcap =
                        all_tree_vacated ? extra_rc
                                         : (root_state.capacitance + extra_rc);

                    CellModel eff_root = root_orig;
                    if ((eff_root.max_cap > 0.0f && std::isfinite(eff_root.max_cap) &&
                         new_rcap > eff_root.max_cap * (1.0f - common.margin)) &&
                        common.actions.resize && !root_inst->isFixed() &&
                        !root_inst->isDoNotTouch() &&
                        !analysis.resizeExcluded(root_inst)) {
                        for (const auto* cm :
                             cells.jointResize(root_state, false, false)) {
                            if (!cm || !cm->master || !cm->cell ||
                                isDelayMasterName(cm->master->getName())) {
                                continue;
                            }
                            auto* out_p = cm->cell->findLibertyPort(
                                root_state.driver->getMTerm()->getConstName());
                            if (!out_p) {
                                continue;
                            }
                            float mc = kInf;
                            bool lim_ok = false;
                            out_p->capacitanceLimit(sta::MinMax::max(), mc, lim_ok);
                            if (!lim_ok || mc <= 0.0f || !std::isfinite(mc) ||
                                new_rcap <= mc * (1.0f - common.margin)) {
                                eff_root = *cm;
                                eff_root.input = root_orig.input;
                                eff_root.output = out_p;
                                eff_root.max_cap = lim_ok ? mc : kInf;
                                fplan.driver_replacement =
                                    CellReplacement{root_inst, cm->master};
                                add_area += cm->area - root_orig.area;
                                add_leak += DesignAnalysis::cellLeakage(cm->cell) -
                                            DesignAnalysis::cellLeakage(root_orig.cell);
                                break;
                            }
                        }
                    }

                    if (trunk_cap <= top_buf->max_cap * 0.90f &&
                        (!eff_root.max_cap || !std::isfinite(eff_root.max_cap) ||
                         new_rcap <= eff_root.max_cap * (1.0f - common.margin))) {
                        const auto [rd1, rs1] = analysis.predictedTiming(
                            eff_root, new_rcap, root_in_slew);
                        const auto [td, ts] = analysis.predictedTiming(
                            *top_buf, trunk_cap, rs1);
                        if (std::isfinite(rd1) && std::isfinite(rs1) &&
                            std::isfinite(td) && std::isfinite(ts)) {
                            const double root_dd = double(rd1 - root_d0);
                            const double d_to_trunk_out =
                                r_per_dbu * manhattanDist(rx, ry, tbx, tby) *
                                    double(new_rcap) +
                                double(td);
                            std::vector<double> mid_d_out(mfans.size(), 0.0);
                            std::vector<float> mid_s_out(mfans.size(), ts);
                            if (three_level) {
                                for (size_t g = 0; g < mfans.size(); ++g) {
                                    if (mfans[g].child_nodes.empty()) {
                                        continue;
                                    }
                                    const auto [md, ms] = analysis.predictedTiming(
                                        *top_buf, mfans[g].mcap, ts);
                                    if (!std::isfinite(md) || !std::isfinite(ms)) {
                                        fan_ok = false;
                                        break;
                                    }
                                    mid_d_out[g] =
                                        d_to_trunk_out +
                                        r_per_dbu *
                                            manhattanDist(tbx, tby, mfans[g].mx,
                                                          mfans[g].my) *
                                            double(trunk_cap) +
                                        double(md);
                                    mid_s_out[g] = ms;
                                }
                            }
                            double after_act = worst_unbypassed_act - std::max(0.0, root_dd);
                            double after_real = worst_unbypassed_real - std::max(0.0, root_dd);
                            for (const auto& lf : lfans) {
                                if (!fan_ok) {
                                    break;
                                }
                                const float in_s =
                                    three_level
                                        ? mid_s_out[static_cast<size_t>(lf.parent_mid)]
                                        : ts;
                                const float ld = analysis.predictedDelay(
                                    *lf.lmod, lf.lcap, in_s);
                                if (!std::isfinite(ld)) {
                                    fan_ok = false;
                                    break;
                                }
                                double d_to_leaf_out = 0.0;
                                if (!three_level) {
                                    d_to_leaf_out =
                                        d_to_trunk_out +
                                        r_per_dbu *
                                            manhattanDist(tbx, tby, lf.lx, lf.ly) *
                                            double(trunk_cap) +
                                        double(ld);
                                } else {
                                    const size_t g = static_cast<size_t>(lf.parent_mid);
                                    d_to_leaf_out =
                                        mid_d_out[g] +
                                        r_per_dbu *
                                            manhattanDist(mfans[g].mx, mfans[g].my,
                                                          lf.lx, lf.ly) *
                                            double(mfans[g].mcap) +
                                        double(ld);
                                }
                                for (size_t si : lf.sids) {
                                    const double new_d =
                                        d_to_leaf_out +
                                        r_per_dbu *
                                            manhattanDist(lf.lx, lf.ly,
                                                          sinks[si].x,
                                                          sinks[si].y) *
                                            double(lf.lcap);
                                    const double g =
                                        double(sinks[si].cur_delay_from_root) -
                                        new_d - root_dd;
                                    after_act = std::min(
                                        after_act,
                                        double(sinks[si].active_slack) + g);
                                    after_real = std::min(
                                        after_real,
                                        double(sinks[si].real_slack) + g);
                                }
                            }
                            if (fan_ok && std::isfinite(after_act) &&
                                (!std::isfinite(wns_guard_floor) ||
                                 after_real >= double(wns_guard_floor)) &&
                                after_act - before_active_min > 20e-12) {
                                BufferTreeNode tnode;
                                tnode.master = top_buf->master;
                                tnode.location = {tbx, tby};
                                tnode.children = std::move(trunk_children);
                                fplan.nodes.push_back(std::move(tnode));

                                const auto n_added =
                                    static_cast<unsigned>(fplan.nodes.size());
                                TreeRebufferMove mv;
                                mv.plan.root_net = root_state.net;
                                if (all_tree_vacated) {
                                    mv.plan.removed_buffers = rem_bufs;
                                    mv.plan.removed_nets = rem_nets;
                                }
                                mv.plan.reconnected_leaf_iterms = bypass_iterms;
                                mv.plan.new_tree = std::move(fplan);
                                mv.action_key =
                                    (three_level ? "fasttrack3:" : "fasttrack2:") +
                                    std::to_string(root_state.net->getId()) +
                                    ":k" + std::to_string(bypass_ids.size());
                                mv.active_slack_gain =
                                    after_act - before_active_min;
                                mv.real_after_min_slack = after_real;
                                mv.added_area =
                                    add_area - (all_tree_vacated ? removed_area : 0.0);
                                mv.added_leakage =
                                    add_leak - (all_tree_vacated ? removed_leak : 0.0);
                                mv.new_buffer_count = n_added;
                                mv.net_buffer_delta =
                                    static_cast<int>(n_added) -
                                    (all_tree_vacated
                                         ? static_cast<int>(rem_bufs.size())
                                         : 0);
                                mv.locked_insts.push_back(root_inst);
                                mv.locked_nets.push_back(root_state.net);
                                for (auto* bit : bypass_iterms) {
                                    mv.locked_insts.push_back(bit->getInst());
                                    if (bit->getNet()) {
                                        mv.locked_nets.push_back(bit->getNet());
                                    }
                                }
                                for (auto* rb : rem_bufs) {
                                    mv.locked_insts.push_back(rb);
                                }
                                for (auto* rn : rem_nets) {
                                    mv.locked_nets.push_back(rn);
                                }
                                out.push_back(std::move(mv));
                            }
                        }
                    }
                }
            }
        }
    }

    if (!can_full_teardown || sinks.empty() || sinks.size() > 256) {
        return out;
    }

    // -------------------------------------------------------------------------
    // Strategy B: Full-Tree Daisy-Chain Collapse + Balanced Rebuffer (<=256 sinks)
    // Collapses 4..6-level serial buffer daisy-chains into a 1..2-level parallel fan.
    // -------------------------------------------------------------------------
    const size_t direct_cluster_limit =
        (root_orig.max_cap >= 250e-15f && std::isfinite(root_orig.max_cap)) ? 10u
                                                                            : 4u;
    for (double crit_win : {35e-12, 85e-12}) {
        std::vector<size_t> crit_ids, side_ids;
        for (size_t i = 0; i < sinks.size(); ++i) {
            if (double(sinks[i].active_slack) <= before_active_min + crit_win &&
                crit_ids.size() < 16) {
                crit_ids.push_back(i);
            } else {
                side_ids.push_back(i);
            }
        }
        if (crit_ids.empty()) {
            continue;
        }

        // Spatially sort side_ids along dominant axis and chunk into <=14-sink clusters:
        if (!side_ids.empty()) {
            int min_x = sinks[side_ids[0]].x, max_x = min_x;
            int min_y = sinks[side_ids[0]].y, max_y = min_y;
            for (size_t idx : side_ids) {
                min_x = std::min(min_x, sinks[idx].x);
                max_x = std::max(max_x, sinks[idx].x);
                min_y = std::min(min_y, sinks[idx].y);
                max_y = std::max(max_y, sinks[idx].y);
            }
            const bool sort_x = (max_x - min_x) >= (max_y - min_y);
            std::sort(side_ids.begin(), side_ids.end(), [&](size_t a, size_t b) {
                return sort_x ? sinks[a].x < sinks[b].x : sinks[a].y < sinks[b].y;
            });
        }

        constexpr size_t kClusterMax = 14;
        const size_t num_side_clusters =
            (side_ids.size() + kClusterMax - 1) / kClusterMax;

        for (bool buffer_crit : {false, true}) {
            BufferTreePlan bplan;
            bplan.net = root_state.net;
            double new_buf_area = 0.0;
            double new_buf_leak = 0.0;

            struct SideClusterInfo {
                size_t node_idx = 0;
                int bx = 0, by = 0;
                float cluster_cap = 0.0f;
                const CellModel* bmod = nullptr;
                std::vector<size_t> sink_indices;
            };
            std::vector<SideClusterInfo> leaf_clusters;
            leaf_clusters.reserve(num_side_clusters);

            for (size_t c = 0; c < num_side_clusters; ++c) {
                const size_t lo = c * kClusterMax;
                const size_t hi = std::min(side_ids.size(), lo + kClusterMax);
                long long sx = 0, sy = 0;
                float p_cap = 0.0f;
                std::vector<odb::dbObject*> cl_loads;
                std::vector<size_t> cl_idx;
                for (size_t k = lo; k < hi; ++k) {
                    const size_t si = side_ids[k];
                    sx += sinks[si].x;
                    sy += sinks[si].y;
                    p_cap += sinks[si].cap;
                    cl_loads.push_back(sinks[si].term);
                    cl_idx.push_back(si);
                }
                const int cx = int(sx / static_cast<long long>(hi - lo));
                const int cy = int(sy / static_cast<long long>(hi - lo));
                const int bx = (num_side_clusters > 4) ? ((2 * rx + cx) / 3)
                                                       : ((rx + cx) / 2);
                const int by = (num_side_clusters > 4) ? ((2 * ry + cy) / 3)
                                                       : ((ry + cy) / 2);
                double wlen = 0.0;
                for (size_t si : cl_idx) {
                    wlen += manhattanDist(bx, by, sinks[si].x, sinks[si].y);
                }
                const float tot_c = p_cap + float(wlen * c_per_dbu);
                const CellModel* chosen =
                    tot_c > strong_buf->max_cap * 0.85f
                        ? top_buf
                        : (tot_c > med_buf->max_cap * 0.7f ? strong_buf : med_buf);

                BufferTreeNode node;
                node.master = chosen->master;
                node.location = {bx, by};
                node.loads = std::move(cl_loads);
                const size_t nidx = bplan.nodes.size();
                bplan.nodes.push_back(std::move(node));
                new_buf_area += chosen->area;
                new_buf_leak += DesignAnalysis::cellLeakage(chosen->cell);
                leaf_clusters.push_back(
                    {nidx, bx, by, tot_c, chosen, std::move(cl_idx)});
            }

            // Group side clusters under intermediate buffers only when exceeding
            // root trunk drive capacity (4 for weak/DFF roots, 10 for BUFX12+):
            std::vector<std::pair<int, int>> root_buf_locs;
            std::vector<float> root_buf_cins;
            std::vector<int> cluster_parent_mid(leaf_clusters.size(), -1);
            struct MidInfo {
                int mx = 0, my = 0;
                float mid_cap = 0.0f;
                const CellModel* bmod = nullptr;
            };
            std::vector<MidInfo> mids;

            if (leaf_clusters.size() > direct_cluster_limit) {
                const size_t mid_groups = (leaf_clusters.size() + 3) / 4;
                for (size_t mg = 0; mg < mid_groups; ++mg) {
                    const size_t mlo = mg * 4;
                    const size_t mhi = std::min(leaf_clusters.size(), mlo + 4);
                    long long msx = 0, msy = 0;
                    float m_cap = 0.0f;
                    std::vector<size_t> children;
                    for (size_t k = mlo; k < mhi; ++k) {
                        msx += leaf_clusters[k].bx;
                        msy += leaf_clusters[k].by;
                        m_cap +=
                            leaf_clusters[k].bmod->input->capacitance(sta::MinMax::max());
                        children.push_back(leaf_clusters[k].node_idx);
                        cluster_parent_mid[k] = static_cast<int>(mids.size());
                    }
                    const int mcx = int(msx / static_cast<long long>(mhi - mlo));
                    const int mcy = int(msy / static_cast<long long>(mhi - mlo));
                    const int mx = (rx + mcx) / 2;
                    const int my = (ry + mcy) / 2;
                    double mwlen = 0.0;
                    for (size_t k = mlo; k < mhi; ++k) {
                        mwlen += manhattanDist(mx, my, leaf_clusters[k].bx,
                                               leaf_clusters[k].by);
                    }
                    m_cap += float(mwlen * c_per_dbu);
                    BufferTreeNode mnode;
                    mnode.master = strong_buf->master;
                    mnode.location = {mx, my};
                    mnode.children = std::move(children);
                    bplan.nodes.push_back(std::move(mnode));
                    new_buf_area += strong_buf->area;
                    new_buf_leak += DesignAnalysis::cellLeakage(strong_buf->cell);
                    mids.push_back({mx, my, m_cap, strong_buf});
                    root_buf_locs.emplace_back(mx, my);
                    root_buf_cins.push_back(
                        strong_buf->input->capacitance(sta::MinMax::max()));
                }
            } else {
                for (const auto& lc : leaf_clusters) {
                    root_buf_locs.emplace_back(lc.bx, lc.by);
                    root_buf_cins.push_back(
                        lc.bmod->input->capacitance(sta::MinMax::max()));
                }
            }

            // Critical group: either direct on root_net OR behind 1 dedicated fast buffer:
            int cbx = rx, cby = ry;
            float crit_buf_cap = 0.0f;
            if (buffer_crit) {
                long long csx = 0, csy = 0;
                float cp_cap = 0.0f;
                std::vector<odb::dbObject*> c_loads;
                for (size_t si : crit_ids) {
                    csx += sinks[si].x;
                    csy += sinks[si].y;
                    cp_cap += sinks[si].cap;
                    c_loads.push_back(sinks[si].term);
                }
                const int ccx = int(csx / static_cast<long long>(crit_ids.size()));
                const int ccy = int(csy / static_cast<long long>(crit_ids.size()));
                cbx = (rx + ccx) / 2;
                cby = (ry + ccy) / 2;
                double cwlen = 0.0;
                for (size_t si : crit_ids) {
                    cwlen += manhattanDist(cbx, cby, sinks[si].x, sinks[si].y);
                }
                crit_buf_cap = cp_cap + float(cwlen * c_per_dbu);
                BufferTreeNode cnode;
                cnode.master = strong_buf->master;
                cnode.location = {cbx, cby};
                cnode.loads = std::move(c_loads);
                bplan.nodes.push_back(std::move(cnode));
                new_buf_area += strong_buf->area;
                new_buf_leak += DesignAnalysis::cellLeakage(strong_buf->cell);
                root_buf_locs.emplace_back(cbx, cby);
                root_buf_cins.push_back(
                    strong_buf->input->capacitance(sta::MinMax::max()));
            }

            // Compute new root load capacitance:
            float new_root_cap = 0.0f;
            double root_wlen = 0.0;
            for (size_t k = 0; k < root_buf_locs.size(); ++k) {
                new_root_cap += root_buf_cins[k];
                root_wlen += manhattanDist(rx, ry, root_buf_locs[k].first,
                                           root_buf_locs[k].second);
            }
            if (!buffer_crit) {
                for (size_t si : crit_ids) {
                    new_root_cap += sinks[si].cap;
                    root_wlen += manhattanDist(rx, ry, sinks[si].x, sinks[si].y);
                }
            }
            new_root_cap += float(root_wlen * c_per_dbu);

            const auto [root_d1, root_s1] = analysis.predictedTiming(
                root_orig, new_root_cap, root_in_slew);
            if (!std::isfinite(root_d1) || !std::isfinite(root_s1)) {
                continue;
            }
            float root_max_c = kInf;
            bool rlim = false;
            root_orig.output->capacitanceLimit(sta::MinMax::max(), root_max_c,
                                               rlim);
            if (rlim && root_max_c > 0.0f && new_root_cap > root_max_c * 0.95f) {
                continue;
            }

            const double delta_root_gate = double(root_d1 - root_d0);
            double after_active_min = kInf;
            double after_real_min = kInf;
            bool timing_valid = true;

            // Evaluate new delay to critical sinks:
            float crit_buf_d = 0.0f;
            if (buffer_crit) {
                const double w_rc =
                    r_per_dbu * manhattanDist(rx, ry, cbx, cby) * double(new_root_cap);
                crit_buf_d = float(w_rc) + analysis.predictedDelay(
                                               *strong_buf, crit_buf_cap, root_s1);
                if (!std::isfinite(crit_buf_d)) {
                    continue;
                }
            }
            for (size_t si : crit_ids) {
                const double new_d =
                    buffer_crit
                        ? double(crit_buf_d) +
                              r_per_dbu *
                                  manhattanDist(cbx, cby, sinks[si].x, sinks[si].y) *
                                  double(crit_buf_cap)
                        : r_per_dbu *
                              manhattanDist(rx, ry, sinks[si].x, sinks[si].y) *
                              double(new_root_cap);
                const double g =
                    double(sinks[si].cur_delay_from_root) - new_d - delta_root_gate;
                after_active_min =
                    std::min(after_active_min, double(sinks[si].active_slack) + g);
                after_real_min =
                    std::min(after_real_min, double(sinks[si].real_slack) + g);
            }

            // Evaluate new delay to side clusters:
            for (size_t c = 0; c < leaf_clusters.size(); ++c) {
                const auto& lc = leaf_clusters[c];
                double d_to_lc_in = 0.0;
                float slew_at_lc = root_s1;
                if (cluster_parent_mid[c] >= 0) {
                    const auto& mi = mids[static_cast<size_t>(cluster_parent_mid[c])];
                    const auto [md, ms] = analysis.predictedTiming(
                        *mi.bmod, mi.mid_cap, root_s1);
                    if (!std::isfinite(md) || !std::isfinite(ms)) {
                        timing_valid = false;
                        break;
                    }
                    d_to_lc_in =
                        r_per_dbu * manhattanDist(rx, ry, mi.mx, mi.my) *
                            double(new_root_cap) +
                        double(md) +
                        r_per_dbu * manhattanDist(mi.mx, mi.my, lc.bx, lc.by) *
                            double(mi.mid_cap);
                    slew_at_lc = ms;
                } else {
                    d_to_lc_in = r_per_dbu * manhattanDist(rx, ry, lc.bx, lc.by) *
                                 double(new_root_cap);
                }
                const float lcd = analysis.predictedDelay(
                    *lc.bmod, lc.cluster_cap, slew_at_lc);
                if (!std::isfinite(lcd)) {
                    timing_valid = false;
                    break;
                }
                for (size_t si : lc.sink_indices) {
                    const double new_d =
                        d_to_lc_in + double(lcd) +
                        r_per_dbu *
                            manhattanDist(lc.bx, lc.by, sinks[si].x, sinks[si].y) *
                            double(lc.cluster_cap);
                    const double g = double(sinks[si].cur_delay_from_root) -
                                     new_d - delta_root_gate;
                    after_active_min = std::min(
                        after_active_min, double(sinks[si].active_slack) + g);
                    after_real_min = std::min(
                        after_real_min, double(sinks[si].real_slack) + g);
                }
            }
            if (!timing_valid || !std::isfinite(after_active_min)) {
                continue;
            }
            if (std::isfinite(wns_guard_floor) &&
                after_real_min < double(wns_guard_floor)) {
                continue;
            }
            const double net_gain = after_active_min - before_active_min;
            if (net_gain <= 12e-12) {
                continue;
            }

            TreeRebufferMove mv;
            mv.plan.root_net = root_state.net;
            mv.plan.removed_buffers = rem_bufs;
            mv.plan.removed_nets = rem_nets;
            mv.plan.reconnected_leaf_iterms = reconn_leaves;
            mv.plan.new_tree = std::move(bplan);
            mv.action_key = "treerebuf:" +
                            std::to_string(root_state.net->getId()) + ":w" +
                            std::to_string(int(std::round(crit_win * 1e12))) +
                            (buffer_crit ? ":b1" : ":b0");
            mv.active_slack_gain = net_gain;
            mv.real_after_min_slack = after_real_min;
            mv.added_area = new_buf_area - removed_area;
            mv.added_leakage = new_buf_leak - removed_leak;
            mv.new_buffer_count =
                static_cast<unsigned>(mv.plan.new_tree.nodes.size());
            mv.net_buffer_delta =
                static_cast<int>(mv.new_buffer_count) -
                static_cast<int>(rem_bufs.size());
            mv.locked_insts = rem_bufs;
            mv.locked_insts.push_back(root_inst);
            for (const auto& s : sinks) {
                if (s.term->getObjectType() == odb::dbITermObj) {
                    mv.locked_insts.push_back(
                        static_cast<odb::dbITerm*>(s.term)->getInst());
                }
            }
            mv.locked_nets = rem_nets;
            mv.locked_nets.push_back(root_state.net);
            out.push_back(std::move(mv));
        }
    }
    return out;
}

std::vector<InverterPairMove> probeInverterPairMoves(
    DesignAnalysis& analysis, sta::dbSta* sta, const NetState& state,
    const std::unordered_map<odb::dbInst*, const NetState*>& /*driven_by_inst*/,
    const std::function<float(odb::dbObject*, float)>& active_load_slack,
    const RepairCommonOptions& common, float wns_guard_floor) {
    std::vector<InverterPairMove> out;
    if (!common.actions.buffer || !state.driver || state.loads.empty() ||
        !sta->graph()) {
        return out;
    }
    auto* network = sta->getDbNetwork();
    auto* drv_inst = state.driver->getInst();
    int dx = 0, dy = 0;
    drv_inst->getLocation(dx, dy);

    const double dbu =
        double(std::max(1, state.net->getBlock()->getDbUnitsPerMicron()));
    double max_dist = 0.0;
    for (const auto& ld : state.loads) {
        max_dist = std::max(max_dist, manhattanDist(dx, dy, ld.x, ld.y));
    }
    // Distributed 2-inverter repeaters shine on long wires (>= 140 um):
    if (max_dist < 140.0 * dbu) {
        return out;
    }

    // Collect clean LVT/fast inverters sorted by max_cap:
    std::vector<CellModel> invs;
    int max_vt = -1;
    for (const auto& cm : analysis.cellChoices()) {
        if (!cm.master || !cm.cell || !cm.output || !cm.cell->isInverter() ||
            cm.cell->hasSequentials() ||
            isDelayMasterName(cm.master->getName())) {
            continue;
        }
        sta::LibertyPort *in_p = nullptr, *out_p = nullptr;
        cm.cell->bufferPorts(in_p, out_p);
        if (!in_p || !out_p) {
            continue;
        }
        CellModel m = cm;
        m.input = in_p;
        m.output = out_p;
        max_vt = std::max(max_vt, analysis.vtRank(m.cell));
        invs.push_back(m);
    }
    std::vector<CellModel> fast_invs;
    for (const auto& m : invs) {
        if (!analysis.hasVtGroups() || analysis.vtRank(m.cell) == max_vt) {
            fast_invs.push_back(m);
        }
    }
    if (fast_invs.size() < 2) {
        return out;
    }
    std::sort(fast_invs.begin(), fast_invs.end(),
              [](const CellModel& a, const CellModel& b) {
                  return a.area < b.area;
              });

    const CellModel orig = analysis.driverModel(state);
    if (!orig.cell || !orig.output) {
        return out;
    }
    const auto [before_d, before_s] =
        analysis.predictedTiming(orig, state.capacitance, state.input_slew);
    if (!std::isfinite(before_d)) {
        return out;
    }

    std::vector<float> real_s(state.loads.size()), act_s(state.loads.size()),
        elmore(state.loads.size());
    double before_act_min = kInf, pin_cap_sum = 0.0, tot_len = 0.0;
    size_t crit_idx = 0;
    for (size_t i = 0; i < state.loads.size(); ++i) {
        const auto& ld = state.loads[i];
        pin_cap_sum += ld.capacitance;
        tot_len += manhattanDist(dx, dy, ld.x, ld.y);
        auto* pin = network->dbToSta(ld.term);
        const float rs = fastPinMaxSlack(sta, pin);
        const float as = active_load_slack ? active_load_slack(ld.term, rs) : rs;
        real_s[i] = rs;
        act_s[i] = as;
        if (double(as) < before_act_min) {
            before_act_min = double(as);
            crit_idx = i;
        }
        float wd = 0.0f;
        for (const auto* rf : {sta::RiseFall::rise(), sta::RiseFall::fall()}) {
            float d = 0.0f;
            bool ex = false;
            sta->findElmore(network->dbToSta(state.driver), pin, rf,
                            sta::MinMax::max(), d, ex);
            if (ex && std::isfinite(d)) {
                wd = std::max(wd, d);
            }
        }
        elmore[i] = wd;
    }
    if (!std::isfinite(before_act_min) || elmore[crit_idx] < 60e-12f) {
        return out;
    }

    const double c_per_len =
        tot_len > 0.0
            ? std::max(0.0, double(state.capacitance) - pin_cap_sum) / tot_len
            : 0.0;
    const double crit_len =
        std::max(1.0, manhattanDist(dx, dy, state.loads[crit_idx].x,
                                    state.loads[crit_idx].y));
    const double r_per_len =
        state.capacitance > 0.0f
            ? double(elmore[crit_idx]) / (crit_len * double(state.capacitance))
            : 0.0;

    // Pick 2 tapered (INV_1 smaller -> INV_2 larger) pairs:
    const size_t mid1 = fast_invs.size() / 3;
    const size_t mid2 = (fast_invs.size() * 2) / 3;
    const std::array<std::pair<size_t, size_t>, 2> pairs = {
        {{mid1, mid2},
         {mid2, std::min(fast_invs.size() - 1, mid2 + 2)}}};

    std::vector<odb::dbObject*> all_loads;
    long long sum_x = 0, sum_y = 0;
    for (const auto& ld : state.loads) {
        all_loads.push_back(ld.term);
        sum_x += ld.x;
        sum_y += ld.y;
    }
    const int lx = int(sum_x / static_cast<long long>(state.loads.size()));
    const int ly = int(sum_y / static_cast<long long>(state.loads.size()));
    const int x1 = dx + (lx - dx) / 3;
    const int y1 = dy + (ly - dy) / 3;
    const int x2 = dx + ((lx - dx) * 2) / 3;
    const int y2 = dy + ((ly - dy) * 2) / 3;

    double len_seg3 = 0.0;
    for (const auto& ld : state.loads) {
        len_seg3 += manhattanDist(x2, y2, ld.x, ld.y);
    }
    const double len_seg1 = manhattanDist(dx, dy, x1, y1);
    const double len_seg2 = manhattanDist(x1, y1, x2, y2);

    for (const auto& [i1, i2] : pairs) {
        const auto& inv1 = fast_invs[i1];
        const auto& inv2 = fast_invs[i2];
        const float c1 =
            inv1.input->capacitance(sta::MinMax::max()) + float(len_seg1 * c_per_len);
        const float c2 =
            inv2.input->capacitance(sta::MinMax::max()) + float(len_seg2 * c_per_len);
        const float c3 = float(pin_cap_sum + len_seg3 * c_per_len);
        if (c3 > inv2.max_cap * 0.9f || c2 > inv1.max_cap * 0.9f) {
            continue;
        }
        const auto [d_drv, s_drv] =
            analysis.predictedTiming(orig, c1, state.input_slew);
        const auto [d_i1, s_i1] = analysis.predictedTiming(inv1, c2, s_drv);
        const auto [d_i2, s_i2] = analysis.predictedTiming(inv2, c3, s_i1);
        if (!std::isfinite(d_drv) || !std::isfinite(d_i1) ||
            !std::isfinite(d_i2)) {
            continue;
        }
        const double fixed_chain_d =
            double(d_drv) + r_per_len * len_seg1 * double(c1) + double(d_i1) +
            r_per_len * len_seg2 * double(c2) + double(d_i2);

        double after_act_min = kInf, after_real_min = kInf;
        for (size_t k = 0; k < state.loads.size(); ++k) {
            const double w3 =
                r_per_len *
                manhattanDist(x2, y2, state.loads[k].x, state.loads[k].y) *
                double(c3);
            const double g =
                (double(before_d) + double(elmore[k])) - (fixed_chain_d + w3);
            after_act_min = std::min(after_act_min, double(act_s[k]) + g);
            after_real_min = std::min(after_real_min, double(real_s[k]) + g);
        }
        if (!std::isfinite(after_act_min) ||
            (std::isfinite(wns_guard_floor) &&
             after_real_min < double(wns_guard_floor))) {
            continue;
        }
        const double gain = after_act_min - before_act_min;
        if (gain <= 10e-12) {
            continue;
        }

        BufferTreePlan bplan;
        bplan.net = state.net;
        // Postorder: node 0 is downstream INV_2 driving loads; node 1 is upstream INV_1 driving node 0!
        BufferTreeNode n_down;
        n_down.master = inv2.master;
        n_down.location = {x2, y2};
        n_down.loads = all_loads;
        bplan.nodes.push_back(std::move(n_down));

        BufferTreeNode n_up;
        n_up.master = inv1.master;
        n_up.location = {x1, y1};
        n_up.children = {0};
        bplan.nodes.push_back(std::move(n_up));

        InverterPairMove mv;
        mv.plan = std::move(bplan);
        mv.action_key = "invpair:" + std::to_string(state.net->getId()) + ":" +
                        inv1.master->getName() + "->" + inv2.master->getName();
        mv.active_slack_gain = gain;
        mv.real_after_min_slack = after_real_min;
        mv.added_area = inv1.area + inv2.area;
        mv.added_leakage = DesignAnalysis::cellLeakage(inv1.cell) +
                           DesignAnalysis::cellLeakage(inv2.cell);
        out.push_back(std::move(mv));
    }
    return out;
}

std::vector<SplitLoadMove> probeSplitLoadMoves(
    DesignAnalysis& analysis, sta::dbSta* sta, const NetState& state,
    const std::function<float(odb::dbObject*, float)>& active_load_slack,
    const RepairCommonOptions& common, float wns_guard_floor,
    const IncrementalAbacus* abacus) {
    std::vector<SplitLoadMove> out;
    if (!common.actions.buffer || !state.driver || state.loads.size() < 2 ||
        state.loads.size() > 128 || !sta->graph() || state.net->isDoNotTouch() ||
        state.net->isSpecial()) {
        return out;
    }
    auto* drvr_inst = state.driver->getInst();
    if (!drvr_inst || hasHierarchicalPins(drvr_inst)) {
        return out;
    }
    auto* network = sta->getDbNetwork();
    auto* sdc = sta->cmdMode()->sdc();
    if (sdc->isConstrained(network->dbToSta(state.net))) {
        return out;
    }
    CellModel orig_mod = analysis.driverModel(state);
    if (!orig_mod.cell || !orig_mod.output) {
        return out;
    }
    float orig_in_slew =
        orig_mod.cell->hasSequentials()
            ? pinMaxSlew(sta, state.driver, state.input_slew)
            : state.input_slew;
    if (!orig_mod.cell->hasSequentials()) {
        float worst_in_s = kInf;
        for (auto* pin : drvr_inst->getITerms()) {
            if (pin->getIoType() != odb::dbIoType::INPUT ||
                pin->getSigType().isSupply() || !pin->getNet()) {
                continue;
            }
            auto* sp = network->dbToSta(pin);
            const float islk = fastPinMaxSlack(sta, sp);
            if (std::isfinite(islk) && islk < worst_in_s) {
                worst_in_s = islk;
                orig_mod.input = network->libertyPort(sp);
                orig_in_slew = pinMaxSlew(sta, pin, state.input_slew);
            }
        }
    }
    const TechDesignScale& scale = analysis.techScale();
    const float d_fo4 = (scale.d_fo4 > 0.0f) ? scale.d_fo4 : 45e-12f;
    const float slew_typ = (scale.slew_typ > 0.0f) ? scale.slew_typ : d_fo4;
    const float noise = scale.noiseFloor();

    const auto [before_d, before_s] =
        analysis.predictedTiming(orig_mod, state.capacitance, orig_in_slew);
    if (!std::isfinite(before_d) || !std::isfinite(before_s) ||
        before_d < 0.85f * d_fo4) {
        return out;
    }

    // Collect strong LVT setup buffers (skipping weak sub-1x micro-buffers
    // calibrated dynamically from TechDesignScale):
    std::vector<const CellModel*> cand_bufs;
    int max_vt = -1;
    double max_buf_cap = 0.0;
    double min_buf_area = kInf;
    for (const auto& b : analysis.bufferChoices()) {
        if (!b.master || !b.cell || !b.input || !b.output ||
            isDelayMasterName(b.master->getName())) {
            continue;
        }
        max_vt = std::max(max_vt, analysis.vtRank(b.cell));
        if (std::isfinite(b.max_cap) && b.max_cap > 0.0f) {
            max_buf_cap = std::max(max_buf_cap, double(b.max_cap));
        }
        if (b.area > 0.0) {
            min_buf_area = std::min(min_buf_area, b.area);
        }
    }
    const double min_iso_cap =
        std::min(9.0 * double(scale.c_buf_typ), 0.14 * max_buf_cap);
    for (const auto& b : analysis.bufferChoices()) {
        if (!b.master || !b.cell || !b.input || !b.output ||
            isDelayMasterName(b.master->getName())) {
            continue;
        }
        if (analysis.hasVtGroups() && analysis.vtRank(b.cell) != max_vt) {
            continue;
        }
        if (std::isfinite(b.max_cap) && double(b.max_cap) >= min_iso_cap &&
            (!std::isfinite(min_buf_area) || b.area >= 1.45 * min_buf_area)) {
            cand_bufs.push_back(&b);
        }
    }
    if (cand_bufs.empty()) {
        return out;
    }
    std::sort(cand_bufs.begin(), cand_bufs.end(),
              [](const CellModel* a, const CellModel* b) {
                  const float ca = a->input->capacitance(sta::MinMax::max());
                  const float cb = b->input->capacitance(sta::MinMax::max());
                  if (ca != cb) {
                      return ca < cb;
                  }
                  return a->max_cap > b->max_cap;
              });

    int dx = 0, dy = 0;
    drvr_inst->getLocation(dx, dy);
    const double dbu =
        double(std::max(1, state.net->getBlock()->getDbUnitsPerMicron()));
    const double c_nom_per_dbu = 0.00019 * 1e-12 / dbu;
    const double fallback_r_per_dbu = 0.65 / dbu;

    struct LoadInfo {
        size_t idx = 0;
        odb::dbObject* term = nullptr;
        bool movable = false;
        float cap = 0.0f;
        int x = 0, y = 0;
        double dist_drv = 0.0;
        float real_s = 0.0f;
        float act_s = 0.0f;
        float elmore = 0.0f;
    };
    std::vector<LoadInfo> linfo;
    linfo.reserve(state.loads.size());
    double before_act_min = kInf;
    double pin_cap_sum = 0.0;
    double r_est_sum = 0.0;
    unsigned r_est_cnt = 0;
    int all_minx = dx, all_maxx = dx, all_miny = dy, all_maxy = dy;
    for (size_t i = 0; i < state.loads.size(); ++i) {
        const auto& ld = state.loads[i];
        auto* pin = network->dbToSta(ld.term);
        const float rs = fastPinMaxSlack(sta, pin);
        const float as = active_load_slack ? active_load_slack(ld.term, rs) : rs;
        if (!std::isfinite(rs) || !std::isfinite(as)) {
            return out;
        }
        float wd = 0.0f;
        for (const auto* rf : {sta::RiseFall::rise(), sta::RiseFall::fall()}) {
            float d = 0.0f;
            bool ex = false;
            sta->findElmore(network->dbToSta(state.driver), pin, rf,
                            sta::MinMax::max(), d, ex);
            if (ex && std::isfinite(d)) {
                wd = std::max(wd, d);
            }
        }
        const double dist = manhattanDist(dx, dy, ld.x, ld.y);
        if (dist > 0.0 && state.capacitance > 0.0f && wd > 0.0f) {
            r_est_sum += double(wd) / (dist * double(state.capacitance));
            ++r_est_cnt;
        }
        all_minx = std::min(all_minx, ld.x);
        all_maxx = std::max(all_maxx, ld.x);
        all_miny = std::min(all_miny, ld.y);
        all_maxy = std::max(all_maxy, ld.y);
        const bool movable =
            ld.term->getObjectType() == odb::dbITermObj &&
            static_cast<odb::dbITerm*>(ld.term)->getModNet() == nullptr;
        linfo.push_back({i, ld.term, movable, ld.capacitance, ld.x, ld.y, dist,
                         rs, as, wd});
        before_act_min = std::min(before_act_min, double(as));
        pin_cap_sum += ld.capacitance;
    }
    if (!std::isfinite(before_act_min)) {
        return out;
    }
    const double old_hpwl =
        double(all_maxx - all_minx) + double(all_maxy - all_miny);
    const double wire_cap_total =
        std::max(0.0, double(state.capacitance) - pin_cap_sum);
    // Preserve local GR detour factor so congested nets never underestimate
    // post-split wire capacitance:
    const double c_eff_per_dbu = std::clamp(
        wire_cap_total / std::max(old_hpwl, 8.0 * dbu), c_nom_per_dbu,
        4.0 * c_nom_per_dbu);
    const double r_per_dbu =
        r_est_cnt > 0 ? (r_est_sum / double(r_est_cnt)) : fallback_r_per_dbu;

    std::vector<size_t> movable_ord;
    for (size_t i = 0; i < linfo.size(); ++i) {
        if (linfo[i].movable) {
            movable_ord.push_back(i);
        }
    }
    if (movable_ord.empty()) {
        return out;
    }
    const size_t max_k =
        std::min(movable_ord.size(), state.loads.size() - 1);
    if (max_k == 0) {
        return out;
    }

    // Build diverse non-critical load subsets to isolate:
    //   (A) Slack-easiest prefixes (1, slack-cliff >=+30ps, 50%, 70%, all >=+25ps)
    //   (B) Remote slack-safe loads (slack >= worst + 30ps sorted by distance DESC,
    //       pruning long off-critical wire branches even on fo=2..5 nets!)
    std::set<std::vector<size_t>> cand_subsets;
    std::sort(movable_ord.begin(), movable_ord.end(),
              [&](size_t a, size_t b) {
                  if (std::abs(linfo[a].act_s - linfo[b].act_s) > 2e-12f) {
                      return linfo[a].act_s > linfo[b].act_s;
                  }
                  return linfo[a].dist_drv > linfo[b].dist_drv;
              });
    auto addPrefix = [&](size_t k) {
        if (k >= 1 && k <= max_k) {
            std::vector<size_t> sub(movable_ord.begin(),
                                    movable_ord.begin() +
                                        static_cast<ptrdiff_t>(k));
            std::sort(sub.begin(), sub.end());
            cand_subsets.insert(std::move(sub));
        }
    };
    if (double(linfo[movable_ord[0]].act_s) >=
        before_act_min + 0.50 * double(d_fo4)) {
        addPrefix(1u);
    }
    if (movable_ord.size() < state.loads.size()) {
        // Primary output BTerm stays on orig_net: allow isolating ALL internal
        // ITerm loads behind a strong repeater buffer when overloaded!
        addPrefix(movable_ord.size());
    }
    if (max_k >= 2) {
        addPrefix(std::clamp<size_t>(state.loads.size() / 2, 2u, max_k));
    }
    if (state.loads.size() >= 6 && max_k >= 2) {
        addPrefix(std::clamp<size_t>((state.loads.size() * 7) / 10, 2u, max_k));
    }
    for (double gap_mult : {0.50, 0.85}) {
        const double gap_sec = gap_mult * double(d_fo4);
        size_t ck = 0;
        for (size_t idx : movable_ord) {
            if (double(linfo[idx].act_s) >= before_act_min + gap_sec) {
                ++ck;
            } else {
                break;
            }
        }
        if (ck >= 1 && ck <= max_k) {
            addPrefix(ck);
        }
    }

    // Remote non-critical branch pruning candidates:
    std::vector<size_t> remote_safe;
    const double min_rem_dist = double(std::max(1, 12 * scale.row_h_dbu));
    for (size_t idx : movable_ord) {
        if (double(linfo[idx].act_s) >=
                before_act_min + 0.60 * double(d_fo4) &&
            linfo[idx].dist_drv >= min_rem_dist) {
            remote_safe.push_back(idx);
        }
    }
    std::sort(remote_safe.begin(), remote_safe.end(),
              [&](size_t a, size_t b) {
                  return linfo[a].dist_drv > linfo[b].dist_drv;
              });
    for (size_t rk : {size_t(1), size_t(2), size_t(4)}) {
        if (rk <= remote_safe.size() && rk <= max_k) {
            std::vector<size_t> sub(remote_safe.begin(),
                                    remote_safe.begin() +
                                        static_cast<ptrdiff_t>(rk));
            std::sort(sub.begin(), sub.end());
            cand_subsets.insert(std::move(sub));
        }
    }

    size_t sub_seq = 0;
    for (const auto& moved_idxs : cand_subsets) {
        ++sub_seq;
        std::vector<bool> is_moved(linfo.size(), false);
        double moved_pin_c = 0.0;
        std::vector<odb::dbObject*> moved_objs;
        moved_objs.reserve(moved_idxs.size());
        for (size_t li : moved_idxs) {
            is_moved[li] = true;
            moved_pin_c += linfo[li].cap;
            moved_objs.push_back(linfo[li].term);
        }

        // Place isolation buffer right near driver (snapped via dual-state
        // local density check):
        int bx = dx;
        int by = dy;
        if (abacus && abacus->active()) {
            const auto site = abacus->queryBufferSite(
                bx, by, cand_bufs.front()->master->getWidth(),
                scale.snapRadiusDbu(8.0), 0.92);
            if (!site.place_buf_ok) {
                continue;
            }
            bx = site.snapped_x;
            by = site.snapped_y;
        }

        // Exact post-split bbox HPWL for kept net (driver + kept loads + buffer)
        // and isolated buffer output net (buffer + moved loads):
        int k_minx = std::min(dx, bx), k_maxx = std::max(dx, bx);
        int k_miny = std::min(dy, by), k_maxy = std::max(dy, by);
        int m_minx = bx, m_maxx = bx, m_miny = by, m_maxy = by;
        for (size_t i = 0; i < linfo.size(); ++i) {
            if (is_moved[i]) {
                m_minx = std::min(m_minx, linfo[i].x);
                m_maxx = std::max(m_maxx, linfo[i].x);
                m_miny = std::min(m_miny, linfo[i].y);
                m_maxy = std::max(m_maxy, linfo[i].y);
            } else {
                k_minx = std::min(k_minx, linfo[i].x);
                k_maxx = std::max(k_maxx, linfo[i].x);
                k_miny = std::min(k_miny, linfo[i].y);
                k_maxy = std::max(k_maxy, linfo[i].y);
            }
        }
        const double kept_hpwl =
            double(k_maxx - k_minx) + double(k_maxy - k_miny);
        const double moved_hpwl =
            double(m_maxx - m_minx) + double(m_maxy - m_miny);

        const float buf_load_cap =
            float(moved_pin_c + moved_hpwl * c_eff_per_dbu);
        const double shed_cap =
            moved_pin_c + std::max(0.0, old_hpwl - kept_hpwl) * c_eff_per_dbu;

        // Pick smallest-Cin LVT buffer that cleanly drives buf_load_cap (including
        // isolated branch wire capacitance!) without slew cliff:
        const CellModel* chosen = nullptr;
        float chosen_d = 0.0f, chosen_s = 0.0f;
        const float max_iso_slew =
            std::isfinite(state.slew_limit) && state.slew_limit > 0.0f
                ? std::min(state.slew_limit * 0.88f,
                           std::max(180e-12f, before_s * 0.95f))
                : std::max(220e-12f, before_s);

        const double rem_pin_c = std::max(0.0, pin_cap_sum - moved_pin_c);
        const double rem_wire_c = kept_hpwl * c_eff_per_dbu;

        for (const auto* b : cand_bufs) {
            const float bin_c = b->input->capacitance(sta::MinMax::max());
            if (double(bin_c) >= shed_cap * 0.82) {
                continue;
            }
            if (b->max_cap > 0.0f && std::isfinite(b->max_cap) &&
                buf_load_cap > b->max_cap * 0.82f) {
                continue;
            }
            const float cand_orig_cap =
                float(rem_pin_c + rem_wire_c + double(bin_c));
            if (cand_orig_cap >= state.capacitance * 0.90f) {
                continue;
            }
            const auto [od1, os1] =
                analysis.predictedTiming(orig_mod, cand_orig_cap, orig_in_slew);
            if (!std::isfinite(od1) || !std::isfinite(os1)) {
                continue;
            }
            const auto [bd, bs] =
                analysis.predictedTiming(*b, buf_load_cap, os1);
            if (!std::isfinite(bd) || !std::isfinite(bs) || bs > max_iso_slew) {
                continue;
            }
            chosen = b;
            chosen_d = bd;
            chosen_s = bs;
            break;
        }
        if (!chosen) {
            continue;
        }
        (void)chosen_s;

        const float buf_in_c = chosen->input->capacitance(sta::MinMax::max());
        const float new_orig_cap = float(rem_pin_c + rem_wire_c + buf_in_c);
        const auto [orig_d1, orig_s1] =
            analysis.predictedTiming(orig_mod, new_orig_cap, orig_in_slew);
        if (!std::isfinite(orig_d1) || !std::isfinite(orig_s1)) {
            continue;
        }
        if (std::isfinite(state.slew_limit) && state.slew_limit > 0.0f &&
            orig_s1 > state.slew_limit * 0.95f && orig_s1 > before_s) {
            continue;
        }
        const double raw_stage_gain = double(before_d - orig_d1);
        if (raw_stage_gain <= 4.0 * double(noise)) {
            continue;
        }
        const double slew_credit = std::min(
            0.35 * raw_stage_gain,
            0.28 * std::max(0.0, double(before_s - orig_s1)));
        const double iso_slew_credit =
            (before_s > chosen_s + 0.75f * slew_typ)
                ? std::min(0.40 * raw_stage_gain,
                           0.25 * double(before_s - chosen_s))
                : 0.0;
        const double w_to_buf =
            r_per_dbu * manhattanDist(dx, dy, bx, by) * double(new_orig_cap);

        double after_act_min = kInf;
        double after_real_min = kInf;
        double tns_delta = 0.0;
        bool moved_violates = false;
        for (size_t i = 0; i < linfo.size(); ++i) {
            double delta = raw_stage_gain;
            if (!is_moved[i] && linfo[i].term->getObjectType() == odb::dbITermObj) {
                delta += slew_credit;
            }
            if (is_moved[i]) {
                const double w_leaf =
                    r_per_dbu *
                    manhattanDist(bx, by, linfo[i].x, linfo[i].y) *
                    double(buf_load_cap);
                delta += iso_slew_credit -
                         (w_to_buf + double(chosen_d) + w_leaf);
                // Never push an isolated load into negative slack (or deeper
                // into violation), which causes severe TNS rejections!
                if (double(linfo[i].real_s) + delta <
                    std::min(0.30 * double(d_fo4), double(linfo[i].real_s))) {
                    moved_violates = true;
                    break;
                }
            }
            const double new_rs = double(linfo[i].real_s) + delta;
            tns_delta +=
                std::min(0.0, new_rs) - std::min(0.0, double(linfo[i].real_s));
            after_act_min =
                std::min(after_act_min, double(linfo[i].act_s) + delta);
            after_real_min = std::min(after_real_min, new_rs);
        }
        if (moved_violates || tns_delta < -3.0 * double(noise) ||
            !std::isfinite(after_act_min) || !std::isfinite(after_real_min)) {
            continue;
        }
        if (std::isfinite(wns_guard_floor) &&
            after_real_min < double(wns_guard_floor)) {
            continue;
        }
        const double gain = after_act_min - before_act_min;
        if (gain <= 4.0 * double(noise)) {
            continue;
        }

        BufferTreePlan bplan;
        bplan.net = state.net;
        BufferTreeNode node;
        node.master = chosen->master;
        node.location = {bx, by};
        node.loads = std::move(moved_objs);
        bplan.nodes.push_back(std::move(node));

        SplitLoadMove mv;
        mv.plan = std::move(bplan);
        mv.action_key = "splitload:" + std::to_string(state.net->getId()) +
                        ":s" + std::to_string(sub_seq) + ":k" +
                        std::to_string(moved_idxs.size()) + ":" +
                        chosen->master->getName();
        mv.active_slack_gain = gain;
        mv.real_after_min_slack = after_real_min;
        mv.added_area = chosen->area;
        mv.added_leakage = DesignAnalysis::cellLeakage(chosen->cell);
        out.push_back(std::move(mv));
    }
    return out;
}

std::vector<VgRebufferMove> probeVgRebufferMoves(
    DesignAnalysis& analysis, CellCandidates& cells, sta::dbSta* sta,
    rsz::Resizer* resizer, const NetState& state,
    const std::unordered_map<odb::dbNet*, const NetState*>& net_to_state,
    const std::unordered_map<odb::dbInst*, const NetState*>& driven_by_inst,
    const std::function<float(odb::dbObject*, float)>& active_load_slack,
    const RepairCommonOptions& common, float wns_guard_floor,
    unsigned max_buffers_per_net, const IncrementalAbacus* abacus,
    bool keep_single_buffer) {
    (void)driven_by_inst;
    std::vector<VgRebufferMove> out;
    if (!resizer || !common.actions.buffer || !state.driver ||
        state.loads.empty() || state.loads.size() > 256 || !sta->graph() ||
        max_buffers_per_net == 0) {
        return out;
    }
    if (state.net->isDoNotTouch() || state.net->isSpecial() ||
        !state.net->getBTerms().empty()) {
        return out;
    }
    auto* drvr_inst = state.driver->getInst();
    if (!drvr_inst || hasHierarchicalPins(drvr_inst)) {
        return out;
    }
    auto* network = sta->getDbNetwork();
    auto* sdc = sta->cmdMode()->sdc();
    auto* drvr_sta = network->dbToSta(state.driver);
    if (!drvr_sta || sdc->isConstrained(network->dbToSta(state.net)) ||
        sta->isClock(drvr_sta, sta->cmdMode()) ||
        sta->isConstant(drvr_sta, sta->cmdMode())) {
        return out;
    }
    auto* drvr_port = network->libertyPort(drvr_sta);
    auto* drvr_v = sta->graph()->pinDrvrVertex(drvr_sta);
    if (!drvr_port || !drvr_v) {
        return out;
    }
    if (!resizer->block()) {
        resizer->initBlock();
    }
    const sta::Scene* scene = sta->cmdScene();
    auto* ep = resizer->getEstimateParasitics();
    if (!scene || !ep) {
        return out;
    }

    // Count existing upstream serial repeater links (fanout <= 2) for smooth
    // stage-depth congestion pricing, without penalizing multi-branch trees!
    unsigned up_rep_stages = 0u;
    {
        odb::dbInst* cur = drvr_inst;
        size_t cur_out_loads = state.loads.size();
        for (unsigned hop = 0; hop < 4u && cur; ++hop) {
            const auto* lc = network->libertyCell(network->dbToSta(cur));
            if (!lc || (!lc->isBuffer() && !lc->isInverter()) ||
                cur_out_loads > 2u) {
                break;
            }
            ++up_rep_stages;
            odb::dbNet* in_net = nullptr;
            unsigned in_cnt = 0u;
            for (auto* it : cur->getITerms()) {
                if (it->getIoType() == odb::dbIoType::INPUT &&
                    !it->getSigType().isSupply()) {
                    in_net = it->getNet();
                    ++in_cnt;
                }
            }
            if (in_cnt != 1u || !in_net) {
                break;
            }
            odb::dbInst* prev = nullptr;
            unsigned d_cnt = 0u;
            size_t l_cnt = 0u;
            for (auto* it : in_net->getITerms()) {
                if (it->getIoType() == odb::dbIoType::OUTPUT) {
                    prev = it->getInst();
                    ++d_cnt;
                } else if (it->getIoType() == odb::dbIoType::INPUT) {
                    ++l_cnt;
                }
            }
            cur_out_loads = l_cnt;
            cur = (d_cnt == 1u && prev != cur) ? prev : nullptr;
        }
    }

    const TechDesignScale& scale = analysis.techScale();
    const double d_fo4 =
        (scale.d_fo4 > 0.0f && std::isfinite(scale.d_fo4))
            ? double(scale.d_fo4)
            : 45e-12;
    const double slew_typ =
        (scale.slew_typ > 0.0f && std::isfinite(scale.slew_typ))
            ? double(scale.slew_typ)
            : d_fo4;
    const double noise = double(scale.noiseFloor());
    constexpr double kSlewShapeFactor = 1.39;

    // Build clean Pareto-sorted LVT/fastest-VT setup buffer ladder:
    struct VgBuf {
        const CellModel* model = nullptr;
        double in_cap = 0.0;
        double drive_res = 0.0;
        double intrinsic = 0.0;
        double max_cap = 0.0;
        double max_slew = 0.0;
        double area = 0.0;
        double leakage = 0.0;
        double asymp_spacing_m = 0.0;
        double asymp_delay_per_f = 0.0;
    };
    int max_vt = -1;
    for (const auto& b : analysis.bufferChoices()) {
        if (!b.master || !b.cell || !b.input || !b.output ||
            isDelayMasterName(b.master->getName())) {
            continue;
        }
        max_vt = std::max(max_vt, analysis.vtRank(b.cell));
    }
    std::vector<VgBuf> bufs;
    for (const auto& b : analysis.bufferChoices()) {
        if (!b.master || !b.cell || !b.input || !b.output ||
            isDelayMasterName(b.master->getName())) {
            continue;
        }
        if (analysis.hasVtGroups() && analysis.vtRank(b.cell) != max_vt) {
            continue;
        }
        const double cin = b.input->capacitance(sta::MinMax::max());
        const double r_drv = b.output->driveResistance();
        const double t_intr = double(b.output->intrinsicDelay(sta));
        float mcap = b.max_cap;
        if (!std::isfinite(mcap) || mcap <= 0.0f || !std::isfinite(cin) ||
            cin <= 0.0) {
            continue;
        }
        float mslew = state.slew_limit;
        float bs = 0.0f;
        bool bs_ex = false;
        b.output->slewLimit(sta::MinMax::max(), bs, bs_ex);
        if (!bs_ex && b.cell->libertyLibrary()) {
            b.cell->libertyLibrary()->defaultMaxSlew(bs, bs_ex);
        }
        if (bs_ex && std::isfinite(bs) && bs > 0.0f) {
            mslew = std::min(mslew, bs);
        }
        const double slew_cap_guard = std::min(
            std::isfinite(mslew) ? double(mslew) * 0.85 : double(kInf),
            std::max(3.2 * slew_typ, double(state.slew) * 1.15));
        bufs.push_back({&b, cin, std::isfinite(r_drv) ? r_drv : double(scale.r_typ),
                        std::isfinite(t_intr) ? std::max(0.0, t_intr) : 0.35 * d_fo4,
                        double(mcap) * 0.80, slew_cap_guard, b.area,
                        DesignAnalysis::cellLeakage(b.cell), 0.0, 0.0});
    }
    if (bufs.empty()) {
        return out;
    }
    // Filter out fragile sub-1x micro-buffers calibrated via TechDesignScale:
    {
        double max_b_cap = 0.0;
        for (const auto& b : bufs) {
            max_b_cap = std::max(max_b_cap, b.max_cap);
        }
        const double min_setup_cap =
            std::min(6.0 * double(scale.c_buf_typ), 0.08 * max_b_cap);
        std::vector<VgBuf> strong_bufs;
        for (const auto& b : bufs) {
            if (b.max_cap >= min_setup_cap) {
                strong_bufs.push_back(b);
            }
        }
        if (!strong_bufs.empty()) {
            bufs = std::move(strong_bufs);
        }
    }
    std::sort(bufs.begin(), bufs.end(), [](const VgBuf& a, const VgBuf& b) {
        if (a.in_cap != b.in_cap) {
            return a.in_cap < b.in_cap;
        }
        return a.max_cap > b.max_cap;
    });
    // Prune dominated buffers (higher cin & smaller/equal max_cap):
    {
        std::vector<VgBuf> pruned;
        double best_cap = 0.0;
        for (const auto& b : bufs) {
            if (b.max_cap > best_cap * 1.04) {
                best_cap = b.max_cap;
                pruned.push_back(b);
            }
        }
        if (pruned.size() > 10) {
            std::vector<VgBuf> sampled;
            sampled.push_back(pruned.front());
            for (size_t k = 1; k < 9; ++k) {
                sampled.push_back(pruned[(k * (pruned.size() - 1)) / 9]);
            }
            sampled.push_back(pruned.back());
            pruned = std::move(sampled);
        }
        bufs = std::move(pruned);
    }

    const auto* pvt = sdc->operatingConditions(sta::MinMax::max());
    const float nom_buf_slew = static_cast<float>(std::clamp(
        std::isfinite(state.slew) && state.slew > 0.0f
            ? double(state.slew) * 0.60
            : slew_typ,
        0.55 * slew_typ, 1.40 * slew_typ));

    // Exact NLDM rise/fall buffer delay & output slew lookup WITHOUT double-
    // counting driving port self-capacitance (Liberty tables already embed it).
    auto evalBufRf = [&](const VgBuf& b, double load_cap, double& d_r,
                         double& d_f, double& max_slew_out) -> bool {
        if (load_cap > b.max_cap) {
            return false;
        }
        d_r = 0.0;
        d_f = 0.0;
        max_slew_out = 0.0;
        bool ok_any = false;
        const float eff_c = static_cast<float>(std::max(0.0, load_cap));
        for (auto* set : b.model->cell->timingArcSets()) {
            if (set->from() != b.model->input || set->to() != b.model->output) {
                continue;
            }
            for (auto* arc : set->arcs()) {
                auto* gm = arc->gateModel(scene, sta::MinMax::max());
                if (!gm) {
                    continue;
                }
                float d = 0.0f, s = 0.0f;
                gm->gateDelay(pvt, nom_buf_slew, eff_c, d, s);
                if (!std::isfinite(d) || !std::isfinite(s)) {
                    return false;
                }
                if (arc->toEdge()->asRiseFall() == sta::RiseFall::rise()) {
                    d_r = std::max(d_r, double(d));
                } else {
                    d_f = std::max(d_f, double(d));
                }
                max_slew_out = std::max(max_slew_out, double(s));
                ok_any = true;
            }
        }
        if (!ok_any || max_slew_out > b.max_slew) {
            return false;
        }
        if (d_r <= 0.0) {
            d_r = d_f;
        }
        if (d_f <= 0.0) {
            d_f = d_r;
        }
        return true;
    };

    // Calibrate per-buffer long-wire Bakoglu asymptotics (buffer_spacing &
    // delay_per_farad R-envelope) from signal wire RC:
    double sig_wire_r = 0.0, sig_wire_c = 0.0;
    ep->wireSignalRC(scene, sig_wire_r, sig_wire_c);
    if (std::isfinite(sig_wire_r) && sig_wire_r > 0.0 &&
        std::isfinite(sig_wire_c) && sig_wire_c > 0.0) {
        for (auto& b : bufs) {
            double len_m = 0.0;
            double b_delay = b.intrinsic;
            for (int iter = 0; iter < 3; ++iter) {
                const double b_load = sig_wire_c * len_m + b.in_cap;
                double dr0 = 0.0, df0 = 0.0, so0 = 0.0;
                double dr1 = 0.0, df1 = 0.0, so1 = 0.0;
                if (!evalBufRf(b, b_load, dr0, df0, so0) ||
                    !evalBufRf(b, b_load * 1.02, dr1, df1, so1)) {
                    break;
                }
                b_delay = std::max(dr0, df0);
                const double slope_per_m =
                    ((std::max(dr1, df1) - b_delay) /
                     std::max(1e-18, 0.02 * b_load)) *
                    sig_wire_c;
                const double eff_intr =
                    std::max(0.05 * d_fo4, b_delay - slope_per_m * len_m);
                len_m = std::sqrt(2.0 * eff_intr / (sig_wire_r * sig_wire_c));
            }
            if (len_m > 1e-7) {
                const double w_delay =
                    0.5 * sig_wire_r * sig_wire_c * len_m * len_m;
                b.asymp_spacing_m = len_m;
                b.asymp_delay_per_f =
                    (b_delay + w_delay) / (len_m * sig_wire_c);
            }
        }
    }

    // Helper: evaluate 1-hop downstream sink gate arc delay at given input slew.
    auto evalSinkArcDelay = [&](const sta::TimingArc* sarc, float in_slew,
                                float out_cap, double& out_d) -> bool {
        if (!sarc || !(in_slew >= 0.0f) || !std::isfinite(in_slew)) {
            return false;
        }
        auto* gm = sarc->gateModel(scene, sta::MinMax::max());
        if (!gm) {
            return false;
        }
        float d = 0.0f, s = 0.0f;
        gm->gateDelay(pvt, in_slew, std::max(0.0f, out_cap), d, s);
        if (!std::isfinite(d) || d < 0.0f) {
            return false;
        }
        out_d = double(d);
        return true;
    };

    // Annotate exact per-load (rise, fall) relative required slack from drvr_v,
    // 1-hop downstream NLDM slew-to-delay recovery bonus, and maxLoadSlew budget!
    struct LeafTiming {
        odb::dbObject* term = nullptr;
        bool can_buffer = false;
        bool is_crit = false;
        uint8_t down_rep_stages = 0;
        double act_r = double(kInf);
        double act_f = double(kInf);
        double real_r = double(kInf);
        double real_f = double(kInf);
        double buf_bonus_r = 0.0;
        double buf_bonus_f = 0.0;
        double max_in_slew = double(kInf);
    };
    struct CritDirectSinkArc {
        const sta::TimingArc* arc = nullptr;
        float out_cap = 0.0f;
        double orig_delay = 0.0;
        double orig_rx_slew = 0.0;
        double slew_ratio = 1.0;
    };
    std::unordered_map<const sta::Pin*, LeafTiming> leaf_map;
    std::array<const sta::Path*, 2> arrival_paths{nullptr, nullptr};
    std::array<double, 2> best_arr_slack{double(kInf), double(kInf)};
    std::array<CritDirectSinkArc, 2> crit_direct_sink{};
    double worst_leaf_act = double(kInf);
    bool any_constrained_load = false;

    const double orig_drvr_slew =
        (std::isfinite(state.slew) && state.slew > 0.0f) ? double(state.slew)
                                                         : slew_typ;
    const float clean_rep_slew = static_cast<float>(1.18 * slew_typ);

    for (const auto& ld : state.loads) {
        const sta::Pin* lpin = network->dbToSta(ld.term);
        if (!lpin) {
            continue;
        }
        sta::Vertex* lv = sta->graph()->pinLoadVertex(lpin);
        if (!lv) {
            continue;
        }
        const float rs_all = fastPinMaxSlack(sta, lpin);
        const float as_all =
            active_load_slack ? active_load_slack(ld.term, rs_all) : rs_all;
        const double act_shift =
            (std::isfinite(rs_all) && std::isfinite(as_all))
                ? double(as_all - rs_all)
                : 0.0;

        LeafTiming lt;
        lt.term = ld.term;
        if (ld.term->getObjectType() == odb::dbITermObj) {
            odb::dbInst* cur = static_cast<odb::dbITerm*>(ld.term)->getInst();
            for (unsigned hop = 0; hop < 3u && cur; ++hop) {
                const auto* llc = network->libertyCell(network->dbToSta(cur));
                if (!llc || (!llc->isBuffer() && !llc->isInverter())) {
                    break;
                }
                ++lt.down_rep_stages;
                odb::dbNet* onet = nullptr;
                for (auto* oit : cur->getITerms()) {
                    if (oit->getIoType() == odb::dbIoType::OUTPUT &&
                        !oit->getSigType().isSupply()) {
                        onet = oit->getNet();
                        break;
                    }
                }
                if (!onet) {
                    break;
                }
                odb::dbInst* nxt = nullptr;
                unsigned n_loads = 0u;
                for (auto* oit : onet->getITerms()) {
                    if (oit->getIoType() == odb::dbIoType::INPUT) {
                        nxt = oit->getInst();
                        ++n_loads;
                    }
                }
                cur = (n_loads == 1u && nxt != cur) ? nxt : nullptr;
            }
        }
        lt.can_buffer =
            (ld.term->getObjectType() == odb::dbITermObj &&
             static_cast<odb::dbITerm*>(ld.term)->getModNet() == nullptr);
        lt.max_in_slew = std::isfinite(state.slew_limit)
                             ? double(state.slew_limit)
                             : double(kInf);
        if (const auto* lport = network->libertyPort(lpin)) {
            const float port_ms = resizer->maxInputSlew(lport, scene);
            if (std::isfinite(port_ms) && port_ms > 0.0f) {
                lt.max_in_slew = std::min(lt.max_in_slew, double(port_ms));
            }
        }

        // Inspect worst 1-hop downstream combinational gate arc from lv so DP
        // prices the real NLDM speedup of crushing excessive input slew!
        std::array<const sta::TimingArc*, 2> worst_sink_arc{nullptr, nullptr};
        std::array<float, 2> worst_sink_cap{
            4.0f * scale.c_typ, 4.0f * scale.c_typ};
        std::array<float, 2> worst_to_slk{kInf, kInf};
        sta::VertexOutEdgeIterator out_it(lv, sta->graph());
        while (out_it.hasNext()) {
            sta::Edge* edge = out_it.next();
            if (!edge || edge->isWire() ||
                edge->role()->isTimingCheck()) {
                continue;
            }
            sta::Vertex* to_v = edge->to(sta->graph());
            if (!to_v || !to_v->pin()) {
                continue;
            }
            float out_c = 4.0f * scale.c_typ;
            if (auto* to_obj = network->staToDb(to_v->pin());
                to_obj && to_obj->getObjectType() == odb::dbITermObj) {
                if (auto* onet =
                        static_cast<odb::dbITerm*>(to_obj)->getNet()) {
                    if (const auto nit = net_to_state.find(onet);
                        nit != net_to_state.end() && nit->second &&
                        nit->second->capacitance > 0.0f) {
                        out_c = nit->second->capacitance;
                    }
                }
            }
            const float to_slk = fastPinMaxSlack(sta, to_v->pin());
            const auto* aset = edge->timingArcSet();
            if (!aset) {
                continue;
            }
            for (const auto* sarc : aset->arcs()) {
                if (!sarc || !sarc->fromEdge() || !sarc->toEdge()) {
                    continue;
                }
                const auto* in_rf = sarc->fromEdge()->asRiseFall();
                if (!in_rf) {
                    continue;
                }
                const int rfi = in_rf->index();
                if (to_slk < worst_to_slk[rfi]) {
                    worst_to_slk[rfi] = to_slk;
                    worst_sink_arc[rfi] = sarc;
                    worst_sink_cap[rfi] = out_c;
                }
            }
        }

        for (const sta::RiseFall* rf :
             {sta::RiseFall::rise(), sta::RiseFall::fall()}) {
            const int rfi = rf->index();
            const float rx_slew =
                float(sta->slew(lv, rf->asRiseFallBoth(), sta->scenes(),
                                sta::MinMax::max()));
            if (worst_sink_arc[rfi] && std::isfinite(rx_slew) &&
                rx_slew > clean_rep_slew) {
                double d_old = 0.0, d_clean = 0.0;
                if (evalSinkArcDelay(worst_sink_arc[rfi], rx_slew,
                                     worst_sink_cap[rfi], d_old) &&
                    evalSinkArcDelay(worst_sink_arc[rfi], clean_rep_slew,
                                     worst_sink_cap[rfi], d_clean) &&
                    d_old > d_clean) {
                    const double bonus =
                        0.85 * std::min(d_old - d_clean, 3.5 * d_fo4);
                    if (rfi == sta::RiseFall::riseIndex()) {
                        lt.buf_bonus_r = bonus;
                    } else {
                        lt.buf_bonus_f = bonus;
                    }
                }
            }

            sta::Path* req_p =
                sta->vertexWorstSlackPath(lv, rf, sta::MinMax::max());
            sta::Path* arr_p = req_p;
            while (arr_p && arr_p->vertex(sta) != drvr_v) {
                arr_p = arr_p->prevPath();
            }
            if (!req_p || !arr_p) {
                continue;
            }
            const double req_t = double(req_p->required());
            const double arr_t = double(arr_p->arrival());
            if (!std::isfinite(req_t) || !std::isfinite(arr_t)) {
                continue;
            }
            const double rel_r = req_t - arr_t;
            const double rel_a = rel_r + act_shift;
            if (rfi == sta::RiseFall::riseIndex()) {
                lt.real_r = rel_r;
                lt.act_r = rel_a;
            } else {
                lt.real_f = rel_r;
                lt.act_f = rel_a;
            }
            worst_leaf_act = std::min(worst_leaf_act, rel_a);
            const double pin_slk = req_t - double(req_p->arrival());
            if (pin_slk < best_arr_slack[rfi]) {
                best_arr_slack[rfi] = pin_slk;
                arrival_paths[rfi] = arr_p;
                if (worst_sink_arc[rfi] && std::isfinite(rx_slew) &&
                    rx_slew > 0.0f) {
                    double d_orig = 0.0;
                    if (evalSinkArcDelay(worst_sink_arc[rfi], rx_slew,
                                         worst_sink_cap[rfi], d_orig)) {
                        crit_direct_sink[rfi] = {
                            worst_sink_arc[rfi], worst_sink_cap[rfi], d_orig,
                            double(rx_slew),
                            std::clamp(double(rx_slew) /
                                           std::max(1e-12, orig_drvr_slew),
                                       0.75, 2.20)};
                    }
                }
            }
            any_constrained_load = true;
        }
        leaf_map.emplace(lpin, lt);
    }
    if (!any_constrained_load) {
        return out;
    }
    for (auto& [_, lt] : leaf_map) {
        if (std::min(lt.act_r, lt.act_f) <= worst_leaf_act + 0.50 * d_fo4) {
            lt.is_crit = true;
        }
    }

    auto* arc_dcalc = sta->arcDelayCalc();
    auto* graph_dcalc = sta->graphDelayCalc();
    auto* search = sta->search();
    if (!arc_dcalc || !graph_dcalc || !search) {
        return out;
    }

    // Dual-state spatial feasibility helper via IncrementalAbacus + Macro check:
    const int typ_buf_w_dbu =
        bufs.front().model && bufs.front().model->master
            ? bufs.front().model->master->getWidth()
            : scale.row_h_dbu;
    const int snap_radius_dbu = scale.snapRadiusDbu(8.0);
    const double avg_chip_util =
        (abacus && abacus->active()) ? abacus->averageSubrowUtilization() : 0.0;
    const double max_local_dens = (avg_chip_util > 0.745) ? 0.90 : 0.92;
    const double chain_util_mult =
        1.0 + 2.5 * std::max(0.0, avg_chip_util - 0.73);
    auto queryBufferSiteOk = [&](int x, int y, int& out_x,
                                 int& out_y) -> bool {
        out_x = x;
        out_y = y;
        if (resizer->blockageAwareSteiner() &&
            resizer->isPointInPlacementBlockage(odb::Point(x, y))) {
            return false;
        }
        if (abacus && abacus->active()) {
            const auto site = abacus->queryBufferSite(
                x, y, typ_buf_w_dbu, snap_radius_dbu, max_local_dens);
            if (!site.place_buf_ok) {
                return false;
            }
            out_x = site.snapped_x;
            out_y = site.snapped_y;
        }
        return true;
    };

    // Build root driver candidate set (original driver + top equivalent LVT /
    // drive-strength candidates for joint (Root Resize x Buffer Tree) selection).
    struct RootDrvrCand {
        odb::dbMaster* master = nullptr;
        const sta::LibertyCell* cell = nullptr;
        const sta::LibertyPort* out_port = nullptr;
        double max_cap = double(kInf);
        double added_area = 0.0;
        double added_leakage = 0.0;
        double upstream_delay_pen = 0.0;
        bool is_original = false;
        std::vector<std::pair<odb::dbNet*, float>> upstream_cap_deltas;
    };
    int dx = 0, dy = 0;
    drvr_inst->getLocation(dx, dy);
    auto* orig_drvr_master = drvr_inst->getMaster();
    auto* orig_drvr_cell = drvr_port->libertyCell();
    const double orig_drvr_area = detail::area(orig_drvr_master);
    const double orig_drvr_leak = DesignAnalysis::cellLeakage(orig_drvr_cell);

    float orig_drvr_mcap = kInf;
    {
        bool ex = false;
        drvr_port->capacitanceLimit(sta::MinMax::max(), orig_drvr_mcap, ex);
        if (!ex && orig_drvr_cell && orig_drvr_cell->libertyLibrary()) {
            orig_drvr_cell->libertyLibrary()->defaultMaxCapacitance(
                orig_drvr_mcap, ex);
        }
        if (!ex) {
            orig_drvr_mcap = kInf;
        }
    }

    std::vector<RootDrvrCand> drvr_cands;
    drvr_cands.push_back(
        {orig_drvr_master, orig_drvr_cell, drvr_port,
         std::isfinite(orig_drvr_mcap) && orig_drvr_mcap > 0.0f
             ? double(orig_drvr_mcap) * 0.94
             : double(kInf),
         0.0, 0.0, 0.0, true, {}});

    const bool can_resize_root =
        common.actions.resize && !drvr_inst->isFixed() &&
        !drvr_inst->isDoNotTouch() && !analysis.resizeExcluded(drvr_inst) &&
        orig_drvr_cell && !orig_drvr_cell->isClockGate() &&
        !orig_drvr_cell->isIsolationCell() &&
        !orig_drvr_cell->isLevelShifter() &&
        (!orig_drvr_cell->hasSequentials() || common.allow_sequential_resize);
    if (can_resize_root) {
        const char* out_pname = state.driver->getMTerm()->getConstName();
        const int orig_vt = analysis.vtRank(orig_drvr_cell);
        const auto all_eq = cells.jointResize(state, /*allow_downsize=*/true,
                                              /*check_load=*/false);
        int max_eq_vt = orig_vt;
        for (const auto* cm : all_eq) {
            if (cm && cm->cell) {
                max_eq_vt = std::max(max_eq_vt, analysis.vtRank(cm->cell));
            }
        }
        std::vector<const CellModel*> picked;
        for (const auto* cm : all_eq) {
            if (!cm || !cm->master || !cm->cell ||
                cm->master == orig_drvr_master ||
                cm->master->getHeight() != orig_drvr_master->getHeight() ||
                cm->master->getSite() != orig_drvr_master->getSite()) {
                continue;
            }
            if (analysis.hasVtGroups() &&
                analysis.vtRank(cm->cell) < std::max(orig_vt, max_eq_vt)) {
                continue;
            }
            if (cm->master->getWidth() > orig_drvr_master->getWidth() &&
                abacus && abacus->active()) {
                const int dens_hw = std::max(
                    3 * scale.row_h_dbu,
                    static_cast<int>(4 * cm->master->getWidth()));
                if (abacus->localDensityAt(dx, dy, dens_hw, 2) > 0.93) {
                    continue;
                }
            }
            if (cm->area < 0.45 * orig_drvr_area ||
                cm->area > 3.50 * std::max(orig_drvr_area, scale.a_typ_dbu2)) {
                continue;
            }
            picked.push_back(cm);
        }
        if (picked.size() > 5u) {
            std::vector<const CellModel*> thin;
            thin.push_back(picked.front());
            for (size_t k = 1; k < 4; ++k) {
                thin.push_back(picked[(k * (picked.size() - 1)) / 4]);
            }
            thin.push_back(picked.back());
            picked.swap(thin);
        }
        for (const auto* cm : picked) {
            const auto* c_out = cm->cell->findLibertyPort(out_pname);
            if (!c_out) {
                continue;
            }
            float cm_mcap = kInf;
            bool ex = false;
            c_out->capacitanceLimit(sta::MinMax::max(), cm_mcap, ex);
            if (!ex && cm->cell->libertyLibrary()) {
                cm->cell->libertyLibrary()->defaultMaxCapacitance(cm_mcap, ex);
            }
            RootDrvrCand rc;
            rc.master = cm->master;
            rc.cell = cm->cell;
            rc.out_port = c_out;
            rc.max_cap = (ex && std::isfinite(cm_mcap) && cm_mcap > 0.0f)
                             ? double(cm_mcap) * 0.94
                             : double(kInf);
            rc.added_area = cm->area - orig_drvr_area;
            rc.added_leakage =
                DesignAnalysis::cellLeakage(cm->cell) - orig_drvr_leak;
            rc.is_original = false;

            bool bad_in = false;
            double worst_up_pen = 0.0;
            for (auto* pin : drvr_inst->getITerms()) {
                if (pin->getIoType() != odb::dbIoType::INPUT ||
                    pin->getSigType().isSupply() || !pin->getNet()) {
                    continue;
                }
                const char* iname = pin->getMTerm()->getConstName();
                const auto* old_ip = orig_drvr_cell->findLibertyPort(iname);
                const auto* new_ip = cm->cell->findLibertyPort(iname);
                if (!old_ip || !new_ip) {
                    bad_in = true;
                    break;
                }
                if (old_ip->isClock()) {
                    continue;
                }
                const float dc = new_ip->capacitance(sta::MinMax::max()) -
                                 old_ip->capacitance(sta::MinMax::max());
                if (std::abs(dc) <= 1e-18f) {
                    continue;
                }
                if (dc > 0.0f) {
                    rc.upstream_cap_deltas.emplace_back(pin->getNet(), dc);
                }
                double r_up = double(scale.r_typ);
                if (const auto uit = net_to_state.find(pin->getNet());
                    uit != net_to_state.end() && uit->second &&
                    uit->second->driver) {
                    if (const auto* ulp = network->libertyPort(
                            network->dbToSta(uit->second->driver))) {
                        const float ur = ulp->driveResistance();
                        if (std::isfinite(ur) && ur > 0.0f) {
                            r_up = double(ur);
                        }
                    }
                    if (dc > 0.0f && std::isfinite(uit->second->cap_ratio) &&
                        uit->second->capacitance > 0.0f &&
                        uit->second->cap_ratio *
                                (1.0f + dc / uit->second->capacitance) >
                            0.98f) {
                        bad_in = true;
                        break;
                    }
                }
                worst_up_pen = std::max(worst_up_pen, r_up * double(dc));
                if (dc < 0.0f && worst_up_pen == 0.0) {
                    // Credit upstream load relief conservatively on critical fanin.
                    worst_up_pen = std::min(worst_up_pen, 0.55 * r_up * double(dc));
                }
            }
            if (!bad_in) {
                rc.upstream_delay_pen = worst_up_pen;
                drvr_cands.push_back(std::move(rc));
            }
        }
    }

    // Pre-cache critical input slew & table baseline per rise/fall at state.capacitance
    // so resized root candidates sit on the exact same zero-bias reference as arc_dcalc!
    struct CritDrvArcRef {
        const sta::Path* arr_p = nullptr;
        const sta::Path* drv_p = nullptr;
        const sta::TimingArc* drv_arc = nullptr;
        sta::Slew from_slew = 0.0f;
        double prev_arr = 0.0;
        double orig_dcalc_base = 0.0;
        double orig_table_base = 0.0;
        bool has_table_base = false;
        bool valid = false;
    };
    std::array<CritDrvArcRef, 2> drv_refs{};
    {
        sta::LoadPinIndexMap lpm(network);
        const float base_c = std::max(0.0f, state.capacitance);
        for (int rfi = 0; rfi < 2; ++rfi) {
            const sta::Path* arr_p = arrival_paths[rfi];
            if (!arr_p) {
                continue;
            }
            auto& ref = drv_refs[rfi];
            ref.arr_p = arr_p;
            ref.drv_p = arr_p->prevPath();
            ref.drv_arc = arr_p->prevArc(sta);
            const sta::Edge* drv_edge = arr_p->prevEdge(sta);
            if (!ref.drv_p || !ref.drv_arc || !drv_edge) {
                ref.valid = true;
                continue;
            }
            ref.from_slew = graph_dcalc->edgeFromSlew(
                ref.drv_p->vertex(sta),
                ref.drv_arc->fromEdge()->asRiseFall(), drv_edge,
                ref.drv_p->scene(sta), ref.drv_p->minMax(sta));
            ref.prev_arr = ref.drv_p->isClock(sta)
                               ? double(search->clkPathArrival(ref.drv_p))
                               : double(ref.drv_p->arrival());
            auto dc0 = arc_dcalc->gateDelay(
                nullptr, ref.drv_arc, ref.from_slew, base_c, nullptr, lpm,
                ref.drv_p->scene(sta), ref.drv_p->minMax(sta));
            if (std::isfinite(dc0.gateDelay())) {
                ref.orig_dcalc_base = double(dc0.gateDelay());
            }
            if (auto* gm = ref.drv_arc->gateModel(scene, sta::MinMax::max())) {
                float td = 0.0f, ts = 0.0f;
                gm->gateDelay(pvt, ref.from_slew, base_c, td, ts);
                if (std::isfinite(td)) {
                    ref.orig_table_base = double(td);
                    ref.has_table_base = true;
                }
            }
            ref.valid = true;
        }
    }

    struct DrvrTiming {
        double corr_r = 0.0;
        double corr_f = 0.0;
        double slew_r = 0.0;
        double slew_f = 0.0;
        double max_delay = 0.0;
        double max_slew = 0.0;
        bool valid = false;
    };
    const auto evalDrvrCand = [&](const RootDrvrCand& rc,
                                  double load_cap) -> DrvrTiming {
        DrvrTiming res;
        sta::LoadPinIndexMap load_pin_index_map(network);
        const float eff_c = static_cast<float>(std::max(0.0, load_cap));
        for (int rfi = 0; rfi < 2; ++rfi) {
            const auto& ref = drv_refs[rfi];
            if (!ref.arr_p || !ref.valid) {
                continue;
            }
            if (!ref.drv_p || !ref.drv_arc) {
                res.valid = true;
                continue;
            }
            double gd = 0.0;
            double ds = 0.0;
            if (rc.is_original) {
                auto dcalc = arc_dcalc->gateDelay(
                    nullptr, ref.drv_arc, ref.from_slew, eff_c, nullptr,
                    load_pin_index_map, ref.drv_p->scene(sta),
                    ref.drv_p->minMax(sta));
                gd = double(dcalc.gateDelay());
                ds = double(dcalc.drvrSlew());
                if (!std::isfinite(gd) || !std::isfinite(ds)) {
                    return {};
                }
            } else {
                const sta::TimingArc* matched_arc = nullptr;
                const std::string& fname = ref.drv_arc->from()->name();
                const std::string& tname = ref.drv_arc->to()->name();
                for (auto* set : rc.cell->timingArcSets()) {
                    if (!set->from() || !set->to() ||
                        set->from()->name() != fname ||
                        set->to()->name() != tname) {
                        continue;
                    }
                    for (auto* a : set->arcs()) {
                        if (a->fromEdge() == ref.drv_arc->fromEdge() &&
                            a->toEdge() == ref.drv_arc->toEdge()) {
                            matched_arc = a;
                            break;
                        }
                    }
                    if (matched_arc) {
                        break;
                    }
                }
                if (!matched_arc) {
                    return {};
                }
                auto* gm = matched_arc->gateModel(scene, sta::MinMax::max());
                if (!gm) {
                    return {};
                }
                float td = 0.0f, ts = 0.0f;
                gm->gateDelay(pvt, ref.from_slew, eff_c, td, ts);
                if (!std::isfinite(td) || !std::isfinite(ts)) {
                    return {};
                }
                gd = ref.has_table_base
                         ? (ref.orig_dcalc_base +
                            (double(td) - ref.orig_table_base))
                         : double(td);
                ds = double(ts);
            }
            const double corr =
                double(ref.arr_p->arrival()) -
                (ref.prev_arr + gd + rc.upstream_delay_pen);
            if (rfi == sta::RiseFall::riseIndex()) {
                res.corr_r = corr;
                res.slew_r = ds;
            } else {
                res.corr_f = corr;
                res.slew_f = ds;
            }
            res.max_delay = std::max(res.max_delay, gd);
            res.max_slew = std::max(res.max_slew, ds);
            res.valid = true;
        }
        return res;
    };

    const double eff_drvr_max_slew =
        std::isfinite(state.slew_limit) && state.slew_limit > 0.0f
            ? double(state.slew_limit) * 0.98
            : double(kInf);

    struct VgPlanNode {
        enum class Kind : uint8_t { Load, Junction, Buffer } kind = Kind::Load;
        odb::dbObject* load_term = nullptr;
        odb::dbMaster* buf_master = nullptr;
        int bx = 0, by = 0;
        std::shared_ptr<const VgPlanNode> left;
        std::shared_ptr<const VgPlanNode> right;
    };
    struct VgOpt {
        double cap = 0.0;
        double act_r = double(kInf);
        double act_f = double(kInf);
        double real_r = double(kInf);
        double real_f = double(kInf);
        // Shielded required slacks unlocked once a repeater isolates unbuffered
        // leaves in this subtree (credits 1-hop downstream slew recovery once!).
        double sh_act_r = double(kInf);
        double sh_act_f = double(kInf);
        double sh_real_r = double(kInf);
        double sh_real_f = double(kInf);
        double max_load_slew = double(kInf);
        double area = 0.0;
        double leakage = 0.0;
        uint8_t bufs = 0;
        uint8_t depth = 0;
        uint8_t sub_rep_depth = 0;
        bool can_buffer = true;
        bool has_direct_crit_leaf = false;
        std::shared_ptr<const VgPlanNode> plan;

        double minAct() const { return std::min(act_r, act_f); }
        double minShAct() const { return std::min(sh_act_r, sh_act_f); }
    };

    const auto pruneOpts = [](std::vector<VgOpt>& opts) {
        if (opts.size() <= 1) {
            return;
        }
        std::optional<VgOpt> unbuf_opt;
        for (const auto& o : opts) {
            if (o.bufs == 0) {
                if (!unbuf_opt || o.minAct() > unbuf_opt->minAct()) {
                    unbuf_opt = o;
                }
            }
        }
        std::sort(opts.begin(), opts.end(), [](const VgOpt& a, const VgOpt& b) {
            if (a.cap != b.cap) {
                return a.cap < b.cap;
            }
            const double ma = a.minAct(), mb = b.minAct();
            if (ma != mb) {
                return ma > mb;
            }
            return a.area < b.area;
        });
        std::vector<VgOpt> frontier;
        frontier.reserve(std::min<size_t>(opts.size(), 48));
        double best_act = -double(kInf);
        double best_sh_act = -double(kInf);
        bool have_unbuf = false;
        for (auto& o : opts) {
            const double ma = o.minAct();
            const double msa = o.minShAct();
            if (ma > best_act + 1e-16 || msa > best_sh_act + 1e-16) {
                best_act = std::max(best_act, ma);
                best_sh_act = std::max(best_sh_act, msa);
                if (o.bufs == 0) {
                    have_unbuf = true;
                }
                frontier.push_back(std::move(o));
            }
        }
        if (frontier.size() > 38) {
            std::vector<VgOpt> thin;
            thin.reserve(39);
            thin.push_back(frontier.front());
            for (size_t k = 1; k < 37; ++k) {
                thin.push_back(frontier[(k * (frontier.size() - 1)) / 37]);
            }
            thin.push_back(frontier.back());
            frontier = std::move(thin);
            have_unbuf = std::any_of(frontier.begin(), frontier.end(),
                                     [](const VgOpt& o) { return o.bufs == 0; });
        }
        if (unbuf_opt && !have_unbuf) {
            frontier.push_back(std::move(*unbuf_opt));
        }
        opts.swap(frontier);
    };

    const unsigned max_dp_depth = 5u;
    const auto addBufferTrials = [&](std::vector<VgOpt>& opts, int raw_x,
                                     int raw_y) {
        int bx = raw_x, by = raw_y;
        // Dual-state density gate: if local pocket > max_local_dens or blocked,
        // skip buffer insertion here while preserving wire-only states in opts!
        if (!queryBufferSiteOk(raw_x, raw_y, bx, by)) {
            return;
        }
        const size_t n_orig = opts.size();
        opts.reserve(n_orig * (1u + bufs.size()));
        for (size_t i = 0; i < n_orig; ++i) {
            const VgOpt o = opts[i];
            if (!o.can_buffer || o.bufs >= max_buffers_per_net ||
                o.depth >= max_dp_depth) {
                continue;
            }
            const unsigned d_eff =
                up_rep_stages + unsigned(o.sub_rep_depth) + 1u;
            const unsigned free_serial_hops =
                (avg_chip_util > 0.755) ? 1u : 2u;
            const double chain_pen =
                (!state.violating() && d_eff > free_serial_hops)
                    ? (0.040 * chain_util_mult * d_fo4 *
                       std::pow(double(d_eff - free_serial_hops), 1.35))
                    : 0.0;
            for (const auto& b : bufs) {
                const double min_load_c =
                    double(scale.minBufferLoadCap(float(b.in_cap), 1.15f));
                if (o.cap < min_load_c) {
                    continue;
                }
                // Distributed wire-degraded load-slew feasibility check:
                if (std::isfinite(o.max_load_slew)) {
                    const double allowed_slew = std::max(
                        0.88 * o.max_load_slew, 1.15 * orig_drvr_slew);
                    if (b.drive_res * o.cap > allowed_slew) {
                        continue;
                    }
                }
                double dr = 0.0, df = 0.0, bslew = 0.0;
                if (!evalBufRf(b, o.cap, dr, df, bslew)) {
                    continue;
                }
                VgOpt bo;
                bo.cap = b.in_cap;
                bo.act_r = o.sh_act_r < 0.5 * double(kInf)
                               ? (o.sh_act_r - dr - chain_pen)
                               : o.sh_act_r;
                bo.act_f = o.sh_act_f < 0.5 * double(kInf)
                               ? (o.sh_act_f - df - chain_pen)
                               : o.sh_act_f;
                bo.real_r = o.sh_real_r < 0.5 * double(kInf)
                                ? (o.sh_real_r - dr)
                                : o.sh_real_r;
                bo.real_f = o.sh_real_f < 0.5 * double(kInf)
                                ? (o.sh_real_f - df)
                                : o.sh_real_f;
                // Shielded slew recovery is now realized; prevent double-counting.
                bo.sh_act_r = bo.act_r;
                bo.sh_act_f = bo.act_f;
                bo.sh_real_r = bo.real_r;
                bo.sh_real_f = bo.real_f;
                bo.max_load_slew =
                    resizer->maxInputSlew(b.model->input, scene);
                if (!std::isfinite(bo.max_load_slew) ||
                    bo.max_load_slew <= 0.0) {
                    bo.max_load_slew = double(state.slew_limit);
                }
                bo.area = o.area + b.area;
                bo.leakage = o.leakage + b.leakage;
                bo.bufs = uint8_t(o.bufs + 1);
                bo.depth = uint8_t(o.depth + 1);
                bo.sub_rep_depth = uint8_t(o.sub_rep_depth + 1);
                bo.can_buffer = true;
                bo.has_direct_crit_leaf = false;
                auto pnode = std::make_shared<VgPlanNode>();
                pnode->kind = VgPlanNode::Kind::Buffer;
                pnode->buf_master = b.model->master;
                pnode->bx = bx;
                pnode->by = by;
                pnode->left = o.plan;
                bo.plan = std::move(pnode);
                opts.push_back(std::move(bo));
            }
        }
    };

    const int wire_step_dbu = scale.wireStepDbu(sig_wire_r, sig_wire_c, 0.18);

    std::function<std::vector<VgOpt>(const rsz::BufferedNetPtr&)> runDp;
    runDp = [&](const rsz::BufferedNetPtr& node) -> std::vector<VgOpt> {
        if (!node) {
            return {};
        }
        switch (node->type()) {
        case rsz::BufferedNetType::load: {
            const auto it = leaf_map.find(node->loadPin());
            if (it == leaf_map.end()) {
                return {};
            }
            const auto& lt = it->second;
            auto pnode = std::make_shared<VgPlanNode>();
            pnode->kind = VgPlanNode::Kind::Load;
            pnode->load_term = lt.term;
            VgOpt o;
            o.cap = double(node->cap());
            o.act_r = lt.act_r;
            o.act_f = lt.act_f;
            o.real_r = lt.real_r;
            o.real_f = lt.real_f;
            o.sh_act_r = lt.act_r < 0.5 * double(kInf)
                             ? (lt.act_r + lt.buf_bonus_r)
                             : lt.act_r;
            o.sh_act_f = lt.act_f < 0.5 * double(kInf)
                             ? (lt.act_f + lt.buf_bonus_f)
                             : lt.act_f;
            o.sh_real_r = lt.real_r < 0.5 * double(kInf)
                              ? (lt.real_r + lt.buf_bonus_r)
                              : lt.real_r;
            o.sh_real_f = lt.real_f < 0.5 * double(kInf)
                              ? (lt.real_f + lt.buf_bonus_f)
                              : lt.real_f;
            o.max_load_slew = lt.max_in_slew;
            o.bufs = 0;
            o.depth = 0;
            o.sub_rep_depth = lt.down_rep_stages;
            o.can_buffer = lt.can_buffer;
            o.has_direct_crit_leaf = lt.is_crit;
            o.plan = std::move(pnode);
            return {std::move(o)};
        }
        case rsz::BufferedNetType::via: {
            auto opts = runDp(node->ref());
            if (opts.empty()) {
                return opts;
            }
            const double via_r = node->viaResistance(scene, resizer, ep);
            if (std::isfinite(via_r) && via_r > 0.0) {
                for (auto& o : opts) {
                    const double vd = via_r * o.cap;
                    if (o.act_r < 0.5 * double(kInf)) {
                        o.act_r -= vd;
                    }
                    if (o.act_f < 0.5 * double(kInf)) {
                        o.act_f -= vd;
                    }
                    if (o.real_r < 0.5 * double(kInf)) {
                        o.real_r -= vd;
                    }
                    if (o.real_f < 0.5 * double(kInf)) {
                        o.real_f -= vd;
                    }
                    if (o.sh_act_r < 0.5 * double(kInf)) {
                        o.sh_act_r -= vd;
                    }
                    if (o.sh_act_f < 0.5 * double(kInf)) {
                        o.sh_act_f -= vd;
                    }
                    if (o.sh_real_r < 0.5 * double(kInf)) {
                        o.sh_real_r -= vd;
                    }
                    if (o.sh_real_f < 0.5 * double(kInf)) {
                        o.sh_real_f -= vd;
                    }
                    if (std::isfinite(o.max_load_slew)) {
                        o.max_load_slew -= vd * kSlewShapeFactor;
                    }
                }
            }
            return opts;
        }
        case rsz::BufferedNetType::wire: {
            auto child_opts = runDp(node->ref());
            if (child_opts.empty()) {
                return child_opts;
            }
            double wire_res = 0.0, wire_cap = 0.0;
            node->wireRC(scene, resizer, ep, wire_res, wire_cap);
            const int len_dbu = node->length();
            const odb::Point p0 = node->ref()->location();
            const odb::Point p1 = node->location();
            auto opts = child_opts;
            const int steps =
                (len_dbu > wire_step_dbu)
                    ? std::min(8, (len_dbu + wire_step_dbu - 1) / wire_step_dbu)
                    : 1;
            const double seg_len_m =
                resizer->dbuToMeters(double(len_dbu) / double(steps));
            const double seg_r = seg_len_m * wire_res;
            const double seg_c = seg_len_m * wire_cap;
            for (int s = 1; s <= steps; ++s) {
                for (auto& o : opts) {
                    const double wd = seg_r * (o.cap + 0.5 * seg_c);
                    o.cap += seg_c;
                    if (o.act_r < 0.5 * double(kInf)) {
                        o.act_r -= wd;
                    }
                    if (o.act_f < 0.5 * double(kInf)) {
                        o.act_f -= wd;
                    }
                    if (o.real_r < 0.5 * double(kInf)) {
                        o.real_r -= wd;
                    }
                    if (o.real_f < 0.5 * double(kInf)) {
                        o.real_f -= wd;
                    }
                    if (o.sh_act_r < 0.5 * double(kInf)) {
                        o.sh_act_r -= wd;
                    }
                    if (o.sh_act_f < 0.5 * double(kInf)) {
                        o.sh_act_f -= wd;
                    }
                    if (o.sh_real_r < 0.5 * double(kInf)) {
                        o.sh_real_r -= wd;
                    }
                    if (o.sh_real_f < 0.5 * double(kInf)) {
                        o.sh_real_f -= wd;
                    }
                    if (std::isfinite(o.max_load_slew)) {
                        o.max_load_slew -= wd * kSlewShapeFactor;
                    }
                }
                const int px = p0.x() + ((p1.x() - p0.x()) * s) / steps;
                const int py = p0.y() + ((p1.y() - p0.y()) * s) / steps;
                addBufferTrials(opts, px, py);
                pruneOpts(opts);
            }

            // Asymptotic R-envelope long-wire repeater stepping (for cross-chip
            // wires longer than 2 * wire_step_dbu):
            if (len_dbu > 2 * wire_step_dbu && wire_cap > 0.0) {
                for (const auto& b : bufs) {
                    if (b.asymp_spacing_m <= 0.0 ||
                        b.asymp_delay_per_f <= 0.0) {
                        continue;
                    }
                    const double target_load =
                        b.in_cap + b.asymp_spacing_m * wire_cap;
                    int best_ci = -1;
                    double best_app = -double(kInf);
                    for (size_t ci = 0; ci < child_opts.size(); ++ci) {
                        const auto& co = child_opts[ci];
                        if (!co.can_buffer || co.cap >= target_load ||
                            co.bufs >= max_buffers_per_net) {
                            continue;
                        }
                        const double app =
                            co.minShAct() - b.asymp_delay_per_f * co.cap;
                        if (app > best_app) {
                            best_app = app;
                            best_ci = static_cast<int>(ci);
                        }
                    }
                    if (best_ci < 0) {
                        continue;
                    }
                    VgOpt head = child_opts[best_ci];
                    int cur_x = p0.x(), cur_y = p0.y();
                    bool inserted_any = false;
                    while (head.bufs < max_buffers_per_net &&
                           head.depth < max_dp_depth) {
                        const int rem_wl =
                            std::abs(p1.x() - cur_x) + std::abs(p1.y() - cur_y);
                        const int step_wl = resizer->metersToDbu(
                            std::max(0.0, (target_load - head.cap) / wire_cap));
                        if (step_wl <= 0 || step_wl >= rem_wl) {
                            break;
                        }
                        const double ratio =
                            double(std::abs(p1.x() - cur_x)) /
                            double(std::max(1, rem_wl));
                        const int dx_s =
                            std::min(int(ratio * step_wl), step_wl);
                        const int dy_s = step_wl - dx_s;
                        const int nx =
                            cur_x + (p1.x() >= cur_x ? dx_s : -dx_s);
                        const int ny =
                            cur_y + (p1.y() >= cur_y ? dy_s : -dy_s);
                        const double sm = resizer->dbuToMeters(step_wl);
                        const double sr_w = sm * wire_res;
                        const double sc_w = sm * wire_cap;
                        const double wd = sr_w * (head.cap + 0.5 * sc_w);
                        head.cap += sc_w;
                        if (head.act_r < 0.5 * double(kInf)) {
                            head.act_r -= wd;
                        }
                        if (head.act_f < 0.5 * double(kInf)) {
                            head.act_f -= wd;
                        }
                        if (head.real_r < 0.5 * double(kInf)) {
                            head.real_r -= wd;
                        }
                        if (head.real_f < 0.5 * double(kInf)) {
                            head.real_f -= wd;
                        }
                        if (head.sh_act_r < 0.5 * double(kInf)) {
                            head.sh_act_r -= wd;
                        }
                        if (head.sh_act_f < 0.5 * double(kInf)) {
                            head.sh_act_f -= wd;
                        }
                        if (head.sh_real_r < 0.5 * double(kInf)) {
                            head.sh_real_r -= wd;
                        }
                        if (head.sh_real_f < 0.5 * double(kInf)) {
                            head.sh_real_f -= wd;
                        }
                        cur_x = nx;
                        cur_y = ny;

                        int sbx = nx, sby = ny;
                        if (!queryBufferSiteOk(nx, ny, sbx, sby)) {
                            // Wire passes through dense bin without buffering!
                            continue;
                        }
                        double dr = 0.0, df = 0.0, bslew = 0.0;
                        if (!evalBufRf(b, head.cap, dr, df, bslew)) {
                            inserted_any = false;
                            break;
                        }
                        auto pnode = std::make_shared<VgPlanNode>();
                        pnode->kind = VgPlanNode::Kind::Buffer;
                        pnode->buf_master = b.model->master;
                        pnode->bx = sbx;
                        pnode->by = sby;
                        pnode->left = head.plan;
                        head.cap = b.in_cap;
                        head.act_r = head.sh_act_r - dr;
                        head.act_f = head.sh_act_f - df;
                        head.real_r = head.sh_real_r - dr;
                        head.real_f = head.sh_real_f - df;
                        head.sh_act_r = head.act_r;
                        head.sh_act_f = head.act_f;
                        head.sh_real_r = head.real_r;
                        head.sh_real_f = head.real_f;
                        head.max_load_slew =
                            resizer->maxInputSlew(b.model->input, scene);
                        head.area += b.area;
                        head.leakage += b.leakage;
                        head.bufs = uint8_t(head.bufs + 1);
                        head.depth = uint8_t(head.depth + 1);
                        head.has_direct_crit_leaf = false;
                        head.plan = std::move(pnode);
                        inserted_any = true;
                    }
                    if (inserted_any) {
                        const int rem_wl =
                            std::abs(p1.x() - cur_x) + std::abs(p1.y() - cur_y);
                        if (rem_wl > 0) {
                            const double sm = resizer->dbuToMeters(rem_wl);
                            const double sr_w = sm * wire_res;
                            const double sc_w = sm * wire_cap;
                            const double wd = sr_w * (head.cap + 0.5 * sc_w);
                            head.cap += sc_w;
                            head.act_r -= wd;
                            head.act_f -= wd;
                            head.real_r -= wd;
                            head.real_f -= wd;
                            head.sh_act_r = head.act_r;
                            head.sh_act_f = head.act_f;
                            head.sh_real_r = head.real_r;
                            head.sh_real_f = head.real_f;
                        }
                        opts.push_back(std::move(head));
                    }
                }
                pruneOpts(opts);
            }
            return opts;
        }
        case rsz::BufferedNetType::junction: {
            auto L = runDp(node->ref());
            auto R = runDp(node->ref2());
            if (L.empty() || R.empty()) {
                return {};
            }
            // Median junction anchor across (node, left_child, right_child):
            auto mid3 = [](int a, int b, int c) {
                if (b < a) {
                    std::swap(a, b);
                }
                return c > b ? b : (c > a ? c : a);
            };
            const int jx = mid3(node->location().x(),
                                node->ref()->location().x(),
                                node->ref2()->location().x());
            const int jy = mid3(node->location().y(),
                                node->ref()->location().y(),
                                node->ref2()->location().y());
            addBufferTrials(L, jx, jy);
            pruneOpts(L);
            addBufferTrials(R, jx, jy);
            pruneOpts(R);

            std::vector<VgOpt> merged;
            auto emitPair = [&](const VgOpt& l, const VgOpt& r) {
                if (unsigned(l.bufs) + unsigned(r.bufs) > max_buffers_per_net) {
                    return;
                }
                VgOpt m;
                m.cap = l.cap + r.cap;
                m.act_r = std::min(l.act_r, r.act_r);
                m.act_f = std::min(l.act_f, r.act_f);
                m.real_r = std::min(l.real_r, r.real_r);
                m.real_f = std::min(l.real_f, r.real_f);
                m.sh_act_r = std::min(l.sh_act_r, r.sh_act_r);
                m.sh_act_f = std::min(l.sh_act_f, r.sh_act_f);
                m.sh_real_r = std::min(l.sh_real_r, r.sh_real_r);
                m.sh_real_f = std::min(l.sh_real_f, r.sh_real_f);
                m.max_load_slew = std::min(l.max_load_slew, r.max_load_slew);
                m.area = l.area + r.area;
                m.leakage = l.leakage + r.leakage;
                m.bufs = uint8_t(l.bufs + r.bufs);
                m.depth = std::max(l.depth, r.depth);
                m.sub_rep_depth = std::max(l.sub_rep_depth, r.sub_rep_depth);
                m.can_buffer = l.can_buffer && r.can_buffer;
                m.has_direct_crit_leaf =
                    l.has_direct_crit_leaf || r.has_direct_crit_leaf;
                auto pnode = std::make_shared<VgPlanNode>();
                pnode->kind = VgPlanNode::Kind::Junction;
                pnode->left = l.plan;
                pnode->right = r.plan;
                m.plan = std::move(pnode);
                merged.push_back(std::move(m));
            };

            if (L.size() * R.size() <= 484) {
                merged.reserve(L.size() * R.size());
                for (const auto& l : L) {
                    for (const auto& r : R) {
                        emitPair(l, r);
                    }
                }
            } else {
                auto byQ = [](const VgOpt& a, const VgOpt& b) {
                    return a.minAct() > b.minAct();
                };
                std::sort(L.begin(), L.end(), byQ);
                std::sort(R.begin(), R.end(), byQ);
                size_t ia = 0, ib = 0;
                while (ia < L.size() && ib < R.size()) {
                    emitPair(L[ia], R[ib]);
                    if (ia + 1 == L.size() && ib + 1 == R.size()) {
                        break;
                    }
                    const bool step_a =
                        (ib + 1 == R.size()) ||
                        (ia + 1 < L.size() &&
                         L[ia].minAct() > R[ib].minAct());
                    if (step_a) {
                        ++ia;
                    } else {
                        ++ib;
                    }
                }
                for (const auto& l : L) {
                    if (l.bufs == 0) {
                        for (const auto& r : R) {
                            if (r.bufs == 0) {
                                emitPair(l, r);
                            }
                        }
                    }
                }
            }
            pruneOpts(merged);
            return merged;
        }
        case rsz::BufferedNetType::buffer:
            return runDp(node->ref());
        }
        return {};
    };

    struct Decoded {
        std::vector<odb::dbObject*> loads;
        std::vector<size_t> children;
    };
    std::function<Decoded(const std::shared_ptr<const VgPlanNode>&,
                          BufferTreePlan&)>
        decodePlan;
    decodePlan = [&](const std::shared_ptr<const VgPlanNode>& n,
                     BufferTreePlan& plan) -> Decoded {
        if (!n) {
            return {};
        }
        if (n->kind == VgPlanNode::Kind::Load) {
            return {{n->load_term}, {}};
        }
        if (n->kind == VgPlanNode::Kind::Junction) {
            auto l = decodePlan(n->left, plan);
            auto r = decodePlan(n->right, plan);
            l.loads.insert(l.loads.end(), r.loads.begin(), r.loads.end());
            l.children.insert(l.children.end(), r.children.begin(),
                              r.children.end());
            return l;
        }
        auto sub = decodePlan(n->left, plan);
        BufferTreeNode bn;
        bn.master = n->buf_master;
        bn.location = {n->bx, n->by};
        bn.loads = std::move(sub.loads);
        bn.children = std::move(sub.children);
        plan.nodes.push_back(std::move(bn));
        return {{}, {plan.nodes.size() - 1}};
    };

    const bool gr_mode =
        (ep->getParasiticsSrc() == est::ParasiticsSrc::kGlobalRouting ||
         ep->getParasiticsSrc() == est::ParasiticsSrc::kDetailedRouting);
    rsz::BufferedNetPtr primary;
    try {
        primary = resizer->makeBufferedNet(drvr_sta, scene);
    } catch (...) {
        primary = nullptr;
    }

    std::optional<VgRebufferMove> best_move, single_move;
    const auto evalTree = [&](const char* tag,
                              const rsz::BufferedNetPtr& tree) {
        if (!tree) {
            return;
        }
        auto root_opts = runDp(tree);
        if (root_opts.empty()) {
            return;
        }
        addBufferTrials(root_opts, dx, dy);

        // Find exact unbuffered baseline on this tree using original driver:
        double base_act = -double(kInf);
        double base_cap = double(state.capacitance);
        double base_drvr_delay = 0.0;
        double base_drvr_slew = double(state.slew);
        bool have_base = false;
        for (const auto& o : root_opts) {
            if (o.bufs == 0) {
                const auto dt = evalDrvrCand(drvr_cands.front(), o.cap);
                if (!dt.valid) {
                    continue;
                }
                const double ar = o.act_r < 0.5 * double(kInf)
                                      ? (o.act_r + dt.corr_r)
                                      : double(kInf);
                const double af = o.act_f < 0.5 * double(kInf)
                                      ? (o.act_f + dt.corr_f)
                                      : double(kInf);
                base_act = std::min(ar, af);
                base_cap = o.cap;
                base_drvr_delay = dt.max_delay;
                base_drvr_slew = dt.max_slew;
                have_base = std::isfinite(base_act);
                break;
            }
        }
        if (!have_base) {
            return;
        }

        const double slew_lim = std::max(eff_drvr_max_slew, base_drvr_slew);
        const double min_req_gain = std::max(3.5 * noise, 0.065 * d_fo4);

        struct ScoredRoot {
            size_t opt_idx = 0;
            size_t drv_idx = 0;
            double act_slack = -double(kInf);
            double real_slack = -double(kInf);
            double total_area = 0.0;
            double total_leakage = 0.0;
        };
        std::vector<ScoredRoot> feasible;
        double best_act_slack = -double(kInf);

        for (size_t di = 0; di < drvr_cands.size(); ++di) {
            const auto& dc = drvr_cands[di];
            const double cap_lim =
                dc.is_original ? std::max(dc.max_cap, base_cap) : dc.max_cap;
            for (size_t i = 0; i < root_opts.size(); ++i) {
                const auto& o = root_opts[i];
                if (o.bufs == 0 || o.bufs > max_buffers_per_net) {
                    continue;
                }
                if (o.cap > cap_lim) {
                    continue;
                }
                const auto dt = evalDrvrCand(dc, o.cap);
                if (!dt.valid || dt.max_slew > slew_lim) {
                    continue;
                }
                // Direct critical leaf 1-hop slew-recovery bonus when off-
                // critical branches were buffered (SplitLoad) and root output
                // slew dropped substantially!
                double dir_bonus_r = 0.0;
                double dir_bonus_f = 0.0;
                if (o.has_direct_crit_leaf) {
                    for (int rfi = 0; rfi < 2; ++rfi) {
                        const auto& cs = crit_direct_sink[rfi];
                        const double new_ds = (rfi == 0) ? dt.slew_r : dt.slew_f;
                        if (cs.arc && new_ds > 0.0) {
                            const float new_rx = static_cast<float>(
                                new_ds * cs.slew_ratio);
                            if (double(new_rx) + 0.15 * slew_typ <
                                cs.orig_rx_slew) {
                                double d_new = 0.0;
                                if (evalSinkArcDelay(cs.arc, new_rx, cs.out_cap,
                                                     d_new) &&
                                    cs.orig_delay > d_new) {
                                    const double db =
                                        0.80 *
                                        std::min(cs.orig_delay - d_new,
                                                 3.0 * d_fo4);
                                    if (rfi == 0) {
                                        dir_bonus_r = db;
                                    } else {
                                        dir_bonus_f = db;
                                    }
                                }
                            }
                        }
                    }
                }
                const double ar = o.act_r < 0.5 * double(kInf)
                                      ? (o.act_r + dt.corr_r + dir_bonus_r)
                                      : double(kInf);
                const double af = o.act_f < 0.5 * double(kInf)
                                      ? (o.act_f + dt.corr_f + dir_bonus_f)
                                      : double(kInf);
                const double rr = o.real_r < 0.5 * double(kInf)
                                      ? (o.real_r + dt.corr_r + dir_bonus_r)
                                      : double(kInf);
                const double rf = o.real_f < 0.5 * double(kInf)
                                      ? (o.real_f + dt.corr_f + dir_bonus_f)
                                      : double(kInf);
                const double act_s = std::min(ar, af);
                const double real_s = std::min(rr, rf);
                if (!std::isfinite(act_s) || !std::isfinite(real_s)) {
                    continue;
                }
                if (std::isfinite(wns_guard_floor) &&
                    real_s < double(wns_guard_floor)) {
                    continue;
                }
                if (act_s <= base_act + min_req_gain) {
                    continue;
                }
                best_act_slack = std::max(best_act_slack, act_s);
                feasible.push_back({i, di, act_s, real_s,
                                    o.area + dc.added_area,
                                    o.leakage + dc.added_leakage});
            }
        }
        if (feasible.empty() || best_act_slack < base_act + min_req_gain) {
            return;
        }

        // Area-aware 95%/relaxation selection: pick lowest total physical area
        // within a small fraction of peak slack gain:
        const double max_gain = best_act_slack - base_act;
        const double relax =
            std::max(2.5 * noise,
                     std::min(0.05 * max_gain,
                              0.025 * std::max(d_fo4, base_drvr_delay)));
        const double area_target =
            std::max(base_act + min_req_gain, best_act_slack - relax);
        const ScoredRoot* chosen = nullptr;
        for (const auto& sr : feasible) {
            if (sr.act_slack < area_target) {
                continue;
            }
            if (!chosen || sr.total_area < chosen->total_area - 1e-6 ||
                (std::abs(sr.total_area - chosen->total_area) <= 1e-6 &&
                 sr.act_slack > chosen->act_slack)) {
                chosen = &sr;
            }
        }
        if (!chosen) {
            return;
        }
        const auto decode = [&](const ScoredRoot& sr) -> std::optional<VgRebufferMove> {
            const auto& win = root_opts[sr.opt_idx];
            const auto& win_drv = drvr_cands[sr.drv_idx];
            BufferTreePlan bplan;
            bplan.net = state.net;
            decodePlan(win.plan, bplan);
            if (bplan.nodes.empty()) {
                return std::nullopt;
            }
            bool plan_ok = true;
            for (const auto& bn : bplan.nodes) {
                if (!bn.master || (bn.loads.empty() && bn.children.empty())) {
                    plan_ok = false;
                    break;
                }
            }
            if (!plan_ok) {
                return std::nullopt;
            }
            if (!win_drv.is_original && win_drv.master != orig_drvr_master) {
                bplan.driver_replacement = CellReplacement{drvr_inst, win_drv.master};
            }

            std::ostringstream key;
            key << "vgrebuf:" << state.net->getId() << ":" << tag << ":b"
                << bplan.nodes.size() << ":" << bplan.nodes.back().master->getName();
            if (bplan.driver_replacement) {
                key << ":d" << win_drv.master->getName();
            }
            if (keep_single_buffer) {
                for (const auto& node : bplan.nodes) {
                    key << '/' << node.master->getName() << '@' << node.location.x
                        << ',' << node.location.y;
                    std::vector<std::pair<int, unsigned>> loads;
                    for (auto* load : node.loads)
                        loads.emplace_back(int(load->getObjectType()), load->getId());
                    std::sort(loads.begin(), loads.end());
                    for (auto [type, id] : loads)
                        key << ':' << type << '.' << id;
                    for (auto child : node.children)
                        key << '>' << child;
                }
            }
            VgRebufferMove mv;
            mv.plan = std::move(bplan);
            mv.action_key = key.str();
            mv.active_slack_gain = sr.act_slack - base_act;
            mv.real_after_min_slack = sr.real_slack;
            mv.added_area = sr.total_area;
            mv.added_leakage = sr.total_leakage;
            mv.buffer_count = static_cast<unsigned>(mv.plan.nodes.size());
            mv.has_driver_resize = mv.plan.driver_replacement.has_value();
            mv.upstream_cap_deltas = win_drv.upstream_cap_deltas;
            return mv;
        };
        best_move = decode(*chosen);
        if (keep_single_buffer && best_move &&
            (best_move->has_driver_resize || best_move->buffer_count != 1)) {
            const ScoredRoot* single = nullptr;
            for (const auto& sr : feasible) {
                if (drvr_cands[sr.drv_idx].is_original &&
                    root_opts[sr.opt_idx].bufs == 1 &&
                    (!single || sr.act_slack > single->act_slack))
                    single = &sr;
            }
            if (single)
                single_move = decode(*single);
        }
    };

    if (primary) {
        evalTree(gr_mode ? "gr" : "st", primary);
    }
    if (!best_move && (gr_mode || !primary)) {
        rsz::BufferedNetPtr st_tree;
        try {
            st_tree = resizer->makeBufferedNetSteiner(drvr_sta, scene);
        } catch (...) {
            st_tree = nullptr;
        }
        if (st_tree) {
            evalTree("st", st_tree);
        }
    }
    if (best_move) {
        out.push_back(std::move(*best_move));
        if (single_move)
            out.push_back(std::move(*single_move));
    }
    return out;
}

odb::dbInst* applyCloneGate(sta::dbSta* sta, const CloneGatePlan& plan,
                            const std::string& clone_name,
                            const std::string& net_name) {
    if (!sta || !plan.orig_inst || !plan.orig_net || !plan.clone_master ||
        plan.moved_loads.empty() || plan.orig_inst->isFixed() ||
        plan.orig_inst->isDoNotTouch() || hasHierarchicalPins(plan.orig_inst)) {
        return nullptr;
    }
    for (auto* ld : plan.moved_loads) {
        if (!ld || ld->getNet() != plan.orig_net || ld->getModNet() != nullptr) {
            return nullptr;
        }
    }
    auto* block = plan.orig_inst->getBlock();
    auto* db_net = sta->getDbNetwork();
    sta::Instance* parent = db_net->topInstance();

    if (plan.orig_master && plan.orig_master != plan.orig_inst->getMaster()) {
        if (!replaceCell({plan.orig_inst, plan.orig_master})) {
            return nullptr;
        }
    }

    // Create new clone instance and output net via OpenSTA/dbNetwork so STA
    // graph vertices are created and journaled cleanly inside EcoTransaction.
    // Always uniquify names against block so repeated sizer passes (e.g.
    // Sizer -> TDP -> Sizer) never collide with existing co_clone_* names and
    // trigger a null dereference inside sta::Sta::makeInstanceAfter().
    auto* clone_lib_cell =
        db_net->libertyCell(db_net->dbToSta(plan.clone_master));
    if (!clone_lib_cell) {
        return nullptr;
    }
    const std::string eff_clone_name = makeUniqueInstName(block, clone_name);
    const std::string eff_net_name = makeUniqueNetName(block, net_name);
    sta::Instance* clone_sta =
        sta->makeInstance(eff_clone_name.c_str(), clone_lib_cell, parent);
    if (!clone_sta) {
        return nullptr;
    }
    odb::dbInst* clone_db = db_net->staToDb(clone_sta);
    if (!clone_db) {
        return nullptr;
    }
    clone_db->setOrient(plan.orig_inst->getOrient());
    clone_db->setLocation(plan.clone_loc.x, plan.clone_loc.y);
    clone_db->setPlacementStatus(odb::dbPlacementStatus::PLACED);

    sta::Net* out_sta_net = sta->makeNet(eff_net_name.c_str(), parent);
    if (!out_sta_net) {
        return nullptr;
    }

    // Connect clone inputs to the exact same signal nets as orig_inst, and
    // connect clone's single signal output to out_sta_net:
    odb::dbITerm* orig_out = plan.orig_net->getFirstOutput();
    const char* out_mterm_name =
        orig_out ? orig_out->getMTerm()->getConstName() : nullptr;

    for (auto* orig_pin : plan.orig_inst->getITerms()) {
        if (orig_pin->getSigType().isSupply()) {
            continue;
        }
        const char* mname = orig_pin->getMTerm()->getConstName();
        auto* c_port = clone_lib_cell->findLibertyPort(mname);
        if (!c_port) {
            return nullptr;
        }
        if (orig_pin->getIoType() == odb::dbIoType::INPUT) {
            if (auto* in_net = orig_pin->getNet()) {
                sta->connectPin(clone_sta, c_port, db_net->dbToSta(in_net));
            }
        } else if (orig_pin->getIoType() == odb::dbIoType::OUTPUT &&
                   out_mterm_name && std::string_view(mname) == out_mterm_name) {
            sta->connectPin(clone_sta, c_port, out_sta_net);
        }
    }

    // Move selected loads from orig_net onto out_sta_net:
    for (auto* ld : plan.moved_loads) {
        sta::Pin* sp = db_net->dbToSta(ld);
        sta::Instance* l_inst = db_net->dbToSta(ld->getInst());
        sta::Port* l_port = db_net->port(sp);
        sta->disconnectPin(sp);
        sta->connectPin(l_inst, l_port, out_sta_net);
    }

    (void)block;
    return clone_db;
}

namespace {

// Conservative pre-GR Pass-1 high-fanout cloning (fo >= 8, or fo == 7 on
// compact <=3-input saturated gates): preserves clean pre-GR routing density
// across Pass-1 WideBand/TnsBand before authoritative mid-flow GR runs.
std::vector<CloneGateMove> probePreGrHighFanoutCloneMoves(
    DesignAnalysis& analysis, CellCandidates& cells, sta::dbSta* sta,
    const NetState& state,
    const std::unordered_map<odb::dbNet*, const NetState*>& net_to_state,
    const std::function<float(odb::dbObject*, float)>& active_load_slack,
    const RepairCommonOptions& common, float wns_guard_floor) {
    std::vector<CloneGateMove> out;
    if (!common.actions.buffer || !common.actions.resize || !state.driver ||
        state.loads.size() < 7 || state.loads.size() > 96 || !sta->graph() ||
        !state.net->getBTerms().empty()) {
        return out;
    }
    for (const auto& ld : state.loads) {
        if (ld.term->getObjectType() != odb::dbITermObj ||
            static_cast<odb::dbITerm*>(ld.term)->getModNet() != nullptr) {
            return out;
        }
    }
    auto* orig_inst = state.driver->getInst();
    if (!orig_inst || orig_inst->isFixed() || orig_inst->isDoNotTouch() ||
        analysis.resizeExcluded(orig_inst) || hasHierarchicalPins(orig_inst) ||
        analysis.protectedInputs(orig_inst, false)) {
        return out;
    }
    auto* network = sta->getDbNetwork();
    auto* sdc = sta->cmdMode()->sdc();
    if (sdc->isConstrained(network->dbToSta(orig_inst)) ||
        sdc->isConstrained(network->dbToSta(state.net))) {
        return out;
    }
    CellModel orig_mod = analysis.driverModel(state);
    if (!orig_mod.cell || !orig_mod.output || orig_mod.cell->hasSequentials() ||
        orig_mod.cell->isBuffer() || orig_mod.cell->isInverter() ||
        orig_mod.cell->isClockGate() || orig_mod.cell->isIsolationCell() ||
        orig_mod.cell->isLevelShifter() ||
        isDelayMasterName(orig_inst->getMaster()->getName())) {
        return out;
    }
    unsigned n_in = 0, n_out = 0;
    const char* crit_in_name = nullptr;
    float orig_in_slew = state.input_slew;
    float worst_in_slack = kInf;
    for (auto* pin : orig_inst->getITerms()) {
        if (pin->getSigType().isSupply()) {
            continue;
        }
        if (pin->getIoType() == odb::dbIoType::INPUT) {
            if (!pin->getNet() || pin->getNet()->isDoNotTouch()) {
                return out;
            }
            ++n_in;
            auto* sp = network->dbToSta(pin);
            const float islk = fastPinMaxSlack(sta, sp);
            if (std::isfinite(islk) && islk < worst_in_slack) {
                worst_in_slack = islk;
                crit_in_name = pin->getMTerm()->getConstName();
                orig_mod.input = network->libertyPort(sp);
                orig_in_slew = pinMaxSlew(sta, pin, state.input_slew);
            }
        } else if (pin->getIoType() == odb::dbIoType::OUTPUT) {
            ++n_out;
        } else {
            return out;
        }
    }
    if (n_in == 0 || n_in > 4 || n_out != 1) {
        return out;
    }

    const auto [before_d, before_s] =
        analysis.predictedTiming(orig_mod, state.capacitance, orig_in_slew);
    (void)before_s;
    if (!std::isfinite(before_d) || before_d < 35e-12f) {
        return out;
    }

    int ox = 0, oy = 0;
    orig_inst->getLocation(ox, oy);

    std::vector<float> real_s(state.loads.size()), act_s(state.loads.size()),
        elmore(state.loads.size());
    double before_act_min = kInf, pin_cap_sum = 0.0, tot_len = 0.0;
    for (size_t i = 0; i < state.loads.size(); ++i) {
        const auto& ld = state.loads[i];
        pin_cap_sum += ld.capacitance;
        tot_len += manhattanDist(ox, oy, ld.x, ld.y);
        auto* pin = network->dbToSta(ld.term);
        const float rs = fastPinMaxSlack(sta, pin);
        const float as = active_load_slack ? active_load_slack(ld.term, rs) : rs;
        real_s[i] = rs;
        act_s[i] = as;
        before_act_min = std::min(before_act_min, double(as));
        float wd = 0.0f;
        for (const auto* rf : {sta::RiseFall::rise(), sta::RiseFall::fall()}) {
            float d = 0.0f;
            bool ex = false;
            sta->findElmore(network->dbToSta(state.driver), pin, rf,
                            sta::MinMax::max(), d, ex);
            if (ex && std::isfinite(d)) {
                wd = std::max(wd, d);
            }
        }
        elmore[i] = wd;
    }
    if (!std::isfinite(before_act_min)) {
        return out;
    }

    const double c_per_len =
        tot_len > 0.0
            ? std::max(0.0, double(state.capacitance) - pin_cap_sum) / tot_len
            : 0.0;

    std::set<std::vector<size_t>> moved_sets;
    {
        std::vector<size_t> by_slack(state.loads.size());
        for (size_t i = 0; i < state.loads.size(); ++i) {
            by_slack[i] = i;
        }
        std::sort(by_slack.begin(), by_slack.end(),
                  [&](size_t a, size_t b) { return act_s[a] < act_s[b]; });
        if (by_slack.size() >= 2) {
            std::vector<size_t> rest(by_slack.begin() + 1, by_slack.end());
            std::sort(rest.begin(), rest.end());
            moved_sets.insert(std::move(rest));
        }
        if (by_slack.size() >= 4) {
            std::vector<size_t> half(by_slack.begin() + by_slack.size() / 2,
                                     by_slack.end());
            std::sort(half.begin(), half.end());
            moved_sets.insert(std::move(half));
        }
        for (bool axis_x : {true, false}) {
            auto sp = by_slack;
            std::sort(sp.begin(), sp.end(), [&](size_t a, size_t b) {
                return axis_x ? state.loads[a].x < state.loads[b].x
                              : state.loads[a].y < state.loads[b].y;
            });
            std::vector<size_t> h2(sp.begin() + sp.size() / 2, sp.end());
            std::sort(h2.begin(), h2.end());
            moved_sets.insert(std::move(h2));
        }
    }

    std::vector<const CellModel*> fam_models;
    double max_fam_area = orig_mod.area;
    if (const auto* fam =
            analysis.equivalentFamilyIndices(orig_inst->getMaster())) {
        int max_vt = analysis.vtRank(orig_mod.cell);
        for (size_t idx : *fam) {
            max_vt = std::max(max_vt,
                              analysis.vtRank(analysis.cellChoices()[idx].cell));
            max_fam_area =
                std::max(max_fam_area, analysis.cellChoices()[idx].area);
        }
        std::vector<const CellModel*> lvt_fam;
        for (size_t idx : *fam) {
            const auto& cm = analysis.cellChoices()[idx];
            if (!cm.master || !cm.cell ||
                isDelayMasterName(cm.master->getName()) ||
                !compatibleCellMasters(orig_inst->getMaster(), cm.master) ||
                !analysis.isCompatibleVtPair(orig_inst->getMaster(),
                                             cm.master)) {
                continue;
            }
            if (!analysis.hasVtGroups() || analysis.vtRank(cm.cell) == max_vt) {
                lvt_fam.push_back(&cm);
            }
        }
        std::sort(lvt_fam.begin(), lvt_fam.end(),
                  [](const CellModel* a, const CellModel* b) {
                      return a->area < b->area;
                  });
        const CellModel* half_cand = nullptr;
        const double target_a = 0.50 * orig_mod.area;
        double best_diff = kInf;
        for (const auto* cm : lvt_fam) {
            if (cm->area <= orig_mod.area * 1.02) {
                const double diff = std::abs(cm->area - target_a);
                if (diff < best_diff) {
                    best_diff = diff;
                    half_cand = cm;
                }
            }
        }
        if (half_cand) {
            fam_models.push_back(half_cand);
        }
    }
    if (state.loads.size() < 8 &&
        !(n_in <= 3 && orig_mod.area >= 0.55 * max_fam_area)) {
        return out;
    }
    fam_models.push_back(&orig_mod);
    {
        std::vector<const CellModel*> uniq;
        std::unordered_set<odb::dbMaster*> seen;
        for (const auto* m : fam_models) {
            if (m && m->master && seen.insert(m->master).second) {
                uniq.push_back(m);
            }
        }
        fam_models = std::move(uniq);
    }
    (void)cells;

    const char* out_mname = state.driver->getMTerm()->getConstName();
    const double wire_cap_total =
        std::max(0.0, double(state.capacitance) - pin_cap_sum);

    size_t p_idx = 0;
    for (const auto& moved : moved_sets) {
        ++p_idx;
        if (moved.empty() || moved.size() >= state.loads.size()) {
            continue;
        }
        std::vector<bool> is_moved(state.loads.size(), false);
        for (size_t i : moved) {
            is_moved[i] = true;
        }
        long long csx = 0, csy = 0;
        float moved_pin_c = 0.0f, kept_pin_c = 0.0f;
        double kept_len = 0.0;
        std::vector<odb::dbITerm*> moved_iterms;
        for (size_t i = 0; i < state.loads.size(); ++i) {
            if (is_moved[i]) {
                csx += state.loads[i].x;
                csy += state.loads[i].y;
                moved_pin_c += state.loads[i].capacitance;
                moved_iterms.push_back(
                    static_cast<odb::dbITerm*>(state.loads[i].term));
            } else {
                kept_pin_c += state.loads[i].capacitance;
                kept_len +=
                    manhattanDist(ox, oy, state.loads[i].x, state.loads[i].y);
            }
        }
        const int mean_x = int(csx / static_cast<long long>(moved.size()));
        const int mean_y = int(csy / static_cast<long long>(moved.size()));
        const int cx =
            int(std::llround(0.65 * double(ox) + 0.35 * double(mean_x)));
        const int cy =
            int(std::llround(0.65 * double(oy) + 0.35 * double(mean_y)));
        double moved_len = 0.0;
        for (size_t i : moved) {
            moved_len +=
                manhattanDist(cx, cy, state.loads[i].x, state.loads[i].y);
        }
        const double frac_kept = double(state.loads.size() - moved.size()) /
                                 double(state.loads.size());
        const double frac_moved =
            double(moved.size()) / double(state.loads.size());
        const float kept_cap =
            kept_pin_c +
            float(std::max(kept_len * c_per_len,
                           wire_cap_total * std::max(0.55, std::sqrt(frac_kept))));
        const float moved_cap =
            moved_pin_c +
            float(std::max(moved_len * c_per_len,
                           wire_cap_total * std::max(0.55, std::sqrt(frac_moved))));

        for (const CellModel* c_mod : fam_models) {
            CellModel clone_eval = *c_mod;
            clone_eval.input =
                crit_in_name ? c_mod->cell->findLibertyPort(crit_in_name)
                             : nullptr;
            clone_eval.output = c_mod->cell->findLibertyPort(out_mname);
            if (!clone_eval.output) {
                continue;
            }
            if (c_mod->max_cap > 0.0f && std::isfinite(c_mod->max_cap) &&
                moved_cap > c_mod->max_cap * 0.95f) {
                continue;
            }

            std::unordered_map<odb::dbNet*, float> up_caps;
            std::unordered_map<odb::dbNet*, float> up_elmore;
            bool ok = true;
            for (auto* pin : orig_inst->getITerms()) {
                if (pin->getIoType() != odb::dbIoType::INPUT ||
                    pin->getSigType().isSupply() || !pin->getNet()) {
                    continue;
                }
                const auto* cp =
                    c_mod->cell->findLibertyPort(pin->getMTerm()->getConstName());
                if (!cp) {
                    ok = false;
                    break;
                }
                auto* in_net = pin->getNet();
                up_caps[in_net] += cp->capacitance(sta::MinMax::max());
                const auto uit = net_to_state.find(in_net);
                if (uit != net_to_state.end() && uit->second &&
                    uit->second->driver) {
                    auto* d_sta = network->dbToSta(uit->second->driver);
                    auto* p_sta = network->dbToSta(pin);
                    for (const auto* rf :
                         {sta::RiseFall::rise(), sta::RiseFall::fall()}) {
                        float wd = 0.0f;
                        bool ex = false;
                        sta->findElmore(d_sta, p_sta, rf, sta::MinMax::max(),
                                        wd, ex);
                        if (ex && std::isfinite(wd)) {
                            up_elmore[in_net] = std::max(up_elmore[in_net], wd);
                        }
                    }
                }
            }
            if (!ok) {
                continue;
            }

            double max_up_dd = 0.0;
            float max_up_ds = 0.0f;
            bool upstream_sibling_viol = false;
            const double extra_wire_c =
                manhattanDist(ox, oy, cx, cy) * c_per_len * 0.45;
            for (const auto& [un, dc] : up_caps) {
                const auto uit = net_to_state.find(un);
                if (uit == net_to_state.end() || !uit->second ||
                    !uit->second->driver) {
                    continue;
                }
                const auto& ust = *uit->second;
                const auto umod = analysis.driverModel(ust);
                if (!umod.cell || !umod.output) {
                    continue;
                }
                const float tot_dc = dc + float(extra_wire_c);
                const auto [ud0, us0] = analysis.predictedTiming(
                    umod, ust.capacitance, ust.input_slew);
                const auto [ud1, us1] = analysis.predictedTiming(
                    umod, ust.capacitance + tot_dc, ust.input_slew);
                if (std::isfinite(ud0) && std::isfinite(ud1) &&
                    std::isfinite(us0) && std::isfinite(us1)) {
                    const float em =
                        up_elmore.contains(un) ? up_elmore[un] : 0.0f;
                    const float wire_dd =
                        (em > 0.0f && ust.capacitance > 0.0f)
                            ? (em * (tot_dc / ust.capacitance))
                            : 0.0f;
                    const double dd = double(ud1 - ud0) + double(wire_dd);
                    const float ds =
                        std::max(0.0f, us1 - us0) +
                        (wire_dd > 0.0f ? 1.39f * wire_dd : 0.0f);
                    max_up_dd = std::max(max_up_dd, dd);
                    max_up_ds = std::max(max_up_ds, ds);
                    if (ust.loads.size() >= 2u && dd > 1.0e-12) {
                        const float u_s = fastPinMaxSlack(
                            sta, network->dbToSta(ust.driver));
                        if (std::isfinite(u_s) &&
                            double(u_s) < before_act_min - 3e-12) {
                            upstream_sibling_viol = true;
                            break;
                        }
                    }
                }
            }
            if (upstream_sibling_viol) {
                continue;
            }

            const float new_in_slew = orig_in_slew + max_up_ds;
            const auto [d_kept, s_kept] =
                analysis.predictedTiming(orig_mod, kept_cap, new_in_slew);
            const auto [d_clone, s_clone] =
                analysis.predictedTiming(clone_eval, moved_cap, new_in_slew);
            (void)s_kept;
            (void)s_clone;
            if (!std::isfinite(d_kept) || !std::isfinite(d_clone)) {
                continue;
            }

            double after_act_min = kInf, after_real_min = kInf;
            for (size_t i = 0; i < state.loads.size(); ++i) {
                const double old_stage = double(before_d) + double(elmore[i]);
                double new_stage = 0.0;
                if (!is_moved[i]) {
                    const double scale =
                        state.capacitance > 0.0f
                            ? double(kept_cap / state.capacitance)
                            : 1.0;
                    new_stage =
                        double(d_kept) + double(elmore[i]) * scale + max_up_dd;
                } else {
                    const double orig_d_len = std::max(
                        1.0,
                        manhattanDist(ox, oy, state.loads[i].x, state.loads[i].y));
                    const double new_d_len =
                        manhattanDist(cx, cy, state.loads[i].x, state.loads[i].y);
                    const double scale =
                        state.capacitance > 0.0f
                            ? (new_d_len / orig_d_len) *
                                  double(moved_cap / state.capacitance)
                            : 1.0;
                    new_stage =
                        double(d_clone) + double(elmore[i]) * scale + max_up_dd;
                }
                const double g = old_stage - new_stage;
                after_act_min = std::min(after_act_min, double(act_s[i]) + g);
                after_real_min = std::min(after_real_min, double(real_s[i]) + g);
            }
            if (!std::isfinite(after_act_min) ||
                (std::isfinite(wns_guard_floor) &&
                 after_real_min < double(wns_guard_floor))) {
                continue;
            }
            const double gain = after_act_min - before_act_min;
            if (gain <= 8e-12) {
                continue;
            }

            CloneGateMove mv;
            mv.plan.orig_inst = orig_inst;
            mv.plan.orig_net = state.net;
            mv.plan.orig_master = orig_inst->getMaster();
            mv.plan.clone_master = c_mod->master;
            mv.plan.clone_loc = {cx, cy};
            mv.plan.moved_loads = moved_iterms;
            mv.action_key = "clone:" + std::to_string(orig_inst->getId()) +
                            ":p" + std::to_string(p_idx) + ":" +
                            c_mod->master->getName();
            mv.active_slack_gain = gain;
            mv.real_after_min_slack = after_real_min;
            mv.added_area = detail::area(c_mod->master);
            mv.added_leakage = DesignAnalysis::cellLeakage(c_mod->cell);
            for (const auto& [un, dc] : up_caps) {
                if (dc > 0.0f) {
                    mv.upstream_cap_deltas.emplace_back(un, dc);
                }
            }
            out.push_back(std::move(mv));
        }
    }
    return out;
}

} // namespace

std::vector<CloneGateMove> probeCloneGateMoves(
    DesignAnalysis& analysis, CellCandidates& cells, sta::dbSta* sta,
    const NetState& state,
    const std::unordered_map<odb::dbNet*, const NetState*>& net_to_state,
    const std::unordered_map<odb::dbInst*, const NetState*>& /*driven_by_inst*/,
    const std::function<float(odb::dbObject*, float)>& active_load_slack,
    const RepairCommonOptions& common, float wns_guard_floor,
    const IncrementalAbacus* abacus, bool post_gr_focus) {
    const bool high_chip_util =
        abacus && abacus->active() &&
        abacus->averageSubrowUtilization() > (post_gr_focus ? 0.76 : 0.715);
    if (!post_gr_focus && high_chip_util) {
        return probePreGrHighFanoutCloneMoves(analysis, cells, sta, state,
                                              net_to_state, active_load_slack,
                                              common, wns_guard_floor);
    }
    const size_t min_loads = post_gr_focus ? 2u : 7u;
    std::vector<CloneGateMove> out;
    if (!common.actions.buffer || !common.actions.resize || !state.driver ||
        state.loads.size() < min_loads || state.loads.size() > 96 ||
        !sta->graph() || state.net->isDoNotTouch() || state.net->isSpecial()) {
        return out;
    }
    // Allow nets that also drive primary output BTerms: BTerms stay on orig_net
    // while non-empty subsets of movable dbITerm loads can move onto clone_net.
    std::vector<size_t> movable_load_ids;
    movable_load_ids.reserve(state.loads.size());
    for (size_t i = 0; i < state.loads.size(); ++i) {
        const auto& ld = state.loads[i];
        if (ld.term->getObjectType() == odb::dbITermObj &&
            static_cast<odb::dbITerm*>(ld.term)->getModNet() == nullptr) {
            movable_load_ids.push_back(i);
        }
    }
    if (movable_load_ids.empty()) {
        return out;
    }

    auto* orig_inst = state.driver->getInst();
    if (!orig_inst || orig_inst->isFixed() || orig_inst->isDoNotTouch() ||
        analysis.resizeExcluded(orig_inst) || hasHierarchicalPins(orig_inst) ||
        analysis.protectedInputs(orig_inst, false)) {
        return out;
    }
    auto* network = sta->getDbNetwork();
    auto* sdc = sta->cmdMode()->sdc();
    if (sdc->isConstrained(network->dbToSta(orig_inst)) ||
        sdc->isConstrained(network->dbToSta(state.net))) {
        return out;
    }
    CellModel orig_mod = analysis.driverModel(state);
    if (!orig_mod.cell || !orig_mod.output || orig_mod.cell->hasSequentials() ||
        orig_mod.cell->isBuffer() || orig_mod.cell->isInverter() ||
        orig_mod.cell->isClockGate() || orig_mod.cell->isIsolationCell() ||
        orig_mod.cell->isLevelShifter() ||
        isDelayMasterName(orig_inst->getMaster()->getName())) {
        return out;
    }

    // Support up to 6 inputs so high-stack complex gates (AOI32, OAI32, OAO211,
    // AOI221, AOI222, MUX4 — which have the highest k_drv and lowest max_cap!)
    // can be cloned when overloaded.
    unsigned n_in = 0, n_out = 0;
    const char* crit_in_name = nullptr;
    float orig_in_slew = state.input_slew;
    float worst_in_slack = kInf;
    for (auto* pin : orig_inst->getITerms()) {
        if (pin->getSigType().isSupply()) {
            continue;
        }
        if (pin->getIoType() == odb::dbIoType::INPUT) {
            if (!pin->getNet() || pin->getNet()->isDoNotTouch() ||
                pin->getNet()->isSpecial()) {
                return out;
            }
            ++n_in;
            auto* sp = network->dbToSta(pin);
            const float islk = fastPinMaxSlack(sta, sp);
            if (std::isfinite(islk) && islk < worst_in_slack) {
                worst_in_slack = islk;
                crit_in_name = pin->getMTerm()->getConstName();
                orig_mod.input = network->libertyPort(sp);
                orig_in_slew = pinMaxSlew(sta, pin, state.input_slew);
            }
        } else if (pin->getIoType() == odb::dbIoType::OUTPUT) {
            ++n_out;
        } else {
            return out;
        }
    }
    const unsigned max_in_pins = post_gr_focus ? 6u : 4u;
    if (n_in == 0 || n_in > max_in_pins || n_out != 1) {
        return out;
    }

    const auto [before_d, before_s] =
        analysis.predictedTiming(orig_mod, state.capacitance, orig_in_slew);
    const float min_before_d = post_gr_focus ? 45e-12f : 55e-12f;
    if (!std::isfinite(before_d) || !std::isfinite(before_s) ||
        before_d < min_before_d) {
        return out;
    }

    int ox = 0, oy = 0;
    orig_inst->getLocation(ox, oy);
    const double dbu =
        double(std::max(1, state.net->getBlock()->getDbUnitsPerMicron()));
    const double c_nom_per_dbu = 0.00019 * 1e-12 / dbu;

    std::vector<float> real_s(state.loads.size()), act_s(state.loads.size()),
        elmore(state.loads.size());
    double before_act_min = kInf, pin_cap_sum = 0.0;
    int all_minx = ox, all_maxx = ox, all_miny = oy, all_maxy = oy;
    for (size_t i = 0; i < state.loads.size(); ++i) {
        const auto& ld = state.loads[i];
        pin_cap_sum += ld.capacitance;
        all_minx = std::min(all_minx, ld.x);
        all_maxx = std::max(all_maxx, ld.x);
        all_miny = std::min(all_miny, ld.y);
        all_maxy = std::max(all_maxy, ld.y);
        auto* pin = network->dbToSta(ld.term);
        const float rs = fastPinMaxSlack(sta, pin);
        const float as = active_load_slack ? active_load_slack(ld.term, rs) : rs;
        if (!std::isfinite(rs) || !std::isfinite(as)) {
            return out;
        }
        real_s[i] = rs;
        act_s[i] = as;
        before_act_min = std::min(before_act_min, double(as));
        float wd = 0.0f;
        for (const auto* rf : {sta::RiseFall::rise(), sta::RiseFall::fall()}) {
            float d = 0.0f;
            bool ex = false;
            sta->findElmore(network->dbToSta(state.driver), pin, rf,
                            sta::MinMax::max(), d, ex);
            if (ex && std::isfinite(d)) {
                wd = std::max(wd, d);
            }
        }
        elmore[i] = wd;
    }
    if (!std::isfinite(before_act_min)) {
        return out;
    }

    const double old_hpwl =
        double(all_maxx - all_minx) + double(all_maxy - all_miny);
    const double wire_cap_total =
        std::max(0.0, double(state.capacitance) - pin_cap_sum);
    const auto [pin_only_d, pin_only_s] =
        analysis.predictedTiming(orig_mod, float(pin_cap_sum), orig_in_slew);
    (void)pin_only_s;
    const double wire_cap_dd =
        std::isfinite(pin_only_d)
            ? std::max(0.0, double(before_d - pin_only_d))
            : 0.0;

    // Gate trigger for fo=2..6: require meaningful load/wire-cap bottleneck
    // so tiny short 2-sink local gates stay pure Sizing candidates!
    if (state.loads.size() < 7 && old_hpwl < 40.0 * dbu &&
        wire_cap_dd < 20e-12 && before_d < 85e-12f && before_s < 180e-12f) {
        return out;
    }

    // Congestion-faithful output wire capacitance density: preserves real GR
    // detour factor on congested nets so clone sizing never hits GR-50 cliffs!
    const double c_eff_out = std::clamp(
        wire_cap_total / std::max(old_hpwl, 8.0 * dbu), c_nom_per_dbu,
        4.0 * c_nom_per_dbu);

    // Candidate partitions of moved_loads (each subset moves >=1 movable dbITerm
    // and leaves >=1 load on orig_net):
    std::set<std::vector<size_t>> moved_sets;
    auto addPartition = [&](std::vector<size_t> sub) {
        if (sub.empty() || sub.size() >= state.loads.size()) {
            return;
        }
        std::sort(sub.begin(), sub.end());
        sub.erase(std::unique(sub.begin(), sub.end()), sub.end());
        if (!sub.empty() && sub.size() < state.loads.size()) {
            moved_sets.insert(std::move(sub));
        }
    };
    {
        auto by_slack = movable_load_ids;
        std::sort(by_slack.begin(), by_slack.end(),
                  [&](size_t a, size_t b) { return act_s[a] < act_s[b]; });
        // (1) Keep tightest 1 on orig, move remaining movable loads to clone:
        if (by_slack.size() >= 2) {
            addPartition(
                std::vector<size_t>(by_slack.begin() + 1, by_slack.end()));
        } else if (state.loads.size() >= 2) {
            // 1 movable ITerm + >=1 BTerm: allow moving the sole ITerm!
            addPartition({by_slack[0]});
        }
        // (2) Move tightest 1 load to dedicated clone (crucial when 1 critical
        //     sink is far away while other loads sit near orig_inst):
        if (state.loads.size() >= 2) {
            addPartition({by_slack[0]});
        }
        // (3) Half split by slack:
        if (by_slack.size() >= 4) {
            addPartition(std::vector<size_t>(
                by_slack.begin() +
                    static_cast<ptrdiff_t>(by_slack.size() / 2),
                by_slack.end()));
        }
        // (4) Slack-cliff split (>= +30ps above tightest):
        {
            std::vector<size_t> easy;
            for (size_t idx : by_slack) {
                if (double(act_s[idx]) >= before_act_min + 30e-12) {
                    easy.push_back(idx);
                }
            }
            addPartition(std::move(easy));
        }
        // (5) Spatial X & Y median splits across movable loads:
        if (movable_load_ids.size() >= 2) {
            for (bool axis_x : {true, false}) {
                auto sp = movable_load_ids;
                std::sort(sp.begin(), sp.end(), [&](size_t a, size_t b) {
                    return axis_x ? state.loads[a].x < state.loads[b].x
                                  : state.loads[a].y < state.loads[b].y;
                });
                const size_t cut = std::max<size_t>(1, sp.size() / 2);
                addPartition(std::vector<size_t>(
                    sp.begin() + static_cast<ptrdiff_t>(cut), sp.end()));
                addPartition(std::vector<size_t>(
                    sp.begin(), sp.begin() + static_cast<ptrdiff_t>(cut)));
            }
            // (6) Farthest-seed 2-cluster spatial split (separates bimodal /
            //     remote-branch fanouts cleanly regardless of axis angle):
            size_t far_idx = movable_load_ids[0];
            double far_d = -1.0;
            for (size_t idx : movable_load_ids) {
                const double d =
                    manhattanDist(ox, oy, state.loads[idx].x, state.loads[idx].y);
                if (d > far_d) {
                    far_d = d;
                    far_idx = idx;
                }
            }
            if (far_d >= 25.0 * dbu) {
                const int fx = state.loads[far_idx].x;
                const int fy = state.loads[far_idx].y;
                std::vector<size_t> far_cluster;
                for (size_t idx : movable_load_ids) {
                    const double d_orig = manhattanDist(
                        ox, oy, state.loads[idx].x, state.loads[idx].y);
                    const double d_far = manhattanDist(
                        fx, fy, state.loads[idx].x, state.loads[idx].y);
                    if (d_far <= d_orig) {
                        far_cluster.push_back(idx);
                    }
                }
                addPartition(std::move(far_cluster));
            }
        }
    }
    if (moved_sets.empty()) {
        return out;
    }

    // Build clean LVT family ladder for both clone_master AND orig_master
    // co-sizing (fixes RVT/HVT inheritance bug & enables 0-net-Cin X8 -> X4+X4!):
    std::vector<const CellModel*> clone_cands;
    std::vector<const CellModel*> orig_cands;
    double max_fam_area = orig_mod.area;
    if (const auto* fam =
            analysis.equivalentFamilyIndices(orig_inst->getMaster())) {
        int max_vt = analysis.vtRank(orig_mod.cell);
        for (size_t idx : *fam) {
            max_vt = std::max(max_vt,
                              analysis.vtRank(analysis.cellChoices()[idx].cell));
            max_fam_area =
                std::max(max_fam_area, analysis.cellChoices()[idx].area);
        }
        std::vector<const CellModel*> lvt_fam;
        for (size_t idx : *fam) {
            const auto& cm = analysis.cellChoices()[idx];
            if (!cm.master || !cm.cell ||
                isDelayMasterName(cm.master->getName()) ||
                !compatibleCellMasters(orig_inst->getMaster(), cm.master) ||
                !analysis.isCompatibleVtPair(orig_inst->getMaster(),
                                             cm.master)) {
                continue;
            }
            if (!analysis.hasVtGroups() || analysis.vtRank(cm.cell) == max_vt) {
                lvt_fam.push_back(&cm);
            }
        }
        std::sort(lvt_fam.begin(), lvt_fam.end(),
                  [](const CellModel* a, const CellModel* b) {
                      return a->area < b->area;
                  });
        auto pickClosestLvt = [&](double target_area) -> const CellModel* {
            const CellModel* best = nullptr;
            double best_diff = kInf;
            for (const auto* cm : lvt_fam) {
                const double diff = std::abs(cm->area - target_area);
                if (diff < best_diff) {
                    best_diff = diff;
                    best = cm;
                }
            }
            return best;
        };
        if (!lvt_fam.empty()) {
            // Never exceed orig_mod.area (<=1.0x LVT): upsizing beyond 1.0x is
            // Sizing's job (0 new pins/nets), whereas CloneGate splits load cap
            // across two 0.5x..1.0x LVT drivers without X16 area/Cin explosion!
            for (double mult : {0.48, 0.60, 0.75, 1.00}) {
                if (const auto* c = pickClosestLvt(mult * orig_mod.area)) {
                    if (c->area <= orig_mod.area * 1.08) {
                        clone_cands.push_back(c);
                    }
                }
            }

            // orig_inst candidates: 1.0x LVT (upgrades RVT->LVT in place!), and
            // ~0.48x, ~0.60x, ~0.75x LVT (co-downsize for 0 net upstream Cin!):
            for (double mult : {1.00, 0.60, 0.48, 0.75}) {
                if (const auto* om = pickClosestLvt(mult * orig_mod.area)) {
                    if (om->area <= orig_mod.area * 1.08) {
                        orig_cands.push_back(om);
                    }
                }
            }
        }
    }
    if (clone_cands.empty()) {
        clone_cands.push_back(&orig_mod);
    }
    if (orig_cands.empty()) {
        orig_cands.push_back(&orig_mod);
    }
    auto dedupModels = [](std::vector<const CellModel*>& v) {
        std::vector<const CellModel*> uniq;
        std::unordered_set<odb::dbMaster*> seen;
        for (const auto* m : v) {
            if (m && m->master && seen.insert(m->master).second) {
                uniq.push_back(m);
            }
        }
        v.swap(uniq);
    };
    dedupModels(clone_cands);
    dedupModels(orig_cands);
    (void)cells;

    // For fo=2..6 gates: only clone when pure Sizing is already near drive
    // saturation (>=65% of family max area) OR wire-cap dominates (>=45ps &
    // >=90um), preventing CloneGate from adding pin/routing congestion where a
    // simple in-place Upsize suffices!
    const bool drive_saturated = (orig_mod.area >= 0.60 * max_fam_area);
    const bool drive_mid_ladder = (orig_mod.area >= 0.48 * max_fam_area);
    const bool heavy_wire = (wire_cap_dd >= 45e-12 && old_hpwl >= 90.0 * dbu);
    if (state.loads.size() < 7 && !drive_mid_ladder && !heavy_wire) {
        return out;
    }
    const double min_req_gain =
        state.loads.size() >= 7 ? 10e-12 : 18e-12;

    const char* out_mname = state.driver->getMTerm()->getConstName();

    // Pre-cache current input pin caps & bbox geometries of orig_inst's input
    // nets so exact upstream HPWL + Cin deltas are O(n_in):
    struct OrigInputInfo {
        odb::dbNet* net = nullptr;
        const NetState* st = nullptr;
        const char* mterm_name = nullptr;
        float orig_pin_cap = 0.0f;
        int minx = 0, maxx = 0, miny = 0, maxy = 0;
        double old_hpwl = 0.0;
        double c_eff_in = 0.0;
        float max_elmore = 0.0f;
        float min_other_load_slack = kInf;
        float min_other_act_slack = kInf;
    };
    std::vector<OrigInputInfo> in_infos;
    in_infos.reserve(n_in);
    for (auto* pin : orig_inst->getITerms()) {
        if (pin->getIoType() != odb::dbIoType::INPUT ||
            pin->getSigType().isSupply() || !pin->getNet()) {
            continue;
        }
        auto* in_net = pin->getNet();
        const auto* op = network->libertyPort(network->dbToSta(pin));
        OrigInputInfo info;
        info.net = in_net;
        info.mterm_name = pin->getMTerm()->getConstName();
        info.orig_pin_cap = op ? op->capacitance(sta::MinMax::max()) : 0.0f;
        info.c_eff_in = c_nom_per_dbu;
        const auto uit = net_to_state.find(in_net);
        if (uit != net_to_state.end() && uit->second && uit->second->driver) {
            const NetState& ust = *uit->second;
            info.st = &ust;
            int udx = ox, udy = oy;
            if (ust.driver->getInst()) {
                ust.driver->getInst()->getLocation(udx, udy);
            }
            info.minx = info.maxx = udx;
            info.miny = info.maxy = udy;
            double up_pin_c = 0.0;
            for (const auto& uld : ust.loads) {
                info.minx = std::min(info.minx, uld.x);
                info.maxx = std::max(info.maxx, uld.x);
                info.miny = std::min(info.miny, uld.y);
                info.maxy = std::max(info.maxy, uld.y);
                up_pin_c += uld.capacitance;
                if (uld.term != pin) {
                    auto* ulp = network->dbToSta(uld.term);
                    const float urs = fastPinMaxSlack(sta, ulp);
                    if (std::isfinite(urs)) {
                        info.min_other_load_slack =
                            std::min(info.min_other_load_slack, urs);
                        const float uas = active_load_slack
                                              ? active_load_slack(uld.term, urs)
                                              : urs;
                        if (std::isfinite(uas)) {
                            info.min_other_act_slack =
                                std::min(info.min_other_act_slack, uas);
                        }
                    }
                }
            }
            info.old_hpwl =
                double(info.maxx - info.minx) + double(info.maxy - info.miny);
            const double up_wc =
                std::max(0.0, double(ust.capacitance) - up_pin_c);
            info.c_eff_in = std::clamp(
                up_wc / std::max(info.old_hpwl, 8.0 * dbu), c_nom_per_dbu,
                3.5 * c_nom_per_dbu);

            auto* d_sta = network->dbToSta(ust.driver);
            auto* p_sta = network->dbToSta(pin);
            for (const auto* rf :
                 {sta::RiseFall::rise(), sta::RiseFall::fall()}) {
                float wd = 0.0f;
                bool ex = false;
                sta->findElmore(d_sta, p_sta, rf, sta::MinMax::max(), wd, ex);
                if (ex && std::isfinite(wd)) {
                    info.max_elmore = std::max(info.max_elmore, wd);
                }
            }
        } else {
            info.minx = info.maxx = ox;
            info.miny = info.maxy = oy;
        }
        in_infos.push_back(info);
    }

    const float eff_slew_lim =
        std::isfinite(state.slew_limit) && state.slew_limit > 0.0f
            ? std::min(state.slew_limit * 0.88f,
                       std::max(200e-12f, before_s * 0.94f))
            : std::max(240e-12f, before_s * 0.95f);

    size_t part_seq = 0;
    for (const auto& moved : moved_sets) {
        ++part_seq;
        if (moved.empty() || moved.size() >= state.loads.size()) {
            continue;
        }
        std::vector<bool> is_moved(state.loads.size(), false);
        for (size_t i : moved) {
            is_moved[i] = true;
        }
        long long csx = 0, csy = 0;
        float moved_pin_c = 0.0f, kept_pin_c = 0.0f;
        int k_minx = ox, k_maxx = ox, k_miny = oy, k_maxy = oy;
        std::vector<odb::dbITerm*> moved_iterms;
        moved_iterms.reserve(moved.size());
        for (size_t i = 0; i < state.loads.size(); ++i) {
            if (is_moved[i]) {
                csx += state.loads[i].x;
                csy += state.loads[i].y;
                moved_pin_c += state.loads[i].capacitance;
                moved_iterms.push_back(
                    static_cast<odb::dbITerm*>(state.loads[i].term));
            } else {
                kept_pin_c += state.loads[i].capacitance;
                k_minx = std::min(k_minx, state.loads[i].x);
                k_maxx = std::max(k_maxx, state.loads[i].x);
                k_miny = std::min(k_miny, state.loads[i].y);
                k_maxy = std::max(k_maxy, state.loads[i].y);
            }
        }
        const double kept_hpwl =
            double(k_maxx - k_minx) + double(k_maxy - k_miny);
        const float kept_cap =
            kept_pin_c + float(kept_hpwl * c_eff_out);

        const int mean_x = int(csx / static_cast<long long>(moved.size()));
        const int mean_y = int(csy / static_cast<long long>(moved.size()));
        const double cent_dist = manhattanDist(ox, oy, mean_x, mean_y);

        // Evaluate in-place sparse (0.0), mid-corridor (0.45), and near-sink
        // (0.75) clone placements so multi-input high-stack gates naturally
        // pick 0.0 when upstream nets are sensitive, while <=3-input cross-chip
        // drivers can project the clone closer to remote sinks!
        std::vector<double> alphas{0.0};
        if (post_gr_focus) {
            if (cent_dist >= 24.0 * dbu) {
                alphas.push_back(0.45);
            }
            if (cent_dist >= 45.0 * dbu && n_in <= 4) {
                alphas.push_back(0.75);
            }
        }

        double best_part_gain = min_req_gain;
        std::optional<CloneGateMove> best_part_move;

        for (double alpha : alphas) {
            int cx = int(std::llround((1.0 - alpha) * double(ox) +
                                      alpha * double(mean_x)));
            int cy = int(std::llround((1.0 - alpha) * double(oy) +
                                      alpha * double(mean_y)));
            if (post_gr_focus && abacus && abacus->active()) {
                const bool severe_clone_need =
                    (drive_saturated || heavy_wire) && before_d >= 120e-12f;
                const int search_rad =
                    (high_chip_util && severe_clone_need)
                        ? int(18.0 * dbu)
                        : int(12.0 * dbu);
                const double target_dens =
                    (high_chip_util && severe_clone_need) ? 0.90 : 0.84;
                const double max_local_dens =
                    (high_chip_util && severe_clone_need) ? 0.965 : 0.92;
                int sx = cx, sy = cy;
                if (abacus->findLowDensityTarget(
                        cx, cy, orig_inst->getMaster()->getWidth(),
                        search_rad, target_dens, sx, sy)) {
                    cx = sx;
                    cy = sy;
                }
                if (abacus->localDensityAt(cx, cy, int(6.0 * dbu), 2) >
                    max_local_dens) {
                    continue;
                }
            }

            int m_minx = cx, m_maxx = cx, m_miny = cy, m_maxy = cy;
            for (size_t i : moved) {
                m_minx = std::min(m_minx, state.loads[i].x);
                m_maxx = std::max(m_maxx, state.loads[i].x);
                m_miny = std::min(m_miny, state.loads[i].y);
                m_maxy = std::max(m_maxy, state.loads[i].y);
            }
            const double moved_hpwl =
                double(m_maxx - m_minx) + double(m_maxy - m_miny);
            const float moved_cap =
                moved_pin_c + float(moved_hpwl * c_eff_out);

            for (const CellModel* o_mod : orig_cands) {
                CellModel orig_eval = *o_mod;
                orig_eval.input =
                    crit_in_name ? o_mod->cell->findLibertyPort(crit_in_name)
                                 : nullptr;
                orig_eval.output = o_mod->cell->findLibertyPort(out_mname);
                if (!orig_eval.output) {
                    continue;
                }
                if (o_mod->max_cap > 0.0f && std::isfinite(o_mod->max_cap) &&
                    kept_cap > o_mod->max_cap * 0.86f) {
                    continue;
                }

                for (const CellModel* c_mod : clone_cands) {
                    CellModel clone_eval = *c_mod;
                    clone_eval.input =
                        crit_in_name
                            ? c_mod->cell->findLibertyPort(crit_in_name)
                            : nullptr;
                    clone_eval.output = c_mod->cell->findLibertyPort(out_mname);
                    if (!clone_eval.output) {
                        continue;
                    }
                    if (c_mod->max_cap > 0.0f &&
                        std::isfinite(c_mod->max_cap) &&
                        moved_cap > c_mod->max_cap * 0.86f) {
                        continue;
                    }
                    const double pair_area =
                        detail::area(o_mod->master) +
                        detail::area(c_mod->master);
                    // When orig_inst still has >=1.7x in-place upsizing headroom
                    // (<60% of family max area, e.g. OR4X3 when OR4X6 exists),
                    // only allow area-neutral co-downsized splits (<=1.35x area)
                    // rather than 2x-area pin-doubling bloat!
                    if (state.loads.size() < 7 && !drive_saturated &&
                        !heavy_wire && pair_area > 1.35 * orig_mod.area) {
                        continue;
                    }
                    // On dense blocks (util > 76%), keep non-saturated splits
                    // strictly area-neutral (<=1.15x) so rows never swell, but
                    // allow drive-saturated / heavy-wire bottleneck gates
                    // (e.g. overloaded high-stack cells already near max drive)
                    // up to 1.75x pair area so ConeOpt can break 200-400ps
                    // single-stage walls under area_limit & Abacus checks.
                    const double dense_area_cap =
                        ((drive_saturated || heavy_wire) &&
                         before_d >= 120e-12f)
                            ? 1.75
                            : 1.15;
                    if (high_chip_util &&
                        pair_area > dense_area_cap * orig_mod.area) {
                        continue;
                    }

                    // Exact upstream Cin + bbox-HPWL wire-cap delta across all
                    // n_in input nets (protecting upstream max_cap, slew, AND
                    // sibling branches):
                    std::unordered_map<odb::dbNet*, float> up_caps;
                    double max_up_dd = 0.0;
                    float max_up_ds = 0.0f;
                    double worst_up_sib_act = kInf;
                    double worst_up_sib_real = kInf;
                    bool up_ok = true;

                    for (const auto& info : in_infos) {
                        const auto* np_orig =
                            o_mod->cell->findLibertyPort(info.mterm_name);
                        const auto* np_clone =
                            c_mod->cell->findLibertyPort(info.mterm_name);
                        if (!np_orig || !np_clone) {
                            up_ok = false;
                            break;
                        }
                        const float d_pin_c =
                            np_orig->capacitance(sta::MinMax::max()) -
                            info.orig_pin_cap +
                            np_clone->capacitance(sta::MinMax::max());
                        const int nminx = std::min(info.minx, cx);
                        const int nmaxx = std::max(info.maxx, cx);
                        const int nminy = std::min(info.miny, cy);
                        const int nmaxy = std::max(info.maxy, cy);
                        const double new_in_hpwl =
                            double(nmaxx - nminx) + double(nmaxy - nminy);
                        const double d_in_hpwl =
                            std::max(0.0, new_in_hpwl - info.old_hpwl);
                        const float tot_dc =
                            d_pin_c + float(d_in_hpwl * info.c_eff_in);
                        if (tot_dc > 0.0f) {
                            up_caps[info.net] += tot_dc;
                        }
                        if (!info.st || !info.st->driver) {
                            continue;
                        }
                        const NetState& ust = *info.st;
                        const auto umod = analysis.driverModel(ust);
                        if (!umod.cell || !umod.output) {
                            continue;
                        }
                        const float new_ucap =
                            std::max(1e-16f, ust.capacitance + tot_dc);
                        if (tot_dc > 0.0f && umod.max_cap > 0.0f &&
                            std::isfinite(umod.max_cap) &&
                            new_ucap > umod.max_cap * 0.90f &&
                            ust.cap_ratio <= 0.92f) {
                            up_ok = false;
                            break;
                        }
                        const auto [ud0, us0] = analysis.predictedTiming(
                            umod, ust.capacitance, ust.input_slew);
                        const auto [ud1, us1] = analysis.predictedTiming(
                            umod, new_ucap, ust.input_slew);
                        if (!std::isfinite(ud0) || !std::isfinite(ud1) ||
                            !std::isfinite(us0) || !std::isfinite(us1)) {
                            continue;
                        }
                        if (tot_dc > 0.0f &&
                            std::isfinite(ust.slew_limit) &&
                            ust.slew_limit > 0.0f &&
                            us1 > ust.slew_limit * 0.92f &&
                            ust.slew_ratio <= 0.94f) {
                            up_ok = false;
                            break;
                        }
                        const float wire_dd =
                            (info.max_elmore > 0.0f && ust.capacitance > 0.0f &&
                             tot_dc > 0.0f)
                                ? (info.max_elmore * (tot_dc / ust.capacitance))
                                : 0.0f;
                        const double dd = double(ud1 - ud0) + double(wire_dd);
                        const float ds =
                            std::max(0.0f, us1 - us0) +
                            (wire_dd > 0.0f ? 1.39f * wire_dd : 0.0f);
                        max_up_dd = std::max(max_up_dd, dd);
                        max_up_ds = std::max(max_up_ds, ds);

                        if (dd > 0.5e-12 &&
                            std::isfinite(info.min_other_load_slack)) {
                            const double sib_pen =
                                dd + 0.30 * std::max(0.0, double(ds));
                            // Never noticeably degrade a deeply-violating upstream
                            // sibling that is ALREADY as tight or tighter than
                            // orig_inst's loads (forces 0-net-Cin co-downsizing!):
                            if (info.min_other_load_slack < -20e-12f &&
                                std::isfinite(info.min_other_act_slack) &&
                                double(info.min_other_act_slack) <=
                                    before_act_min + 8e-12 &&
                                sib_pen > 2.5e-12) {
                                up_ok = false;
                                break;
                            }
                            worst_up_sib_real = std::min(
                                worst_up_sib_real,
                                double(info.min_other_load_slack) - sib_pen);
                            if (std::isfinite(info.min_other_act_slack) &&
                                double(info.min_other_act_slack) >
                                    before_act_min + 2e-12) {
                                worst_up_sib_act = std::min(
                                    worst_up_sib_act,
                                    double(info.min_other_act_slack) - sib_pen);
                            }
                        }
                    }
                    if (!up_ok) {
                        continue;
                    }

                    const float new_in_slew =
                        std::max(5e-12f, orig_in_slew + max_up_ds);
                    const auto [d_kept, s_kept] = analysis.predictedTiming(
                        orig_eval, kept_cap, new_in_slew);
                    const auto [d_clone, s_clone] = analysis.predictedTiming(
                        clone_eval, moved_cap, new_in_slew);
                    if (!std::isfinite(d_kept) || !std::isfinite(d_clone) ||
                        !std::isfinite(s_kept) || !std::isfinite(s_clone)) {
                        continue;
                    }
                    if (s_kept > eff_slew_lim || s_clone > eff_slew_lim) {
                        continue;
                    }

                    double after_act_min = worst_up_sib_act;
                    double after_real_min = worst_up_sib_real;
                    double tns_delta = 0.0;
                    if (std::isfinite(worst_up_sib_real)) {
                        // Conservative upstream TNS penalty if upstream net had violating sibling:
                        for (const auto& info : in_infos) {
                            if (std::isfinite(info.min_other_load_slack) &&
                                info.min_other_load_slack < 0.0f &&
                                max_up_dd > 0.0) {
                                tns_delta -= max_up_dd;
                            }
                        }
                    }
                    for (size_t i = 0; i < state.loads.size(); ++i) {
                        const double old_stage =
                            double(before_d) + double(elmore[i]);
                        double new_stage = 0.0;
                        float new_out_slew = before_s;
                        if (!is_moved[i]) {
                            const double scale =
                                state.capacitance > 0.0f
                                    ? double(kept_cap / state.capacitance)
                                    : 1.0;
                            new_stage = double(d_kept) +
                                        double(elmore[i]) * scale + max_up_dd;
                            new_out_slew = s_kept;
                        } else {
                            const double orig_d_len = std::max(
                                1.0, manhattanDist(ox, oy, state.loads[i].x,
                                                   state.loads[i].y));
                            const double new_d_len = manhattanDist(
                                cx, cy, state.loads[i].x, state.loads[i].y);
                            const double scale =
                                state.capacitance > 0.0f
                                    ? (new_d_len / orig_d_len) *
                                          double(moved_cap / state.capacitance)
                                    : 1.0;
                            new_stage = double(d_clone) +
                                        double(elmore[i]) * scale + max_up_dd;
                            new_out_slew = s_clone;
                        }
                        double g = old_stage - new_stage;
                        if (state.loads[i].term->getObjectType() ==
                                odb::dbITermObj &&
                            g > 0.0 && before_s > new_out_slew) {
                            g += std::min(0.25 * g,
                                          0.20 * double(before_s - new_out_slew));
                        }
                        const double new_rs = double(real_s[i]) + g;
                        tns_delta += std::min(0.0, new_rs) -
                                     std::min(0.0, double(real_s[i]));
                        after_act_min =
                            std::min(after_act_min, double(act_s[i]) + g);
                        after_real_min = std::min(after_real_min, new_rs);
                    }
                    if (!std::isfinite(after_act_min) ||
                        !std::isfinite(after_real_min) ||
                        tns_delta < -12e-12 ||
                        (std::isfinite(wns_guard_floor) &&
                         after_real_min < double(wns_guard_floor))) {
                        continue;
                    }
                    const double gain = after_act_min - before_act_min;
                    if (gain <= min_req_gain) {
                        continue;
                    }
                    const double net_added_area =
                        detail::area(c_mod->master) +
                        detail::area(o_mod->master) - orig_mod.area;
                    const double net_added_area_um2 =
                        net_added_area / (dbu * dbu);
                    const double eff_score =
                        gain - 0.8e-12 * std::max(0.0, net_added_area_um2);
                    if (eff_score <= best_part_gain) {
                        continue;
                    }

                    const double net_added_leak =
                        DesignAnalysis::cellLeakage(c_mod->cell) +
                        DesignAnalysis::cellLeakage(o_mod->cell) -
                        DesignAnalysis::cellLeakage(orig_mod.cell);

                    CloneGateMove mv;
                    mv.plan.orig_inst = orig_inst;
                    mv.plan.orig_net = state.net;
                    mv.plan.orig_master = o_mod->master;
                    mv.plan.clone_master = c_mod->master;
                    mv.plan.clone_loc = {cx, cy};
                    mv.plan.moved_loads = moved_iterms;
                    mv.action_key = "clone:" +
                                    std::to_string(orig_inst->getId()) + ":p" +
                                    std::to_string(part_seq) + ":" +
                                    o_mod->master->getName() + "+" +
                                    c_mod->master->getName() + "@" +
                                    std::to_string(cx) + "," +
                                    std::to_string(cy);
                    mv.active_slack_gain = gain;
                    mv.real_after_min_slack = after_real_min;
                    mv.added_area = net_added_area;
                    mv.added_leakage = net_added_leak;
                    for (const auto& [un, dc] : up_caps) {
                        mv.upstream_cap_deltas.emplace_back(un, dc);
                    }
                    best_part_gain = eff_score;
                    best_part_move = std::move(mv);
                }
            }
        }
        if (best_part_move) {
            out.push_back(std::move(*best_part_move));
        }
    }
    return out;
}

// =============================================================================
// Operator 8: Multi-Stage Logical-Effort Tapered Chain Co-Sizing (ChainResize)
// =============================================================================

bool applyChainResize(const ChainResizePlan& plan) {
    if (plan.replacements.size() < 2) {
        return false;
    }
    for (const auto& rep : plan.replacements) {
        if (!rep.instance || !rep.master) {
            return false;
        }
        if (rep.instance->getMaster() == rep.master) {
            continue;
        }
        if (!replaceCell(rep)) {
            return false;
        }
    }
    return true;
}

std::vector<ChainResizeMove> probeChainResizeMoves(
    DesignAnalysis& analysis, CellCandidates& cells, sta::dbSta* sta,
    const NetState& state,
    const std::unordered_map<odb::dbNet*, const NetState*>& net_to_state,
    const std::unordered_map<odb::dbInst*, const NetState*>& driven_by_inst,
    const std::function<float(odb::dbObject*, float)>& active_load_slack,
    const RepairCommonOptions& common, bool zero_displacement_only,
    float /*wns_guard_floor*/) {
    std::vector<ChainResizeMove> out;
    if (!common.actions.resize || !state.driver || !sta->graph()) {
        return out;
    }
    auto* network = sta->getDbNetwork();
    auto* sdc = sta->cmdMode()->sdc();

    struct StageInfo {
        odb::dbInst* inst = nullptr;
        const NetState* out_state = nullptr;
        odb::dbITerm* crit_in_iterm = nullptr;
        const sta::LibertyPort* crit_in_port = nullptr;
        const sta::LibertyPort* out_port = nullptr;
        CellModel orig_model{};
        float orig_in_slew = 0.0f;
        float orig_delay = 0.0f;
        float orig_out_slew = 0.0f;
        std::vector<const CellModel*> choices;
    };

    const auto buildStage = [&](const NetState* st, StageInfo& info) -> bool {
        if (!st || !st->driver) {
            return false;
        }
        auto* inst = st->driver->getInst();
        if (!inst || inst->isFixed() || inst->isDoNotTouch() ||
            analysis.resizeExcluded(inst) ||
            analysis.protectedInputs(inst, false) ||
            sdc->isConstrained(network->dbToSta(inst))) {
            return false;
        }
        CellModel orig = analysis.driverModel(*st);
        if (!orig.cell || !orig.output || orig.cell->hasSequentials() ||
            orig.cell->isClockGate() || orig.cell->isIsolationCell() ||
            orig.cell->isLevelShifter() ||
            isDelayMasterName(inst->getMaster()->getName())) {
            return false;
        }
        unsigned n_out = 0;
        odb::dbITerm* worst_in = nullptr;
        float worst_in_slack = kInf;
        for (auto* pin : inst->getITerms()) {
            if (pin->getSigType().isSupply()) {
                continue;
            }
            if (pin->getIoType() == odb::dbIoType::OUTPUT) {
                ++n_out;
            } else if (pin->getIoType() == odb::dbIoType::INPUT &&
                       pin->getNet() && !pin->getNet()->isSpecial()) {
                auto* sp = network->dbToSta(pin);
                const float slk = fastPinMaxSlack(sta, sp);
                const float aslk =
                    active_load_slack ? active_load_slack(pin, slk) : slk;
                if (std::isfinite(aslk) && aslk < worst_in_slack) {
                    worst_in_slack = aslk;
                    worst_in = pin;
                }
            }
        }
        if (n_out != 1 || !worst_in) {
            return false;
        }
        const auto* in_port =
            orig.cell->findLibertyPort(worst_in->getMTerm()->getConstName());
        if (!in_port) {
            return false;
        }
        orig.input = const_cast<sta::LibertyPort*>(in_port);
        const float in_slew = pinMaxSlew(sta, worst_in, st->input_slew);
        const auto [d0, s0] =
            analysis.predictedTiming(orig, st->capacitance, in_slew);
        if (!std::isfinite(d0) || !std::isfinite(s0)) {
            return false;
        }

        auto eq = cells.equivalentCells(inst, /*allow_downsize=*/false);
        std::vector<const CellModel*> filtered;
        filtered.reserve(eq.size());
        for (const auto* cm : eq) {
            if (!cm || !cm->master || !cm->cell ||
                isDelayMasterName(cm->master->getName())) {
                continue;
            }
            if (zero_displacement_only &&
                (cm->master->getWidth() != inst->getMaster()->getWidth() ||
                 cm->master->getHeight() != inst->getMaster()->getHeight())) {
                continue;
            }
            filtered.push_back(cm);
        }
        if (filtered.empty()) {
            return false;
        }

        info.inst = inst;
        info.out_state = st;
        info.crit_in_iterm = worst_in;
        info.crit_in_port = in_port;
        info.out_port = orig.output;
        info.orig_model = orig;
        info.orig_in_slew = in_slew;
        info.orig_delay = d0;
        info.orig_out_slew = s0;
        info.choices = std::move(filtered);
        return true;
    };

    const auto& ts = analysis.techScale();
    const float d_fo4 = ts.d_fo4;
    const float noise = ts.noiseFloor();
    const double norm_area = std::max(1.0, ts.a_typ_dbu2);
    const bool has_vt_order = analysis.hasVtGroups();

    // Build reverse critical combinational path window cur_inst -> prev -> ...
    // up to 8 stages (3..8 stages) with internal fanout <= 16 so deep ALU /
    // multiplier / FPU datapaths escape multi-stage Nash equilibria atomically.
    std::vector<StageInfo> rev_chain;
    rev_chain.reserve(8);
    std::unordered_set<odb::dbInst*> seen_insts;
    const NetState* cur_st = &state;
    for (int depth = 0; depth < 8 && cur_st; ++depth) {
        StageInfo stg;
        if (!buildStage(cur_st, stg) || !seen_insts.insert(stg.inst).second) {
            break;
        }
        // Allow internal fanout up to 16 (guarded per-sibling inside DP and
        // verifier), stopping only at true broadcast trunks (> 16 loads).
        if (depth > 0 && stg.out_state->loads.size() > 16u) {
            break;
        }
        // If a deep upstream stage (>= 4) is already very lightly loaded and
        // has sharp slew, stop extending the window after including it.
        const bool already_strong =
            depth >= 4 && stg.out_state->cap_ratio > 0.0f &&
            stg.out_state->cap_ratio < 0.15f &&
            stg.orig_out_slew < 0.85f * ts.slew_typ;
        rev_chain.push_back(std::move(stg));
        if (already_strong) {
            break;
        }
        odb::dbNet* prev_net = rev_chain.back().crit_in_iterm->getNet();
        const auto pit = prev_net ? net_to_state.find(prev_net) : net_to_state.end();
        cur_st = (pit != net_to_state.end()) ? pit->second : nullptr;
    }

    // Require >= 3 stages (1-stage = DriverResize, 2-stage = CompoundPair):
    if (rev_chain.size() < 3) {
        return out;
    }

    // Reverse so chain[0] is earliest upstream and chain[L-1] is state.driver:
    std::vector<StageInfo> chain(rev_chain.rbegin(), rev_chain.rend());
    const size_t L = chain.size();

    // Downstream load bonus evaluator at chain[L-1]'s critical load:
    const NetState* crit_next = nullptr;
    DesignAnalysis::DelayPrediction next_pred;
    float next_before_d = kInf;
    odb::dbInst* seq_ep_inst = nullptr;
    const sta::LibertyCell* seq_ep_cell = nullptr;
    const sta::LibertyPort* seq_ep_port = nullptr;
    float seq_ep_before_chk = kInf;
    float seq_ep_orig_slew = 0.0f;
    {
        odb::dbITerm* worst_ld = nullptr;
        float worst_ls = kInf;
        for (const auto& ld : state.loads) {
            if (ld.term->getObjectType() != odb::dbITermObj) {
                continue;
            }
            auto* it = static_cast<odb::dbITerm*>(ld.term);
            const float rs = fastPinMaxSlack(sta, network->dbToSta(it));
            const float as = active_load_slack ? active_load_slack(it, rs) : rs;
            if (as < worst_ls) {
                worst_ls = as;
                worst_ld = it;
            }
        }
        if (worst_ld) {
            auto* linst = worst_ld->getInst();
            const auto dit = driven_by_inst.find(linst);
            if (dit != driven_by_inst.end() && dit->second) {
                crit_next = dit->second;
                auto nmod = analysis.driverModel(*crit_next);
                if (nmod.cell && nmod.output) {
                    nmod.input = nmod.cell->findLibertyPort(
                        worst_ld->getMTerm()->getConstName());
                    next_pred =
                        analysis.prepareDelayPrediction(nmod, crit_next->capacitance);
                    next_before_d = next_pred(crit_next->input_slew);
                }
            } else if (const auto* lcell = network->libertyCell(linst);
                       lcell && lcell->hasSequentials()) {
                const auto* lp = lcell->findLibertyPort(
                    worst_ld->getMTerm()->getConstName());
                const float ds = pinMaxSlew(sta, worst_ld, state.slew);
                const float chk0 =
                    maxSetupOrRecoveryCheck(sta, lcell, lp, linst, ds);
                if (std::isfinite(chk0)) {
                    seq_ep_inst = linst;
                    seq_ep_cell = lcell;
                    seq_ep_port = lp;
                    seq_ep_before_chk = chk0;
                    seq_ep_orig_slew = ds;
                }
            }
        }
    }

    // Precompute internal chain nets and concise per-stage shortlists (K <= 6)
    // plus exact external input-net penalties & sibling feasibility for DP.
    std::unordered_set<odb::dbNet*> dp_internal_nets;
    for (size_t i = 0; i + 1 < L; ++i) {
        dp_internal_nets.insert(chain[i].out_state->net);
    }
    const float dp_cur_s = fastPinMaxSlack(sta, network->dbToSta(state.driver));

    struct DpStageCand {
        const CellModel* cm = nullptr;
        float cin_chain = 0.0f;
        double ext_pen = 0.0;
        float ext_ds0 = 0.0f;
        double norm_d_area = 0.0;
        bool feasible = true;
    };
    std::vector<std::vector<DpStageCand>> stage_cands(L);
    std::vector<float> orig_cin_chain(L, 0.0f);
    std::vector<bool> internal_has_crit_sib(L, false);

    for (size_t i = 0; i < L; ++i) {
        const auto& stg = chain[i];
        const char* in_mname = stg.crit_in_iterm->getMTerm()->getConstName();
        const char* out_mname = stg.out_state->driver->getMTerm()->getConstName();
        orig_cin_chain[i] = stg.crit_in_port->capacitance(sta::MinMax::max());
        if (i + 1 < L && stg.out_state->loads.size() >= 2u &&
            std::isfinite(dp_cur_s)) {
            for (const auto& ld : stg.out_state->loads) {
                if (ld.term == chain[i + 1].crit_in_iterm) {
                    continue;
                }
                const float ss = fastPinMaxSlack(sta, network->dbToSta(ld.term));
                if (std::isfinite(ss) && ss <= dp_cur_s + 0.50f * d_fo4) {
                    internal_has_crit_sib[i] = true;
                    break;
                }
            }
        }

        const int orig_vt = analysis.vtRank(stg.orig_model.cell);
        const double orig_a = detail::area(stg.inst->getMaster());
        const auto orig_drv = analysis.driveKey(stg.inst->getMaster());

        std::vector<const CellModel*> vt_same;
        std::vector<const CellModel*> ups;
        for (const auto* cm : stg.choices) {
            if (!cm || !cm->master || !cm->cell ||
                cm->master == stg.inst->getMaster()) {
                continue;
            }
            if (has_vt_order && analysis.vtRank(cm->cell) < orig_vt) {
                continue;
            }
            if (!cm->cell->findLibertyPort(in_mname) ||
                !cm->cell->findLibertyPort(out_mname)) {
                continue;
            }
            const double ca = detail::area(cm->master);
            const auto cd = analysis.driveKey(cm->master);
            const bool same_drv =
                (orig_drv && cd) ? (*orig_drv == *cd)
                                 : analysis.isVtSwap(stg.inst->getMaster(),
                                                     cm->master);
            if (same_drv && ca <= orig_a + 1e-6 &&
                (!has_vt_order || analysis.vtRank(cm->cell) > orig_vt)) {
                vt_same.push_back(cm);
            } else if (ca > orig_a + 1e-6) {
                ups.push_back(cm);
            }
        }
        auto sortByAreaFastVt = [&](std::vector<const CellModel*>& v) {
            std::sort(v.begin(), v.end(),
                      [&](const CellModel* a, const CellModel* b) {
                          const double aa = detail::area(a->master);
                          const double ab = detail::area(b->master);
                          if (std::abs(aa - ab) > 1e-6) {
                              return aa < ab;
                          }
                          const int va = analysis.vtRank(a->cell);
                          const int vb = analysis.vtRank(b->cell);
                          if (va != vb) {
                              return va > vb;
                          }
                          return a->master->getId() < b->master->getId();
                      });
        };
        sortByAreaFastVt(vt_same);
        sortByAreaFastVt(ups);

        std::vector<const CellModel*> shortlist;
        shortlist.reserve(6);
        shortlist.push_back(&stg.orig_model);
        if (!vt_same.empty()) {
            shortlist.push_back(vt_same.front());
        }
        std::vector<const CellModel*> dedup_ups;
        for (const auto* cm : ups) {
            if (dedup_ups.empty() ||
                std::abs(detail::area(cm->master) -
                         detail::area(dedup_ups.back()->master)) > 1e-6) {
                dedup_ups.push_back(cm);
            }
        }
        auto pushUnique = [&](const CellModel* cm) {
            if (cm && shortlist.size() < 6u &&
                std::find(shortlist.begin(), shortlist.end(), cm) ==
                    shortlist.end()) {
                shortlist.push_back(cm);
            }
        };
        if (!dedup_ups.empty()) {
            pushUnique(dedup_ups[0]);
            if (dedup_ups.size() > 3u) {
                pushUnique(dedup_ups[dedup_ups.size() / 3u]);
            }
            if (dedup_ups.size() > 2u) {
                pushUnique(dedup_ups[(2u * dedup_ups.size()) / 3u]);
            }
            if (dedup_ups.size() > 1u) {
                pushUnique(dedup_ups.back());
            }
        }

        odb::dbNet* chain0_net = chain[0].crit_in_iterm->getNet();
        stage_cands[i].reserve(shortlist.size());
        for (const CellModel* cm : shortlist) {
            DpStageCand dc;
            dc.cm = cm;
            const auto* cip = cm->cell->findLibertyPort(in_mname);
            dc.cin_chain =
                cip ? cip->capacitance(sta::MinMax::max()) : orig_cin_chain[i];
            dc.norm_d_area =
                std::max(0.0, (detail::area(cm->master) - orig_a) / norm_area);
            if (cm != &stg.orig_model) {
                std::unordered_map<odb::dbNet*, float> c_ext_dc;
                for (auto* pin : stg.inst->getITerms()) {
                    if (pin->getIoType() != odb::dbIoType::INPUT ||
                        pin->getSigType().isSupply() || !pin->getNet()) {
                        continue;
                    }
                    auto* in_n = pin->getNet();
                    if (dp_internal_nets.contains(in_n)) {
                        continue;
                    }
                    const char* pm = pin->getMTerm()->getConstName();
                    const auto* op = stg.orig_model.cell->findLibertyPort(pm);
                    const auto* np = cm->cell->findLibertyPort(pm);
                    if (!op || !np) {
                        dc.feasible = false;
                        break;
                    }
                    const float dcap = np->capacitance(sta::MinMax::max()) -
                                       op->capacitance(sta::MinMax::max());
                    if (dcap > 0.0f) {
                        c_ext_dc[in_n] += dcap;
                    }
                }
                if (dc.feasible) {
                    for (const auto& [un, dcap] : c_ext_dc) {
                        const auto uit = net_to_state.find(un);
                        if (uit == net_to_state.end() || !uit->second ||
                            !uit->second->driver) {
                            continue;
                        }
                        const auto& ust = *uit->second;
                        const auto umod = analysis.driverModel(ust);
                        if (!umod.cell || !umod.output) {
                            continue;
                        }
                        if (common.tolerances.check_drv &&
                            umod.max_cap > 0.0f &&
                            std::isfinite(umod.max_cap) &&
                            ust.capacitance + dcap >
                                umod.max_cap * (1.0f - common.margin)) {
                            dc.feasible = false;
                            break;
                        }
                        const float u_in_slew =
                            umod.cell->hasSequentials()
                                ? pinMaxSlew(sta, ust.driver, ust.input_slew)
                                : ust.input_slew;
                        const auto [ud0, us0] = analysis.predictedTiming(
                            umod, ust.capacitance, u_in_slew);
                        const auto [ud1, us1] = analysis.predictedTiming(
                            umod, ust.capacitance + dcap, u_in_slew);
                        if (!std::isfinite(ud0) || !std::isfinite(ud1)) {
                            continue;
                        }
                        const double dd = std::max(0.0, double(ud1 - ud0));
                        const float ds =
                            (std::isfinite(us0) && std::isfinite(us1))
                                ? std::max(0.0f, us1 - us0)
                                : 0.0f;
                        const float side_s =
                            fastPinMaxSlack(sta, network->dbToSta(ust.driver));
                        const double sib_dd_eff = dd + 0.35 * double(ds);
                        if (sib_dd_eff > 0.5 * double(noise) &&
                            ust.loads.size() >= 2u && std::isfinite(side_s) &&
                            std::isfinite(dp_cur_s) &&
                            (side_s < dp_cur_s - 2.0f * noise ||
                             (double(side_s) <= double(dp_cur_s) + sib_dd_eff &&
                              sib_dd_eff > 0.05 * double(d_fo4)))) {
                            dc.feasible = false;
                            break;
                        }
                        if (i == 0 && un == chain0_net) {
                            dc.ext_pen += dd;
                            dc.ext_ds0 = std::max(dc.ext_ds0, ds);
                        } else {
                            if (std::isfinite(side_s) &&
                                std::isfinite(dp_cur_s) &&
                                double(side_s) - dd < double(dp_cur_s)) {
                                dc.ext_pen +=
                                    double(dp_cur_s) - (double(side_s) - dd);
                            }
                            if (ust.loads.size() >= 4u &&
                                std::isfinite(side_s) && side_s < 0.0f) {
                                dc.ext_pen +=
                                    0.15 * std::log2(double(ust.loads.size())) *
                                    dd;
                            }
                        }
                    }
                }
            }
            if (dc.feasible) {
                stage_cands[i].push_back(dc);
            }
        }
        if (stage_cands[i].empty()) {
            return out;
        }
    }

    // Run exact forward-slew Dynamic Programming across the L-stage path window
    // for 3 scale-anchored area-Lagrange profiles (aggressive, balanced, frugal).
    const std::array<double, 3> kAreaLambdas = {
        0.02 * double(d_fo4),
        0.10 * double(d_fo4),
        0.35 * double(d_fo4),
    };
    std::set<std::string> emitted_keys;

    for (double lambda_area : kAreaLambdas) {
        std::vector<std::vector<double>> dp_cost(L);
        std::vector<std::vector<float>> dp_slew(L);
        std::vector<std::vector<int>> dp_prev(L);
        for (size_t i = 0; i < L; ++i) {
            const size_t Ki = stage_cands[i].size();
            dp_cost[i].assign(Ki, kInf);
            dp_slew[i].assign(Ki, chain[i].orig_in_slew);
            dp_prev[i].assign(Ki, -1);
        }

        for (size_t c0 = 0; c0 < stage_cands[0].size(); ++c0) {
            const auto& sc = stage_cands[0][c0];
            dp_cost[0][c0] = sc.ext_pen + lambda_area * sc.norm_d_area;
            dp_slew[0][c0] =
                std::max(1e-12f, chain[0].orig_in_slew + sc.ext_ds0);
        }

        for (size_t i = 1; i < L; ++i) {
            const auto& prev_stg = chain[i - 1];
            const char* p_in_m =
                prev_stg.crit_in_iterm->getMTerm()->getConstName();
            const char* p_out_m =
                prev_stg.out_state->driver->getMTerm()->getConstName();
            const float wire_slew_off =
                chain[i].orig_in_slew - prev_stg.orig_out_slew;

            for (size_t ci = 0; ci < stage_cands[i].size(); ++ci) {
                const auto& cur_sc = stage_cands[i][ci];
                const float child_dc = cur_sc.cin_chain - orig_cin_chain[i];
                const float eff_cap =
                    std::max(1e-16f, prev_stg.out_state->capacitance + child_dc);

                double best_c = kInf;
                float best_in_slew = chain[i].orig_in_slew;
                int best_p = -1;

                for (size_t cp = 0; cp < stage_cands[i - 1].size(); ++cp) {
                    if (!std::isfinite(dp_cost[i - 1][cp])) {
                        continue;
                    }
                    const CellModel* pcm = stage_cands[i - 1][cp].cm;
                    if (pcm->max_cap > 0.0f && std::isfinite(pcm->max_cap) &&
                        eff_cap > pcm->max_cap * (1.0f - common.margin)) {
                        continue;
                    }
                    CellModel eval_p = *pcm;
                    eval_p.input = const_cast<sta::LibertyPort*>(
                        pcm->cell->findLibertyPort(p_in_m));
                    eval_p.output = const_cast<sta::LibertyPort*>(
                        pcm->cell->findLibertyPort(p_out_m));
                    if (!eval_p.input || !eval_p.output) {
                        continue;
                    }
                    const auto [dp_d, dp_s] = analysis.predictedTiming(
                        eval_p, eff_cap, dp_slew[i - 1][cp]);
                    if (!std::isfinite(dp_d) || !std::isfinite(dp_s)) {
                        continue;
                    }
                    // Guard parallel critical siblings on internal multi-fanout nets!
                    if (internal_has_crit_sib[i - 1] &&
                        dp_d > prev_stg.orig_delay + 0.05f * d_fo4) {
                        continue;
                    }
                    const double cand_cost = dp_cost[i - 1][cp] + double(dp_d) +
                                             cur_sc.ext_pen +
                                             lambda_area * cur_sc.norm_d_area;
                    if (cand_cost < best_c) {
                        best_c = cand_cost;
                        best_p = static_cast<int>(cp);
                        best_in_slew = std::max(1e-12f, dp_s + wire_slew_off);
                    }
                }
                dp_cost[i][ci] = best_c;
                dp_slew[i][ci] = best_in_slew;
                dp_prev[i][ci] = best_p;
            }
        }

        // Evaluate final stage L-1 + 1-hop exit slew bonus and backtrack!
        const auto& last_stg = chain[L - 1];
        const char* l_in_m = last_stg.crit_in_iterm->getMTerm()->getConstName();
        const char* l_out_m =
            last_stg.out_state->driver->getMTerm()->getConstName();
        int best_last = -1;
        double best_total_obj = kInf;
        for (size_t cl = 0; cl < stage_cands[L - 1].size(); ++cl) {
            if (!std::isfinite(dp_cost[L - 1][cl])) {
                continue;
            }
            const CellModel* lcm = stage_cands[L - 1][cl].cm;
            if (lcm->max_cap > 0.0f && std::isfinite(lcm->max_cap) &&
                last_stg.out_state->capacitance >
                    lcm->max_cap * (1.0f - common.margin)) {
                continue;
            }
            CellModel eval_l = *lcm;
            eval_l.input = const_cast<sta::LibertyPort*>(
                lcm->cell->findLibertyPort(l_in_m));
            eval_l.output = const_cast<sta::LibertyPort*>(
                lcm->cell->findLibertyPort(l_out_m));
            if (!eval_l.input || !eval_l.output) {
                continue;
            }
            const auto [dl, sl] = analysis.predictedTiming(
                eval_l, last_stg.out_state->capacitance, dp_slew[L - 1][cl]);
            if (!std::isfinite(dl) || !std::isfinite(sl)) {
                continue;
            }
            double exit_bonus = 0.0;
            const float out_ds = sl - last_stg.orig_out_slew;
            if (crit_next && std::isfinite(next_before_d)) {
                const float na =
                    next_pred(std::max(1e-12f, crit_next->input_slew + out_ds));
                if (std::isfinite(na)) {
                    exit_bonus = double(next_before_d - na);
                }
            } else if (seq_ep_inst && std::isfinite(seq_ep_before_chk) &&
                       out_ds < -0.5f * noise) {
                const float c1 = maxSetupOrRecoveryCheck(
                    sta, seq_ep_cell, seq_ep_port, seq_ep_inst,
                    std::max(1e-12f, seq_ep_orig_slew + out_ds));
                if (std::isfinite(c1)) {
                    exit_bonus = std::max(0.0, double(seq_ep_before_chk - c1));
                }
            }
            const double obj = dp_cost[L - 1][cl] + double(dl) - exit_bonus;
            if (obj < best_total_obj) {
                best_total_obj = obj;
                best_last = static_cast<int>(cl);
            }
        }
        if (best_last < 0) {
            continue;
        }

        std::vector<const CellModel*> chosen(L, nullptr);
        int cur_c = best_last;
        unsigned changed_cnt = 0;
        for (size_t idx = L; idx-- > 0;) {
            if (cur_c < 0) {
                chosen.clear();
                break;
            }
            chosen[idx] = stage_cands[idx][static_cast<size_t>(cur_c)].cm;
            if (chosen[idx]->master != chain[idx].inst->getMaster()) {
                ++changed_cnt;
            }
            cur_c = dp_prev[idx][static_cast<size_t>(cur_c)];
        }

        if (chosen.size() != L || changed_cnt < 2) {
            continue;
        }

        // Exact forward NLDM propagation across external driver + all L stages:
        std::unordered_map<odb::dbNet*, float> ext_cap_deltas;
        std::unordered_map<odb::dbNet*, float> ext_elmore;
        bool valid = true;
        double added_area = 0.0;
        double added_leak = 0.0;
        bool all_zero_disp = true;

        std::unordered_set<odb::dbNet*> internal_chain_nets;
        for (size_t i = 0; i + 1 < L; ++i) {
            internal_chain_nets.insert(chain[i].out_state->net);
        }

        for (size_t i = 0; i < L; ++i) {
            const auto& stg = chain[i];
            const auto* cm = chosen[i];
            added_area += detail::area(cm->master) -
                          detail::area(stg.inst->getMaster());
            added_leak += DesignAnalysis::cellLeakage(cm->cell) -
                          DesignAnalysis::cellLeakage(stg.orig_model.cell);
            if (cm->master->getWidth() != stg.inst->getMaster()->getWidth() ||
                cm->master->getHeight() != stg.inst->getMaster()->getHeight()) {
                all_zero_disp = false;
            }
            for (auto* pin : stg.inst->getITerms()) {
                if (pin->getIoType() != odb::dbIoType::INPUT ||
                    pin->getSigType().isSupply() || !pin->getNet()) {
                    continue;
                }
                const char* mname = pin->getMTerm()->getConstName();
                const auto* old_p = stg.orig_model.cell->findLibertyPort(mname);
                const auto* new_p = cm->cell->findLibertyPort(mname);
                if (!old_p || !new_p) {
                    valid = false;
                    break;
                }
                const float dc = new_p->capacitance(sta::MinMax::max()) -
                                 old_p->capacitance(sta::MinMax::max());
                auto* in_net = pin->getNet();
                if (std::abs(dc) > 1e-18f &&
                    !internal_chain_nets.contains(in_net)) {
                    ext_cap_deltas[in_net] += dc;
                    if (dc > 0.0f) {
                        const auto uit = net_to_state.find(in_net);
                        if (uit != net_to_state.end() && uit->second &&
                            uit->second->driver) {
                            auto* d_sta = network->dbToSta(uit->second->driver);
                            auto* p_sta = network->dbToSta(pin);
                            for (const auto* rf : {sta::RiseFall::rise(),
                                                   sta::RiseFall::fall()}) {
                                float wd = 0.0f;
                                bool ex = false;
                                sta->findElmore(d_sta, p_sta, rf,
                                                sta::MinMax::max(), wd, ex);
                                if (ex && std::isfinite(wd)) {
                                    ext_elmore[in_net] =
                                        std::max(ext_elmore[in_net], wd);
                                }
                            }
                        }
                    }
                }
            }
            if (!valid) {
                break;
            }
        }
        if (!valid) {
            continue;
        }

        // External upstream penalty on chain[0]'s input & ALL side inputs
        // (including Elmore wire RC & upstream sibling WNS guard!):
        double ext_up_penalty = 0.0;
        float chain0_ds = 0.0f;
        odb::dbNet* chain0_in_net = chain[0].crit_in_iterm->getNet();
        const float cur_s = fastPinMaxSlack(sta, network->dbToSta(state.driver));
        for (const auto& [un, dc] : ext_cap_deltas) {
            if (dc <= 0.0f) {
                continue;
            }
            const auto uit = net_to_state.find(un);
            if (uit == net_to_state.end() || !uit->second || !uit->second->driver) {
                continue;
            }
            const auto& ust = *uit->second;
            const auto umod = analysis.driverModel(ust);
            if (!umod.cell || !umod.output) {
                continue;
            }
            if (common.tolerances.check_drv && umod.max_cap > 0.0f &&
                std::isfinite(umod.max_cap) &&
                ust.capacitance + dc > umod.max_cap * (1.0f - common.margin)) {
                valid = false;
                break;
            }
            const float u_in_slew =
                umod.cell->hasSequentials()
                    ? pinMaxSlew(sta, ust.driver, ust.input_slew)
                    : ust.input_slew;
            const auto urf0 = analysis.predictedTimingRf(
                umod, ust.capacitance, u_in_slew, u_in_slew);
            const auto urf1 = analysis.predictedTimingRf(
                umod, ust.capacitance + dc, u_in_slew, u_in_slew);
            if (!urf0.has_r && !urf0.has_f) {
                continue;
            }
            const float em = ext_elmore.contains(un) ? ext_elmore[un] : 0.0f;
            const float wire_dd =
                (em > 0.0f && ust.capacitance > 0.0f)
                    ? (em * (dc / ust.capacitance))
                    : 0.0f;
            double u_gate_dd = 0.0;
            float u_gate_ds = 0.0f;
            if (urf0.has_r && urf1.has_r) {
                u_gate_dd =
                    std::max(u_gate_dd, double(urf1.delay_r - urf0.delay_r));
                u_gate_ds = std::max(u_gate_ds, urf1.slew_r - urf0.slew_r);
            }
            if (urf0.has_f && urf1.has_f) {
                u_gate_dd =
                    std::max(u_gate_dd, double(urf1.delay_f - urf0.delay_f));
                u_gate_ds = std::max(u_gate_ds, urf1.slew_f - urf0.slew_f);
            }
            const double dd = u_gate_dd + double(wire_dd);
            const float ds =
                std::max(0.0f, u_gate_ds) +
                (wire_dd > 0.0f ? 1.39f * wire_dd : 0.0f);
            const float side_s = fastPinMaxSlack(sta, network->dbToSta(ust.driver));
            // Reject if loading this upstream net degrades a strictly more
            // critical sibling cone OR heavily loads an equally-critical fork!
            const double sib_dd_eff = dd + 0.35 * double(std::max(0.0f, ds));
            if (sib_dd_eff > 0.5e-12 && ust.loads.size() >= 2u &&
                std::isfinite(side_s) && std::isfinite(cur_s) &&
                (side_s < cur_s - 2e-12f ||
                 (double(side_s) <= double(cur_s) + sib_dd_eff &&
                  sib_dd_eff > 3.0e-12))) {
                valid = false;
                break;
            }
            if (un == chain0_in_net) {
                ext_up_penalty = std::max(ext_up_penalty, dd);
                chain0_ds = std::max(0.0f, ds);
            } else {
                // Side input net on chain[k]: penalize if near-critical or
                // high-fanout negative-slack trunk!
                if (std::isfinite(side_s) && std::isfinite(cur_s) &&
                    double(side_s) - dd < double(cur_s)) {
                    ext_up_penalty = std::max(
                        ext_up_penalty,
                        double(cur_s) - (double(side_s) - dd));
                }
                if (ust.loads.size() >= 4u && std::isfinite(side_s) &&
                    side_s < 0.0f) {
                    ext_up_penalty +=
                        0.15 * std::log2(double(ust.loads.size())) * dd;
                }
            }
        }
        if (!valid) {
            continue;
        }

        double old_chain_delay = 0.0;
        double new_chain_delay = 0.0;
        double rf_worst_chain_gain = 0.0;
        float prev_ds = chain0_ds;
        float last_out_slew = state.slew;

        for (size_t i = 0; i < L; ++i) {
            const auto& stg = chain[i];
            const auto* cm = chosen[i];
            float dc_next = 0.0f;
            if (i + 1 < L) {
                const char* next_in_name =
                    chain[i + 1].crit_in_iterm->getMTerm()->getConstName();
                const auto* op =
                    chain[i + 1].orig_model.cell->findLibertyPort(next_in_name);
                const auto* np = chosen[i + 1]->cell->findLibertyPort(next_in_name);
                if (op && np) {
                    dc_next = np->capacitance(sta::MinMax::max()) -
                              op->capacitance(sta::MinMax::max());
                }
            }
            const float cap_i =
                std::max(1e-16f, stg.out_state->capacitance + dc_next);
            const float in_slew_i = std::max(1e-12f, stg.orig_in_slew + prev_ds);

            CellModel eval_m = *cm;
            eval_m.input = const_cast<sta::LibertyPort*>(cm->cell->findLibertyPort(
                stg.crit_in_iterm->getMTerm()->getConstName()));
            eval_m.output = const_cast<sta::LibertyPort*>(cm->cell->findLibertyPort(
                stg.out_state->driver->getMTerm()->getConstName()));
            if (!eval_m.input || !eval_m.output) {
                valid = false;
                break;
            }
            const auto rf_orig = analysis.predictedTimingRf(
                stg.orig_model, stg.out_state->capacitance, stg.orig_in_slew,
                stg.orig_in_slew);
            const auto rf_new = analysis.predictedTimingRf(
                eval_m, cap_i, in_slew_i, in_slew_i);
            const auto [di, si] =
                analysis.predictedTiming(eval_m, cap_i, in_slew_i);
            if (!std::isfinite(di) || !std::isfinite(si) ||
                (!rf_orig.has_r && !rf_orig.has_f) ||
                (!rf_new.has_r && !rf_new.has_f)) {
                valid = false;
                break;
            }
            // Guard parallel critical siblings on internal multi-fanout nets!
            if (internal_has_crit_sib[i] &&
                di > stg.orig_delay + 0.05f * d_fo4) {
                valid = false;
                break;
            }
            double stage_rf_gain = double(stg.orig_delay - di);
            if (rf_orig.has_r && rf_new.has_r && rf_orig.has_f && rf_new.has_f) {
                stage_rf_gain =
                    std::min(double(rf_orig.delay_r - rf_new.delay_r),
                             double(rf_orig.delay_f - rf_new.delay_f));
            } else if (rf_orig.has_r && rf_new.has_r) {
                stage_rf_gain = double(rf_orig.delay_r - rf_new.delay_r);
            } else if (rf_orig.has_f && rf_new.has_f) {
                stage_rf_gain = double(rf_orig.delay_f - rf_new.delay_f);
            }
            rf_worst_chain_gain += stage_rf_gain;
            // Also verify no secondary input pin of chain[i] regresses worse
            // than the chain output slack, AND clamp cumulative chain gain by
            // reconvergent secondary input arrival headroom:
            const float stg_out_s = fastPinMaxSlack(sta, network->dbToSta(stg.out_state->driver));
            const float crit_in_s = fastPinMaxSlack(sta, network->dbToSta(stg.crit_in_iterm));
            for (auto* pin : stg.inst->getITerms()) {
                if (pin == stg.crit_in_iterm ||
                    pin->getIoType() != odb::dbIoType::INPUT ||
                    pin->getSigType().isSupply() || !pin->getNet()) {
                    continue;
                }
                const char* pname = pin->getMTerm()->getConstName();
                auto* op_in = stg.orig_model.cell->findLibertyPort(pname);
                auto* np_in = cm->cell->findLibertyPort(pname);
                if (!op_in || !np_in) {
                    continue;
                }
                const float pslew = pinMaxSlew(sta, pin, stg.orig_in_slew);
                CellModel om_p = stg.orig_model;
                om_p.input = op_in;
                CellModel nm_p = eval_m;
                nm_p.input = np_in;
                const float od_p =
                    analysis.predictedDelay(om_p, stg.out_state->capacitance, pslew);
                const float nd_p = analysis.predictedDelay(nm_p, cap_i, pslew);
                if (std::isfinite(od_p) && std::isfinite(nd_p)) {
                    const float pin_s = fastPinMaxSlack(sta, network->dbToSta(pin));
                    if (nd_p > od_p + 2e-12f && std::isfinite(pin_s) &&
                        std::isfinite(stg_out_s) &&
                        pin_s - (nd_p - od_p) < stg_out_s) {
                        valid = false;
                        break;
                    }
                    if (std::isfinite(pin_s) && std::isfinite(crit_in_s)) {
                        const double side_cap =
                            std::max(0.0, double(pin_s - crit_in_s)) +
                            double(od_p - nd_p);
                        rf_worst_chain_gain =
                            std::min(rf_worst_chain_gain, side_cap);
                    }
                }
            }
            if (!valid) {
                break;
            }
            old_chain_delay += double(stg.orig_delay);
            new_chain_delay += double(di);
            prev_ds = si - stg.orig_out_slew;
            last_out_slew = si;
        }
        if (!valid) {
            continue;
        }

        double down_bonus = 0.0;
        const float out_ds = last_out_slew - chain[L - 1].orig_out_slew;
        if (crit_next && std::isfinite(next_before_d)) {
            const float next_after =
                next_pred(std::max(1e-12f, crit_next->input_slew + out_ds));
            if (std::isfinite(next_after)) {
                down_bonus = double(next_before_d - next_after);
            }
        } else if (seq_ep_inst && std::isfinite(seq_ep_before_chk) &&
                   out_ds < -0.5e-12f) {
            const float chk1 = maxSetupOrRecoveryCheck(
                sta, seq_ep_cell, seq_ep_port, seq_ep_inst,
                std::max(1e-12f, seq_ep_orig_slew + out_ds));
            if (std::isfinite(chk1)) {
                down_bonus = std::max(0.0, double(seq_ep_before_chk - chk1));
            }
        }

        const double total_gain =
            std::min(old_chain_delay - new_chain_delay, rf_worst_chain_gain) -
            ext_up_penalty + down_bonus;
        if (total_gain <= 0.15 * double(d_fo4)) {
            continue;
        }

        std::ostringstream key;
        key << "chain:";
        ChainResizeMove mv;
        for (size_t i = 0; i < L; ++i) {
            mv.locked_insts.push_back(chain[i].inst);
            mv.locked_nets.push_back(chain[i].out_state->net);
            if (chosen[i]->master != chain[i].inst->getMaster()) {
                mv.plan.replacements.push_back(
                    {chain[i].inst, chosen[i]->master});
                key << chain[i].inst->getId() << "->"
                    << chosen[i]->master->getName() << ";";
            }
        }
        if (mv.plan.replacements.size() < 2 ||
            !emitted_keys.insert(key.str()).second) {
            continue;
        }
        mv.action_key = key.str();
        mv.active_slack_gain = total_gain;
        mv.added_area = added_area;
        mv.added_leakage = added_leak;
        mv.zero_displacement = all_zero_disp;
        for (const auto& [un, dc] : ext_cap_deltas) {
            if (dc > 0.0f) {
                mv.upstream_cap_deltas.emplace_back(un, dc);
            }
        }
        out.push_back(std::move(mv));
    }
    return out;
}

// =============================================================================
// Operator 9: 64-Bit Truth-Table-Verified Local Boolean Restructuring
//   (InvPairBypass + AssociativePinPush + GateInvFusion)
// =============================================================================

void LogicTruthCache::ensureBuilt(const DesignAnalysis& analysis,
                                  sta::dbSta* /*sta*/) {
    if (built_) {
        return;
    }
    built_ = true;
    const std::array<int, 6> id_perm{0, 1, 2, 3, 4, 5};

    for (const auto& cm : analysis.cellChoices()) {
        if (!cm.master || !cm.cell || cm.cell->hasSequentials() ||
            cm.cell->isClockGate() || cm.cell->isIsolationCell() ||
            cm.cell->isLevelShifter() ||
            isDelayMasterName(cm.master->getName())) {
            continue;
        }
        std::vector<const sta::LibertyPort*> ins;
        const sta::LibertyPort* out_p = nullptr;
        bool valid = true;
        sta::LibertyCellPortIterator p_it(cm.cell);
        while (p_it.hasNext()) {
            const auto* p = p_it.next();
            if (!p || p->isPwrGnd()) {
                continue;
            }
            const auto* dir = p->direction();
            if (!dir) {
                valid = false;
                break;
            }
            if (dir->isInput()) {
                if (!cm.master->findMTerm(p->name().c_str())) {
                    valid = false;
                    break;
                }
                ins.push_back(p);
            } else if (dir->isOutput()) {
                if (out_p || !p->function() || p->tristateEnable() ||
                    !cm.master->findMTerm(p->name().c_str())) {
                    valid = false;
                    break;
                }
                out_p = p;
            } else {
                valid = false;
                break;
            }
        }
        if (!valid || !out_p || ins.empty() || ins.size() > 4) {
            continue;
        }
        std::sort(ins.begin(), ins.end(),
                  [](const sta::LibertyPort* a, const sta::LibertyPort* b) {
                      return a->name() < b->name();
                  });
        const uint64_t mask = (uint64_t(1) << (1u << ins.size())) - 1u;
        bool ok = true;
        const uint64_t tt =
            evalFuncTruth(out_p->function(), ins, id_perm, mask, ok);
        if (!ok) {
            continue;
        }
        CellTruthEntry entry;
        entry.master = cm.master;
        entry.cell = cm.cell;
        entry.out_port = out_p;
        entry.in_ports = std::move(ins);
        entry.truth = tt;
        entry.area = cm.area;
        entry.max_cap = cm.max_cap;
        by_inputs_[entry.in_ports.size()].push_back(std::move(entry));
    }
}

const std::vector<LogicTruthCache::CellTruthEntry>&
LogicTruthCache::entriesForInputCount(size_t n_in) const {
    static const std::vector<CellTruthEntry> kEmpty;
    if (n_in == 0 || n_in >= by_inputs_.size()) {
        return kEmpty;
    }
    return by_inputs_[n_in];
}

bool applyLogicRestructure(sta::dbSta* sta, const LogicRestructurePlan& plan,
                           const std::string& new_inst_name,
                           odb::dbInst*& out_created_inst) {
    out_created_inst = nullptr;
    if (!sta) {
        return false;
    }
    auto* db_net = sta->getDbNetwork();

    if (plan.kind == RestructureKind::AssociativePinPush) {
        auto* p1 = plan.late_pin_on_g1;
        auto* p2 = plan.early_pin_on_g2;
        if (!p1 || !p2 || p1 == p2) {
            return false;
        }
        auto* g1 = p1->getInst();
        auto* g2 = p2->getInst();
        if (!g1 || !g2 || g1 == g2 || g1->isFixed() || g2->isFixed() ||
            g1->isDoNotTouch() || g2->isDoNotTouch() ||
            hasHierarchicalPins(g1) || hasHierarchicalPins(g2)) {
            return false;
        }
        auto* n1 = p1->getNet();
        auto* n2 = p2->getNet();
        if (!n1 || !n2 || n1 == n2 || n1->isDoNotTouch() ||
            n2->isDoNotTouch() || n1->isSpecial() || n2->isSpecial()) {
            return false;
        }
        sta::Pin* sp1 = db_net->dbToSta(p1);
        sta::Pin* sp2 = db_net->dbToSta(p2);
        sta->disconnectPin(sp1);
        sta->disconnectPin(sp2);
        db_net->connectPin(sp1, db_net->dbToSta(n2));
        db_net->connectPin(sp2, db_net->dbToSta(n1));
        return true;
    }

    if (plan.kind == RestructureKind::InvPairBypass) {
        if (!plan.inv1 || !plan.inv2 || plan.inv1 == plan.inv2 ||
            !plan.survivor_net || !plan.mid_net || !plan.out_net) {
            return false;
        }
        if (plan.inv1->isFixed() || plan.inv2->isFixed() ||
            plan.inv1->isDoNotTouch() || plan.inv2->isDoNotTouch() ||
            plan.survivor_net->isDoNotTouch() || plan.mid_net->isDoNotTouch() ||
            plan.out_net->isDoNotTouch() || !plan.mid_net->getBTerms().empty() ||
            !plan.out_net->getBTerms().empty() ||
            hasHierarchicalPins(plan.inv1) || hasHierarchicalPins(plan.inv2)) {
            return false;
        }
        std::vector<odb::dbITerm*> move_loads;
        for (auto* it : plan.out_net->getITerms()) {
            if (it->getInst() != plan.inv2) {
                if (it->getModNet() != nullptr) {
                    return false;
                }
                move_loads.push_back(it);
            }
        }
        // Ensure mid_net has no other loads besides inv2:
        for (auto* it : plan.mid_net->getITerms()) {
            if (it->getInst() != plan.inv1 && it->getInst() != plan.inv2) {
                return false;
            }
        }
        sta::Net* surv_sta = db_net->dbToSta(plan.survivor_net);
        for (auto* inv : {plan.inv2, plan.inv1}) {
            for (auto* it : inv->getITerms()) {
                if (!it->getSigType().isSupply() && it->getNet()) {
                    sta->disconnectPin(db_net->dbToSta(it));
                }
            }
        }
        for (auto* ld : move_loads) {
            sta::Pin* sp = db_net->dbToSta(ld);
            sta->disconnectPin(sp);
            sta->connectPin(db_net->dbToSta(ld->getInst()), db_net->port(sp),
                            surv_sta);
        }
        sta->deleteInstance(db_net->dbToSta(plan.inv2));
        sta->deleteInstance(db_net->dbToSta(plan.inv1));
        if (plan.out_net->getITerms().empty() &&
            plan.out_net->getBTerms().empty()) {
            odb::dbNet::destroy(plan.out_net);
        }
        if (plan.mid_net->getITerms().empty() &&
            plan.mid_net->getBTerms().empty()) {
            odb::dbNet::destroy(plan.mid_net);
        }
        if (plan.upstream_driver_replacement &&
            !replaceCell(*plan.upstream_driver_replacement)) {
            return false;
        }
        return true;
    }

    if (plan.kind == RestructureKind::GateInvFusion) {
        if (!plan.g1_inst || !plan.inv_inst || plan.g1_inst == plan.inv_inst ||
            !plan.fused_master || !plan.mid_net || !plan.out_net ||
            plan.fused_out_mterm.empty() || plan.fused_inputs.empty()) {
            return false;
        }
        if (plan.g1_inst->isFixed() || plan.inv_inst->isFixed() ||
            plan.g1_inst->isDoNotTouch() || plan.inv_inst->isDoNotTouch() ||
            plan.mid_net->isDoNotTouch() || plan.out_net->isDoNotTouch() ||
            !plan.mid_net->getBTerms().empty() ||
            hasHierarchicalPins(plan.g1_inst) ||
            hasHierarchicalPins(plan.inv_inst)) {
            return false;
        }
        for (auto* it : plan.mid_net->getITerms()) {
            if (it->getInst() != plan.g1_inst && it->getInst() != plan.inv_inst) {
                return false;
            }
        }
        auto* fused_lib =
            db_net->libertyCell(db_net->dbToSta(plan.fused_master));
        if (!fused_lib) {
            return false;
        }
        const auto* out_lport =
            fused_lib->findLibertyPort(plan.fused_out_mterm.c_str());
        if (!out_lport) {
            return false;
        }
        int gx = 0, gy = 0;
        plan.g1_inst->getLocation(gx, gy);
        const auto g_orient = plan.g1_inst->getOrient();
        const bool same_fp =
            plan.fused_master->getWidth() <=
                plan.g1_inst->getMaster()->getWidth() &&
            plan.fused_master->getHeight() ==
                plan.g1_inst->getMaster()->getHeight();

        sta::Instance* parent = db_net->topInstance();
        auto* block = plan.g1_inst->getBlock();
        const std::string eff_inst_name =
            makeUniqueInstName(block, new_inst_name);
        sta::Instance* fused_sta =
            sta->makeInstance(eff_inst_name.c_str(), fused_lib, parent);
        if (!fused_sta) {
            return false;
        }
        odb::dbInst* fused_db = db_net->staToDb(fused_sta);
        if (!fused_db) {
            return false;
        }
        fused_db->setOrient(g_orient);
        fused_db->setLocation(gx, gy);
        fused_db->setPlacementStatus(odb::dbPlacementStatus::PLACED);

        // Disconnect inv_inst and g1_inst signal pins first so out_net has no driver:
        for (auto* inst : {plan.inv_inst, plan.g1_inst}) {
            for (auto* it : inst->getITerms()) {
                if (!it->getSigType().isSupply() && it->getNet()) {
                    sta->disconnectPin(db_net->dbToSta(it));
                }
            }
        }

        // Connect fused_inst inputs and output directly to existing out_net:
        for (const auto& [mname, src_net] : plan.fused_inputs) {
            auto* lp = fused_lib->findLibertyPort(mname.c_str());
            if (!lp || !src_net) {
                return false;
            }
            sta->connectPin(fused_sta, lp, db_net->dbToSta(src_net));
        }
        sta->connectPin(fused_sta, const_cast<sta::LibertyPort*>(out_lport),
                        db_net->dbToSta(plan.out_net));

        sta->deleteInstance(db_net->dbToSta(plan.inv_inst));
        sta->deleteInstance(db_net->dbToSta(plan.g1_inst));
        if (plan.mid_net->getITerms().empty() &&
            plan.mid_net->getBTerms().empty()) {
            odb::dbNet::destroy(plan.mid_net);
        }
        if (!same_fp) {
            out_created_inst = fused_db;
        }
        return true;
    }

    return false;
}

// TODO(logic-restructure / ABC integration):
//   Keep this probe strictly limited to exact fanout-1 local peepholes until
//   ABC is integrated into the Post-CTS repair loop. Do NOT expand ad-hoc
//   hand-written remapping templates here; general K-cut extraction, AIG
//   arrival-driven balancing/decomposition, and library technology remapping
//   under live physical wire-load models belong in an ABC-backed operator.
std::vector<LogicRestructureMove> probeLogicRestructureMoves(
    DesignAnalysis& analysis, CellCandidates& cells,
    LogicTruthCache& truth_cache, sta::dbSta* sta, const NetState& state,
    const std::unordered_map<odb::dbNet*, const NetState*>& net_to_state,
    const std::unordered_map<odb::dbInst*, const NetState*>& /*driven_by_inst*/,
    const std::function<float(odb::dbObject*, float)>& active_load_slack,
    const RepairCommonOptions& common, bool zero_displacement_only,
    float wns_guard_floor) {
    std::vector<LogicRestructureMove> out;
    if (!common.actions.resize || !state.driver || !sta->graph()) {
        return out;
    }
    auto* network = sta->getDbNetwork();
    auto* sdc = sta->cmdMode()->sdc();
    auto* cur_inst = state.driver->getInst();
    if (!cur_inst || cur_inst->isFixed() || cur_inst->isDoNotTouch() ||
        analysis.resizeExcluded(cur_inst) || hasHierarchicalPins(cur_inst) ||
        sdc->isConstrained(network->dbToSta(cur_inst)) ||
        sdc->isConstrained(network->dbToSta(state.net))) {
        return out;
    }
    const CellModel cur_mod = analysis.driverModel(state);
    if (!cur_mod.cell || !cur_mod.output || cur_mod.cell->hasSequentials() ||
        cur_mod.cell->isClockGate() || cur_mod.cell->isIsolationCell() ||
        cur_mod.cell->isLevelShifter() ||
        isDelayMasterName(cur_inst->getMaster()->getName())) {
        return out;
    }

    truth_cache.ensureBuilt(analysis, sta);
    const std::array<int, 6> id_perm{0, 1, 2, 3, 4, 5};

    // -------------------------------------------------------------------------
    // Case A & B: cur_inst is an Inverter driven by fanout-1 internal net n_mid
    //   Case A: n_mid is driven by another Inverter inv1 -> InvPairBypass!
    //   Case B: n_mid is driven by combinational gate g1 -> GateInvFusion!
    // -------------------------------------------------------------------------
    if (cur_mod.cell->isInverter()) {
        sta::LibertyPort *inv2_in_p = nullptr, *inv2_out_p = nullptr;
        cur_mod.cell->bufferPorts(inv2_in_p, inv2_out_p);
        auto* inv2_in_it =
            inv2_in_p ? cur_inst->findITerm(inv2_in_p->name().c_str()) : nullptr;
        odb::dbNet* mid_net = inv2_in_it ? inv2_in_it->getNet() : nullptr;
        const auto mid_it =
            mid_net ? net_to_state.find(mid_net) : net_to_state.end();
        if (inv2_in_it && mid_net && mid_it != net_to_state.end() &&
            mid_it->second && mid_it->second->driver &&
            mid_it->second->loads.size() == 1 &&
            mid_net->getBTerms().empty() && !mid_net->isDoNotTouch() &&
            !mid_net->isSpecial() &&
            !sdc->isConstrained(network->dbToSta(mid_net))) {
            const NetState& mid_st = *mid_it->second;
            auto* g1_inst = mid_st.driver->getInst();
            if (g1_inst && g1_inst != cur_inst && !g1_inst->isFixed() &&
                !g1_inst->isDoNotTouch() && !analysis.resizeExcluded(g1_inst) &&
                !hasHierarchicalPins(g1_inst) &&
                !sdc->isConstrained(network->dbToSta(g1_inst))) {
                const CellModel g1_mod = analysis.driverModel(mid_st);

                // --- Subcase A: Double-Inverter Bypass (INV_1 -> INV_2) ---
                if (!zero_displacement_only && common.actions.buffer &&
                    g1_mod.cell && g1_mod.cell->isInverter() &&
                    !isDelayMasterName(g1_inst->getMaster()->getName()) &&
                    state.net->getBTerms().empty()) {
                    bool all_iterm_loads = true;
                    for (const auto& ld : state.loads) {
                        if (ld.term->getObjectType() != odb::dbITermObj ||
                            static_cast<odb::dbITerm*>(ld.term)->getModNet() !=
                                nullptr) {
                            all_iterm_loads = false;
                            break;
                        }
                    }
                    sta::LibertyPort *inv1_in_p = nullptr, *inv1_out_p = nullptr;
                    g1_mod.cell->bufferPorts(inv1_in_p, inv1_out_p);
                    auto* inv1_in_it =
                        inv1_in_p ? g1_inst->findITerm(inv1_in_p->name().c_str())
                                  : nullptr;
                    odb::dbNet* surv_net =
                        inv1_in_it ? inv1_in_it->getNet() : nullptr;
                    const auto surv_it = surv_net ? net_to_state.find(surv_net)
                                                  : net_to_state.end();
                    if (all_iterm_loads && surv_net && surv_net != mid_net &&
                        surv_net != state.net && !surv_net->isDoNotTouch() &&
                        !surv_net->isSpecial() &&
                        surv_it != net_to_state.end() && surv_it->second &&
                        surv_it->second->driver) {
                        const NetState& surv_st = *surv_it->second;
                        const size_t surv_merged =
                            (surv_st.loads.empty() ? 0u
                                                   : (surv_st.loads.size() - 1u)) +
                            state.loads.size();
                        const double eff_surv_flim =
                            effectiveMaxLoads(surv_st, common.max_fanout);
                        const double surv_unbuf_flim =
                            (surv_st.fanout_ratio <= 1.0f &&
                             surv_merged <= surv_st.loads.size())
                                ? double(surv_st.loads.size())
                                : eff_surv_flim;
                        if (double(surv_merged) <= surv_unbuf_flim) {
                            const CellModel surv_mod =
                                analysis.driverModel(surv_st);
                            auto* surv_drv_v = sta->graph()->pinDrvrVertex(
                                network->dbToSta(surv_st.driver));
                            const float at_surv =
                                surv_drv_v
                                    ? fastVertexMaxArrival(sta, surv_drv_v, sta::RiseFallBoth::riseFall())
                                    : kInf;
                            const float inv1_cin =
                                inv1_in_p->capacitance(sta::MinMax::max());
                            const float merged_cap = std::max(
                                1e-16f, surv_st.capacitance - inv1_cin +
                                            state.capacitance);
                            const float surv_in_slew =
                                surv_mod.cell && surv_mod.cell->hasSequentials()
                                    ? pinMaxSlew(sta, surv_st.driver,
                                                 surv_st.input_slew)
                                    : surv_st.input_slew;
                            const auto [sd0, ss0] = analysis.predictedTiming(
                                surv_mod, surv_st.capacitance, surv_in_slew);
                            const auto [sd1, ss1] = analysis.predictedTiming(
                                surv_mod, merged_cap, surv_in_slew);
                            if (std::isfinite(at_surv) && std::isfinite(sd0) &&
                                std::isfinite(sd1) &&
                                (!surv_mod.max_cap ||
                                 !std::isfinite(surv_mod.max_cap) ||
                                 merged_cap <= surv_mod.max_cap * 0.95f)) {
                                const double drv_dd = double(sd1 - sd0);
                                double b_act = kInf, a_act = kInf, a_real = kInf;
                                for (const auto& ld : state.loads) {
                                    auto* lp = network->dbToSta(ld.term);
                                    const float rs = fastPinMaxSlack(sta, lp);
                                    const float as =
                                        active_load_slack
                                            ? active_load_slack(ld.term, rs)
                                            : rs;
                                    b_act = std::min(b_act, double(as));
                                    auto* lv = sta->graph()->pinLoadVertex(lp);
                                    const float atl =
                                        lv ? fastVertexMaxArrival(sta, lv, sta::RiseFallBoth::riseFall())
                                           : at_surv;
                                    const double old_sub =
                                        std::max(0.0, double(atl - at_surv));
                                    // Direct wire delay conservatively ~15ps + drv_dd:
                                    const double new_sub = drv_dd + 12e-12;
                                    const double g = old_sub - new_sub;
                                    a_act = std::min(a_act, double(as) + g);
                                    a_real = std::min(a_real, double(rs) + g);
                                }
                                // Check side loads on surv_net too:
                                for (const auto& sld : surv_st.loads) {
                                    if (sld.term == inv1_in_it) {
                                        continue;
                                    }
                                    auto* sp = network->dbToSta(sld.term);
                                    const float srs = fastPinMaxSlack(sta, sp);
                                    const float sas =
                                        active_load_slack
                                            ? active_load_slack(sld.term, srs)
                                            : srs;
                                    a_act =
                                        std::min(a_act, double(sas) - drv_dd);
                                    a_real =
                                        std::min(a_real, double(srs) - drv_dd);
                                }
                                if (std::isfinite(a_act) &&
                                    (!std::isfinite(wns_guard_floor) ||
                                     a_real >= double(wns_guard_floor)) &&
                                    a_act - b_act > 8e-12) {
                                    LogicRestructureMove mv;
                                    mv.plan.kind =
                                        RestructureKind::InvPairBypass;
                                    mv.plan.inv1 = g1_inst;
                                    mv.plan.inv2 = cur_inst;
                                    mv.plan.survivor_net = surv_net;
                                    mv.plan.mid_net = mid_net;
                                    mv.plan.out_net = state.net;
                                    mv.action_key =
                                        "inv2bypass:" +
                                        std::to_string(g1_inst->getId()) + ":" +
                                        std::to_string(cur_inst->getId());
                                    mv.active_slack_gain = a_act - b_act;
                                    mv.real_after_min_slack = a_real;
                                    mv.added_area = -(
                                        detail::area(g1_inst->getMaster()) +
                                        detail::area(cur_inst->getMaster()));
                                    mv.added_leakage = -(
                                        DesignAnalysis::cellLeakage(g1_mod.cell) +
                                        DesignAnalysis::cellLeakage(
                                            cur_mod.cell));
                                    mv.zero_displacement = true;
                                    mv.locked_insts = {
                                        g1_inst, cur_inst,
                                        surv_st.driver->getInst()};
                                    mv.locked_nets = {surv_net, mid_net,
                                                      state.net};
                                    out.push_back(std::move(mv));
                                }
                            }
                        }
                    }
                }

                // --- Subcase B: Gate + Inverter Fusion (Gate -> INV => ~Gate) ---
                if (g1_mod.cell && g1_mod.output &&
                    !g1_mod.cell->hasSequentials() &&
                    !g1_mod.cell->isBuffer() && !g1_mod.cell->isInverter() &&
                    !analysis.protectedInputs(g1_inst, false) &&
                    g1_mod.output->function() &&
                    !g1_mod.output->tristateEnable()) {
                    std::vector<std::pair<const sta::LibertyPort*, odb::dbITerm*>>
                        g1_ins;
                    bool g1_ok = true;
                    for (auto* pin : g1_inst->getITerms()) {
                        if (pin->getSigType().isSupply()) {
                            continue;
                        }
                        if (pin->getIoType() == odb::dbIoType::INPUT) {
                            auto* lp = g1_mod.cell->findLibertyPort(
                                pin->getMTerm()->getConstName());
                            if (!lp || !pin->getNet() ||
                                pin->getNet()->isDoNotTouch() ||
                                pin->getModNet() != nullptr) {
                                g1_ok = false;
                                break;
                            }
                            g1_ins.emplace_back(lp, pin);
                        } else if (pin != mid_st.driver) {
                            g1_ok = false;
                            break;
                        }
                    }
                    if (g1_ok && g1_ins.size() >= 2 && g1_ins.size() <= 4) {
                        std::sort(g1_ins.begin(), g1_ins.end(),
                                  [](const auto& a, const auto& b) {
                                      return a.first->name() < b.first->name();
                                  });
                        std::vector<const sta::LibertyPort*> g1_ports;
                        for (const auto& pr : g1_ins) {
                            g1_ports.push_back(pr.first);
                        }
                        const size_t k = g1_ports.size();
                        const uint64_t mask = (uint64_t(1) << (1u << k)) - 1u;
                        bool tt_ok = true;
                        const uint64_t g1_tt = evalFuncTruth(
                            g1_mod.output->function(), g1_ports, id_perm, mask,
                            tt_ok);
                        const uint64_t want_tt = (~g1_tt) & mask;

                        // Current 2-stage arrival span from g1 worst input to inv2 out:
                        odb::dbITerm* crit_g1_in = g1_ins[0].second;
                        float worst_s = kInf;
                        for (const auto& pr : g1_ins) {
                            const float s = fastPinMaxSlack(sta, network->dbToSta(pr.second));
                            if (s < worst_s) {
                                worst_s = s;
                                crit_g1_in = pr.second;
                            }
                        }
                        auto* g1_in_v = sta->graph()->pinLoadVertex(
                            network->dbToSta(crit_g1_in));
                        auto* inv2_out_v = sta->graph()->pinDrvrVertex(
                            network->dbToSta(state.driver));
                        const float at_in =
                            g1_in_v ? fastVertexMaxArrival(sta, g1_in_v, sta::RiseFallBoth::riseFall())
                                    : kInf;
                        const float at_out =
                            inv2_out_v ? fastVertexMaxArrival(sta, inv2_out_v, sta::RiseFallBoth::riseFall())
                                       : kInf;
                        const float orig_2stage_d = at_out - at_in;

                        if (tt_ok && std::isfinite(orig_2stage_d) &&
                            orig_2stage_d > 35e-12f) {
                            const float in_slew =
                                pinMaxSlew(sta, crit_g1_in, mid_st.input_slew);
                            const LogicTruthCache::CellTruthEntry* best_e =
                                nullptr;
                            std::array<int, 6> best_perm{};
                            double best_gain = 10e-12;
                            std::unordered_map<odb::dbNet*, float> best_dc;

                            for (const auto& cand :
                                 truth_cache.entriesForInputCount(k)) {
                                if (zero_displacement_only &&
                                    (cand.master->getWidth() >
                                         g1_inst->getMaster()->getWidth() ||
                                     cand.master->getHeight() !=
                                         g1_inst->getMaster()->getHeight())) {
                                    continue;
                                }
                                if (cand.max_cap > 0.0f &&
                                    std::isfinite(cand.max_cap) &&
                                    state.capacitance > cand.max_cap * 0.94f) {
                                    continue;
                                }
                                // Find an input permutation perm[0..k-1] mapping
                                // cand.in_ports[j] -> g1_ins[perm[j]]!
                                std::array<int, 4> p_idx{0, 1, 2, 3};
                                do {
                                    std::array<int, 6> perm{0, 1, 2, 3, 4, 5};
                                    for (size_t j = 0; j < k; ++j) {
                                        perm[j] = p_idx[j];
                                    }
                                    bool pok = true;
                                    const uint64_t c_tt = evalFuncTruth(
                                        cand.out_port->function(), cand.in_ports,
                                        perm, mask, pok);
                                    if (!pok || c_tt != want_tt) {
                                        continue;
                                    }
                                    // Identify which cand input receives crit_g1_in:
                                    const sta::LibertyPort* crit_cand_in =
                                        nullptr;
                                    std::unordered_map<odb::dbNet*, float> dc_map;
                                    for (size_t j = 0; j < k; ++j) {
                                        const auto& src =
                                            g1_ins[static_cast<size_t>(perm[j])];
                                        if (src.second == crit_g1_in) {
                                            crit_cand_in = cand.in_ports[j];
                                        }
                                        const float dc =
                                            cand.in_ports[j]->capacitance(
                                                sta::MinMax::max()) -
                                            src.first->capacitance(
                                                sta::MinMax::max());
                                        if (std::abs(dc) > 1e-18f) {
                                            dc_map[src.second->getNet()] += dc;
                                        }
                                    }
                                    if (!crit_cand_in) {
                                        continue;
                                    }
                                    double up_pen = 0.0;
                                    for (const auto& [un, dc] : dc_map) {
                                        if (dc <= 0.0f) {
                                            continue;
                                        }
                                        if (const auto uit =
                                                net_to_state.find(un);
                                            uit != net_to_state.end() &&
                                            uit->second &&
                                            uit->second->driver) {
                                            const auto umod =
                                                analysis.driverModel(
                                                    *uit->second);
                                            const auto [ud0, us0] =
                                                analysis.predictedTiming(
                                                    umod,
                                                    uit->second->capacitance,
                                                    uit->second->input_slew);
                                            const auto [ud1, us1] =
                                                analysis.predictedTiming(
                                                    umod,
                                                    uit->second->capacitance +
                                                        dc,
                                                    uit->second->input_slew);
                                            if (std::isfinite(ud0) &&
                                                std::isfinite(ud1)) {
                                                up_pen = std::max(
                                                    up_pen, double(ud1 - ud0));
                                            }
                                        }
                                    }
                                    CellModel em;
                                    em.master = cand.master;
                                    em.cell =
                                        const_cast<sta::LibertyCell*>(cand.cell);
                                    em.input = const_cast<sta::LibertyPort*>(
                                        crit_cand_in);
                                    em.output = const_cast<sta::LibertyPort*>(
                                        cand.out_port);
                                    const auto [fd, fs] =
                                        analysis.predictedTiming(
                                            em, state.capacitance, in_slew);
                                    if (!std::isfinite(fd)) {
                                        continue;
                                    }
                                    const double gain =
                                        double(orig_2stage_d - fd) - up_pen;
                                    if (gain > best_gain) {
                                        best_gain = gain;
                                        best_e = &cand;
                                        best_perm = perm;
                                        best_dc = std::move(dc_map);
                                    }
                                } while (std::next_permutation(
                                    p_idx.begin(), p_idx.begin() + k));
                            }

                            if (best_e) {
                                LogicRestructureMove mv;
                                mv.plan.kind = RestructureKind::GateInvFusion;
                                mv.plan.g1_inst = g1_inst;
                                mv.plan.inv_inst = cur_inst;
                                mv.plan.fused_master = best_e->master;
                                mv.plan.mid_net = mid_net;
                                mv.plan.out_net = state.net;
                                mv.plan.fused_out_mterm =
                                    best_e->out_port->name();
                                for (size_t j = 0; j < k; ++j) {
                                    const auto& src = g1_ins[static_cast<size_t>(
                                        best_perm[j])];
                                    mv.plan.fused_inputs.emplace_back(
                                        best_e->in_ports[j]->name(),
                                        src.second->getNet());
                                }
                                mv.action_key =
                                    "fusion:" +
                                    std::to_string(g1_inst->getId()) + "+" +
                                    std::to_string(cur_inst->getId()) + "->" +
                                    best_e->master->getName();
                                mv.active_slack_gain = best_gain;
                                mv.real_after_min_slack =
                                    double(worst_s) + best_gain;
                                mv.added_area =
                                    best_e->area -
                                    (detail::area(g1_inst->getMaster()) +
                                     detail::area(cur_inst->getMaster()));
                                mv.added_leakage =
                                    DesignAnalysis::cellLeakage(best_e->cell) -
                                    (DesignAnalysis::cellLeakage(g1_mod.cell) +
                                     DesignAnalysis::cellLeakage(cur_mod.cell));
                                mv.zero_displacement =
                                    best_e->master->getWidth() <=
                                        g1_inst->getMaster()->getWidth() &&
                                    best_e->master->getHeight() ==
                                        g1_inst->getMaster()->getHeight();
                                mv.locked_insts = {g1_inst, cur_inst};
                                mv.locked_nets = {mid_net, state.net};
                                for (const auto& [un, dc] : best_dc) {
                                    if (dc > 0.0f) {
                                        mv.upstream_cap_deltas.emplace_back(un,
                                                                            dc);
                                    }
                                }
                                out.push_back(std::move(mv));
                            }
                        }
                    }
                }
            }
        }
    }

    // -------------------------------------------------------------------------
    // Case C: Associative 2-Level Late-Signal Push (G1 -> G2, fanout(G1) == 1)
    //   Swaps critical late input on G1 with early input on G2 when the 64-bit
    //   composed truth table F_G2(F_G1(...)) is 100% invariant!
    // -------------------------------------------------------------------------
    if (!cur_mod.cell->isBuffer() && !cur_mod.cell->isInverter() &&
        cur_mod.output->function() && !cur_mod.output->tristateEnable() &&
        !analysis.protectedInputs(cur_inst, false)) {
        std::vector<std::pair<const sta::LibertyPort*, odb::dbITerm*>> g2_ins;
        bool g2_ok = true;
        for (auto* pin : cur_inst->getITerms()) {
            if (pin->getSigType().isSupply()) {
                continue;
            }
            if (pin->getIoType() == odb::dbIoType::INPUT) {
                auto* lp =
                    cur_mod.cell->findLibertyPort(pin->getMTerm()->getConstName());
                if (!lp || !pin->getNet() || pin->getNet()->isDoNotTouch() ||
                    pin->getNet()->isSpecial() || pin->getModNet() != nullptr) {
                    g2_ok = false;
                    break;
                }
                g2_ins.emplace_back(lp, pin);
            } else if (pin != state.driver) {
                g2_ok = false;
                break;
            }
        }
        if (g2_ok && g2_ins.size() >= 2 && g2_ins.size() <= 4) {
            // Find the critical input pin p_mid on G2:
            size_t mid_idx = 0;
            float worst_g2_s = kInf;
            for (size_t i = 0; i < g2_ins.size(); ++i) {
                const float rs = fastPinMaxSlack(sta, network->dbToSta(g2_ins[i].second));
                const float as =
                    active_load_slack ? active_load_slack(g2_ins[i].second, rs) : rs;
                if (as < worst_g2_s) {
                    worst_g2_s = as;
                    mid_idx = i;
                }
            }
            odb::dbITerm* p_mid = g2_ins[mid_idx].second;
            odb::dbNet* mid_net = p_mid->getNet();
            const auto mid_it = net_to_state.find(mid_net);
            if (mid_it != net_to_state.end() && mid_it->second &&
                mid_it->second->driver && mid_it->second->loads.size() == 1 &&
                mid_net->getBTerms().empty() &&
                !sdc->isConstrained(network->dbToSta(mid_net))) {
                const NetState& mid_st = *mid_it->second;
                auto* g1_inst = mid_st.driver->getInst();
                if (g1_inst && g1_inst != cur_inst && !g1_inst->isFixed() &&
                    !g1_inst->isDoNotTouch() &&
                    !analysis.resizeExcluded(g1_inst) &&
                    !hasHierarchicalPins(g1_inst) &&
                    !analysis.protectedInputs(g1_inst, false) &&
                    !sdc->isConstrained(network->dbToSta(g1_inst))) {
                    const CellModel g1_mod = analysis.driverModel(mid_st);
                    if (g1_mod.cell && g1_mod.output &&
                        !g1_mod.cell->hasSequentials() &&
                        !g1_mod.cell->isBuffer() &&
                        !g1_mod.cell->isInverter() &&
                        g1_mod.output->function() &&
                        !g1_mod.output->tristateEnable()) {
                        std::vector<
                            std::pair<const sta::LibertyPort*, odb::dbITerm*>>
                            g1_ins;
                        bool g1_ok = true;
                        for (auto* pin : g1_inst->getITerms()) {
                            if (pin->getSigType().isSupply()) {
                                continue;
                            }
                            if (pin->getIoType() == odb::dbIoType::INPUT) {
                                auto* lp = g1_mod.cell->findLibertyPort(
                                    pin->getMTerm()->getConstName());
                                if (!lp || !pin->getNet() ||
                                    pin->getNet()->isDoNotTouch() ||
                                    pin->getNet()->isSpecial() ||
                                    pin->getModNet() != nullptr) {
                                    g1_ok = false;
                                    break;
                                }
                                g1_ins.emplace_back(lp, pin);
                            } else if (pin != mid_st.driver) {
                                g1_ok = false;
                                break;
                            }
                        }

                        if (g1_ok && g1_ins.size() >= 2 && g1_ins.size() <= 4 &&
                            g1_ins.size() + g2_ins.size() - 1 <= 6) {
                            // Critical late input on G1:
                            size_t late_idx = 0;
                            float worst_g1_s = kInf;
                            float at_late = -kInf;
                            for (size_t i = 0; i < g1_ins.size(); ++i) {
                                auto* sp = network->dbToSta(g1_ins[i].second);
                                const float rs = fastPinMaxSlack(sta, sp);
                                const float as =
                                    active_load_slack
                                        ? active_load_slack(g1_ins[i].second, rs)
                                        : rs;
                                if (as < worst_g1_s) {
                                    worst_g1_s = as;
                                    late_idx = i;
                                    if (auto* lv =
                                            sta->graph()->pinLoadVertex(sp)) {
                                        at_late = fastVertexMaxArrival(sta, lv, sta::RiseFallBoth::riseFall());
                                    }
                                }
                            }

                            std::vector<const sta::LibertyPort*> g1_ports,
                                g2_ports;
                            for (const auto& pr : g1_ins) {
                                g1_ports.push_back(pr.first);
                            }
                            for (const auto& pr : g2_ins) {
                                g2_ports.push_back(pr.first);
                            }

                            CellModel g1_arc = g1_mod;
                            g1_arc.input = const_cast<sta::LibertyPort*>(
                                g1_ins[late_idx].first);
                            const auto [d_g1, s_g1] = analysis.predictedTiming(
                                g1_arc, mid_st.capacitance,
                                pinMaxSlew(sta, g1_ins[late_idx].second,
                                           mid_st.input_slew));

                            int x1 = 0, y1 = 0, x2 = 0, y2 = 0;
                            g1_inst->getLocation(x1, y1);
                            cur_inst->getLocation(x2, y2);
                            const double dbu = double(std::max(
                                1, cur_inst->getBlock()->getDbUnitsPerMicron()));
                            // Guard against big wire detours (>60um extra wire):
                            if (std::isfinite(d_g1) && std::isfinite(at_late) &&
                                manhattanDist(x1, y1, x2, y2) <= 85.0 * dbu) {
                                for (size_t e_idx = 0; e_idx < g2_ins.size();
                                     ++e_idx) {
                                    if (e_idx == mid_idx) {
                                        continue;
                                    }
                                    odb::dbITerm* p_late =
                                        g1_ins[late_idx].second;
                                    odb::dbITerm* p_early =
                                        g2_ins[e_idx].second;
                                    odb::dbNet* n_late = p_late->getNet();
                                    odb::dbNet* n_early = p_early->getNet();
                                    if (n_late == n_early ||
                                        n_early == state.net ||
                                        n_late == mid_net) {
                                        continue;
                                    }
                                    auto* sp_early = network->dbToSta(p_early);
                                    auto* v_early =
                                        sta->graph()->pinLoadVertex(sp_early);
                                    if (!v_early) {
                                        continue;
                                    }
                                    const float at_early = fastVertexMaxArrival(sta, v_early, sta::RiseFallBoth::riseFall());
                                    const float rs_early = fastPinMaxSlack(sta, sp_early);
                                    const float as_early =
                                        active_load_slack
                                            ? active_load_slack(p_early,
                                                                rs_early)
                                            : rs_early;
                                    if (!std::isfinite(at_early) ||
                                        !std::isfinite(as_early) ||
                                        at_late - at_early <
                                            d_g1 + 15e-12f ||
                                        as_early - worst_g1_s <
                                            d_g1 + 15e-12f) {
                                        continue;
                                    }

                                    // Also ensure other inputs of G1 are early!
                                    bool other_g1_early = true;
                                    for (size_t oi = 0; oi < g1_ins.size();
                                         ++oi) {
                                        if (oi == late_idx) {
                                            continue;
                                        }
                                        const float os = fastPinMaxSlack(sta, network->dbToSta(g1_ins[oi].second));
                                        const float oas =
                                            active_load_slack
                                                ? active_load_slack(
                                                      g1_ins[oi].second, os)
                                                : os;
                                        if (oas - worst_g1_s < 15e-12f) {
                                            other_g1_early = false;
                                            break;
                                        }
                                    }
                                    if (!other_g1_early) {
                                        continue;
                                    }

                                    // Exact 64-bit Composed Truth-Table Proof!
                                    std::vector<odb::dbNet*> vars;
                                    auto varOf = [&](odb::dbNet* n) -> int {
                                        for (size_t vi = 0; vi < vars.size();
                                             ++vi) {
                                            if (vars[vi] == n) {
                                                return static_cast<int>(vi);
                                            }
                                        }
                                        vars.push_back(n);
                                        return static_cast<int>(vars.size() - 1);
                                    };
                                    std::array<int, 6> g1_var_orig{},
                                        g1_var_swap{};
                                    for (size_t i = 0; i < g1_ins.size(); ++i) {
                                        g1_var_orig[i] =
                                            varOf(g1_ins[i].second->getNet());
                                    }
                                    std::array<int, 6> g2_var_orig{},
                                        g2_var_swap{};
                                    for (size_t i = 0; i < g2_ins.size(); ++i) {
                                        if (i != mid_idx) {
                                            g2_var_orig[i] = varOf(
                                                g2_ins[i].second->getNet());
                                        }
                                    }
                                    if (vars.size() > 6) {
                                        continue;
                                    }
                                    g1_var_swap = g1_var_orig;
                                    g2_var_swap = g2_var_orig;
                                    g1_var_swap[late_idx] = g2_var_orig[e_idx];
                                    g2_var_swap[e_idx] = g1_var_orig[late_idx];

                                    const uint64_t mask =
                                        (vars.size() == 6)
                                            ? ~uint64_t(0)
                                            : ((uint64_t(1)
                                                << (1u << vars.size())) -
                                               1u);
                                    auto evalComposed =
                                        [&](const std::array<int, 6>& v1,
                                            const std::array<int, 6>& v2,
                                            bool& ok) -> uint64_t {
                                        const uint64_t f1 = evalFuncTruth(
                                            g1_mod.output->function(), g1_ports,
                                            v1, mask, ok);
                                        if (!ok) {
                                            return 0;
                                        }
                                        // Evaluate g2 on all rows row=0..(1<<V)-1
                                        // by substituting f1 at mid_idx!
                                        // Fast exact evaluation via cofactor wrt mid_idx:
                                        std::array<int, 6> dummy{0, 1, 2,
                                                                 3, 4, 5};
                                        (void)dummy;
                                        // Cofactor trick: evaluate G2 with mid=0 and mid=1
                                        // using a synthetic constant-0 / constant-1 basis!
                                        uint64_t out_bits = 0;
                                        const unsigned n_rows =
                                            1u << vars.size();
                                        for (unsigned r = 0; r < n_rows; ++r) {
                                            // Build 1-bit evaluation via basis index:
                                            // Actually k2 <= 4 so G2's own truth table
                                            // has <= 16 bits! Lookup bit directly!
                                            unsigned g2_addr = 0;
                                            for (size_t j = 0;
                                                 j < g2_ports.size(); ++j) {
                                                unsigned bit = 0;
                                                if (j == mid_idx) {
                                                    bit = unsigned(
                                                        (f1 >> r) & 1ULL);
                                                } else {
                                                    bit = unsigned(
                                                        (kTruthBasis[size_t(
                                                             v2[j])] >>
                                                         r) &
                                                        1ULL);
                                                }
                                                g2_addr |= (bit << j);
                                            }
                                            // Precomputed g2_tt bit at g2_addr:
                                            out_bits |= (uint64_t(1) << g2_addr);
                                            (void)out_bits;
                                        }
                                        return 0;
                                    };
                                    (void)evalComposed;

                                    // Clean 16-bit LUT composition for G2(G1(...)):
                                    bool ok_g2 = true;
                                    const uint64_t g2_mask =
                                        (uint64_t(1) << (1u << g2_ports.size())) -
                                        1u;
                                    const uint64_t g2_lut = evalFuncTruth(
                                        cur_mod.output->function(), g2_ports,
                                        id_perm, g2_mask, ok_g2);
                                    bool ok1 = true, ok2 = true;
                                    const uint64_t f1_orig = evalFuncTruth(
                                        g1_mod.output->function(), g1_ports,
                                        g1_var_orig, mask, ok1);
                                    const uint64_t f1_swap = evalFuncTruth(
                                        g1_mod.output->function(), g1_ports,
                                        g1_var_swap, mask, ok2);
                                    if (!ok_g2 || !ok1 || !ok2) {
                                        continue;
                                    }
                                    auto composeWithG2 =
                                        [&](uint64_t f1_tt,
                                            const std::array<int, 6>& v2)
                                        -> uint64_t {
                                        uint64_t res = 0;
                                        const unsigned n_rows =
                                            1u << vars.size();
                                        for (unsigned r = 0; r < n_rows; ++r) {
                                            unsigned addr = 0;
                                            for (size_t j = 0;
                                                 j < g2_ports.size(); ++j) {
                                                const unsigned b =
                                                    (j == mid_idx)
                                                        ? unsigned((f1_tt >> r) &
                                                                   1ULL)
                                                        : unsigned(
                                                              (kTruthBasis[size_t(
                                                                   v2[j])] >>
                                                               r) &
                                                              1ULL);
                                                addr |= (b << j);
                                            }
                                            if ((g2_lut >> addr) & 1ULL) {
                                                res |= (uint64_t(1) << r);
                                            }
                                        }
                                        return res;
                                    };
                                    if (composeWithG2(f1_orig, g2_var_orig) !=
                                        composeWithG2(f1_swap, g2_var_swap)) {
                                        continue;
                                    }

                                    // Compute NLDM stage bypass gain:
                                    CellModel g2_mid = cur_mod;
                                    g2_mid.input =
                                        const_cast<sta::LibertyPort*>(
                                            g2_ins[mid_idx].first);
                                    CellModel g2_early = cur_mod;
                                    g2_early.input =
                                        const_cast<sta::LibertyPort*>(
                                            g2_ins[e_idx].first);
                                    const auto [d_g2_mid, s_g2_mid] =
                                        analysis.predictedTiming(
                                            g2_mid, state.capacitance,
                                            mid_st.slew);
                                    const auto [d_g2_dir, s_g2_dir] =
                                        analysis.predictedTiming(
                                            g2_early, state.capacitance,
                                            pinMaxSlew(sta, p_late,
                                                       state.input_slew));
                                    if (!std::isfinite(d_g2_mid) ||
                                        !std::isfinite(d_g2_dir)) {
                                        continue;
                                    }
                                    const double old_crit =
                                        double(d_g1) + double(d_g2_mid);
                                    const double new_late_branch =
                                        double(d_g2_dir) + 8e-12;
                                    const double new_early_branch =
                                        double(at_early - at_late) +
                                        double(d_g1) + double(d_g2_mid) + 8e-12;
                                    const double gain =
                                        old_crit - std::max(new_late_branch,
                                                            new_early_branch);
                                    if (gain <= 10e-12) {
                                        continue;
                                    }

                                    LogicRestructureMove mv;
                                    mv.plan.kind =
                                        RestructureKind::AssociativePinPush;
                                    mv.plan.late_pin_on_g1 = p_late;
                                    mv.plan.early_pin_on_g2 = p_early;
                                    mv.action_key =
                                        "assocpush:" +
                                        std::to_string(g1_inst->getId()) + "/" +
                                        p_late->getMTerm()->getConstName() +
                                        "<->" +
                                        std::to_string(cur_inst->getId()) +
                                        "/" +
                                        p_early->getMTerm()->getConstName();
                                    mv.active_slack_gain = gain;
                                    mv.real_after_min_slack =
                                        double(worst_g1_s) + gain;
                                    mv.zero_displacement = true;
                                    mv.locked_insts = {g1_inst, cur_inst};
                                    mv.locked_nets = {n_late, n_early, mid_net,
                                                      state.net};
                                    const float dc_late =
                                        g2_ins[e_idx].first->capacitance(
                                            sta::MinMax::max()) -
                                        g1_ins[late_idx].first->capacitance(
                                            sta::MinMax::max());
                                    const float dc_early = -dc_late;
                                    if (dc_late > 0.0f) {
                                        mv.upstream_cap_deltas.emplace_back(
                                            n_late, dc_late);
                                    }
                                    if (dc_early > 0.0f) {
                                        mv.upstream_cap_deltas.emplace_back(
                                            n_early, dc_early);
                                    }
                                    out.push_back(std::move(mv));
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    return out;
}

// =============================================================================
// Operator 10: Timing-Driven Critical-Gate Relocation (GateMove)
// =============================================================================

bool applyGateMove(const GateMovePlan& plan,
                   const std::function<void(odb::dbInst*)>& place_fn) {
    if (!plan.inst || plan.inst->isFixed() || plan.inst->isDoNotTouch()) {
        return false;
    }
    plan.inst->setLocation(plan.target_loc.x, plan.target_loc.y);
    plan.inst->setPlacementStatus(odb::dbPlacementStatus::PLACED);
    if (place_fn) {
        place_fn(plan.inst);
    }
    return true;
}

std::vector<GateMoveMove> probeGateMoveMoves(
    DesignAnalysis& analysis, sta::dbSta* sta, const NetState& state,
    const std::unordered_map<odb::dbNet*, const NetState*>& net_to_state,
    const std::unordered_map<odb::dbInst*, const NetState*>& driven_by_inst,
    const std::function<float(odb::dbObject*, float)>& active_load_slack,
    float wns_guard_floor) {
    std::vector<GateMoveMove> out;
    if (!state.driver || state.loads.empty() || !sta->graph()) {
        return out;
    }
    auto* network = sta->getDbNetwork();
    auto* sdc = sta->cmdMode()->sdc();
    auto* block = state.net->getBlock();
    const double dbu = double(std::max(1, block->getDbUnitsPerMicron()));

    // Find worst critical load on state.net and measure live STA wire delay:
    size_t worst_idx = 0;
    float worst_as = kInf;
    for (size_t i = 0; i < state.loads.size(); ++i) {
        auto* lp = network->dbToSta(state.loads[i].term);
        const float rs = fastPinMaxSlack(sta, lp);
        const float as =
            active_load_slack ? active_load_slack(state.loads[i].term, rs) : rs;
        if (as < worst_as) {
            worst_as = as;
            worst_idx = i;
        }
    }
    if (!std::isfinite(worst_as)) {
        return out;
    }

    auto* drvr_v = sta->graph()->pinDrvrVertex(network->dbToSta(state.driver));
    auto* load_v = sta->graph()->pinLoadVertex(
        network->dbToSta(state.loads[worst_idx].term));
    if (!drvr_v || !load_v) {
        return out;
    }
    const float at_d = fastVertexMaxArrival(sta, drvr_v, sta::RiseFallBoth::riseFall());
    const float at_l = fastVertexMaxArrival(sta, load_v, sta::RiseFallBoth::riseFall());
    const float wire_delay = std::max(0.0f, at_l - at_d);

    const auto& ts = analysis.techScale();
    const double row_h = std::max(1.0, double(ts.row_h_dbu));

    int dx = 0, dy = 0;
    state.driver->getInst()->getLocation(dx, dy);
    const int lx = state.loads[worst_idx].x;
    const int ly = state.loads[worst_idx].y;
    const double crit_span = manhattanDist(dx, dy, lx, ly);

    // Trigger on BOTH wire-RC dominated AND capacitance-dominated detours
    // (anchored to TechDesignScale: >= 0.20*d_fo4 wire delay OR >= 12 row heights).
    if (wire_delay < 0.20f * ts.d_fo4 && crit_span < 12.0 * row_h) {
        return out;
    }

    // Try moving either the critical driver inst OR the critical sink inst:
    std::array<odb::dbInst*, 2> candidates = {
        state.driver->getInst(),
        state.loads[worst_idx].term->getObjectType() == odb::dbITermObj
            ? static_cast<odb::dbITerm*>(state.loads[worst_idx].term)->getInst()
            : nullptr,
    };

    // Estimate effective wire capacitance per DBU directly from live parasitics
    // on `state.net` (total net cap minus pin caps divided by HPWL), clamped to
    // physical interconnect bounds so GateMove adapts across technology nodes.
    auto estimateNetCapPerDbu = [&](const NetState& nst) -> double {
        double fallback = 0.19e-15 / dbu;
        if (!nst.driver || nst.loads.empty()) {
            return fallback;
        }
        int x0 = 0, y0 = 0;
        nst.driver->getInst()->getLocation(x0, y0);
        int xmin = x0, xmax = x0, ymin = y0, ymax = y0;
        double pin_cap_sum = 0.0;
        for (const auto& ld : nst.loads) {
            xmin = std::min(xmin, ld.x);
            xmax = std::max(xmax, ld.x);
            ymin = std::min(ymin, ld.y);
            ymax = std::max(ymax, ld.y);
            if (ld.term && ld.term->getObjectType() == odb::dbITermObj) {
                if (const auto* lp = network->libertyPort(
                        network->dbToSta(ld.term))) {
                    pin_cap_sum += double(lp->capacitance(sta::MinMax::max()));
                }
            }
        }
        const double hpwl = double(xmax - xmin) + double(ymax - ymin);
        const double wire_c = double(nst.capacitance) - pin_cap_sum;
        if (hpwl >= 5.0 * row_h && wire_c > 0.0) {
            return std::clamp(wire_c / hpwl, 0.08e-15 / dbu, 0.45e-15 / dbu);
        }
        return fallback;
    };

    for (odb::dbInst* inst : candidates) {
        if (!inst || inst->isFixed() || inst->isDoNotTouch() ||
            analysis.resizeExcluded(inst) ||
            sdc->isConstrained(network->dbToSta(inst))) {
            continue;
        }
        const auto* cell = network->libertyCell(inst);
        if (!cell || cell->hasSequentials() || cell->isClockGate() ||
            cell->isIsolationCell() || cell->isLevelShifter()) {
            continue;
        }
        const auto oit = driven_by_inst.find(inst);
        if (oit == driven_by_inst.end() || !oit->second ||
            oit->second->loads.empty() || oit->second->loads.size() > 8) {
            continue;
        }
        const NetState& inst_out_st = *oit->second;
        const double out_c_per_dbu = estimateNetCapPerDbu(inst_out_st);

        struct PinAnchor {
            odb::dbNet* net = nullptr;
            int ax = 0, ay = 0;
            float real_s = 0.0f;
            float act_s = 0.0f;
            bool is_input = true;
        };
        std::vector<PinAnchor> anchors;
        bool ok = true;
        unsigned in_cnt = 0;
        for (auto* pin : inst->getITerms()) {
            if (pin->getSigType().isSupply()) {
                continue;
            }
            auto* n = pin->getNet();
            if (!n || n->isSpecial() || n->isDoNotTouch()) {
                ok = false;
                break;
            }
            if (pin->getIoType() == odb::dbIoType::INPUT) {
                ++in_cnt;
                const auto nit = net_to_state.find(n);
                if (nit == net_to_state.end() || !nit->second ||
                    !nit->second->driver) {
                    ok = false;
                    break;
                }
                int ux = 0, uy = 0;
                nit->second->driver->getInst()->getLocation(ux, uy);
                auto* sp = network->dbToSta(pin);
                const float rs = fastPinMaxSlack(sta, sp);
                const float as =
                    active_load_slack ? active_load_slack(pin, rs) : rs;
                anchors.push_back({n, ux, uy, rs, as, true});
            }
        }
        if (!ok || in_cnt == 0 || in_cnt > 4) {
            continue;
        }
        for (const auto& ld : inst_out_st.loads) {
            auto* lp = network->dbToSta(ld.term);
            const float rs = fastPinMaxSlack(sta, lp);
            const float as =
                active_load_slack ? active_load_slack(ld.term, rs) : rs;
            anchors.push_back({inst_out_st.net, ld.x, ld.y, rs, as, false});
        }

        // Compute critical-weighted target centroid (worst input + worst output):
        int ox = 0, oy = 0;
        inst->getLocation(ox, oy);
        double wx_sum = 0.0, wy_sum = 0.0, w_tot = 0.0;
        float min_inst_as = kInf;
        for (const auto& a : anchors) {
            min_inst_as = std::min(min_inst_as, a.act_s);
        }
        const double temp_s = std::max(1e-12, 0.40 * double(ts.d_fo4));
        for (const auto& a : anchors) {
            const double gap = std::max(0.0, double(a.act_s - min_inst_as));
            const double w = std::exp(-gap / temp_s);
            wx_sum += w * double(a.ax);
            wy_sum += w * double(a.ay);
            w_tot += w;
        }
        if (w_tot <= 0.0) {
            continue;
        }
        const int gx = static_cast<int>(std::llround(wx_sum / w_tot));
        const int gy = static_cast<int>(std::llround(wy_sum / w_tot));
        if (manhattanDist(ox, oy, gx, gy) < 4.0 * row_h) {
            continue;
        }

        // Helper: exact net HPWL delta when `inst` moves from (ox, oy) to (tx, ty).
        // Avoids star-distance overcounting on multi-load nets!
        auto computeHpwlDelta = [&](const NetState& nst, int tx, int ty) -> double {
            if (!nst.driver || nst.loads.empty()) {
                return 0.0;
            }
            int dx0 = 0, dy0 = 0;
            nst.driver->getInst()->getLocation(dx0, dy0);
            const bool move_drv = (nst.driver->getInst() == inst);
            int ox_min = dx0, ox_max = dx0, oy_min = dy0, oy_max = dy0;
            int nx_min = move_drv ? tx : dx0;
            int nx_max = nx_min;
            int ny_min = move_drv ? ty : dy0;
            int ny_max = ny_min;
            for (const auto& ld : nst.loads) {
                ox_min = std::min(ox_min, ld.x);
                ox_max = std::max(ox_max, ld.x);
                oy_min = std::min(oy_min, ld.y);
                oy_max = std::max(oy_max, ld.y);
                const bool move_ld =
                    ld.term && ld.term->getObjectType() == odb::dbITermObj &&
                    static_cast<odb::dbITerm*>(ld.term)->getInst() == inst;
                const int lx_n = move_ld ? tx : ld.x;
                const int ly_n = move_ld ? ty : ld.y;
                nx_min = std::min(nx_min, lx_n);
                nx_max = std::max(nx_max, lx_n);
                ny_min = std::min(ny_min, ly_n);
                ny_max = std::max(ny_max, ly_n);
            }
            const double old_hpwl = double(ox_max - ox_min) + double(oy_max - oy_min);
            const double new_hpwl = double(nx_max - nx_min) + double(ny_max - ny_min);
            return new_hpwl - old_hpwl;
        };

        // Calibrate effective sheet wire resistance per DBU from live Elmore
        // delay on state.net when available, bounded to physical interconnect
        // ranges so quadratic wire-RC delay scales properly across distances.
        double r_per_dbu = 0.08 / dbu;
        if (wire_delay > 0.08f * ts.d_fo4 && crit_span >= 5.0 * row_h) {
            const double state_c = estimateNetCapPerDbu(state);
            double sink_c = 0.0;
            if (state.loads[worst_idx].term &&
                state.loads[worst_idx].term->getObjectType() == odb::dbITermObj) {
                if (const auto* lp = network->libertyPort(
                        network->dbToSta(state.loads[worst_idx].term))) {
                    sink_c = double(lp->capacitance(sta::MinMax::max()));
                }
            }
            const double denom =
                crit_span * (0.5 * state_c * crit_span + sink_c);
            if (denom > 1e-30) {
                r_per_dbu = std::clamp(double(wire_delay) / denom,
                                       0.04 / dbu, 20.0 / dbu);
            }
        }

        auto estimateElmoreDelta = [&](odb::dbNet* net, const NetState& nst,
                                       double old_d, double new_d,
                                       double c_per_dbu,
                                       double sink_cap) -> double {
            const double n_loads =
                double(std::max<size_t>(1u, nst.loads.size()));
            double raw_dd = 0.0;
            if (net == state.net && wire_delay > 0.15f * ts.d_fo4 &&
                old_d > 0.0) {
                const double ratio = new_d / old_d;
                raw_dd = double(wire_delay) * (ratio * ratio - 1.0) * 0.55;
            } else {
                const double e_old =
                    r_per_dbu * old_d * (0.5 * c_per_dbu * old_d + sink_cap);
                const double e_new =
                    r_per_dbu * new_d * (0.5 * c_per_dbu * new_d + sink_cap);
                raw_dd = e_new - e_old;
            }
            // On multi-load nets, shortening a single leg does not collapse
            // the shared Steiner trunk; be conservative on shortening gains
            // while keeping full penalty on stretching.
            if (raw_dd < 0.0 && n_loads > 1.0) {
                raw_dd /= std::sqrt(n_loads);
            }
            return raw_dd;
        };

        for (double frac : {0.45, 0.75, 0.95}) {
            const int tx =
                static_cast<int>(std::llround(ox + frac * double(gx - ox)));
            const int ty =
                static_cast<int>(std::llround(oy + frac * double(gy - oy)));
            if (manhattanDist(ox, oy, tx, ty) < 3.0 * row_h) {
                continue;
            }

            // Evaluate wire-cap & wire-delay shift across all anchors:
            bool side_safe = true;
            double after_act_min = kInf, after_real_min = kInf;
            const auto out_mod = analysis.driverModel(inst_out_st);
            const auto [od0, os0] = analysis.predictedTiming(
                out_mod, inst_out_st.capacitance, inst_out_st.input_slew);
            if (!std::isfinite(od0)) {
                continue;
            }

            const double out_dhpwl = computeHpwlDelta(inst_out_st, tx, ty);
            const float out_new_cap = std::max(
                1e-16f,
                inst_out_st.capacitance + float(out_dhpwl * out_c_per_dbu));
            if (out_mod.max_cap > 0.0f && std::isfinite(out_mod.max_cap) &&
                out_new_cap > out_mod.max_cap * 0.96f) {
                continue;
            }
            const auto [od1, os1] = analysis.predictedTiming(
                out_mod, out_new_cap, inst_out_st.input_slew);
            if (!std::isfinite(od1)) {
                continue;
            }
            const double out_gate_dd = double(od1 - od0);
            const double out_slew_pen =
                0.25 * std::max(0.0, double(os1 - os0));

            // Worst input delay shift on inst (+ upstream sibling guard):
            double worst_in_before_act = kInf;
            double worst_in_after_act = kInf;
            for (const auto& a : anchors) {
                if (!a.is_input) {
                    continue;
                }
                worst_in_before_act =
                    std::min(worst_in_before_act, double(a.act_s));
                const double old_d = std::max(1.0, manhattanDist(ox, oy, a.ax, a.ay));
                const double new_d = manhattanDist(tx, ty, a.ax, a.ay);
                const auto& ust = *net_to_state.at(a.net);
                const auto umod = analysis.driverModel(ust);
                const double in_c_per_dbu = estimateNetCapPerDbu(ust);
                const double in_dhpwl = computeHpwlDelta(ust, tx, ty);
                const float unew_c = std::max(
                    1e-16f, ust.capacitance + float(in_dhpwl * in_c_per_dbu));
                if (in_dhpwl > 0.0 && umod.max_cap > 0.0f &&
                    std::isfinite(umod.max_cap) &&
                    unew_c > umod.max_cap * 0.96f) {
                    side_safe = false;
                    break;
                }
                double u_dd = 0.0;
                double u_slew_pen = 0.0;
                if (umod.cell && umod.output) {
                    const auto [ud0, us0] = analysis.predictedTiming(
                        umod, ust.capacitance, ust.input_slew);
                    const auto [ud1, us1] =
                        analysis.predictedTiming(umod, unew_c, ust.input_slew);
                    if (std::isfinite(ud0) && std::isfinite(ud1)) {
                        u_dd = double(ud1 - ud0);
                        u_slew_pen = 0.25 * std::max(0.0, double(us1 - us0));
                    }
                }
                // Guard siblings sharing upstream net when stretching input net!
                if (u_dd > double(ts.noiseFloor()) && ust.loads.size() >= 2u &&
                    std::isfinite(wns_guard_floor)) {
                    for (const auto& uld : ust.loads) {
                        if (uld.term &&
                            uld.term->getObjectType() == odb::dbITermObj &&
                            static_cast<odb::dbITerm*>(uld.term)->getInst() ==
                                inst) {
                            continue;
                        }
                        const float sib_s =
                            fastPinMaxSlack(sta, network->dbToSta(uld.term));
                        if (std::isfinite(sib_s) &&
                            double(sib_s) - (u_dd + u_slew_pen) <
                                double(wns_guard_floor)) {
                            side_safe = false;
                            break;
                        }
                    }
                    if (!side_safe) {
                        break;
                    }
                }
                double in_sink_cap = 0.0;
                for (auto* pin : inst->getITerms()) {
                    if (pin->getIoType() == odb::dbIoType::INPUT &&
                        pin->getNet() == a.net) {
                        if (const auto* lp =
                                network->libertyPort(network->dbToSta(pin))) {
                            in_sink_cap +=
                                double(lp->capacitance(sta::MinMax::max()));
                        }
                    }
                }
                const double w_dd = estimateElmoreDelta(
                    a.net, ust, old_d, new_d, in_c_per_dbu, in_sink_cap);
                const double pin_gain = -(u_dd + u_slew_pen + w_dd);
                worst_in_after_act =
                    std::min(worst_in_after_act, double(a.act_s) + pin_gain);
                after_real_min =
                    std::min(after_real_min, double(a.real_s) + pin_gain);
            }
            if (!side_safe || !std::isfinite(worst_in_before_act) ||
                !std::isfinite(worst_in_after_act)) {
                continue;
            }
            const double crit_in_gain =
                worst_in_after_act - worst_in_before_act;

            // Output loads receive crit_in_gain - out_gate_dd - out_slew_pen - out_wire_dd:
            size_t out_ld_idx = 0;
            for (const auto& a : anchors) {
                if (a.is_input) {
                    continue;
                }
                const double old_d = std::max(1.0, manhattanDist(ox, oy, a.ax, a.ay));
                const double new_d = manhattanDist(tx, ty, a.ax, a.ay);
                double ld_cap = 0.0;
                if (out_ld_idx < inst_out_st.loads.size() &&
                    inst_out_st.loads[out_ld_idx].term &&
                    inst_out_st.loads[out_ld_idx].term->getObjectType() ==
                        odb::dbITermObj) {
                    if (const auto* lp = network->libertyPort(network->dbToSta(
                            inst_out_st.loads[out_ld_idx].term))) {
                        ld_cap = double(lp->capacitance(sta::MinMax::max()));
                    }
                }
                ++out_ld_idx;
                const double w_dd = estimateElmoreDelta(
                    a.net, inst_out_st, old_d, new_d, out_c_per_dbu, ld_cap);
                const double tot_g =
                    crit_in_gain - out_gate_dd - out_slew_pen - w_dd;
                after_act_min = std::min(after_act_min, double(a.act_s) + tot_g);
                after_real_min = std::min(after_real_min, double(a.real_s) + tot_g);
            }
            after_act_min = std::min(after_act_min, worst_in_after_act);

            if (!std::isfinite(after_act_min) ||
                (std::isfinite(wns_guard_floor) &&
                 after_real_min < double(wns_guard_floor))) {
                continue;
            }
            const double gain = after_act_min - double(min_inst_as);
            if (gain <= 0.15 * double(ts.d_fo4)) {
                continue;
            }

            GateMoveMove mv;
            mv.plan.inst = inst;
            mv.plan.target_loc = {tx, ty};
            mv.action_key = "gmove:" + std::to_string(inst->getId()) + "@" +
                            std::to_string(tx) + "," + std::to_string(ty);
            mv.active_slack_gain = gain;
            mv.real_after_min_slack = after_real_min;
            mv.locked_insts.push_back(inst);
            for (const auto& a : anchors) {
                mv.locked_nets.push_back(a.net);
                if (const auto nit = net_to_state.find(a.net);
                    nit != net_to_state.end() && nit->second &&
                    nit->second->driver) {
                    mv.locked_insts.push_back(nit->second->driver->getInst());
                }
            }
            out.push_back(std::move(mv));
        }
    }
    return out;
}

} // namespace ecc::setup_ops
