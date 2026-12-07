// SPDX-FileCopyrightText: 2026 ICT, CAS
// SPDX-License-Identifier: Apache-2.0

#include "repair/local_cone_evaluator.h"

#include "db_sta/dbNetwork.hh"
#include "db_sta/dbSta.hh"
#include "est/EstimateParasitics.h"
#include "grt/GlobalRouter.h"
#include "odb/db.h"
#include "search/ClkInfo.hh"
#include "sta/Fuzzy.hh"
#include "sta/Graph.hh"
#include "sta/GraphDelayCalc.hh"
#include "sta/Liberty.hh"
#include "sta/MinMax.hh"
#include "sta/Mode.hh"
#include "sta/Parasitics.hh"
#include "sta/Path.hh"
#include "sta/PortDirection.hh"
#include "sta/Scene.hh"
#include "sta/Sdc.hh"
#include "sta/Search.hh"

#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>

namespace ecc {

namespace {

float totalInputCap(const sta::LibertyCell* cell) {
    if (!cell) {
        return 0.0f;
    }
    float total = 0.0f;
    sta::LibertyCellPortIterator port_iter(const_cast<sta::LibertyCell*>(cell));
    while (port_iter.hasNext()) {
        auto* port = port_iter.next();
        if (port && port->direction()->isAnyInput() && !port->isClock()) {
            total += port->capacitance();
        }
    }
    return total;
}

bool isClockNet(sta::dbSta* sta, sta::dbNetwork* network, odb::dbNet* net) {
    if (!net) {
        return false;
    }
    if (net->getSigType() == odb::dbSigType::CLOCK) {
        return true;
    }
    auto* sta_net = network->dbToSta(net);
    return sta_net && sta->isClock(sta_net, sta->cmdMode());
}

std::vector<odb::dbNet*> incidentSignalNets(sta::dbSta* sta,
                                            sta::dbNetwork* network,
                                            odb::dbInst* inst) {
    std::vector<odb::dbNet*> nets;
    if (!inst) {
        return nets;
    }
    for (auto* iterm : inst->getITerms()) {
        auto* net = iterm->getNet();
        if (!net || net->isSpecial() || net->getSigType().isSupply() ||
            isClockNet(sta, network, net)) {
            continue;
        }
        if (std::find(nets.begin(), nets.end(), net) == nets.end()) {
            nets.push_back(net);
        }
    }
    return nets;
}

odb::dbITerm* findNetDriverITerm(odb::dbNet* net) {
    if (!net) {
        return nullptr;
    }
    for (auto* iterm : net->getITerms()) {
        if (iterm->getIoType() == odb::dbIoType::OUTPUT) {
            return iterm;
        }
    }
    return nullptr;
}

float pinSetupSlack(sta::dbSta* sta, const sta::Pin* pin) {
    if (!sta || !pin) {
        return std::numeric_limits<float>::infinity();
    }
    const float s = float(sta->slack(pin, sta::RiseFallBoth::riseFall(),
                                     sta->scenes(), sta::MinMax::max()));
    return std::isfinite(s) ? s : std::numeric_limits<float>::infinity();
}

float instWorstPinSlack(sta::dbSta* sta, sta::dbNetwork* network,
                        odb::dbInst* inst) {
    if (!inst) {
        return std::numeric_limits<float>::infinity();
    }
    float worst = std::numeric_limits<float>::infinity();
    for (auto* iterm : inst->getITerms()) {
        const auto sig = iterm->getSigType();
        if (sig.isSupply() || sig == odb::dbSigType::CLOCK) {
            continue;
        }
        if (iterm->getIoType() == odb::dbIoType::OUTPUT ||
            iterm->getIoType() == odb::dbIoType::INOUT) {
            worst = std::min(worst, pinSetupSlack(sta, network->dbToSta(iterm)));
        }
    }
    if (!std::isfinite(worst)) {
        for (auto* iterm : inst->getITerms()) {
            const auto sig = iterm->getSigType();
            if (sig.isSupply() || sig == odb::dbSigType::CLOCK) {
                continue;
            }
            if (iterm->getIoType() == odb::dbIoType::INPUT) {
                worst = std::min(worst,
                                 pinSetupSlack(sta, network->dbToSta(iterm)));
            }
        }
    }
    return worst;
}

bool isEligibleForLocalSizing(odb::dbInst* inst, sta::dbSta* sta,
                              sta::dbNetwork* network,
                              const detail::DesignAnalysis* analysis,
                              const RepairCommonOptions* common,
                              const LocalTuneOptions& opts) {
    if (!inst || !analysis || !common) {
        return false;
    }
    if (inst->isFixed() || inst->isDoNotTouch()) {
        return false;
    }
    const auto status = inst->getPlacementStatus();
    if (status == odb::dbPlacementStatus::FIRM ||
        status == odb::dbPlacementStatus::LOCKED) {
        return false;
    }
    if (analysis->resizeExcluded(inst)) {
        return false;
    }
    auto* master = inst->getMaster();
    if (!master || !master->isCore()) {
        return false;
    }
    auto* lcell = network->libertyCell(network->dbToSta(master));
    if (!lcell || lcell->dontUse()) {
        return false;
    }
    if (lcell->hasSequentials() &&
        !(opts.allow_sequential && common->allow_sequential_resize)) {
        return false;
    }
    if (analysis->protectedInputs(inst, /*allow_clock_input=*/opts.allow_sequential)) {
        return false;
    }
    for (auto* iterm : inst->getITerms()) {
        if (iterm->getIoType() == odb::dbIoType::OUTPUT) {
            if (auto* net = iterm->getNet()) {
                if (isClockNet(sta, network, net)) {
                    return false;
                }
            }
        }
    }
    return true;
}

} // namespace

LocalConeEvaluator::LocalConeEvaluator(
    odb::dbBlock* block, sta::dbSta* sta, detail::DesignAnalysis* analysis,
    detail::CellCandidates* cells, IncrementalAbacus* abacus,
    est::EstimateParasitics* estimator, const RepairCommonOptions* common,
    std::function<void()> fallback_refresh,
    std::function<void(bool)> set_local_eval_paused,
    std::function<void(const std::vector<odb::dbNet*>&, bool)>
        mark_nets_dirty_for_gr)
    : block_(block), sta_(sta), analysis_(analysis), cells_(cells),
      abacus_(abacus), estimator_(estimator), common_(common),
      fallback_refresh_(std::move(fallback_refresh)),
      set_local_eval_paused_(std::move(set_local_eval_paused)),
      mark_nets_dirty_for_gr_(std::move(mark_nets_dirty_for_gr)) {
    if (sta_) {
        sta_->checkSlewsPreamble();
        sta_->checkCapacitancesPreamble(sta_->scenes());
        sta_->checkFanoutPreamble();
    }
}

bool LocalConeEvaluator::canUseLocalSteinerRc() const {
    return estimator_ != nullptr && estimator_->haveEstimatedParasitics();
}

bool LocalConeEvaluator::hasGrRoutes() const {
    return canUseLocalSteinerRc() &&
           estimator_->getParasiticsSrc() ==
               est::ParasiticsSrc::kGlobalRouting &&
           estimator_->getGlobalRouter() != nullptr &&
           estimator_->getGlobalRouter()->haveRoutes();
}

bool LocalConeEvaluator::isManagedSignalNet(odb::dbNet* net) const {
    if (!net || net->isSpecial() || net->getSigType().isSupply()) {
        return false;
    }
    return !isClockNet(sta_, sta_->getDbNetwork(), net);
}

void LocalConeEvaluator::clearNetworkDriverCache() const {
    if (!sta_) {
        return;
    }
    auto* network = sta_->getDbNetwork();
    if (!network) {
        return;
    }
    sta::LibertyLibrary* default_lib = network->defaultLibertyLibrary();
    network->sta::Network::clear();
    network->setDefaultLibertyLibrary(default_lib);
}

void LocalConeEvaluator::evictNetworkDriverCache(
    const std::vector<odb::dbNet*>& nets) const {
    if (!sta_ || nets.empty()) {
        return;
    }
    auto* network = sta_->getDbNetwork();
    if (!network) {
        return;
    }
    for (auto* net : nets) {
        if (!net) {
            continue;
        }
        if (auto* sta_net = network->dbToSta(net)) {
            network->deleteNetBefore(sta_net);
        }
    }
}

void LocalConeEvaluator::evictNetworkDriverCache(
    const std::unordered_set<const sta::Net*>& sta_nets) const {
    if (!sta_ || sta_nets.empty()) {
        return;
    }
    auto* network = sta_->getDbNetwork();
    if (!network) {
        return;
    }
    for (const sta::Net* sta_net : sta_nets) {
        if (sta_net) {
            network->deleteNetBefore(sta_net);
        }
    }
}

void LocalConeEvaluator::deleteNetParasitics(odb::dbNet* net) const {
    if (!sta_ || !net) {
        return;
    }
    auto* network = sta_->getDbNetwork();
    auto* sta_net = network->dbToSta(net);
    if (!sta_net) {
        return;
    }
    std::vector<sta::Parasitics*> visited;
    for (sta::Scene* scene : sta_->scenes()) {
        for (const sta::MinMax* mm : sta::MinMax::range()) {
            sta::Parasitics* p = scene->parasitics(mm);
            if (!p || std::find(visited.begin(), visited.end(), p) !=
                          visited.end()) {
                continue;
            }
            visited.push_back(p);
            p->deleteParasitics(sta_net);
        }
    }
}

void LocalConeEvaluator::markNetsDirtyForGr(
    const std::vector<odb::dbNet*>& nets, bool created_insts) const {
    if (mark_nets_dirty_for_gr_) {
        mark_nets_dirty_for_gr_(nets, created_insts);
    }
}

void LocalConeEvaluator::refreshLocalNets(
    const std::vector<odb::dbNet*>& nets, bool topology_changed,
    bool update_requireds, bool run_find_all_arrivals) const {
    if (!sta_) {
        return;
    }
    if (topology_changed) {
        evictNetworkDriverCache(nets);
    }
    if (canUseLocalSteinerRc()) {
        auto* network = sta_->getDbNetwork();
        std::unordered_set<odb::dbNet*> seen;
        for (auto* net : nets) {
            if (!isManagedSignalNet(net) || !seen.insert(net).second) {
                continue;
            }
            auto* sta_net = network->dbToSta(net);
            if (!sta_net) {
                continue;
            }
            if (topology_changed || !estimator_->isSpefNet(sta_net)) {
                deleteNetParasitics(net);
                if (net->getITerms().empty() && net->getBTerms().empty()) {
                    continue;
                }
                estimator_->estimateWireParasitic(sta_net);
            }
            sta_->delaysInvalidFromFanin(sta_net);
        }
    } else if (fallback_refresh_) {
        fallback_refresh_();
        return;
    }
    if (run_find_all_arrivals || update_requireds) {
        sta_->updateTiming(false);
    }
    if (update_requireds) {
        sta_->findRequireds();
    }
}

void LocalConeEvaluator::refreshLocalSizing(
    const std::vector<odb::dbNet*>& geom_changed_nets,
    const std::vector<odb::dbNet*>& pin_cap_only_nets,
    bool update_requireds, bool run_find_all_arrivals) const {
    if (!sta_) {
        return;
    }
    if (canUseLocalSteinerRc()) {
        auto* network = sta_->getDbNetwork();
        std::unordered_set<odb::dbNet*> seen_geom;
        for (auto* net : geom_changed_nets) {
            if (!isManagedSignalNet(net) || !seen_geom.insert(net).second) {
                continue;
            }
            auto* sta_net = network->dbToSta(net);
            if (!sta_net) {
                continue;
            }
            if (!estimator_->isSpefNet(sta_net)) {
                deleteNetParasitics(net);
                if (net->getITerms().empty() && net->getBTerms().empty()) {
                    continue;
                }
                estimator_->estimateWireParasitic(sta_net);
            }
            sta_->delaysInvalidFromFanin(sta_net);
        }
        for (auto* net : pin_cap_only_nets) {
            if (!isManagedSignalNet(net) || seen_geom.contains(net)) {
                continue;
            }
            if (auto* sta_net = network->dbToSta(net)) {
                sta_->delaysInvalidFromFanin(sta_net);
            }
        }
    } else if (fallback_refresh_) {
        fallback_refresh_();
        return;
    }
    if (run_find_all_arrivals || update_requireds) {
        sta_->updateTiming(false);
    }
    if (update_requireds) {
        sta_->findRequireds();
    }
}

void LocalConeEvaluator::restoreOriginalNets(
    const std::vector<odb::dbNet*>& nets, bool update_requireds,
    bool run_find_all_arrivals, bool topology_changed) const {
    if (!sta_) {
        return;
    }
    if (topology_changed) {
        evictNetworkDriverCache(nets);
    }
    if (canUseLocalSteinerRc()) {
        auto* network = sta_->getDbNetwork();
        const bool use_gr = hasGrRoutes();
        const auto* gr_routes =
            use_gr ? &estimator_->getGlobalRouter()->getRoutes() : nullptr;
        std::unordered_set<odb::dbNet*> seen;
        for (auto* net : nets) {
            if (!isManagedSignalNet(net) || !seen.insert(net).second) {
                continue;
            }
            auto* sta_net = network->dbToSta(net);
            if (!sta_net) {
                continue;
            }
            const bool preserve_spef =
                !topology_changed && estimator_->isSpefNet(sta_net) &&
                sta_->scenes().front()->parasitics(sta::MinMax::max()) &&
                sta_->scenes()
                        .front()
                        ->parasitics(sta::MinMax::max())
                        ->findParasiticNetwork(sta_net) != nullptr;
            if (!preserve_spef) {
                deleteNetParasitics(net);
                if (use_gr && gr_routes) {
                    auto* grouter = estimator_->getGlobalRouter();
                    const bool restored_external =
                        grouter && grouter->isNetRestored(net);
                    const auto it = gr_routes->find(net);
                    if (!restored_external && it != gr_routes->end() &&
                        !it->second.empty()) {
                        estimator_->estimateGlobalRouteRC(net);
                    } else {
                        if (restored_external) {
                            estimator_->clearSpefNet(net);
                            grouter->addDirtyNet(net);
                            estimator_->parasiticsInvalid(net);
                        }
                        estimator_->estimateWireParasitic(sta_net);
                    }
                } else {
                    estimator_->estimateWireParasitic(sta_net);
                }
            }
            estimator_->removeNetFromParasiticsInvalid(sta_net);
            sta_->delaysInvalidFromFanin(sta_net);
        }
    } else if (fallback_refresh_) {
        fallback_refresh_();
        return;
    }
    if (run_find_all_arrivals || update_requireds) {
        sta_->updateTiming(false);
    }
    if (update_requireds) {
        sta_->findRequireds();
    }
}

LocalConeMetrics LocalConeEvaluator::measureCone(
    const std::vector<odb::dbITerm*>& watched_iterms,
    const std::vector<odb::dbBTerm*>& watched_bterms,
    const std::vector<odb::dbNet*>& local_nets) const {
    LocalConeMetrics m;
    if (!sta_) {
        return m;
    }
    sta_->checkSlewsPreamble();
    sta_->checkCapacitancesPreamble(sta_->scenes());
    sta_->checkFanoutPreamble();
    auto* network = sta_->getDbNetwork();
    m.global_wns = float(sta_->worstSlack(sta::MinMax::max()));
    m.global_tns = float(sta_->totalNegativeSlack(sta::MinMax::max()));
    m.global_hold_wns = float(sta_->worstSlack(sta::MinMax::min()));
    m.global_hold_tns = float(sta_->totalNegativeSlack(sta::MinMax::min()));

    std::unordered_set<const sta::Pin*> watched_pins;
    watched_pins.reserve(watched_iterms.size() + watched_bterms.size() + 8);
    for (auto* iterm : watched_iterms) {
        if (iterm && iterm->getNet()) {
            if (const auto* pin = network->dbToSta(iterm)) {
                watched_pins.insert(pin);
            }
        }
    }
    for (auto* bterm : watched_bterms) {
        if (bterm && bterm->getNet()) {
            if (const auto* pin = network->dbToSta(bterm)) {
                watched_pins.insert(pin);
            }
        }
    }

    for (const auto* pin : watched_pins) {
        const float s = pinSetupSlack(sta_, pin);
        if (!std::isfinite(s)) {
            continue;
        }
        m.cone_worst_slack = std::min(m.cone_worst_slack, s);
        if (s < 0.0f) {
            m.cone_tns += s;
        }
    }
    if (!std::isfinite(m.cone_worst_slack)) {
        m.cone_worst_slack = m.global_wns;
    }

    const float max_fanout_opt =
        (common_ && common_->max_fanout > 0) ? float(common_->max_fanout)
                                             : 20.0f;
    const auto& scenes = sta_->scenes();
    std::unordered_set<odb::dbNet*> seen_nets;
    for (auto* net : local_nets) {
        if (!isManagedSignalNet(net) || !seen_nets.insert(net).second) {
            continue;
        }
        auto check_pin_slew = [&](const sta::Pin* pin) {
            if (!pin) {
                return;
            }
            if (auto* g = sta_->graph()) {
                sta::Vertex *pv = nullptr, *pbv = nullptr;
                g->pinVertices(pin, pv, pbv);
                if (pv) {
                    sta_->findDelays(pv);
                }
                if (pbv) {
                    sta_->findDelays(pbv);
                }
            }
            sta::Slew slew;
            const sta::RiseFall* rf = nullptr;
            const sta::Scene* scene = nullptr;
            float limit = 0.0f;
            float slack = 0.0f;
            sta_->checkSlew(pin, scenes, sta::MinMax::max(), false, slew, limit,
                            slack, rf, scene);
            if (scene && limit > 0.0f && std::isfinite(limit)) {
                m.worst_slew_ratio =
                    std::max(m.worst_slew_ratio, float(slew) / limit);
                if (slack < 0.0f) {
                    ++m.local_slew_vios;
                }
            }
        };

        auto* driver_iterm = findNetDriverITerm(net);
        unsigned load_count = 0;
        for (auto* iterm : net->getITerms()) {
            if (iterm == driver_iterm) {
                continue;
            }
            if (iterm->getIoType() == odb::dbIoType::INPUT ||
                iterm->getIoType() == odb::dbIoType::INOUT) {
                ++load_count;
                check_pin_slew(network->dbToSta(iterm));
            }
        }
        for (auto* bterm : net->getBTerms()) {
            if (bterm->getIoType() == odb::dbIoType::OUTPUT ||
                bterm->getIoType() == odb::dbIoType::INOUT) {
                ++load_count;
                check_pin_slew(network->dbToSta(bterm));
            }
        }

        if (driver_iterm) {
            auto* drvr_pin = network->dbToSta(driver_iterm);
            check_pin_slew(drvr_pin);

            const sta::RiseFall* rf = nullptr;
            const sta::Scene* scene = nullptr;
            float cap = 0.0f;
            float cap_limit = 0.0f;
            float cap_slack = 0.0f;
            sta_->checkCapacitance(drvr_pin, scenes, sta::MinMax::max(), cap,
                                   cap_limit, cap_slack, rf, scene);
            if (scene && cap_limit > 0.0f && std::isfinite(cap_limit)) {
                m.worst_cap_ratio =
                    std::max(m.worst_cap_ratio, cap / cap_limit);
                if (sta::fuzzyLess(cap_slack, 0.0f)) {
                    ++m.local_cap_vios;
                }
            }

            float fo = 0.0f;
            float fo_limit = 0.0f;
            float fo_slack = 0.0f;
            sta_->checkFanout(drvr_pin, sta_->cmdMode(), sta::MinMax::max(), fo,
                              fo_limit, fo_slack);
            float fo_ratio = float(load_count) / max_fanout_opt;
            if (fo_limit > 0.0f && std::isfinite(fo_limit)) {
                fo_ratio = std::max(fo_ratio, fo / fo_limit);
            }
            m.worst_fanout_ratio = std::max(m.worst_fanout_ratio, fo_ratio);
            if (fo_ratio > 1.0f || fo_slack < 0.0f) {
                ++m.local_fanout_vios;
            }
        }
    }

    return m;
}

FrozenConeBoundary LocalConeEvaluator::snapshotConeBoundary(
    const std::vector<odb::dbITerm*>& watched_iterms,
    const std::vector<odb::dbBTerm*>& watched_bterms,
    const std::vector<odb::dbNet*>& fanin_orig_nets,
    bool ensure_requireds, odb::dbInst* root_exclude_inst) const {
    FrozenConeBoundary out;
    if (!sta_ || !sta_->graph()) {
        return out;
    }
    if (ensure_requireds) {
        sta_->updateTiming(false);
        sta_->findRequireds();
    }
    out.ref_global_wns = float(sta_->worstSlack(sta::MinMax::max()));
    out.ref_global_tns = float(sta_->totalNegativeSlack(sta::MinMax::max()));
    out.ref_global_hold_wns = float(sta_->worstSlack(sta::MinMax::min()));

    auto* network = sta_->getDbNetwork();
    auto* graph = sta_->graph();
    const auto& scenes = sta_->scenes();
    const sta::Scene* cmd_scene = sta_->cmdScene();
    const size_t ap_max =
        cmd_scene ? cmd_scene->dcalcAnalysisPtIndex(sta::MinMax::max()) : 0u;

    std::unordered_set<sta::Vertex*> seen_v;
    seen_v.reserve(watched_iterms.size() + watched_bterms.size() + 16);

    auto buildPinReq = [&](sta::Vertex* cand_v)
        -> std::optional<FrozenConeBoundary::PinReq> {
        if (!cand_v) {
            return std::nullopt;
        }
        FrozenConeBoundary::PinReq pr;
        pr.vertex = cand_v;
        const float smax_r = float(sta_->slack(
            cand_v, sta::RiseFallBoth::rise(), scenes, sta::MinMax::max()));
        const float smax_f = float(sta_->slack(
            cand_v, sta::RiseFallBoth::fall(), scenes, sta::MinMax::max()));
        const float amax_r = float(sta_->arrival(
            cand_v, sta::RiseFallBoth::rise(), scenes, sta::MinMax::max()));
        const float amax_f = float(sta_->arrival(
            cand_v, sta::RiseFallBoth::fall(), scenes, sta::MinMax::max()));
        if (std::isfinite(smax_r) && std::abs(smax_r) < 1.0e18f &&
            std::isfinite(amax_r) && std::abs(amax_r) < 1.0e18f) {
            pr.orig_slk_max_r = smax_r;
            pr.orig_arr_max_r = amax_r;
        }
        if (std::isfinite(smax_f) && std::abs(smax_f) < 1.0e18f &&
            std::isfinite(amax_f) && std::abs(amax_f) < 1.0e18f) {
            pr.orig_slk_max_f = smax_f;
            pr.orig_arr_max_f = amax_f;
        }

        const float smin_r = float(sta_->slack(
            cand_v, sta::RiseFallBoth::rise(), scenes, sta::MinMax::min()));
        const float smin_f = float(sta_->slack(
            cand_v, sta::RiseFallBoth::fall(), scenes, sta::MinMax::min()));
        const float amin_r = float(sta_->arrival(
            cand_v, sta::RiseFallBoth::rise(), scenes, sta::MinMax::min()));
        const float amin_f = float(sta_->arrival(
            cand_v, sta::RiseFallBoth::fall(), scenes, sta::MinMax::min()));
        if (std::isfinite(smin_r) && std::abs(smin_r) < 1.0e18f &&
            std::isfinite(amin_r) && std::abs(amin_r) < 1.0e18f) {
            pr.orig_slk_min_r = smin_r;
            pr.orig_arr_min_r = amin_r;
        }
        if (std::isfinite(smin_f) && std::abs(smin_f) < 1.0e18f &&
            std::isfinite(amin_f) && std::abs(amin_f) < 1.0e18f) {
            pr.orig_slk_min_f = smin_f;
            pr.orig_arr_min_f = amin_f;
        }
        if (!std::isfinite(pr.orig_slk_max_r) &&
            !std::isfinite(pr.orig_slk_max_f) &&
            !std::isfinite(pr.orig_slk_min_r) &&
            !std::isfinite(pr.orig_slk_min_f)) {
            return std::nullopt;
        }

        // Capture the worst outgoing combinational gate arc from cand_v per
        // input transition so measureFrozenCone captures exact 1-hop NLDM
        // slew-to-delay propagation AT cand_v without multi-input masking!
        if (cmd_scene) {
            float best_to_slk_r = std::numeric_limits<float>::infinity();
            float best_to_slk_f = std::numeric_limits<float>::infinity();
            sta::VertexOutEdgeIterator e_it(cand_v, graph);
            while (e_it.hasNext()) {
                sta::Edge* edge = e_it.next();
                if (!edge || edge->isWire() || edge->role()->isTimingCheck()) {
                    continue;
                }
                sta::Vertex* to_v = edge->to(graph);
                const auto* aset = edge->timingArcSet();
                if (!to_v || !aset) {
                    continue;
                }
                for (const auto* arc : aset->arcs()) {
                    if (!arc || !arc->fromEdge() || !arc->toEdge()) {
                        continue;
                    }
                    const auto* in_rf = arc->fromEdge()->asRiseFall();
                    const auto* out_rf = arc->toEdge()->asRiseFall();
                    if (!in_rf || !out_rf) {
                        continue;
                    }
                    const float d0 =
                        float(graph->arcDelay(edge, arc, ap_max));
                    if (!std::isfinite(d0)) {
                        continue;
                    }
                    const float to_slk = float(sta_->slack(
                        to_v, out_rf->asRiseFallBoth(), scenes,
                        sta::MinMax::max()));
                    if (!std::isfinite(to_slk) || std::abs(to_slk) > 1.0e18f) {
                        continue;
                    }
                    if (in_rf == sta::RiseFall::rise()) {
                        if (to_slk < best_to_slk_r) {
                            best_to_slk_r = to_slk;
                            pr.crit_out_r = {to_v,
                                             static_cast<int>(in_rf->index()),
                                             static_cast<int>(out_rf->index()),
                                             ap_max, d0};
                        }
                    } else {
                        if (to_slk < best_to_slk_f) {
                            best_to_slk_f = to_slk;
                            pr.crit_out_f = {to_v,
                                             static_cast<int>(in_rf->index()),
                                             static_cast<int>(out_rf->index()),
                                             ap_max, d0};
                        }
                    }
                }
            }
            // Align snapshot orig_delay with evalLiveOutArcDelay's exact max
            // reduction across all matching (to_v, in_rf, out_rf) conditional
            // arcs so a no-op evaluation guarantees orig_delay - d_live == 0.
            auto alignMaxArcDelay = [&](FrozenConeBoundary::OutArcRef& ref) {
                if (!ref.to_vertex || ref.in_rf_idx < 0 || ref.out_rf_idx < 0) {
                    return;
                }
                float max_d = -std::numeric_limits<float>::infinity();
                sta::VertexOutEdgeIterator a_it(cand_v, graph);
                while (a_it.hasNext()) {
                    sta::Edge* edge = a_it.next();
                    if (!edge || edge->isWire() ||
                        edge->role()->isTimingCheck() ||
                        edge->to(graph) != ref.to_vertex) {
                        continue;
                    }
                    const auto* aset = edge->timingArcSet();
                    if (!aset) {
                        continue;
                    }
                    for (const auto* arc : aset->arcs()) {
                        if (!arc || !arc->fromEdge() || !arc->toEdge()) {
                            continue;
                        }
                        const auto* frf = arc->fromEdge()->asRiseFall();
                        const auto* trf = arc->toEdge()->asRiseFall();
                        if (!frf || !trf ||
                            static_cast<int>(frf->index()) != ref.in_rf_idx ||
                            static_cast<int>(trf->index()) != ref.out_rf_idx) {
                            continue;
                        }
                        const float d =
                            float(graph->arcDelay(edge, arc, ref.ap_index));
                        if (std::isfinite(d) && d > max_d) {
                            max_d = d;
                        }
                    }
                }
                if (std::isfinite(max_d)) {
                    ref.orig_delay = max_d;
                }
            };
            alignMaxArcDelay(pr.crit_out_r);
            alignMaxArcDelay(pr.crit_out_f);
        }
        return pr;
    };

    auto appendPin = [&](const sta::Pin* pin,
                         std::vector<FrozenConeBoundary::PinReq>& dst) {
        if (!pin) {
            return;
        }
        sta::Vertex *v = nullptr, *bv = nullptr;
        graph->pinVertices(pin, v, bv);
        for (sta::Vertex* cand_v : {v, bv}) {
            if (!cand_v || !seen_v.insert(cand_v).second) {
                continue;
            }
            if (auto pr = buildPinReq(cand_v)) {
                dst.push_back(*pr);
            }
        }
    };

    for (auto* it : watched_iterms) {
        if (it && !it->getSigType().isSupply() &&
            it->getSigType() != odb::dbSigType::CLOCK) {
            appendPin(network->dbToSta(it), out.pins);
        }
    }
    for (auto* bt : watched_bterms) {
        if (bt) {
            appendPin(network->dbToSta(bt), out.pins);
        }
    }

    // Track true upstream fanin siblings in a SEPARATE guard list so sibling
    // slacks never mask cone_worst_slack (d_cone = 0), while still protecting
    // global_wns if root or downstream polish overloads a critical fanin net!
    unsigned fanin_sibs = 0;
    for (auto* fn : fanin_orig_nets) {
        if (!fn || !isManagedSignalNet(fn) || fanin_sibs >= 16u) {
            continue;
        }
        for (auto* fit : fn->getITerms()) {
            if (fit && fit->getIoType() == odb::dbIoType::INPUT &&
                fit->getInst() != root_exclude_inst) {
                appendPin(network->dbToSta(fit), out.fanin_guards);
                if (++fanin_sibs >= 16u) {
                    break;
                }
            }
        }
    }
    return out;
}

LocalConeMetrics
LocalConeEvaluator::measureFrozenCone(const FrozenConeBoundary& boundary,
                                      const std::vector<odb::dbNet*>& local_nets,
                                      bool collect_hold) const {
    LocalConeMetrics m;
    if (!sta_ || !sta_->graph()) {
        return m;
    }
    m.global_wns = boundary.ref_global_wns;
    m.global_tns = boundary.ref_global_tns;
    m.global_hold_wns = boundary.ref_global_hold_wns;

    // Ensure graph & topological levels are up-to-date AFTER any buffer/clone
    // topology edits BEFORE reading vertex->level()!
    sta_->searchPreamble();
    auto* graph = sta_->graph();
    if (!graph) {
        return m;
    }
    const auto& scenes = sta_->scenes();
    const sta::Scene* single_scene =
        (scenes.size() == 1u) ? scenes.front() : nullptr;
    const sta::SceneSet scenes_set =
        single_scene ? sta::SceneSet{} : sta::Scene::sceneSet(scenes);

    // Trigger level-bounded forward arrival & delay calculation ONCE at the
    // highest vertex level in the frozen boundary (replaces up to 6*N redundant
    // Sta::arrival() -> searchPreamble() + findArrivals() + SceneSet allocs!).
    sta::Vertex* max_arr_v = nullptr;
    int max_arr_level = -1;
    auto considerArrVertex = [&](sta::Vertex* v) {
        if (v && v->level() > max_arr_level) {
            max_arr_level = v->level();
            max_arr_v = v;
        }
    };
    for (const auto& pr : boundary.pins) {
        considerArrVertex(pr.vertex);
        considerArrVertex(pr.crit_out_r.to_vertex);
        considerArrVertex(pr.crit_out_f.to_vertex);
    }
    for (const auto& fg : boundary.fanin_guards) {
        considerArrVertex(fg.vertex);
        considerArrVertex(fg.crit_out_r.to_vertex);
        considerArrVertex(fg.crit_out_f.to_vertex);
    }
    if (max_arr_v) {
        (void)sta_->arrival(max_arr_v, sta::RiseFallBoth::riseFall(), scenes,
                            sta::MinMax::max());
    }

    auto* search = sta_->search();
    auto readVertexArrivals = [&](sta::Vertex* v, float& out_max_r,
                                  float& out_max_f, float& out_min_r,
                                  float& out_min_f) {
        sta::Arrival max_r = sta::MinMax::max()->initValue();
        sta::Arrival max_f = sta::MinMax::max()->initValue();
        sta::Arrival min_r = sta::MinMax::min()->initValue();
        sta::Arrival min_f = sta::MinMax::min()->initValue();
        if (v) {
            sta::VertexPathIterator path_iter(v, sta_);
            while (path_iter.hasNext()) {
                sta::Path* path = path_iter.next();
                const sta::ClkInfo* clk_info = path->clkInfo(search);
                if (!clk_info || clk_info->isGenClkSrcPath()) {
                    continue;
                }
                if (single_scene) {
                    if (path->scene(sta_) != single_scene) {
                        continue;
                    }
                } else if (!scenes_set.contains(path->scene(sta_))) {
                    continue;
                }
                const sta::Arrival& pa = path->arrival();
                const bool is_rise =
                    (path->transition(sta_) == sta::RiseFall::rise());
                if (path->minMax(sta_) == sta::MinMax::max()) {
                    if (is_rise) {
                        if (sta::delayGreater(pa, max_r, sta::MinMax::max(),
                                              sta_)) {
                            max_r = pa;
                        }
                    } else {
                        if (sta::delayGreater(pa, max_f, sta::MinMax::max(),
                                              sta_)) {
                            max_f = pa;
                        }
                    }
                } else {
                    if (is_rise) {
                        if (sta::delayGreater(pa, min_r, sta::MinMax::min(),
                                              sta_)) {
                            min_r = pa;
                        }
                    } else {
                        if (sta::delayGreater(pa, min_f, sta::MinMax::min(),
                                              sta_)) {
                            min_f = pa;
                        }
                    }
                }
            }
        }
        out_max_r = float(max_r);
        out_max_f = float(max_f);
        out_min_r = float(min_r);
        out_min_f = float(min_f);
    };

    auto evalLiveOutArcDelay =
        [&](sta::Vertex* from_v,
            const FrozenConeBoundary::OutArcRef& ref) -> float {
        if (!from_v || !ref.to_vertex || ref.in_rf_idx < 0 ||
            ref.out_rf_idx < 0) {
            return std::numeric_limits<float>::quiet_NaN();
        }
        float d_live = -std::numeric_limits<float>::infinity();
        sta::VertexOutEdgeIterator e_it(from_v, graph);
        while (e_it.hasNext()) {
            sta::Edge* edge = e_it.next();
            if (!edge || edge->isWire() || edge->role()->isTimingCheck() ||
                edge->to(graph) != ref.to_vertex) {
                continue;
            }
            const auto* aset = edge->timingArcSet();
            if (!aset) {
                continue;
            }
            for (const auto* arc : aset->arcs()) {
                if (!arc || !arc->fromEdge() || !arc->toEdge()) {
                    continue;
                }
                const auto* frf = arc->fromEdge()->asRiseFall();
                const auto* trf = arc->toEdge()->asRiseFall();
                if (!frf || !trf || frf->index() != ref.in_rf_idx ||
                    trf->index() != ref.out_rf_idx) {
                    continue;
                }
                const float d = float(graph->arcDelay(edge, arc, ref.ap_index));
                if (std::isfinite(d) && d > d_live) {
                    d_live = d;
                }
            }
        }
        return std::isfinite(d_live) ? d_live
                                     : std::numeric_limits<float>::quiet_NaN();
    };

    auto evalSetupFromArr = [&](const FrozenConeBoundary::PinReq& pr, float ar,
                                float af) -> float {
        float setup_s = std::numeric_limits<float>::infinity();
        if (std::isfinite(pr.orig_slk_max_r)) {
            if (std::isfinite(ar) && std::abs(ar) < 1.0e18f) {
                float d_sink_delta = 0.0f;
                const float d_live =
                    evalLiveOutArcDelay(pr.vertex, pr.crit_out_r);
                if (std::isfinite(d_live)) {
                    d_sink_delta = pr.crit_out_r.orig_delay - d_live;
                }
                setup_s = std::min(
                    setup_s,
                    pr.orig_slk_max_r + (pr.orig_arr_max_r - ar) +
                        d_sink_delta);
            }
        }
        if (std::isfinite(pr.orig_slk_max_f)) {
            if (std::isfinite(af) && std::abs(af) < 1.0e18f) {
                float d_sink_delta = 0.0f;
                const float d_live =
                    evalLiveOutArcDelay(pr.vertex, pr.crit_out_f);
                if (std::isfinite(d_live)) {
                    d_sink_delta = pr.crit_out_f.orig_delay - d_live;
                }
                setup_s = std::min(
                    setup_s,
                    pr.orig_slk_max_f + (pr.orig_arr_max_f - af) +
                        d_sink_delta);
            }
        }
        return setup_s;
    };

    float cone_hold_worst = std::numeric_limits<float>::infinity();
    for (const auto& pr : boundary.pins) {
        float pin_hold = std::numeric_limits<float>::infinity();
        if (!pr.vertex) {
            if (collect_hold)
                m.hold_at_boundary.push_back(pin_hold);
            continue;
        }
        float ar = 0.0f, af = 0.0f, ar_min = 0.0f, af_min = 0.0f;
        readVertexArrivals(pr.vertex, ar, af, ar_min, af_min);
        const float setup_s = evalSetupFromArr(pr, ar, af);
        if (std::isfinite(setup_s)) {
            m.cone_worst_slack = std::min(m.cone_worst_slack, setup_s);
            if (setup_s < 0.0f) {
                m.cone_tns += setup_s;
            }
        }
        if (std::isfinite(pr.orig_slk_min_r) && std::isfinite(ar_min) &&
            std::abs(ar_min) < 1.0e18f) {
            pin_hold = std::min(
                pin_hold, pr.orig_slk_min_r + (ar_min - pr.orig_arr_min_r));
        }
        if (std::isfinite(pr.orig_slk_min_f) && std::isfinite(af_min) &&
            std::abs(af_min) < 1.0e18f) {
            pin_hold = std::min(
                pin_hold, pr.orig_slk_min_f + (af_min - pr.orig_arr_min_f));
        }
        cone_hold_worst = std::min(cone_hold_worst, pin_hold);
        if (collect_hold)
            m.hold_at_boundary.push_back(pin_hold);
    }
    if (!std::isfinite(m.cone_worst_slack)) {
        m.cone_worst_slack = boundary.ref_global_wns;
    }
    if (std::isfinite(m.cone_worst_slack)) {
        m.global_wns = std::min(boundary.ref_global_wns, m.cone_worst_slack);
    }
    for (const auto& fg : boundary.fanin_guards) {
        if (fg.vertex) {
            float ar = 0.0f, af = 0.0f, ar_min = 0.0f, af_min = 0.0f;
            readVertexArrivals(fg.vertex, ar, af, ar_min, af_min);
            const float fg_s = evalSetupFromArr(fg, ar, af);
            if (std::isfinite(fg_s)) {
                m.global_wns = std::min(m.global_wns, fg_s);
            }
        }
    }
    if (std::isfinite(cone_hold_worst)) {
        m.global_hold_wns =
            std::min(boundary.ref_global_hold_wns, cone_hold_worst);
    }

    auto* network = sta_->getDbNetwork();
    const float max_fanout_opt =
        (common_ && common_->max_fanout > 0) ? float(common_->max_fanout)
                                             : 20.0f;
    std::vector<odb::dbNet*> unique_local_nets;
    unique_local_nets.reserve(local_nets.size());
    std::unordered_set<odb::dbNet*> seen_nets;
    sta::Vertex* max_drv_v = nullptr;
    int max_drv_level = max_arr_level;
    auto considerPinDelayLevel = [&](const sta::Pin* pin) {
        if (!pin) {
            return;
        }
        sta::Vertex *pv = nullptr, *pbv = nullptr;
        graph->pinVertices(pin, pv, pbv);
        if (pv && pv->level() > max_drv_level) {
            max_drv_level = pv->level();
            max_drv_v = pv;
        }
        if (pbv && pbv->level() > max_drv_level) {
            max_drv_level = pbv->level();
            max_drv_v = pbv;
        }
    };
    for (auto* net : local_nets) {
        if (!isManagedSignalNet(net) || !seen_nets.insert(net).second) {
            continue;
        }
        unique_local_nets.push_back(net);
        for (auto* iterm : net->getITerms()) {
            considerPinDelayLevel(network->dbToSta(iterm));
        }
        for (auto* bterm : net->getBTerms()) {
            considerPinDelayLevel(network->dbToSta(bterm));
        }
    }
    if (max_drv_v) {
        sta_->findDelays(max_drv_v);
    }
    for (auto* net : unique_local_nets) {
        auto check_pin_slew = [&](const sta::Pin* pin) {
            if (!pin) {
                return;
            }
            sta::Slew slew;
            const sta::RiseFall* rf = nullptr;
            const sta::Scene* scene = nullptr;
            float limit = 0.0f;
            float slack = 0.0f;
            sta_->checkSlew(pin, scenes, sta::MinMax::max(), false, slew, limit,
                            slack, rf, scene);
            if (scene && limit > 0.0f && std::isfinite(limit)) {
                m.worst_slew_ratio =
                    std::max(m.worst_slew_ratio, float(slew) / limit);
                if (slack < 0.0f) {
                    ++m.local_slew_vios;
                }
            }
        };

        auto* driver_iterm = findNetDriverITerm(net);
        unsigned load_count = 0;
        for (auto* iterm : net->getITerms()) {
            if (iterm == driver_iterm) {
                continue;
            }
            if (iterm->getIoType() == odb::dbIoType::INPUT ||
                iterm->getIoType() == odb::dbIoType::INOUT) {
                ++load_count;
                check_pin_slew(network->dbToSta(iterm));
            }
        }
        for (auto* bterm : net->getBTerms()) {
            if (bterm->getIoType() == odb::dbIoType::OUTPUT ||
                bterm->getIoType() == odb::dbIoType::INOUT) {
                ++load_count;
                check_pin_slew(network->dbToSta(bterm));
            }
        }

        if (driver_iterm) {
            auto* drvr_pin = network->dbToSta(driver_iterm);
            check_pin_slew(drvr_pin);

            const sta::RiseFall* rf = nullptr;
            const sta::Scene* scene = nullptr;
            float cap = 0.0f;
            float cap_limit = 0.0f;
            float cap_slack = 0.0f;
            sta_->checkCapacitance(drvr_pin, scenes, sta::MinMax::max(), cap,
                                   cap_limit, cap_slack, rf, scene);
            if (scene && cap_limit > 0.0f && std::isfinite(cap_limit)) {
                m.worst_cap_ratio =
                    std::max(m.worst_cap_ratio, cap / cap_limit);
                if (sta::fuzzyLess(cap_slack, 0.0f)) {
                    ++m.local_cap_vios;
                }
            }

            float fo = 0.0f;
            float fo_limit = 0.0f;
            float fo_slack = 0.0f;
            sta_->checkFanout(drvr_pin, sta_->cmdMode(), sta::MinMax::max(), fo,
                              fo_limit, fo_slack);
            float fo_ratio = float(load_count) / max_fanout_opt;
            if (fo_limit > 0.0f && std::isfinite(fo_limit)) {
                fo_ratio = std::max(fo_ratio, fo / fo_limit);
            }
            m.worst_fanout_ratio = std::max(m.worst_fanout_ratio, fo_ratio);
            if (fo_ratio > 1.0f || fo_slack < 0.0f) {
                ++m.local_fanout_vios;
            }
        }
    }
    return m;
}

LocalConeEvaluator::TrialScope::TrialScope(
    LocalConeEvaluator& eval, const std::vector<odb::dbNet*>& initial_orig_nets,
    bool pause_gr_observers)
    : eval_(eval), tx_(eval.block_) {
    if (pause_gr_observers && eval_.set_local_eval_paused_) {
        eval_.set_local_eval_paused_(true);
        paused_ = true;
    }
    if (eval_.abacus_ && eval_.abacus_->active()) {
        eval_.abacus_->beginTx();
        abacus_tx_active_ = true;
    }
    trackOriginalNets(initial_orig_nets);
}

LocalConeEvaluator::TrialScope::~TrialScope() {
    if (active_) {
        rollback();
    }
}

void LocalConeEvaluator::TrialScope::trackOriginalNet(odb::dbNet* net) {
    if (!net || !eval_.isManagedSignalNet(net)) {
        return;
    }
    const uint32_t id = net->getId();
    if (eval_.sta_) {
        if (auto* sn = eval_.sta_->getDbNetwork()->dbToSta(net)) {
            touched_sta_nets_.insert(sn);
        }
    }
    if (!created_net_ids_.contains(id)) {
        if (orig_net_ids_.insert(id).second) {
            tx_.preserveNetPinOrder(net);
        }
    }
}

void LocalConeEvaluator::TrialScope::trackOriginalNets(
    const std::vector<odb::dbNet*>& nets) {
    for (auto* net : nets) {
        trackOriginalNet(net);
    }
}

void LocalConeEvaluator::TrialScope::trackIncidentOriginalNets(
    odb::dbInst* inst) {
    if (!inst) {
        return;
    }
    for (auto* iterm : inst->getITerms()) {
        trackOriginalNet(iterm->getNet());
    }
}

void LocalConeEvaluator::TrialScope::trackCreatedNet(odb::dbNet* net) {
    if (!net) {
        return;
    }
    const uint32_t id = net->getId();
    if (eval_.sta_) {
        if (auto* sn = eval_.sta_->getDbNetwork()->dbToSta(net)) {
            touched_sta_nets_.insert(sn);
        }
    }
    orig_net_ids_.erase(id);
    created_net_ids_.insert(id);
}

void LocalConeEvaluator::TrialScope::trackCreatedInst(odb::dbInst* inst) {
    if (inst) {
        created_any_inst_ = true;
    }
}

bool LocalConeEvaluator::TrialScope::legalizePending() {
    if (!eval_.abacus_ || !eval_.abacus_->active()) {
        return true;
    }
    // Always record Abacus placement writes inside a child EcoTransaction
    // merged into tx_, because OpenDB undoEco/commitEco leaves block->journal_
    // null after any earlier nested child transaction.
    EcoTransaction leg_tx(eval_.block_);
    std::vector<odb::dbInst*> moved;
    eval_.abacus_->applyPendingToDb(&moved);
    leg_tx.commit();
    for (auto* inst : moved) {
        trackIncidentOriginalNets(inst);
    }
    return true;
}

std::vector<odb::dbNet*> LocalConeEvaluator::TrialScope::collectLiveTrackedNets(
    const std::vector<odb::dbNet*>& extra_nets) const {
    std::vector<odb::dbNet*> live;
    live.reserve(orig_net_ids_.size() + created_net_ids_.size() +
                 extra_nets.size());
    std::unordered_set<odb::dbNet*> seen;
    auto push_if_valid = [&](odb::dbNet* net) {
        if (net && eval_.isManagedSignalNet(net) && seen.insert(net).second) {
            live.push_back(net);
        }
    };
    for (uint32_t id : orig_net_ids_) {
        push_if_valid(odb::dbNet::getValidNet(eval_.block_, id));
    }
    for (uint32_t id : created_net_ids_) {
        push_if_valid(odb::dbNet::getValidNet(eval_.block_, id));
    }
    for (auto* net : extra_nets) {
        push_if_valid(net);
    }
    return live;
}

void LocalConeEvaluator::TrialScope::refreshLocal(
    const std::vector<odb::dbNet*>& extra_nets, bool update_requireds,
    bool run_find_all_arrivals, bool topology_changed) {
    legalizePending();
    for (auto* net : extra_nets) {
        trackOriginalNet(net);
    }
    if (topology_changed) {
        eval_.evictNetworkDriverCache(touched_sta_nets_);
    }
    eval_.refreshLocalNets(collectLiveTrackedNets(extra_nets),
                           /*topology_changed=*/false, update_requireds,
                           run_find_all_arrivals);
}

LocalConeMetrics LocalConeEvaluator::TrialScope::measure(
    const std::vector<odb::dbITerm*>& watched_iterms,
    const std::vector<odb::dbBTerm*>& watched_bterms,
    const std::vector<odb::dbNet*>& extra_nets) const {
    return eval_.measureCone(watched_iterms, watched_bterms,
                             collectLiveTrackedNets(extra_nets));
}

LocalConeMetrics LocalConeEvaluator::TrialScope::measureFrozen(
    const FrozenConeBoundary& boundary, const std::vector<odb::dbNet*>& extra_nets,
    bool collect_hold) const {
    return eval_.measureFrozenCone(boundary, collectLiveTrackedNets(extra_nets),
                                   collect_hold);
}

LocalTuneStats LocalConeEvaluator::TrialScope::tuneNeighborhood(
    const std::vector<odb::dbInst*>& focus_insts,
    const std::vector<odb::dbITerm*>& watched_iterms,
    const std::vector<odb::dbBTerm*>& watched_bterms,
    const LocalTuneOptions& opts) {
    LocalTuneStats stats;
    if (!active_ || !eval_.cells_ || !eval_.analysis_ || !eval_.sta_) {
        return stats;
    }

    auto* network = eval_.sta_->getDbNetwork();

    // Deduplicate and filter eligible focus instances (bounded by max_insts).
    std::vector<odb::dbInst*> insts;
    insts.reserve(std::min<size_t>(focus_insts.size(), opts.max_insts));
    std::unordered_set<odb::dbInst*> seen_insts;
    for (auto* inst : focus_insts) {
        if (!inst || !seen_insts.insert(inst).second) {
            continue;
        }
        if (!isEligibleForLocalSizing(inst, eval_.sta_, network, eval_.analysis_,
                                      eval_.common_, opts)) {
            continue;
        }
        insts.push_back(inst);
        if (insts.size() >= opts.max_insts) {
            break;
        }
    }
    if (insts.empty()) {
        return stats;
    }

    for (auto* inst : insts) {
        trackIncidentOriginalNets(inst);
    }

    // Track instances owning watched pins: resizing them alters required times
    // at watched pins, whereas upstream root/repeater sizing only alters forward
    // arrivals (allowing O(cone) arrival-only probes without findRequireds!).
    std::unordered_set<odb::dbInst*> watched_owners;
    watched_owners.reserve(watched_iterms.size() + 8);
    for (auto* it : watched_iterms) {
        if (it && it->getInst()) {
            watched_owners.insert(it->getInst());
        }
    }

    // Build compact hot-watched pin subset (up to 32 worst-slack pins) so
    // inner probes run in O(32) even on 650-leaf trees!
    struct HotPin {
        const sta::Pin* pin = nullptr;
        float base_req = 0.0f;
    };
    std::vector<HotPin> hot_pins;
    {
        std::vector<std::tuple<float, const sta::Pin*, float>> ranked;
        ranked.reserve(watched_iterms.size() + watched_bterms.size());
        std::unordered_set<const sta::Pin*> seen_p;
        auto addPin = [&](const sta::Pin* p) {
            if (!p || !seen_p.insert(p).second) {
                return;
            }
            const float slk = pinSetupSlack(eval_.sta_, p);
            if (!std::isfinite(slk)) {
                return;
            }
            const float arr = float(eval_.sta_->arrival(
                p, sta::RiseFallBoth::riseFall(), sta::MinMax::max()));
            const float req = std::isfinite(arr) ? (slk + arr) : slk;
            ranked.emplace_back(slk, p, req);
        };
        for (auto* it : watched_iterms) {
            if (it && it->getNet()) {
                addPin(network->dbToSta(it));
            }
        }
        for (auto* bt : watched_bterms) {
            if (bt && bt->getNet()) {
                addPin(network->dbToSta(bt));
            }
        }
        std::sort(ranked.begin(), ranked.end(),
                  [](const auto& a, const auto& b) {
                      return std::get<0>(a) < std::get<0>(b);
                  });
        const size_t cap_n = std::min<size_t>(ranked.size(), 32u);
        hot_pins.reserve(cap_n);
        for (size_t i = 0; i < cap_n; ++i) {
            hot_pins.push_back({std::get<1>(ranked[i]), std::get<2>(ranked[i])});
        }
    }
    if (hot_pins.empty()) {
        return stats;
    }

    auto refreshBaseReqs = [&]() {
        eval_.sta_->findRequireds();
        for (auto& hp : hot_pins) {
            const float slk = pinSetupSlack(eval_.sta_, hp.pin);
            const float arr = float(eval_.sta_->arrival(
                hp.pin, sta::RiseFallBoth::riseFall(), sta::MinMax::max()));
            if (std::isfinite(slk) && std::isfinite(arr)) {
                hp.base_req = slk + arr;
            }
        }
    };

    struct FastMetrics {
        float cone_worst = std::numeric_limits<float>::infinity();
        float cone_tns = 0.0f;
        unsigned drv_vios = 0;
        float worst_slew_ratio = 0.0f;
        float worst_cap_ratio = 0.0f;
    };

    auto measureFast = [&](const std::vector<odb::dbNet*>& check_nets,
                           bool use_live_slack) -> FastMetrics {
        FastMetrics fm;
        for (const auto& hp : hot_pins) {
            float s = 0.0f;
            if (use_live_slack) {
                s = pinSetupSlack(eval_.sta_, hp.pin);
            } else {
                const float arr = float(eval_.sta_->arrival(
                    hp.pin, sta::RiseFallBoth::riseFall(), sta::MinMax::max()));
                s = std::isfinite(arr) ? (hp.base_req - arr)
                                       : pinSetupSlack(eval_.sta_, hp.pin);
            }
            if (!std::isfinite(s)) {
                continue;
            }
            fm.cone_worst = std::min(fm.cone_worst, s);
            if (s < 0.0f) {
                fm.cone_tns += s;
            }
        }
        const auto& scenes = eval_.sta_->scenes();
        for (auto* net : check_nets) {
            if (!eval_.isManagedSignalNet(net)) {
                continue;
            }
            auto* drvr_it = findNetDriverITerm(net);
            if (!drvr_it) {
                continue;
            }
            auto* drvr_pin = network->dbToSta(drvr_it);
            const sta::RiseFall* rf = nullptr;
            const sta::Scene* scene = nullptr;
            float cap = 0.0f, cap_lim = 0.0f, cap_slk = 0.0f;
            eval_.sta_->checkCapacitance(drvr_pin, scenes, sta::MinMax::max(),
                                         cap, cap_lim, cap_slk, rf, scene);
            if (scene && cap_lim > 0.0f && std::isfinite(cap_lim)) {
                fm.worst_cap_ratio = std::max(fm.worst_cap_ratio, cap / cap_lim);
                if (sta::fuzzyLess(cap_slk, 0.0f)) {
                    ++fm.drv_vios;
                }
            }
            auto checkPinSlew = [&](const sta::Pin* p) {
                if (!p) {
                    return;
                }
                sta::Slew sl;
                const sta::Scene* sc = nullptr;
                float lim = 0.0f, slk = 0.0f;
                eval_.sta_->checkSlew(p, scenes, sta::MinMax::max(), false, sl,
                                      lim, slk, rf, sc);
                if (sc && lim > 0.0f && std::isfinite(lim)) {
                    fm.worst_slew_ratio =
                        std::max(fm.worst_slew_ratio, float(sl) / lim);
                    if (slk < 0.0f) {
                        ++fm.drv_vios;
                    }
                }
            };
            checkPinSlew(drvr_pin);
            unsigned checked_loads = 0;
            for (auto* it : net->getITerms()) {
                if (it == drvr_it) {
                    continue;
                }
                if (it->getIoType() == odb::dbIoType::INPUT ||
                    it->getIoType() == odb::dbIoType::INOUT) {
                    checkPinSlew(network->dbToSta(it));
                    if (++checked_loads >= 20u) {
                        break;
                    }
                }
            }
        }
        return fm;
    };

    // Helper: select a compact ladder (<= opts.max_candidates_per_inst + 1) of
    // equivalent masters for an instance.
    auto pickCandidates = [&](odb::dbInst* inst, bool drv_only,
                              bool want_downsize,
                              bool allow_1step_downsize) {
        std::vector<odb::dbMaster*> chosen;
        auto* cur_master = inst->getMaster();
        auto* cur_lcell = network->libertyCell(network->dbToSta(cur_master));
        if (!cur_master || !cur_lcell) {
            return chosen;
        }
        const double cur_area = detail::area(cur_master);
        const int cur_w = static_cast<int>(cur_master->getWidth());
        const int cur_vt = eval_.analysis_->vtRank(cur_master);
        const auto cur_dk = eval_.analysis_->driveKey(cur_master);
        const float cur_in_cap = totalInputCap(cur_lcell);

        auto equivs =
            eval_.cells_->equivalentCells(inst, /*allow_downsize=*/true);

        std::vector<const detail::CellModel*> ups;
        std::vector<const detail::CellModel*> vt_same_drive;
        std::vector<const detail::CellModel*> downs;

        for (const auto* cm : equivs) {
            if (!cm || !cm->master || cm->master == cur_master) {
                continue;
            }
            if (!compatibleCellMasters(cur_master, cm->master)) {
                continue;
            }
            if (opts.zero_displacement_only &&
                static_cast<int>(cm->master->getWidth()) != cur_w) {
                continue;
            }
            const int cand_vt = eval_.analysis_->vtRank(cm->master);
            const auto cand_dk = eval_.analysis_->driveKey(cm->master);
            const double cand_area = detail::area(cm->master);
            const float cand_in_cap = totalInputCap(cm->cell);

            const bool stronger_drive =
                (cur_dk && cand_dk) ? (*cand_dk > *cur_dk)
                                    : (cand_area > cur_area + 1e-6);
            const bool same_drive =
                (cur_dk && cand_dk) ? (*cand_dk == *cur_dk)
                                    : (std::abs(cand_area - cur_area) <= 1e-6);
            const bool weaker_drive = !stronger_drive && !same_drive;

            if (same_drive && cand_vt > cur_vt) {
                vt_same_drive.push_back(cm);
            } else if (stronger_drive && cand_vt >= cur_vt) {
                ups.push_back(cm);
            } else if (weaker_drive && cand_in_cap < cur_in_cap - 1e-18f) {
                downs.push_back(cm);
            }
        }

        std::sort(ups.begin(), ups.end(), [&](const auto* a, const auto* b) {
            const double aa = detail::area(a->master);
            const double ba = detail::area(b->master);
            if (std::abs(aa - ba) > 1e-6) {
                return aa < ba;
            }
            return eval_.analysis_->vtRank(a->master) >
                   eval_.analysis_->vtRank(b->master);
        });
        std::sort(vt_same_drive.begin(), vt_same_drive.end(),
                  [&](const auto* a, const auto* b) {
                      return eval_.analysis_->vtRank(a->master) >
                             eval_.analysis_->vtRank(b->master);
                  });
        std::sort(downs.begin(), downs.end(), [&](const auto* a, const auto* b) {
            const float ca = totalInputCap(a->cell);
            const float cb = totalInputCap(b->cell);
            if (std::abs(ca - cb) > 1e-18f) {
                return ca < cb;
            }
            return eval_.analysis_->vtRank(a->master) >
                   eval_.analysis_->vtRank(b->master);
        });

        const unsigned cap_cands = std::max(2u, opts.max_candidates_per_inst);
        auto pushUnique = [&](odb::dbMaster* m) {
            if (m && chosen.size() < cap_cands &&
                std::find(chosen.begin(), chosen.end(), m) == chosen.end()) {
                chosen.push_back(m);
            }
        };

        if (want_downsize) {
            if (!downs.empty()) {
                pushUnique(downs.front()->master);
                if (downs.size() > 1) {
                    pushUnique(downs.back()->master);
                }
            }
            return chosen;
        }

        if (!vt_same_drive.empty()) {
            pushUnique(vt_same_drive.front()->master);
        }

        std::vector<const detail::CellModel*> dedup_ups;
        for (const auto* cm : ups) {
            if (dedup_ups.empty() ||
                std::abs(detail::area(cm->master) -
                         detail::area(dedup_ups.back()->master)) > 1e-6) {
                dedup_ups.push_back(cm);
            }
        }
        if (!dedup_ups.empty()) {
            pushUnique(dedup_ups[0]->master);
            if (dedup_ups.size() > 2) {
                pushUnique(dedup_ups[dedup_ups.size() / 2]->master);
            }
            if (dedup_ups.size() > 1) {
                pushUnique(dedup_ups.back()->master);
            }
        }

        if (!drv_only && allow_1step_downsize && !downs.empty() &&
            chosen.size() < cap_cands + 1u) {
            odb::dbMaster* dm = downs.back()->master;
            if (dm && std::find(chosen.begin(), chosen.end(), dm) == chosen.end()) {
                chosen.push_back(dm);
            }
        }
        return chosen;
    };

    auto applyBestSwapDirectly = [&](odb::dbInst* inst,
                                     odb::dbMaster* cand_master,
                                     bool need_req) -> bool {
        if (!inst || !cand_master || inst->getMaster() == cand_master) {
            return false;
        }
        const auto inst_nets = incidentSignalNets(eval_.sta_, network, inst);
        const int prev_w = static_cast<int>(inst->getMaster()->getWidth());
        const int new_w = static_cast<int>(cand_master->getWidth());

        // CRITICAL: wrap every committed swap inside its own child
        // EcoTransaction + commit() so edits are always merged into the outer
        // TrialScope journal even after earlier probe_tx.rollback() calls left
        // OpenDB's active block->journal_ == nullptr!
        EcoTransaction apply_tx(eval_.block_);
        bool apply_abacus = false;
        if (eval_.abacus_ && eval_.abacus_->active()) {
            eval_.abacus_->beginTx();
            apply_abacus = true;
        }
        if (!replaceCell({inst, cand_master})) {
            apply_tx.rollback();
            if (apply_abacus) {
                eval_.abacus_->rollbackTx();
            }
            return false;
        }
        std::vector<odb::dbNet*> geom_nets;
        std::vector<odb::dbNet*> cap_nets = inst_nets;
        if (apply_abacus && new_w != prev_w) {
            if (!eval_.abacus_->resizeCell(inst, new_w)) {
                apply_tx.rollback();
                eval_.abacus_->rollbackTx();
                return false;
            }
            geom_nets = inst_nets;
            std::vector<odb::dbInst*> moved;
            eval_.abacus_->applyPendingToDb(&moved);
            for (auto* mi : moved) {
                for (auto* mn : incidentSignalNets(eval_.sta_, network, mi)) {
                    trackOriginalNet(mn);
                    if (std::find(geom_nets.begin(), geom_nets.end(), mn) ==
                        geom_nets.end()) {
                        geom_nets.push_back(mn);
                    }
                }
            }
        }
        apply_tx.commit();
        if (apply_abacus) {
            eval_.abacus_->commitTx();
        }
        eval_.refreshLocalSizing(geom_nets, cap_nets, need_req);
        if (need_req) {
            refreshBaseReqs();
        }
        return true;
    };

    const TechDesignScale scale =
        eval_.analysis_ ? eval_.analysis_->techScale() : TechDesignScale{};
    const float d_fo4 = (scale.d_fo4 > 0.0f) ? scale.d_fo4 : 1.0e-11f;
    const float slack_noise =
        (scale.d_fo4 > 0.0f) ? scale.noiseFloor() : (d_fo4 / 60.0f);
    const float drv_timing_tol = std::max(3.0f * slack_noise, 0.05f * d_fo4);
    const float eff_sib_margin =
        (opts.sibling_downsize_margin >= 0.0f)
            ? opts.sibling_downsize_margin
            : (1.67f * d_fo4);
    const float eff_min_gain =
        (opts.min_slack_gain >= 0.0f)
            ? opts.min_slack_gain
            : (0.5f * slack_noise);
    const double norm_area = std::max(1.0, scale.a_typ_dbu2);

    // Pass 1: Clear local DRV & proactive slew/cap cushion on focus drivers.
    for (auto* inst : insts) {
        const auto inst_nets = incidentSignalNets(eval_.sta_, network, inst);
        if (inst_nets.empty()) {
            continue;
        }
        const bool need_req = watched_owners.contains(inst);
        const FastMetrics base_fm = measureFast(inst_nets, need_req);
        if (base_fm.drv_vios == 0 &&
            base_fm.worst_slew_ratio <= opts.slew_repair_ratio &&
            base_fm.worst_cap_ratio <= opts.cap_repair_ratio) {
            continue;
        }
        const auto cands = pickCandidates(inst, /*drv_only=*/true,
                                          /*want_downsize=*/false,
                                          /*allow_1step_downsize=*/false);
        odb::dbMaster* best_master = nullptr;
        double best_score = -1e30;
        const int prev_w = static_cast<int>(inst->getMaster()->getWidth());
        for (auto* cand : cands) {
            const int new_w = static_cast<int>(cand->getWidth());
            EcoTransaction probe_tx(eval_.block_);
            bool probe_abacus = false;
            if (eval_.abacus_ && eval_.abacus_->active()) {
                eval_.abacus_->beginTx();
                probe_abacus = true;
            }
            ++stats.evaluated_candidates;
            bool ok = replaceCell({inst, cand});
            std::vector<odb::dbNet*> geom_nets;
            std::vector<odb::dbNet*> check_nets = inst_nets;
            if (ok && probe_abacus && new_w != prev_w) {
                ok = eval_.abacus_->resizeCell(inst, new_w);
                if (ok) {
                    geom_nets = inst_nets;
                    std::vector<odb::dbInst*> moved;
                    eval_.abacus_->applyPendingToDb(&moved);
                    for (auto* mi : moved) {
                        for (auto* mn :
                             incidentSignalNets(eval_.sta_, network, mi)) {
                            // Register displaced neighbor nets BEFORE Steiner RC
                            // overwrites their GR parasitics so TrialScope
                            // rollback restores exact original GR RC!
                            trackOriginalNet(mn);
                            if (std::find(geom_nets.begin(), geom_nets.end(),
                                          mn) == geom_nets.end()) {
                                geom_nets.push_back(mn);
                            }
                        }
                    }
                }
            }
            if (ok) {
                eval_.refreshLocalSizing(geom_nets, inst_nets, need_req);
                const FastMetrics m = measureFast(check_nets, need_req);
                const float cur_ratio = std::max(base_fm.worst_slew_ratio,
                                                 base_fm.worst_cap_ratio);
                const float new_ratio =
                    std::max(m.worst_slew_ratio, m.worst_cap_ratio);
                const bool drv_better =
                    m.drv_vios < base_fm.drv_vios ||
                    (m.drv_vios == base_fm.drv_vios &&
                     new_ratio < cur_ratio - 0.03f);
                const bool timing_safe =
                    m.cone_worst >= base_fm.cone_worst - drv_timing_tol;
                if (drv_better && timing_safe) {
                    const double score =
                        double(int(base_fm.drv_vios) - int(m.drv_vios)) * 100.0 +
                        double(cur_ratio - new_ratio) * 10.0 +
                        double(m.cone_worst - base_fm.cone_worst) /
                            double(d_fo4) * 3.5;
                    if (score > best_score) {
                        best_score = score;
                        best_master = cand;
                    }
                }
            }
            probe_tx.rollback();
            if (probe_abacus) {
                eval_.abacus_->rollbackTx();
            }
            eval_.refreshLocalSizing(geom_nets, inst_nets, /*update_requireds=*/false);
        }
        if (best_master && applyBestSwapDirectly(inst, best_master, need_req)) {
            ++stats.drv_fixes;
        }
    }

    // Pass 2: Fast coordinate setup polish (critical upsizing/VT + slack-rich
    // non-critical sibling downsizing).
    for (unsigned round = 0; round < opts.max_rounds; ++round) {
        bool round_improved = false;
        for (auto* inst : insts) {
            const auto inst_nets = incidentSignalNets(eval_.sta_, network, inst);
            if (inst_nets.empty()) {
                continue;
            }
            const bool need_req = watched_owners.contains(inst);
            const FastMetrics base_fm = measureFast(inst_nets, need_req);
            const float inst_slack =
                need_req ? instWorstPinSlack(eval_.sta_, network, inst)
                         : base_fm.cone_worst;
            const bool is_slack_rich_sibling =
                need_req && opts.allow_downsize && std::isfinite(inst_slack) &&
                inst_slack > base_fm.cone_worst + eff_sib_margin &&
                inst_slack > 0.0f;

            const auto cands =
                pickCandidates(inst, /*drv_only=*/false,
                               /*want_downsize=*/is_slack_rich_sibling,
                               /*allow_1step_downsize=*/opts.allow_downsize);
            if (cands.empty()) {
                continue;
            }

            odb::dbMaster* best_master = nullptr;
            double best_score = -1e30;
            const double cur_area = detail::area(inst->getMaster());
            const int prev_w = static_cast<int>(inst->getMaster()->getWidth());

            for (auto* cand : cands) {
                const int new_w = static_cast<int>(cand->getWidth());
                EcoTransaction probe_tx(eval_.block_);
                bool probe_abacus = false;
                if (eval_.abacus_ && eval_.abacus_->active()) {
                    eval_.abacus_->beginTx();
                    probe_abacus = true;
                }
                ++stats.evaluated_candidates;
                bool ok = replaceCell({inst, cand});
                std::vector<odb::dbNet*> geom_nets;
                if (ok && probe_abacus && new_w != prev_w) {
                    ok = eval_.abacus_->resizeCell(inst, new_w);
                    if (ok) {
                        geom_nets = inst_nets;
                        std::vector<odb::dbInst*> moved;
                        eval_.abacus_->applyPendingToDb(&moved);
                        for (auto* mi : moved) {
                            for (auto* mn :
                                 incidentSignalNets(eval_.sta_, network, mi)) {
                                // Register displaced neighbor nets BEFORE
                                // Steiner RC overwrites their GR parasitics!
                                trackOriginalNet(mn);
                                if (std::find(geom_nets.begin(),
                                              geom_nets.end(),
                                              mn) == geom_nets.end()) {
                                    geom_nets.push_back(mn);
                                }
                            }
                        }
                    }
                }
                if (ok) {
                    eval_.refreshLocalSizing(geom_nets, inst_nets, need_req);
                    const FastMetrics m = measureFast(inst_nets, need_req);
                    const bool drv_ok =
                        m.drv_vios <= base_fm.drv_vios &&
                        m.worst_slew_ratio <=
                            std::max(base_fm.worst_slew_ratio + 0.01f, 0.90f) &&
                        m.worst_cap_ratio <=
                            std::max(base_fm.worst_cap_ratio + 0.01f, 0.94f);
                    const float d_wns = m.cone_worst - base_fm.cone_worst;
                    const float d_tns = m.cone_tns - base_fm.cone_tns;
                    const float sibling_after =
                        is_slack_rich_sibling
                            ? instWorstPinSlack(eval_.sta_, network, inst)
                            : 0.0f;
                    const bool sibling_safe =
                        !is_slack_rich_sibling ||
                        !std::isfinite(sibling_after) ||
                        sibling_after >
                            base_fm.cone_worst + 0.5f * eff_sib_margin;
                    const bool improved =
                        (d_wns > eff_min_gain && d_tns >= -slack_noise) ||
                        (d_wns >= -eff_min_gain &&
                         d_tns > 2.0f * eff_min_gain);

                    if (drv_ok && sibling_safe && improved) {
                        const double d_area = detail::area(cand) - cur_area;
                        const double score =
                            double(d_wns) / double(d_fo4) * 350.0 +
                            double(d_tns) / double(d_fo4) * 70.0 -
                            std::max(0.0, d_area) / norm_area * 0.01;
                        if (score > best_score) {
                            best_score = score;
                            best_master = cand;
                        }
                    }
                }
                probe_tx.rollback();
                if (probe_abacus) {
                    eval_.abacus_->rollbackTx();
                }
                eval_.refreshLocalSizing(geom_nets, inst_nets,
                                         /*update_requireds=*/false,
                                         /*run_find_all_arrivals=*/false);
            }

            if (best_master) {
                const bool was_downsize =
                    detail::area(best_master) < cur_area - 1e-6;
                if (applyBestSwapDirectly(inst, best_master, need_req)) {
                    round_improved = true;
                    if (was_downsize) {
                        ++stats.downsizes;
                    } else {
                        ++stats.upsizes;
                    }
                }
            }
        }
        if (!round_improved) {
            break;
        }
    }

    // One final requireds sync after coordinate tuning completes so subsequent
    // TrialScope::measure() sees exact global WNS/TNS/hold.
    eval_.sta_->updateTiming(false);
    eval_.sta_->findRequireds();
    return stats;
}

LocalTuneStats LocalConeEvaluator::TrialScope::polishFrozenCone(
    const std::vector<odb::dbInst*>& focus_insts,
    const FrozenConeBoundary& boundary, const LocalTuneOptions& opts,
    std::vector<std::pair<odb::dbInst*, odb::dbMaster*>>* out_applied_swaps) {
    LocalTuneStats stats;
    if (!active_ || !eval_.cells_ || !eval_.analysis_ || !eval_.sta_ ||
        boundary.pins.empty()) {
        return stats;
    }
    auto* network = eval_.sta_->getDbNetwork();
    const auto& scale = eval_.analysis_->techScale();
    const float d_fo4 = scale.d_fo4;
    const float noise = scale.noiseFloor();
    const double norm_area = std::max(1.0, scale.a_typ_dbu2);
    const float eff_min_gain =
        (opts.min_slack_gain >= 0.0f) ? opts.min_slack_gain : (0.5f * noise);

    std::vector<odb::dbInst*> insts;
    insts.reserve(std::min<size_t>(focus_insts.size(), opts.max_insts));
    std::unordered_set<odb::dbInst*> seen;
    std::unordered_map<odb::dbInst*, odb::dbMaster*> orig_masters;
    for (auto* inst : focus_insts) {
        if (!inst || !seen.insert(inst).second) {
            continue;
        }
        if (!isEligibleForLocalSizing(inst, eval_.sta_, network, eval_.analysis_,
                                      eval_.common_, opts)) {
            continue;
        }
        insts.push_back(inst);
        orig_masters.emplace(inst, inst->getMaster());
        trackIncidentOriginalNets(inst);
        if (insts.size() >= opts.max_insts) {
            break;
        }
    }
    if (insts.empty()) {
        return stats;
    }

    auto collectShortlist = [&](odb::dbInst* inst,
                                bool drv_pressure) -> std::vector<odb::dbMaster*> {
        std::vector<odb::dbMaster*> chosen;
        auto* cur_m = inst->getMaster();
        const auto* cur_lc = network->libertyCell(inst);
        const auto* fam = eval_.analysis_->equivalentFamilyIndices(cur_m);
        if (!cur_lc || !fam || fam->empty()) {
            return chosen;
        }
        const double cur_area = detail::area(cur_m);
        const int cur_vt = eval_.analysis_->vtRank(cur_lc);
        const bool has_vt = eval_.analysis_->hasVtGroups();
        const auto cur_drv = eval_.analysis_->driveKey(cur_m);
        const auto& choices = eval_.analysis_->cellChoices();

        std::vector<const detail::CellModel*> vt_same;
        std::vector<const detail::CellModel*> ups;
        std::vector<const detail::CellModel*> downs;
        for (size_t idx : *fam) {
            const auto& cm = choices[idx];
            if (!cm.master || !cm.cell || cm.master == cur_m) {
                continue;
            }
            if (has_vt && eval_.analysis_->vtRank(cm.cell) < cur_vt) {
                continue;
            }
            if (opts.zero_displacement_only &&
                (cm.master->getWidth() > cur_m->getWidth() ||
                 cm.master->getHeight() != cur_m->getHeight() ||
                 cm.master->getSite() != cur_m->getSite())) {
                continue;
            }
            const double ca = detail::area(cm.master);
            const auto cd = eval_.analysis_->driveKey(cm.master);
            const bool same_drv =
                (cur_drv && cd)
                    ? (*cur_drv == *cd)
                    : eval_.analysis_->isVtSwap(cur_m, cm.master);
            if (same_drv && ca <= cur_area + 1e-6 &&
                (!has_vt || eval_.analysis_->vtRank(cm.cell) > cur_vt)) {
                vt_same.push_back(&cm);
            } else if (ca > cur_area + 1e-6) {
                ups.push_back(&cm);
            } else if (opts.allow_downsize && ca < cur_area - 1e-6 &&
                       !drv_pressure) {
                downs.push_back(&cm);
            }
        }
        auto sortByAreaFastVt = [&](std::vector<const detail::CellModel*>& v) {
            std::sort(v.begin(), v.end(),
                      [&](const detail::CellModel* a,
                          const detail::CellModel* b) {
                          const double aa = detail::area(a->master);
                          const double ab = detail::area(b->master);
                          if (std::abs(aa - ab) > 1e-6) {
                              return aa < ab;
                          }
                          return eval_.analysis_->vtRank(a->cell) >
                                 eval_.analysis_->vtRank(b->cell);
                      });
        };
        sortByAreaFastVt(vt_same);
        sortByAreaFastVt(ups);
        sortByAreaFastVt(downs);

        const unsigned cap_cands = std::max(2u, opts.max_candidates_per_inst);
        auto pushU = [&](odb::dbMaster* m) {
            if (m && chosen.size() < cap_cands &&
                std::find(chosen.begin(), chosen.end(), m) == chosen.end()) {
                chosen.push_back(m);
            }
        };
        if (!vt_same.empty()) {
            pushU(vt_same.front()->master);
        }
        std::vector<const detail::CellModel*> dedup_ups;
        for (const auto* cm : ups) {
            if (dedup_ups.empty() ||
                std::abs(detail::area(cm->master) -
                         detail::area(dedup_ups.back()->master)) > 1e-6) {
                dedup_ups.push_back(cm);
            }
        }
        if (!dedup_ups.empty()) {
            pushU(dedup_ups[0]->master);
            if (dedup_ups.size() > 2u) {
                pushU(dedup_ups[dedup_ups.size() / 2u]->master);
            }
            if (dedup_ups.size() > 1u) {
                pushU(dedup_ups.back()->master);
            }
        }
        if (!downs.empty() && chosen.size() < cap_cands) {
            pushU(downs.back()->master);
        }
        return chosen;
    };

    auto applySwapZeroReq = [&](odb::dbInst* inst,
                                odb::dbMaster* cand_master) -> bool {
        if (!inst || !cand_master || inst->getMaster() == cand_master) {
            return false;
        }
        const auto inst_nets = incidentSignalNets(eval_.sta_, network, inst);
        const int prev_w = static_cast<int>(inst->getMaster()->getWidth());
        const int new_w = static_cast<int>(cand_master->getWidth());

        EcoTransaction apply_tx(eval_.block_);
        bool apply_abacus = false;
        if (eval_.abacus_ && eval_.abacus_->active()) {
            eval_.abacus_->beginTx();
            apply_abacus = true;
        }
        bool ok = replaceCell({inst, cand_master});
        std::vector<odb::dbNet*> geom_nets;
        if (ok && apply_abacus && new_w != prev_w) {
            ok = eval_.abacus_->resizeCell(inst, new_w);
            if (ok) {
                geom_nets = inst_nets;
                std::vector<odb::dbInst*> moved;
                eval_.abacus_->applyPendingToDb(&moved);
                for (auto* mi : moved) {
                    trackIncidentOriginalNets(mi);
                    for (auto* mn : incidentSignalNets(eval_.sta_, network, mi)) {
                        if (std::find(geom_nets.begin(), geom_nets.end(), mn) ==
                            geom_nets.end()) {
                            geom_nets.push_back(mn);
                        }
                    }
                }
            }
        }
        if (!ok) {
            apply_tx.rollback();
            if (apply_abacus) {
                eval_.abacus_->rollbackTx();
            }
            eval_.refreshLocalSizing(geom_nets, inst_nets,
                                     /*update_requireds=*/false,
                                     /*run_find_all_arrivals=*/false);
            return false;
        }
        apply_tx.commit();
        if (apply_abacus) {
            eval_.abacus_->commitTx();
        }
        eval_.refreshLocalSizing(geom_nets, inst_nets,
                                 /*update_requireds=*/false,
                                 /*run_find_all_arrivals=*/false);
        return true;
    };

    LocalConeMetrics cur_m = measureFrozen(boundary);
    const float hold_floor =
        std::min(boundary.ref_global_hold_wns, 0.0f) - 1.5f * noise;

    for (unsigned round = 0; round < opts.max_rounds; ++round) {
        bool round_improved = false;
        for (auto* inst : insts) {
            const auto inst_nets = incidentSignalNets(eval_.sta_, network, inst);
            if (inst_nets.empty()) {
                continue;
            }
            const bool drv_pressure =
                cur_m.totalLocalDrv() > 0u ||
                cur_m.worst_slew_ratio > opts.slew_repair_ratio ||
                cur_m.worst_cap_ratio > opts.cap_repair_ratio;
            const auto cands = collectShortlist(inst, drv_pressure);
            if (cands.empty()) {
                continue;
            }

            odb::dbMaster* best_master = nullptr;
            double best_score = -1e30;
            LocalConeMetrics best_m = cur_m;
            const double cur_area = detail::area(inst->getMaster());
            const int prev_w = static_cast<int>(inst->getMaster()->getWidth());

            for (auto* cand : cands) {
                const int new_w = static_cast<int>(cand->getWidth());
                EcoTransaction probe_tx(eval_.block_);
                bool probe_abacus = false;
                if (eval_.abacus_ && eval_.abacus_->active()) {
                    eval_.abacus_->beginTx();
                    probe_abacus = true;
                }
                ++stats.evaluated_candidates;
                bool ok = replaceCell({inst, cand});
                std::vector<odb::dbNet*> geom_nets;
                if (ok && probe_abacus && new_w != prev_w) {
                    ok = eval_.abacus_->resizeCell(inst, new_w);
                    if (ok) {
                        geom_nets = inst_nets;
                        std::vector<odb::dbInst*> moved;
                        eval_.abacus_->applyPendingToDb(&moved);
                        for (auto* mi : moved) {
                            for (auto* mn :
                                 incidentSignalNets(eval_.sta_, network, mi)) {
                                // Register displaced neighbor nets BEFORE
                                // Steiner RC overwrites their GR parasitics!
                                trackOriginalNet(mn);
                                if (std::find(geom_nets.begin(),
                                              geom_nets.end(),
                                              mn) == geom_nets.end()) {
                                    geom_nets.push_back(mn);
                                }
                            }
                        }
                    }
                }
                if (ok) {
                    eval_.refreshLocalSizing(geom_nets, inst_nets,
                                             /*update_requireds=*/false,
                                             /*run_find_all_arrivals=*/false);
                    const LocalConeMetrics m = measureFrozen(boundary, geom_nets);
                    const bool hold_ok =
                        !opts.check_hold || (m.global_hold_wns >= hold_floor);
                    const bool drv_ok =
                        m.totalLocalDrv() <= cur_m.totalLocalDrv() &&
                        m.worst_slew_ratio <=
                            std::max(cur_m.worst_slew_ratio + 0.02f, 0.94f) &&
                        m.worst_cap_ratio <=
                            std::max(cur_m.worst_cap_ratio + 0.02f, 0.96f);
                    const bool drv_fixed =
                        (m.totalLocalDrv() < cur_m.totalLocalDrv()) ||
                        (cur_m.worst_slew_ratio > opts.slew_repair_ratio &&
                         m.worst_slew_ratio < cur_m.worst_slew_ratio - 0.04f) ||
                        (cur_m.worst_cap_ratio > opts.cap_repair_ratio &&
                         m.worst_cap_ratio < cur_m.worst_cap_ratio - 0.04f);
                    const float d_wns = m.global_wns - cur_m.global_wns;
                    const float d_cone =
                        m.cone_worst_slack - cur_m.cone_worst_slack;
                    const float d_tns = m.cone_tns - cur_m.cone_tns;
                    const bool is_width_growing = (new_w > prev_w);
                    const float req_cone_gain =
                        is_width_growing
                            ? std::max(eff_min_gain, 0.06f * d_fo4)
                            : eff_min_gain;
                    const bool global_safe = d_wns >= -noise;
                    const bool timing_gain =
                        (d_cone > req_cone_gain && d_tns >= -2.0f * noise) ||
                        (!is_width_growing && d_cone >= -0.5f * noise &&
                         d_tns > 3.0f * eff_min_gain);
                    const bool drv_gain =
                        drv_fixed && d_cone >= -1.5f * noise;

                    if (hold_ok && drv_ok && global_safe &&
                        (timing_gain || drv_gain)) {
                        const double d_area = detail::area(cand) - cur_area;
                        const double score =
                            (drv_fixed ? 25.0 : 0.0) +
                            double(d_cone) / double(d_fo4) * 350.0 +
                            double(d_tns) / double(d_fo4) * 45.0 -
                            std::max(0.0, d_area) / norm_area * 0.15;
                        if (score > best_score) {
                            best_score = score;
                            best_master = cand;
                            best_m = m;
                        }
                    }
                }
                probe_tx.rollback();
                if (probe_abacus) {
                    eval_.abacus_->rollbackTx();
                }
                eval_.refreshLocalSizing(geom_nets, inst_nets,
                                         /*update_requireds=*/false,
                                         /*run_find_all_arrivals=*/false);
            }

            if (best_master) {
                const bool was_down =
                    detail::area(best_master) < cur_area - 1e-6;
                const bool was_drv = best_m.totalLocalDrv() < cur_m.totalLocalDrv();
                if (applySwapZeroReq(inst, best_master)) {
                    cur_m = measureFrozen(boundary);
                    round_improved = true;
                    if (was_drv) {
                        ++stats.drv_fixes;
                    } else if (was_down) {
                        ++stats.downsizes;
                    } else {
                        ++stats.upsizes;
                    }
                }
            }
        }
        if (!round_improved) {
            break;
        }
    }

    if (out_applied_swaps) {
        out_applied_swaps->clear();
        for (auto* inst : insts) {
            if (inst && inst->getMaster() != orig_masters[inst]) {
                out_applied_swaps->emplace_back(inst, inst->getMaster());
            }
        }
    }
    return stats;
}

std::vector<odb::dbNet*> LocalConeEvaluator::TrialScope::commit() {
    if (!active_) {
        return {};
    }
    legalizePending();
    auto dirty_nets = collectLiveTrackedNets();
    tx_.commit();
    if (abacus_tx_active_) {
        eval_.abacus_->commitTx();
        abacus_tx_active_ = false;
    }
    active_ = false;
    if (paused_ && eval_.set_local_eval_paused_) {
        eval_.set_local_eval_paused_(false);
        paused_ = false;
    }
    if (eval_.mark_nets_dirty_for_gr_) {
        eval_.mark_nets_dirty_for_gr_(dirty_nets, created_any_inst_);
    }
    return dirty_nets;
}

void LocalConeEvaluator::TrialScope::rollback(bool update_requireds,
                                              bool run_find_all_arrivals,
                                              bool topology_changed) {
    if (!active_) {
        return;
    }
    // Delete OpenSTA parasitics for created trial nets BEFORE EcoTransaction
    // destroys those dbNet objects.
    auto* network = eval_.sta_ ? eval_.sta_->getDbNetwork() : nullptr;
    if (topology_changed) {
        eval_.evictNetworkDriverCache(touched_sta_nets_);
    }
    for (uint32_t id : created_net_ids_) {
        if (auto* net = odb::dbNet::getValidNet(eval_.block_, id)) {
            eval_.deleteNetParasitics(net);
            if (eval_.estimator_ && network) {
                if (auto* sta_net = network->dbToSta(net)) {
                    eval_.estimator_->eraseParasitics(sta_net);
                }
            }
        }
    }

    // Roll back OpenDB BEFORE Abacus so destroyed instances are restored in
    // block_ before Abacus rebinds any removed cells.
    tx_.rollback();
    if (abacus_tx_active_) {
        eval_.abacus_->rollbackTx();
        abacus_tx_active_ = false;
    }

    std::vector<odb::dbNet*> live_orig_nets;
    live_orig_nets.reserve(orig_net_ids_.size());
    for (uint32_t id : orig_net_ids_) {
        if (auto* net = odb::dbNet::getValidNet(eval_.block_, id)) {
            live_orig_nets.push_back(net);
        }
    }
    eval_.restoreOriginalNets(live_orig_nets, update_requireds,
                              run_find_all_arrivals, topology_changed);

    active_ = false;
    if (paused_ && eval_.set_local_eval_paused_) {
        eval_.set_local_eval_paused_(false);
        paused_ = false;
    }
}

} // namespace ecc
