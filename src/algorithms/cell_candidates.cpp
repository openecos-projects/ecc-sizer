// SPDX-License-Identifier: Apache-2.0
#include "algorithms/cell_candidates.h"
#include "actions/netlist.h"
#include "db_sta/dbSta.hh"
#include "db_sta/dbNetwork.hh"
#include "sta/Liberty.hh"
#include "sta/EquivCells.hh"
#include "sta/Graph.hh"
namespace ecc::detail {
CellCandidates::CellCandidates(DesignAnalysis& analysis, sta::dbSta* sta,
                               const RepairCommonOptions& options)
    : analysis_(analysis), sta_(sta), network_(sta->getDbNetwork()),
      opts_(options) {
}
const std::vector<CellModel>&
CellCandidates::lookupEquivalents(odb::dbMaster* master,
                                  sta::LibertyCell* original) {
    auto [it, fresh] = equivalents_.try_emplace(original);
    if (fresh) {
        const auto& all_cells = analysis_.cellChoices();
        if (const auto* fam = analysis_.equivalentFamilyIndices(master)) {
            for (size_t idx : *fam) {
                const auto& candidate = all_cells[idx];
                if (analysis_.isCompatibleVtPair(master, candidate.master)) {
                    it->second.push_back(candidate);
                }
            }
        } else {
            for (const auto& candidate : all_cells) {
                if (!analysis_.isCompatibleVtPair(master, candidate.master) ||
                    !sta::equivCellsArcs(original, candidate.cell)) {
                    continue;
                }
                it->second.push_back(candidate);
            }
        }
        std::sort(it->second.begin(), it->second.end(),
                  [&](const CellModel& a, const CellModel& b) {
                      const auto ka = analysis_.driveKey(a.master);
                      const auto kb = analysis_.driveKey(b.master);
                      if (ka && kb && *ka != *kb) {
                          return *ka < *kb;
                      }
                      if (a.area != b.area) {
                          return a.area < b.area;
                      }
                      const int va = analysis_.vtRank(a.cell);
                      const int vb = analysis_.vtRank(b.cell);
                      if (va != vb) {
                          return va < vb;
                      }
                      return a.master->getName() < b.master->getName();
                  });
    }
    return it->second;
}

bool CellCandidates::passesLoadCheck(const NetState& state,
                                     const CellModel& candidate,
                                     sta::LibertyPort* out_port) const {
    float max_cap = candidate.max_cap;
    if (out_port != candidate.output) {
        bool cap_exists = false;
        out_port->capacitanceLimit(sta::MinMax::max(), max_cap, cap_exists);
        if (!cap_exists) {
            candidate.cell->libertyLibrary()->defaultMaxCapacitance(max_cap,
                                                                    cap_exists);
        }
        if (!cap_exists) {
            max_cap = kInf;
        }
    }
    // Allow pure VT/equal-cap upgrades when the net is currently legal
    // (<= max_cap) even if it sits in the [1-margin, 1.0] band, as long as
    // candidate max_cap is at least as strong as the current driver's max_cap!
    float orig_max_cap = 0.0f;
    if (state.driver) {
        if (auto* orig_port = network_->libertyPort(network_->dbToSta(state.driver))) {
            bool o_ex = false;
            orig_port->capacitanceLimit(sta::MinMax::max(), orig_max_cap, o_ex);
            if (!o_ex && orig_port->libertyCell() &&
                orig_port->libertyCell()->libertyLibrary()) {
                orig_port->libertyCell()->libertyLibrary()->defaultMaxCapacitance(
                    orig_max_cap, o_ex);
            }
            if (!o_ex) {
                orig_max_cap = 0.0f;
            }
        }
    }
    const float cap_ok_limit =
        (orig_max_cap > 0.0f && max_cap >= orig_max_cap * 0.999f &&
         state.capacitance <= max_cap)
            ? max_cap
            : max_cap * (1 - opts_.margin);
    if (state.capacitance > cap_ok_limit) {
        return false;
    }
    float limit = state.slew_limit, local_limit;
    bool exists = false;
    out_port->slewLimit(sta::MinMax::max(), local_limit, exists);
    if (!exists) {
        candidate.cell->libertyLibrary()->defaultMaxSlew(local_limit, exists);
    }
    if (exists) {
        limit = std::min(limit, local_limit);
    }
    CellModel eval = candidate;
    eval.output = out_port;
    float in_slew = state.input_slew;
    if (candidate.cell && candidate.cell->hasSequentials() && sta_ &&
        sta_->graph() && state.driver) {
        if (auto* inst = state.driver->getInst()) {
            float clk_s = 0.0f;
            bool found_clk = false;
            for (auto* pin : inst->getITerms()) {
                if (pin->getIoType() != odb::dbIoType::INPUT) {
                    continue;
                }
                auto* sp = network_->dbToSta(pin);
                const auto* lp = network_->libertyPort(sp);
                if (!lp || !lp->isClock()) {
                    continue;
                }
                if (auto* v = sta_->graph()->pinLoadVertex(sp)) {
                    const float s = float(sta_->slew(
                        v, sta::RiseFallBoth::riseFall(), sta_->scenes(),
                        sta::MinMax::max()));
                    if (std::isfinite(s) && s > 0.0f) {
                        clk_s = std::max(clk_s, s);
                        found_clk = true;
                    }
                }
            }
            if (found_clk) {
                in_slew = clk_s;
            }
        }
    }
    const float slew =
        analysis_.predictedSlew(eval, state.capacitance, in_slew);
    return std::isfinite(slew) && slew <= limit * (1 - opts_.margin);
}

std::vector<const CellModel*> CellCandidates::resize(const NetState& state,
                                                     bool downsize, bool vt_only,
                                                     bool check_load) {
    std::vector<const CellModel*> result;
    auto* driver = state.driver->getInst();
    auto* original = network_->libertyCell(driver);
    const bool allow_clock_input =
        original && original->hasSequentials() && opts_.allow_sequential_resize;
    if (!original || driver->isFixed() || driver->isDoNotTouch() ||
        analysis_.resizeExcluded(driver) || state.fanout_ratio > 1 ||
        (vt_only && analysis_.protectedInputs(driver, allow_clock_input))) {
        return result;
    }
    auto* master = driver->getMaster();
    const auto& equivs = lookupEquivalents(master, original);
    const auto orig_drive = analysis_.driveKey(master);
    const double orig_area = area(master);
    const char* driver_port_name = state.driver->getMTerm()->getConstName();
    for (const auto& candidate : equivs) {
        if (vt_only) {
            if (!analysis_.isVtSwap(master, candidate.master)) {
                continue;
            }
        } else {
            if (candidate.cell->libertyLibrary() != original->libertyLibrary()) {
                continue;
            }
            const auto cand_drive = analysis_.driveKey(candidate.master);
            const bool skip =
                (orig_drive && cand_drive)
                    ? (downsize ? *cand_drive >= *orig_drive
                                : *cand_drive <= *orig_drive)
                    : (downsize ? candidate.area >= orig_area
                                : candidate.area <= orig_area);
            if (skip) {
                continue;
            }
        }
        if (!compatibleCellMasters(master, candidate.master)) {
            continue;
        }
        auto* out_port = candidate.cell->findLibertyPort(driver_port_name);
        if (!out_port) {
            out_port = candidate.output;
        }
        if (!out_port) {
            continue;
        }
        if (!check_load || passesLoadCheck(state, candidate, out_port)) {
            result.push_back(&candidate);
        }
    }
    return result;
}

std::vector<const CellModel*> CellCandidates::jointResize(const NetState& state,
                                                          bool allow_downsize,
                                                          bool check_load) {
    std::vector<const CellModel*> result;
    if (!state.driver) {
        return result;
    }
    auto* driver = state.driver->getInst();
    auto* original = network_->libertyCell(driver);
    if (!original || driver->isFixed() || driver->isDoNotTouch() ||
        analysis_.resizeExcluded(driver) ||
        (original->hasSequentials() && !opts_.allow_sequential_resize)) {
        return result;
    }
    auto* master = driver->getMaster();
    const auto& equivs = lookupEquivalents(master, original);
    const auto orig_drive = analysis_.driveKey(master);
    const double orig_area = area(master);
    const char* driver_port_name = state.driver->getMTerm()->getConstName();
    for (const auto& candidate : equivs) {
        if (candidate.master == master ||
            !compatibleCellMasters(master, candidate.master)) {
            continue;
        }
        if (!allow_downsize) {
            const auto cand_drive = analysis_.driveKey(candidate.master);
            const bool smaller = (orig_drive && cand_drive)
                                     ? (*cand_drive < *orig_drive)
                                     : (candidate.area < orig_area);
            if (smaller) {
                continue;
            }
        }
        auto* out_port = candidate.cell->findLibertyPort(driver_port_name);
        if (!out_port) {
            out_port = candidate.output;
        }
        if (!out_port) {
            continue;
        }
        if (!check_load || passesLoadCheck(state, candidate, out_port)) {
            result.push_back(&candidate);
        }
    }
    return result;
}

std::vector<const CellModel*>
CellCandidates::equivalentCells(odb::dbInst* inst, bool allow_downsize) {
    std::vector<const CellModel*> result;
    if (!inst || inst->isFixed() || inst->isDoNotTouch() ||
        analysis_.resizeExcluded(inst)) {
        return result;
    }
    auto* original = network_->libertyCell(inst);
    if (!original ||
        (original->hasSequentials() && !opts_.allow_sequential_resize)) {
        return result;
    }
    auto* master = inst->getMaster();
    const auto& equivs = lookupEquivalents(master, original);
    const auto orig_drive = analysis_.driveKey(master);
    const double orig_area = area(master);
    for (const auto& candidate : equivs) {
        if (candidate.master == master ||
            !compatibleCellMasters(master, candidate.master)) {
            continue;
        }
        if (!allow_downsize) {
            const auto cand_drive = analysis_.driveKey(candidate.master);
            const bool smaller = (orig_drive && cand_drive)
                                     ? (*cand_drive < *orig_drive)
                                     : (candidate.area < orig_area);
            if (smaller) {
                continue;
            }
        }
        result.push_back(&candidate);
    }
    return result;
}

LoadDownsizePlanner::LoadDownsizePlanner(DesignAnalysis& analysis, sta::dbSta* sta,
                                         const std::vector<NetState>& states,
                                         const RepairCommonOptions& options)
    : analysis_(analysis), owned_cells_(std::in_place, analysis, sta, options),
      cells_(&*owned_cells_), sta_(sta), options_(options),
      outputs_(&owned_outputs_) {
    if (options.actions.load_downsize) {
        owned_outputs_.reserve(states.size());
        for (const auto& state : states) {
            owned_outputs_.emplace(state.driver->getInst(), &state);
        }
    }
}

LoadDownsizePlanner::LoadDownsizePlanner(
    DesignAnalysis& analysis, sta::dbSta* sta,
    const std::unordered_map<odb::dbInst*, const NetState*>& outputs,
    CellCandidates* shared_cells, const RepairCommonOptions& options)
    : analysis_(analysis), sta_(sta), options_(options), outputs_(&outputs) {
    if (shared_cells) {
        cells_ = shared_cells;
    } else {
        owned_cells_.emplace(analysis, sta, options);
        cells_ = &*owned_cells_;
    }
}

std::vector<LoadDownsizeCandidate> LoadDownsizePlanner::candidates(
    const NetState& source,
    const std::unordered_set<odb::dbObject*>& protected_loads,
    std::optional<float> min_load_slack) {
    const float slack_floor =
        min_load_slack.value_or(options_.load_downsize_slack_margin);
    std::vector<LoadDownsizeCandidate> result;
    if (!options_.actions.load_downsize) {
        return result;
    }
    auto* network = sta_->getDbNetwork();
    std::unordered_set<odb::dbInst*> protected_instances;
    for (auto* pin : protected_loads) {
        if (pin->getObjectType() == odb::dbITermObj) {
            protected_instances.insert(static_cast<odb::dbITerm*>(pin)->getInst());
        }
    }
    std::unordered_set<odb::dbInst*> seen;
    const auto driver_model = analysis_.driverModel(source);
    const float source_delay =
        analysis_.predictedDelay(driver_model, source.capacitance, source.input_slew);
    for (const auto& load : source.loads) {
        if (load.term->getObjectType() != odb::dbITermObj) {
            continue;
        }
        auto* inst = static_cast<odb::dbITerm*>(load.term)->getInst();
        if (inst == source.driver->getInst() || protected_instances.contains(inst) ||
            !seen.insert(inst).second) {
            continue;
        }
        const auto found = outputs_->find(inst);
        if (found == outputs_->end()) {
            continue; // Includes protected/fixed-function/undriven output
        }
        // nets.
        const auto& output = *found->second;
        bool protected_net = false;
        unsigned out_pins = 0;
        for (auto* pin : inst->getITerms()) {
            if (pin->getSigType() == odb::dbSigType::POWER ||
                pin->getSigType() == odb::dbSigType::GROUND) {
                continue;
            }
            if (pin->getIoType() == odb::dbIoType::OUTPUT) {
                ++out_pins;
            }
            auto* net = pin->getNet();
            if (!net || pin->getIoType() == odb::dbIoType::INOUT ||
                net->isDoNotTouch() || net->isSpecial() ||
                sta_->isClock(network->dbToSta(net), sta_->cmdMode())) {
                protected_net = true;
            }
        }
        if (protected_net || out_pins != 1u) {
            continue;
        }
        const auto replacements = cells_->resize(output, true);
        if (replacements.empty()) {
            continue;
        }
        const float slack = float(sta_->slack(network->dbToSta(output.driver),
                                              sta::RiseFallBoth::riseFall(),
                                              sta_->scenes(), sta::MinMax::max()));
        if (std::isnan(slack) || slack < slack_floor) {
            continue;
        }
        const auto original = analysis_.driverModel(output);
        const float old_delay =
            analysis_.predictedDelay(original, output.capacitance, output.input_slew);
        if (!std::isfinite(old_delay)) {
            continue;
        }
        for (const auto* replacement : replacements) {
            float reduction = 0;
            bool increases_input_cap = false;
            // Sum all pins of the same cell on this source, avoiding double
            // counting tied inputs. Do not increase another input net's load.
            for (auto* pin : inst->getITerms()) {
                if (pin->getIoType() != odb::dbIoType::INPUT) {
                    continue;
                }
                const auto* old_port = network->libertyPort(network->dbToSta(pin));
                const auto* new_port =
                    replacement->cell->findLibertyPort(pin->getMTerm()->getConstName());
                if (!old_port || !new_port) {
                    increases_input_cap = true;
                    break;
                }
                const float delta = old_port->capacitance(sta::MinMax::max()) -
                                    new_port->capacitance(sta::MinMax::max());
                increases_input_cap |= delta < 0;
                if (pin->getNet() == source.net) {
                    reduction += delta;
                }
            }
            if (increases_input_cap || reduction <= 0) {
                continue;
            }
            const float new_delay = analysis_.predictedDelay(
                *replacement, output.capacitance, output.input_slew);
            const float penalty = std::max(0.0f, new_delay - old_delay);
            if (!std::isfinite(new_delay) || slack < penalty + slack_floor) {
                continue;
            }
            // Guard against creating a new DRV violation on the downsized side load:
            const float new_slew = analysis_.predictedSlew(
                *replacement, output.capacitance, output.input_slew);
            if (std::isfinite(output.slew_limit) && output.slew_limit > 0.0f &&
                std::isfinite(new_slew) && new_slew > output.slew_limit * 0.95f) {
                continue;
            }
            if (replacement->max_cap > 0.0f &&
                std::isfinite(replacement->max_cap) &&
                output.capacitance > replacement->max_cap * 0.95f) {
                continue;
            }
            const float after = analysis_.predictedDelay(
                driver_model, std::max(0.0f, source.capacitance - reduction),
                source.input_slew);
            const float gain = source_delay - after;
            if (!std::isfinite(gain) || gain <= 0) {
                continue;
            }
            result.push_back({inst, replacement->master, reduction, gain,
                              slack - penalty, replacement->area - original.area});
        }
    }
    std::sort(result.begin(), result.end(), [](const auto& a, const auto& b) {
        if (a.cap_reduction != b.cap_reduction) {
            return a.cap_reduction > b.cap_reduction;
        }
        if (a.slack != b.slack) {
            return a.slack > b.slack;
        }
        if (a.added_area != b.added_area) {
            return a.added_area < b.added_area;
        }
        if (a.inst->getName() != b.inst->getName()) {
            return a.inst->getName() < b.inst->getName();
        }
        return a.master->getName() < b.master->getName();
    });
    return result;
}
} // namespace ecc::detail
