// SPDX-FileCopyrightText: 2026 ICT, CAS
// SPDX-License-Identifier: Apache-2.0
#include "design_analysis.h"
#include "algorithms/delay_penalty.h"
#include "lef_layer_rc.h"
#include "spdlog/spdlog.h"
#include "sta/Clock.hh"
#include "sta/EquivCells.hh"
#include "sta/Fuzzy.hh"
#include "db_sta/dbNetwork.hh"
#include "db_sta/dbSta.hh"
#include "odb/db.h"
#include "sta/GraphDelayCalc.hh"
#include "sta/Graph.hh"
#include "sta/TimingRole.hh"
#include "sta/Liberty.hh"
#include "sta/Mode.hh"
#include "sta/PortDirection.hh"
#include "sta/Sdc.hh"
#include "sta/Scene.hh"
#include "sta/TableModel.hh"
#include "sta/TimingArc.hh"
#include "sta/TimingModel.hh"

namespace ecc::detail {

double area(odb::dbMaster* master) {
    return double(master->getWidth()) * master->getHeight();
}

float DesignAnalysis::DelayPrediction::operator()(float in_slew) const {
    if (arcs_.empty()) {
        return kInf;
    }
    float worst = 0;
    for (const auto& arc : arcs_) {
        float delay = 0;
        if (arc.table) {
            auto values = arc.values;
            for (size_t i = 0; i < values.size(); ++i) {
                if (arc.slew_axis[i]) {
                    values[i] = in_slew;
                }
            }
            delay =
                arc.table->findValue(arc.cell, pvt_, values[0], values[1], values[2]);
        } else if (arc.fallback) {
            float slew;
            arc.fallback->gateDelay(pvt_, in_slew, cap_, delay, slew);
        }
        if (!std::isfinite(delay)) {
            return kInf;
        }
        worst = std::max(worst, delay);
    }
    return worst;
}

bool DesignAnalysis::resizeExcluded(odb::dbInst* inst) const {
    return excluded_.contains(inst) ||
           std::find(constraints_.excluded_resize_instances.begin(),
                     constraints_.excluded_resize_instances.end(),
                     inst) != constraints_.excluded_resize_instances.end();
}

DesignAnalysis::DesignAnalysis(odb::dbBlock* block, sta::dbSta* sta,
                               const RepairCommonOptions& options,
                               const DesignConstraints& constraints)
    : block_(block), sta_(sta), network_(sta->getDbNetwork()), opts_(options),
      constraints_(constraints), excluded_(constraints.excluded_instances.begin(),
                                           constraints.excluded_instances.end()) {
    std::unordered_set<odb::dbMaster*> excluded_masters(
        constraints_.excluded_masters.begin(), constraints_.excluded_masters.end());
    for (auto* lib : block->getDataBase()->getLibs()) {
        for (auto* master : lib->getMasters()) {
            if (!master->isFrozen() || !master->isCore() ||
                excluded_masters.contains(master)) {
                continue;
            }
            auto* cell = network_->libertyCell(network_->dbToSta(master));
            const bool sequential = cell && cell->hasSequentials();
            if (cell == nullptr || cell->dontUse() ||
                (sequential && !opts_.allow_sequential_resize) ||
                cell->isClockGate() || cell->isIsolationCell() ||
                cell->isLevelShifter()) {
                continue;
            }
            sta::LibertyPort *input = nullptr, *output = nullptr;
            unsigned inputs = 0, outputs = 0;
            bool invalid = false;
            for (auto* term : master->getMTerms()) {
                if (term->getSigType() == odb::dbSigType::POWER ||
                    term->getSigType() == odb::dbSigType::GROUND) {
                    continue;
                }
                auto* port = cell->findLibertyPort(term->getConstName());
                if (!port) {
                    invalid = true;
                    break;
                }
                if (term->getIoType() == odb::dbIoType::INPUT) {
                    input = port;
                    ++inputs;
                } else if (term->getIoType() == odb::dbIoType::OUTPUT) {
                    if (port->tristateEnable()) {
                        invalid = true;
                        break;
                    }
                    output = port;
                    ++outputs;
                } else {
                    invalid = true;
                }
            }
            if (invalid || inputs == 0 || (sequential ? outputs == 0 : outputs != 1) ||
                (!sequential && (!output->function() || output->tristateEnable()))) {
                continue;
            }
            float cap = 0;
            bool exists = false;
            output->capacitanceLimit(sta::MinMax::max(), cap, exists);
            if (!exists) {
                cell->libertyLibrary()->defaultMaxCapacitance(cap, exists);
            }
            if (!exists) {
                cap = kInf;
            }
            cells_.push_back({master, cell, nullptr, output, area(master), cap});
            if (!sequential && cell->isBuffer() && inputs == 1) {
                buffers_.push_back({master, cell, input, output, area(master), cap});
            }
        }
    }
    std::sort(buffers_.begin(), buffers_.end(),
              [](const CellModel& a, const CellModel& b) {
                  if (a.area != b.area) {
                      return a.area < b.area;
                  }
                  return a.master->getName() < b.master->getName();
              });

    if (!cells_.empty()) {
        std::vector<std::pair<std::string, double>> vt_observations;
        vt_observations.reserve(cells_.size());
        sta::LibertyLibrarySeq libs;
        std::unordered_set<const sta::LibertyLibrary*> seen_libs;
        for (const auto& model : cells_) {
            auto* lib = model.cell->libertyLibrary();
            if (lib) {
                vt_observations.emplace_back(lib->name(), cellLeakage(model.cell));
                if (seen_libs.insert(lib).second) {
                    libs.push_back(lib);
                }
            }
        }
        constexpr int kMaxAutoVtGroups = 4;
        try {
            vt_groups_ = derive_vt_groups(vt_observations, kMaxAutoVtGroups);
        } catch (const std::runtime_error& err) {
            spdlog::debug("design-analysis: auto VT grouping inactive ({})",
                          err.what());
            vt_groups_ = {};
        }

        if (!libs.empty()) {
            sta::EquivCells equiv(&libs, nullptr);
            std::unordered_map<const sta::LibertyCellSeq*, std::vector<size_t>>
                raw_groups;
            std::vector<const sta::LibertyCellSeq*> group_order;
            std::vector<size_t> singletons;
            for (size_t i = 0; i < cells_.size(); ++i) {
                const auto* seq = equiv.equivs(cells_[i].cell);
                if (!seq) {
                    singletons.push_back(i);
                    continue;
                }
                auto [it, inserted] = raw_groups.try_emplace(seq);
                if (inserted) {
                    group_order.push_back(seq);
                }
                it->second.push_back(i);
            }

            auto register_family = [&](std::vector<size_t> members) {
                const size_t fid = families_.size();
                std::vector<FamilyCell> family;
                family.reserve(members.size());
                for (size_t idx : members) {
                    const auto& m = cells_[idx];
                    const auto* lib = m.cell->libertyLibrary();
                    family.push_back({lib ? lib->name() : std::string{}, m.area,
                                      cellLeakage(m.cell)});
                }
                const auto keys = derive_drive_keys(family);
                for (size_t k = 0; k < members.size(); ++k) {
                    auto* master = cells_[members[k]].master;
                    drive_keys_[master] = keys[k];
                    family_id_[master] = fid;
                }
                families_.push_back(std::move(members));
            };

            for (size_t idx : singletons) {
                register_family({idx});
            }
            for (const auto* seq : group_order) {
                const auto& bucket = raw_groups[seq];
                std::vector<std::vector<size_t>> sub_families;
                for (size_t idx : bucket) {
                    bool placed = false;
                    for (auto& sub : sub_families) {
                        if (sta::equivCellsArcs(cells_[sub.front()].cell,
                                                cells_[idx].cell)) {
                            sub.push_back(idx);
                            placed = true;
                            break;
                        }
                    }
                    if (!placed) {
                        sub_families.push_back({idx});
                    }
                }
                for (auto& sub : sub_families) {
                    register_family(std::move(sub));
                }
            }
        }
    }

    // Calibrate process- and design-derived physical anchors (TechDesignScale)
    // once from Liberty timing/electrical tables, LEF/row geometry, and SDC.
    {
        auto medianOf = [](std::vector<double>& vals) -> double {
            if (vals.empty()) {
                return 0.0;
            }
            const size_t mid = vals.size() / 2;
            std::nth_element(vals.begin(), vals.begin() + mid, vals.end());
            return vals[mid];
        };

        tech_scale_.dbu_per_micron =
            block_ ? std::max(1, block_->getDbUnitsPerMicron()) : 1000;

        // 1. Standard-cell row height in DBU from placement rows or core masters.
        std::vector<double> row_heights;
        if (block_) {
            for (auto* row : block_->getRows()) {
                if (row && row->getSite() && row->getSite()->getHeight() > 0) {
                    row_heights.push_back(double(row->getSite()->getHeight()));
                }
            }
        }
        if (row_heights.empty()) {
            for (const auto& cm : cells_) {
                if (cm.master && cm.master->getHeight() > 0) {
                    row_heights.push_back(double(cm.master->getHeight()));
                }
            }
        }
        tech_scale_.row_h_dbu =
            !row_heights.empty()
                ? std::max(1, static_cast<int>(std::lround(medianOf(row_heights))))
                : tech_scale_.dbu_per_micron;

        // 2. Minimum positive SDC clock period (seconds).
        float min_period = kInf;
        if (sta_ && sta_->cmdMode() && sta_->cmdMode()->sdc()) {
            for (const auto* clk : sta_->cmdMode()->sdc()->clocks()) {
                if (clk) {
                    const float p = clk->period();
                    if (std::isfinite(p) && p > 0.0f) {
                        min_period = std::min(min_period, p);
                    }
                }
            }
        }
        tech_scale_.clk_period = std::isfinite(min_period) ? min_period : 0.0f;

        // 3. Electrical anchors (c_typ, c_buf_typ, r_typ, max_cap_typ) from Liberty.
        std::vector<double> cell_caps;
        std::vector<double> cell_res;
        std::vector<double> cell_mcaps;
        for (const auto& cm : cells_) {
            if (!cm.cell || !cm.master ||
                isDelayCellName(cm.master->getName())) {
                continue;
            }
            if (cm.output) {
                const float r = cm.output->driveResistance();
                if (std::isfinite(r) && r > 0.0f) {
                    cell_res.push_back(double(r));
                }
            }
            if (std::isfinite(cm.max_cap) && cm.max_cap > 0.0f) {
                cell_mcaps.push_back(double(cm.max_cap));
            }
            sta::LibertyCellPortIterator pit(cm.cell);
            while (pit.hasNext()) {
                const auto* port = pit.next();
                if (port && port->direction()->isInput() && !port->isClock() &&
                    !port->isPwrGnd()) {
                    const float c = port->capacitance();
                    if (std::isfinite(c) && c > 0.0f) {
                        cell_caps.push_back(double(c));
                    }
                }
            }
        }

        std::vector<double> buf_caps;
        std::vector<double> buf_res;
        std::vector<double> buf_mcaps;
        std::vector<double> fo4_delays;
        std::vector<double> fo4_slews;

        // Self-consistent 3-step FO4+wire fixed-point iteration per non-delay
        // repeater (4.5 * C_in = FO4 + 0.5x local interconnect cap):
        // s_{k+1} = slew(buf, 4.5 * C_in, s_k), starting from 0 (no hardcoded
        // ps seed and no process-specific clamp).
        auto measureFo4 = [&](const CellModel& rep) {
            if (!rep.master || !rep.cell || !rep.input || !rep.output ||
                isDelayCellName(rep.master->getName())) {
                return;
            }
            const float cin = rep.input->capacitance();
            if (!std::isfinite(cin) || cin <= 0.0f) {
                return;
            }
            buf_caps.push_back(double(cin));
            const float r = rep.output->driveResistance();
            if (std::isfinite(r) && r > 0.0f) {
                buf_res.push_back(double(r));
            }
            if (std::isfinite(rep.max_cap) && rep.max_cap > 0.0f) {
                buf_mcaps.push_back(double(rep.max_cap));
            }
            float in_slew = 0.0f;
            for (int iter = 0; iter < 3; ++iter) {
                const auto [d, ns] = predictedTiming(rep, 4.5f * cin, in_slew);
                if (!std::isfinite(ns) || ns <= 0.0f) {
                    if (iter == 0 && tech_scale_.clk_period > 0.0f) {
                        in_slew = 0.05f * tech_scale_.clk_period;
                        continue;
                    }
                    break;
                }
                in_slew = ns;
            }
            const auto [d_conv, s_conv] =
                predictedTiming(rep, 4.5f * cin, in_slew);
            if (std::isfinite(d_conv) && d_conv > 0.0f) {
                fo4_delays.push_back(double(d_conv));
            }
            if (std::isfinite(s_conv) && s_conv > 0.0f) {
                fo4_slews.push_back(double(s_conv));
            }
        };

        for (const auto& buf : buffers_) {
            measureFo4(buf);
        }
        // Fallback when a library exposes only inverters and no buffers.
        if (fo4_delays.empty()) {
            for (const auto& cm : cells_) {
                if (!cm.cell || !cm.cell->isInverter() || !cm.output) {
                    continue;
                }
                sta::LibertyPort* in_p = nullptr;
                sta::LibertyCellPortIterator pit(cm.cell);
                while (pit.hasNext()) {
                    auto* p = pit.next();
                    if (p && p->direction()->isInput() && !p->isPwrGnd()) {
                        in_p = p;
                        break;
                    }
                }
                if (in_p) {
                    CellModel inv_m = cm;
                    inv_m.input = in_p;
                    measureFo4(inv_m);
                }
            }
        }

        tech_scale_.c_typ =
            static_cast<float>(!cell_caps.empty() ? medianOf(cell_caps)
                                                  : medianOf(buf_caps));
        tech_scale_.c_buf_typ =
            static_cast<float>(!buf_caps.empty() ? medianOf(buf_caps)
                                                 : double(tech_scale_.c_typ));
        tech_scale_.r_typ =
            static_cast<float>(!buf_res.empty() ? medianOf(buf_res)
                                                : medianOf(cell_res));
        tech_scale_.max_cap_typ =
            static_cast<float>(!buf_mcaps.empty() ? medianOf(buf_mcaps)
                                                  : medianOf(cell_mcaps));

        if (!fo4_delays.empty()) {
            tech_scale_.d_fo4 = static_cast<float>(medianOf(fo4_delays));
        } else if (tech_scale_.r_typ > 0.0f && tech_scale_.c_buf_typ > 0.0f) {
            tech_scale_.d_fo4 = 4.0f * tech_scale_.r_typ * tech_scale_.c_buf_typ;
        } else if (tech_scale_.clk_period > 0.0f) {
            tech_scale_.d_fo4 = 0.02f * tech_scale_.clk_period;
        } else {
            tech_scale_.d_fo4 = 1.0e-11f;
        }
        tech_scale_.slew_typ =
            !fo4_slews.empty() ? static_cast<float>(medianOf(fo4_slews))
                               : tech_scale_.d_fo4;

        // 4. Typical movable core cell area (DBU^2) and leakage (W).
        std::vector<double> inst_areas;
        std::vector<double> inst_leaks;
        if (block_) {
            const size_t total_insts = block_->getInsts().size();
            const size_t stride =
                (total_insts > 4096) ? (total_insts / 2048) : 1;
            inst_areas.reserve(2048);
            inst_leaks.reserve(2048);
            size_t idx = 0;
            for (auto* inst : block_->getInsts()) {
                if ((idx++ % stride) != 0) {
                    continue;
                }
                if (inst->isFixed() || !inst->getMaster() ||
                    !inst->getMaster()->isCore()) {
                    continue;
                }
                const double a = area(inst->getMaster());
                if (a > 0.0) {
                    inst_areas.push_back(a);
                }
                if (const auto* cell = network_->libertyCell(inst)) {
                    const double lk = cellLeakage(cell);
                    if (std::isfinite(lk) && lk > 0.0) {
                        inst_leaks.push_back(lk);
                    }
                }
            }
        }
        if (inst_areas.empty() || inst_leaks.empty()) {
            const bool need_areas = inst_areas.empty();
            const bool need_leaks = inst_leaks.empty();
            for (const auto& cm : cells_) {
                if (need_areas && cm.area > 0.0) {
                    inst_areas.push_back(cm.area);
                }
                if (need_leaks && cm.cell) {
                    const double lk = cellLeakage(cm.cell);
                    if (std::isfinite(lk) && lk > 0.0) {
                        inst_leaks.push_back(lk);
                    }
                }
            }
        }
        if (!inst_areas.empty()) {
            tech_scale_.a_typ_dbu2 = std::max(1.0, medianOf(inst_areas));
        }
        if (!inst_leaks.empty()) {
            tech_scale_.l_typ_w = std::max(1e-18, medianOf(inst_leaks));
        }

        // 5. Reference interconnect RC over 20 standard-cell row heights from
        // technology LEF signal routing layers (fallback to cell electrical scale).
        {
            double max_c_per_m = 0.0;
            std::vector<double> layer_r_per_m;
            if (block_ && block_->getDataBase() &&
                block_->getDataBase()->getTech()) {
                auto* tech = block_->getDataBase()->getTech();
                const double tech_dbu =
                    std::max(1, tech->getDbUnitsPerMicron());
                for (auto* layer : tech->getLayers()) {
                    if (!layer ||
                        layer->getType() != odb::dbTechLayerType::ROUTING) {
                        continue;
                    }
                    const auto rc = lefLayerRC(
                        double(layer->getWidth()) / tech_dbu,
                        layer->getResistance(), layer->getCapacitance(),
                        layer->getEdgeCapacitance());
                    if (rc && std::isfinite(rc->capacitance_per_meter) &&
                        rc->capacitance_per_meter > 0.0) {
                        max_c_per_m =
                            std::max(max_c_per_m, rc->capacitance_per_meter);
                    }
                    if (rc && std::isfinite(rc->resistance_per_meter) &&
                        rc->resistance_per_meter > 0.0) {
                        layer_r_per_m.push_back(rc->resistance_per_meter);
                    }
                }
            }
            const double ref_len_m =
                20.0 * double(tech_scale_.row_h_dbu) * 1.0e-6 /
                double(std::max(1, tech_scale_.dbu_per_micron));
            if (max_c_per_m > 0.0 && ref_len_m > 0.0) {
                tech_scale_.c_wire_base =
                    static_cast<float>(ref_len_m * max_c_per_m);
            } else {
                tech_scale_.c_wire_base = 5.0f * tech_scale_.c_typ;
            }
            if (!layer_r_per_m.empty() && ref_len_m > 0.0) {
                tech_scale_.r_wire_base =
                    static_cast<float>(ref_len_m * medianOf(layer_r_per_m));
            }
        }

        spdlog::debug(
            "tech-scale: d_fo4={:.2f}ps slew_typ={:.2f}ps c_typ={:.2f}fF "
            "c_buf={:.2f}fF c_wire20h={:.2f}fF r_typ={:.1f}Ohm "
            "max_cap={:.1f}fF row_h={}dbu clk_T={:.3f}ns noise={:.2f}ps",
            tech_scale_.d_fo4 * 1e12f, tech_scale_.slew_typ * 1e12f,
            tech_scale_.c_typ * 1e15f, tech_scale_.c_buf_typ * 1e15f,
            tech_scale_.c_wire_base * 1e15f, tech_scale_.r_typ,
            tech_scale_.max_cap_typ * 1e15f, tech_scale_.row_h_dbu,
            tech_scale_.clk_period * 1e9f, tech_scale_.noiseFloor() * 1e12f);
    }
}

void DesignAnalysis::clearIncrementalCache() {
    analysis_initialized_ = false;
    vertex_slew_cache_valid_ = false;
    analysis_net_slots_.clear();
    analysis_inst_slots_.clear();
    net_nonzero_severity_.clear();
    cached_net_to_state_.clear();
    cached_driven_by_inst_.clear();
    cached_vertex_slew_.clear();
    inst_slew_viol_sum_ = 0;
    inst_cap_viol_sum_ = 0;
    inst_fanout_viol_sum_ = 0;
    inst_area_sum_ = 0.0;
    net_skipped_sum_ = 0;
    net_fanout_sum_ = 0;
    net_cap_sum_ = 0;
    net_slew_sum_ = 0;
    analysis_ports_ = {};
}

void DesignAnalysis::invalidateIncrementalCache() {
    clearIncrementalCache();
}

void DesignAnalysis::eraseNetSlot(unsigned id) {
    if (id >= analysis_net_slots_.size()) {
        return;
    }
    auto& slot = analysis_net_slots_[id];
    if (!slot.present) {
        return;
    }
    net_skipped_sum_ -= slot.contrib.skipped_nets;
    net_fanout_sum_ -= slot.contrib.fanout_nets;
    net_cap_sum_ -= slot.contrib.capacitance_nets;
    net_slew_sum_ -= slot.contrib.slew_nets;
    if (slot.contrib.severity > 0.0) {
        net_nonzero_severity_.erase(id);
    }
    if (slot.net) {
        cached_net_to_state_.erase(slot.net);
    }
    if (slot.driver_inst && slot.state) {
        const NetState* old_ptr = &*slot.state;
        const auto dit = cached_driven_by_inst_.find(slot.driver_inst);
        if (dit != cached_driven_by_inst_.end() && dit->second == old_ptr) {
            cached_driven_by_inst_.erase(dit);
        }
    }
    slot.state.reset();
    slot.contrib = {};
    slot.net = nullptr;
    slot.driver_inst = nullptr;
    slot.present = false;
}

void DesignAnalysis::updateNetSlot(odb::dbNet* net) {
    if (!net) {
        return;
    }
    const unsigned id = net->getId();
    if (id >= analysis_net_slots_.size()) {
        analysis_net_slots_.resize(id + 1u);
    }
    auto& slot = analysis_net_slots_[id];
    odb::dbInst* prev_driver = slot.driver_inst;
    const NetState* prev_ptr = (slot.present && slot.state) ? &*slot.state : nullptr;
    if (slot.present) {
        net_skipped_sum_ -= slot.contrib.skipped_nets;
        net_fanout_sum_ -= slot.contrib.fanout_nets;
        net_cap_sum_ -= slot.contrib.capacitance_nets;
        net_slew_sum_ -= slot.contrib.slew_nets;
        if (slot.contrib.severity > 0.0) {
            net_nonzero_severity_.erase(id);
        }
        if (slot.net && slot.net != net) {
            cached_net_to_state_.erase(slot.net);
        }
    }
    DesignMetrics contribution;
    auto state = analyzeNet(net, contribution);
    slot.state = std::move(state);
    slot.contrib = contribution;
    slot.net = net;
    slot.driver_inst =
        (slot.state && slot.state->driver) ? slot.state->driver->getInst() : nullptr;
    slot.present = true;

    net_skipped_sum_ += contribution.skipped_nets;
    net_fanout_sum_ += contribution.fanout_nets;
    net_cap_sum_ += contribution.capacitance_nets;
    net_slew_sum_ += contribution.slew_nets;
    if (contribution.severity > 0.0) {
        net_nonzero_severity_[id] = contribution.severity;
    }

    if (prev_driver && prev_ptr &&
        (!slot.state || slot.driver_inst != prev_driver)) {
        const auto dit = cached_driven_by_inst_.find(prev_driver);
        if (dit != cached_driven_by_inst_.end() && dit->second == prev_ptr) {
            cached_driven_by_inst_.erase(dit);
        }
    }
    if (slot.state) {
        const NetState* ptr = &*slot.state;
        cached_net_to_state_[net] = ptr;
        if (slot.driver_inst) {
            auto [dit, inserted] =
                cached_driven_by_inst_.emplace(slot.driver_inst, ptr);
            if (!inserted && dit->second != ptr) {
                // Keep smallest net ID for multi-output cells (matching ID-order scan).
                if (!dit->second || !dit->second->net ||
                    id < dit->second->net->getId()) {
                    dit->second = ptr;
                }
            }
        }
    } else {
        cached_net_to_state_.erase(net);
    }
}

void DesignAnalysis::eraseInstSlot(unsigned id) {
    if (id >= analysis_inst_slots_.size()) {
        return;
    }
    auto& slot = analysis_inst_slots_[id];
    if (!slot.present) {
        return;
    }
    inst_slew_viol_sum_ -= slot.contrib.total_slew_violations;
    inst_cap_viol_sum_ -= slot.contrib.total_cap_violations;
    inst_fanout_viol_sum_ -= slot.contrib.total_fanout_violations;
    inst_area_sum_ -= slot.contrib.area;
    slot.contrib = {};
    slot.present = false;
}

void DesignAnalysis::updateInstSlot(odb::dbInst* inst) {
    if (!inst) {
        return;
    }
    const unsigned id = inst->getId();
    if (id >= analysis_inst_slots_.size()) {
        analysis_inst_slots_.resize(id + 1u);
    }
    auto& slot = analysis_inst_slots_[id];
    if (slot.present) {
        inst_slew_viol_sum_ -= slot.contrib.total_slew_violations;
        inst_cap_viol_sum_ -= slot.contrib.total_cap_violations;
        inst_fanout_viol_sum_ -= slot.contrib.total_fanout_violations;
        inst_area_sum_ -= slot.contrib.area;
    }
    DesignMetrics contrib = pinCounts(network_->dbToSta(inst));
    contrib.area = area(inst->getMaster());
    slot.contrib = contrib;
    slot.present = true;
    inst_slew_viol_sum_ += contrib.total_slew_violations;
    inst_cap_viol_sum_ += contrib.total_cap_violations;
    inst_fanout_viol_sum_ += contrib.total_fanout_violations;
    inst_area_sum_ += contrib.area;
}

std::pair<float, float> DesignAnalysis::vertexMaxSlews(sta::Vertex* v) const {
    if (!v) {
        return {0.0f, 0.0f};
    }
    const auto& scenes = sta_->scenes();
    if (scenes.size() == 1u) {
        auto* graph = sta_->graph();
        const auto ap = scenes.front()->dcalcAnalysisPtIndex(sta::MinMax::max());
        return {float(graph->slew(v, sta::RiseFall::rise(), ap)),
                float(graph->slew(v, sta::RiseFall::fall(), ap))};
    }
    return {float(sta_->slew(v, sta::RiseFallBoth::rise(), scenes,
                             sta::MinMax::max())),
            float(sta_->slew(v, sta::RiseFallBoth::fall(), scenes,
                             sta::MinMax::max()))};
}

void DesignAnalysis::refreshVertexSlewCache() {
    auto* graph = sta_->ensureGraph();
    if (!graph) {
        vertex_slew_cache_valid_ = false;
        return;
    }
    const size_t vcount = static_cast<size_t>(graph->vertexCount());
    cached_vertex_slew_.assign(vcount, {kInf, kInf});
    sta::VertexIterator v_iter(graph);
    while (v_iter.hasNext()) {
        sta::Vertex* v = v_iter.next();
        if (!v) {
            continue;
        }
        const size_t vid = static_cast<size_t>(graph->id(v));
        if (vid >= cached_vertex_slew_.size()) {
            cached_vertex_slew_.resize(vid + 1u, {kInf, kInf});
        }
        cached_vertex_slew_[vid] = vertexMaxSlews(v);
    }
    vertex_slew_cache_valid_ = true;
}

void DesignAnalysis::expandSlewConeChanges(
    const std::unordered_set<odb::dbNet*>& seed_nets,
    AnalysisChanges& changes) {
    if (seed_nets.empty()) {
        return;
    }
    auto* graph = sta_->ensureGraph();
    const size_t vcount = graph ? static_cast<size_t>(graph->vertexCount()) : 0u;
    if (!graph || vcount == 0u) {
        return;
    }
    const auto record_vertex = [&](sta::Vertex* v) {
        if (!v || !v->pin()) {
            return;
        }
        auto* obj = network_->staToDb(v->pin());
        if (!obj) {
            return;
        }
        if (obj->getObjectType() == odb::dbITermObj) {
            auto* it = static_cast<odb::dbITerm*>(obj);
            if (auto* inst = it->getInst()) {
                changes.instances.insert(inst);
            }
            if (auto* n = it->getNet(); n && !n->isSpecial()) {
                changes.nets.insert(n);
            }
        } else if (obj->getObjectType() == odb::dbBTermObj) {
            changes.ports = true;
            auto* bt = static_cast<odb::dbBTerm*>(obj);
            if (auto* n = bt->getNet(); n && !n->isSpecial()) {
                changes.nets.insert(n);
            }
        }
    };

    if (!vertex_slew_cache_valid_) {
        for (sta::Vertex* v : timingCone(sta_, seed_nets)) {
            record_vertex(v);
        }
        refreshVertexSlewCache();
        return;
    }
    if (cached_vertex_slew_.size() < vcount) {
        cached_vertex_slew_.resize(vcount, {kInf, kInf});
    }

    if (cone_visit_gen_.size() < vcount) {
        cone_visit_gen_.resize(vcount, 0u);
    }
    if (++cone_gen_ == 0u) {
        std::fill(cone_visit_gen_.begin(), cone_visit_gen_.end(), 0u);
        cone_gen_ = 1u;
    }
    const uint32_t gen = cone_gen_;

    std::vector<std::pair<sta::Vertex*, bool>> queue;
    queue.reserve(std::max<size_t>(seed_nets.size() * 8u, 64u));
    const auto enqueue = [&](sta::Vertex* v, bool force_prop) {
        if (!v) {
            return;
        }
        const size_t vid = static_cast<size_t>(graph->id(v));
        if (vid >= cone_visit_gen_.size()) {
            cone_visit_gen_.resize(vid + 1u, 0u);
        }
        if (cone_visit_gen_[vid] != gen) {
            cone_visit_gen_[vid] = gen;
            queue.emplace_back(v, force_prop);
        }
    };
    const auto enqueue_pin = [&](const sta::Pin* pin) {
        sta::Vertex *load = nullptr, *driver = nullptr;
        graph->pinVertices(pin, load, driver);
        enqueue(load, true);
        enqueue(driver, true);
    };
    for (auto* net : seed_nets) {
        if (!net) {
            continue;
        }
        for (auto* pin : net->getITerms()) {
            enqueue_pin(network_->dbToSta(pin));
        }
        for (auto* pin : net->getBTerms()) {
            enqueue_pin(network_->dbToSta(pin));
        }
    }

    constexpr float kSlewEps = 1e-15f;
    for (size_t i = 0; i < queue.size(); ++i) {
        auto [v, force_prop] = queue[i];
        record_vertex(v);
        const size_t vid = static_cast<size_t>(graph->id(v));
        const auto cur = vertexMaxSlews(v);
        bool changed = force_prop;
        if (vid >= cached_vertex_slew_.size()) {
            cached_vertex_slew_.resize(vid + 1u, {kInf, kInf});
            changed = true;
        }
        const auto prev = cached_vertex_slew_[vid];
        if (!changed) {
            const bool r_diff =
                (std::isfinite(cur.first) != std::isfinite(prev.first)) ||
                (std::isfinite(cur.first) &&
                 std::abs(cur.first - prev.first) > kSlewEps);
            const bool f_diff =
                (std::isfinite(cur.second) != std::isfinite(prev.second)) ||
                (std::isfinite(cur.second) &&
                 std::abs(cur.second - prev.second) > kSlewEps);
            changed = r_diff || f_diff;
        }
        cached_vertex_slew_[vid] = cur;
        if (!changed) {
            continue;
        }
        sta::VertexOutEdgeIterator edges(v, graph);
        while (edges.hasNext()) {
            auto* edge = edges.next();
            if (!edge->role()->isTimingCheck()) {
                enqueue(edge->to(graph), false);
            }
        }
    }
}

std::vector<NetState> DesignAnalysis::analyze(DesignMetrics& metrics, bool all_nets) {
    clearIncrementalCache();
    sta_->findRequireds();
    sta_->checkSlewsPreamble();
    sta_->checkCapacitancesPreamble(sta_->scenes());
    sta_->checkFanoutPreamble();
    metrics = {};
    metrics.setup_wns = std::min(0.0f, float(sta_->worstSlack(sta::MinMax::max())));
    metrics.hold_wns = std::min(0.0f, float(sta_->worstSlack(sta::MinMax::min())));
    metrics.setup_tns = float(sta_->totalNegativeSlack(sta::MinMax::max()));
    metrics.hold_tns = float(sta_->totalNegativeSlack(sta::MinMax::min()));
    metrics.total_slew_violations = sta_->maxSlewViolationCount();
    metrics.total_cap_violations = sta_->maxCapacitanceViolationCount();
    metrics.total_fanout_violations =
        sta_->fanoutViolationCount(sta::MinMax::max(), sta_->modes());
    for (auto* inst : block_->getInsts()) {
        metrics.area += area(inst->getMaster());
    }
    std::vector<NetState> states;
    for (auto* net : block_->getNets()) {
        auto state = analyzeNet(net, metrics);
        if (state && (all_nets || state->violating())) {
            states.push_back(std::move(*state));
        }
    }
    return states;
}

void DesignAnalysis::analyzeIncrementalInPlace(DesignMetrics& metrics,
                                               AnalysisChanges changes) {
    sta_->findRequireds();
    sta_->checkSlewsPreamble();
    sta_->checkCapacitancesPreamble(sta_->scenes());
    sta_->checkFanoutPreamble();
    ++analysis_statistics_.inspections;
    if (!analysis_initialized_) {
        clearIncrementalCache();
        ++analysis_statistics_.full_scans;
        const size_t n_nets = block_->getNets().size();
        const size_t n_insts = block_->getInsts().size();
        cached_net_to_state_.reserve(n_nets * 2u + 16u);
        cached_driven_by_inst_.reserve(n_insts * 2u + 16u);
        for (auto* net : block_->getNets()) {
            updateNetSlot(net);
            ++analysis_statistics_.net_checks;
        }
        for (auto* inst : block_->getInsts()) {
            updateInstSlot(inst);
            ++analysis_statistics_.instance_checks;
        }
        analysis_ports_ = pinCounts(network_->topInstance());
        refreshVertexSlewCache();
        analysis_initialized_ = true;
    } else {
        for (auto id : changes.removed_nets) {
            eraseNetSlot(id);
        }
        for (auto id : changes.removed_instances) {
            eraseInstSlot(id);
        }
        for (auto* net : changes.nets) {
            updateNetSlot(net);
            ++analysis_statistics_.net_checks;
        }
        for (auto* inst : changes.instances) {
            updateInstSlot(inst);
            ++analysis_statistics_.instance_checks;
        }
        if (changes.ports) {
            analysis_ports_ = pinCounts(network_->topInstance());
        }
    }
    metrics = {};
    metrics.setup_wns = std::min(0.0f, float(sta_->worstSlack(sta::MinMax::max())));
    metrics.hold_wns = std::min(0.0f, float(sta_->worstSlack(sta::MinMax::min())));
    metrics.setup_tns = float(sta_->totalNegativeSlack(sta::MinMax::max()));
    metrics.hold_tns = float(sta_->totalNegativeSlack(sta::MinMax::min()));
    metrics.total_slew_violations =
        analysis_ports_.total_slew_violations + inst_slew_viol_sum_;
    metrics.total_cap_violations =
        analysis_ports_.total_cap_violations + inst_cap_viol_sum_;
    metrics.total_fanout_violations =
        analysis_ports_.total_fanout_violations + inst_fanout_viol_sum_;
    metrics.area = analysis_ports_.area + inst_area_sum_;
    metrics.skipped_nets = net_skipped_sum_;
    metrics.fanout_nets = net_fanout_sum_;
    metrics.capacitance_nets = net_cap_sum_;
    metrics.slew_nets = net_slew_sum_;
    // Accumulate nonzero severities in ascending DB-ID order to preserve exact
    // floating-point summation at strict electrical acceptance boundaries.
    for (const auto& [id, sev] : net_nonzero_severity_) {
        metrics.severity += sev;
    }
}

std::vector<NetState> DesignAnalysis::analyzeIncremental(DesignMetrics& metrics,
                                                         AnalysisChanges changes) {
    analyzeIncrementalInPlace(metrics, std::move(changes));
    std::vector<NetState> states;
    states.reserve(cached_net_to_state_.size());
    for (const auto& slot : analysis_net_slots_) {
        if (slot.present && slot.state) {
            states.push_back(*slot.state);
        }
    }
    return states;
}

DesignAnalysis::DelayPrediction
DesignAnalysis::prepareDelayPrediction(const CellModel& buffer, float cap) const {
    DelayPrediction prediction;
    prediction.cap_ = cap;
    prediction.pvt_ = sta_->cmdMode()->sdc()->operatingConditions(sta::MinMax::max());
    if (!buffer.cell || !buffer.output) {
        return prediction;
    }
    auto* scene = sta_->cmdScene();
    for (auto* set : buffer.cell->timingArcSets()) {
        if ((buffer.input && set->from() != buffer.input) || !set->from() ||
            set->to() != buffer.output) {
            continue;
        }
        for (auto* arc : set->arcs()) {
            auto* model = arc->gateModel(scene, sta::MinMax::max());
            if (!model) {
                continue;
            }
            DelayPrediction::Arc entry;
            entry.fallback = model;
            const auto* scene_arc =
                arc->sceneArc(scene->libertyIndex(sta::MinMax::max()));
            const auto* table = dynamic_cast<const sta::GateTableModel*>(model);
            // A separate operating-condition model may belong to another
            // cell. Leave that case to OpenSTA instead of guessing its PVT.
            if (table && model == scene_arc->model()) {
                entry.cell = scene_arc->set()->libertyCell();
                entry.table = table->delayModel();
                if (!entry.table || sta::GateTableModel::checkAxes(entry.table)) {
                    entry.fallback = nullptr;
                    if (entry.table) {
                        const std::array axes{entry.table->axis1(),
                                              entry.table->axis2(),
                                              entry.table->axis3()};
                        for (size_t i = 0; i < axes.size(); ++i) {
                            if (!axes[i]) {
                                continue;
                            }
                            const auto variable = axes[i]->variable();
                            entry.slew_axis[i] =
                                variable ==
                                    sta::TableAxisVariable::input_transition_time ||
                                variable ==
                                    sta::TableAxisVariable::input_net_transition;
                            if (variable ==
                                sta::TableAxisVariable::total_output_net_capacitance) {
                                entry.values[i] = cap;
                            }
                        }
                    }
                } else {
                    entry.table = nullptr;
                }
            }
            prediction.arcs_.push_back(entry);
        }
    }
    return prediction;
}

CellModel DesignAnalysis::driverModel(const NetState& state) const {
    auto* inst = state.driver->getInst();
    auto* cell = network_->libertyCell(inst);
    auto* port = network_->libertyPort(network_->dbToSta(state.driver));
    return {inst->getMaster(), cell, nullptr, port, area(inst->getMaster()), kInf};
}

std::pair<float, float> DesignAnalysis::predictedTiming(const CellModel& buffer,
                                                        float cap,
                                                        float in_slew) const {
    if (!buffer.cell || !buffer.output) {
        return {kInf, kInf};
    }
    float worst_delay = 0, worst_slew = 0;
    bool found = false, invalid_delay = false, invalid_slew = false;
    const auto* pvt = sta_->cmdMode()->sdc()->operatingConditions(sta::MinMax::max());
    const PredictionKey key{buffer.cell,
                            buffer.input,
                            buffer.output,
                            sta_->cmdScene(),
                            pvt,
                            std::bit_cast<uint32_t>(cap),
                            std::bit_cast<uint32_t>(in_slew)};
    if (prediction_cache_active_) {
        const auto found = predictions_.find(key);
        if (found != predictions_.end()) {
            found->second.epoch = prediction_epoch_;
            return found->second.value;
        }
    }
    for (auto* set : buffer.cell->timingArcSets()) {
        if ((buffer.input && set->from() != buffer.input) || !set->from() ||
            set->to() != buffer.output) {
            continue;
        }
        for (auto* arc : set->arcs()) {
            auto* model = arc->gateModel(sta_->cmdScene(), sta::MinMax::max());
            if (!model) {
                continue;
            }
            float delay, slew;
            model->gateDelay(pvt, in_slew, cap, delay, slew);
            invalid_delay |= !std::isfinite(delay);
            invalid_slew |= !std::isfinite(slew);
            worst_delay = std::max(worst_delay, delay);
            worst_slew = std::max(worst_slew, slew);
            found = true;
        }
    }
    const std::pair<float, float> value{found && !invalid_delay ? worst_delay : kInf,
                                        found && !invalid_slew ? worst_slew : kInf};
    if (prediction_cache_active_) {
        predictions_.emplace(key, Prediction{value, prediction_epoch_});
    }
    return value;
}

DesignAnalysis::RfTiming DesignAnalysis::predictedTimingRf(
    const CellModel& buffer, float cap, float in_slew_r,
    float in_slew_f) const {
    RfTiming out;
    if (!buffer.cell || !buffer.output) {
        return out;
    }
    const auto* pvt = sta_->cmdMode()->sdc()->operatingConditions(sta::MinMax::max());
    float dr = 0.0f, sr = 0.0f, df = 0.0f, sf = 0.0f;
    bool inv_r = false, inv_f = false;
    for (auto* set : buffer.cell->timingArcSets()) {
        if ((buffer.input && set->from() != buffer.input) || !set->from() ||
            set->to() != buffer.output) {
            continue;
        }
        for (auto* arc : set->arcs()) {
            auto* model = arc->gateModel(sta_->cmdScene(), sta::MinMax::max());
            if (!model) {
                continue;
            }
            const auto* from_rf = arc->fromEdge()->asRiseFall();
            const auto* to_rf = arc->toEdge()->asRiseFall();
            if (!from_rf || !to_rf) {
                continue;
            }
            const float islew =
                (from_rf == sta::RiseFall::rise()) ? in_slew_r : in_slew_f;
            float delay = 0.0f, slew = 0.0f;
            model->gateDelay(pvt, islew, cap, delay, slew);
            if (to_rf == sta::RiseFall::rise()) {
                out.has_r = true;
                if (!std::isfinite(delay) || !std::isfinite(slew)) {
                    inv_r = true;
                } else {
                    dr = std::max(dr, delay);
                    sr = std::max(sr, slew);
                }
            } else {
                out.has_f = true;
                if (!std::isfinite(delay) || !std::isfinite(slew)) {
                    inv_f = true;
                } else {
                    df = std::max(df, delay);
                    sf = std::max(sf, slew);
                }
            }
        }
    }
    if (out.has_r && !inv_r) {
        out.delay_r = dr;
        out.slew_r = sr;
    } else {
        out.has_r = false;
    }
    if (out.has_f && !inv_f) {
        out.delay_f = df;
        out.slew_f = sf;
    } else {
        out.has_f = false;
    }
    return out;
}

const CellModel* DesignAnalysis::select(float cap, float slew_limit,
                                        float in_slew) const {
    for (const auto& b : buffers_) {
        if (cap > b.max_cap * (1 - opts_.margin)) {
            continue;
        }
        float candidate_limit = slew_limit;
        float buffer_limit;
        bool exists = false;
        b.output->slewLimit(sta::MinMax::max(), buffer_limit, exists);
        if (!exists) {
            b.cell->libertyLibrary()->defaultMaxSlew(buffer_limit, exists);
        }
        if (exists) {
            candidate_limit = std::min(candidate_limit, buffer_limit);
        }
        const float predicted = predictedSlew(b, cap, in_slew);
        if (std::isfinite(predicted) &&
            predicted <= candidate_limit * (1 - opts_.margin)) {
            return &b;
        }
    }
    return nullptr;
}

static bool samePvt(const sta::LibertyLibrary* la, const sta::LibertyLibrary* lb) {
    if (!la || !lb) {
        return false;
    }
    const auto* oa = la->defaultOperatingConditions();
    const auto* ob = lb->defaultOperatingConditions();
    return la->nominalVoltage() > 0 && la->nominalVoltage() == lb->nominalVoltage() &&
           la->nominalProcess() == lb->nominalProcess() &&
           la->nominalTemperature() == lb->nominalTemperature() &&
           ((!oa && !ob) ||
            (oa && ob && oa->process() == ob->process() &&
             oa->voltage() == ob->voltage() && oa->temperature() == ob->temperature()));
}

double DesignAnalysis::cellLeakage(const sta::LibertyCell* cell) {
    if (!cell) {
        return 0.0;
    }
    float leak = 0.0f;
    bool exists = false;
    cell->leakagePower(leak, exists);
    if (exists && std::isfinite(leak) && leak > 0.0f) {
        return static_cast<double>(leak);
    }
    const auto& pwrs = cell->leakagePowers();
    if (!pwrs.empty()) {
        double sum = 0.0;
        size_t count = 0;
        for (const auto& p : pwrs) {
            if (std::isfinite(p.power()) && p.power() > 0.0f) {
                sum += static_cast<double>(p.power());
                ++count;
            }
        }
        if (count > 0) {
            return sum / static_cast<double>(count);
        }
    }
    return 0.0;
}

int DesignAnalysis::vtRank(const sta::LibertyCell* cell) const {
    if (!cell || !cell->libertyLibrary()) {
        return 0;
    }
    return vt_groups_.vt_of(cell->libertyLibrary()->name());
}

int DesignAnalysis::vtRank(odb::dbMaster* master) const {
    if (!master) {
        return 0;
    }
    return vtRank(network_->libertyCell(network_->dbToSta(master)));
}

std::optional<DriveKey> DesignAnalysis::driveKey(odb::dbMaster* master) const {
    const auto it = drive_keys_.find(master);
    if (it == drive_keys_.end()) {
        return std::nullopt;
    }
    return it->second;
}

const std::vector<size_t>*
DesignAnalysis::equivalentFamilyIndices(odb::dbMaster* master) const {
    const auto it = family_id_.find(master);
    if (it == family_id_.end()) {
        return nullptr;
    }
    return &families_[it->second];
}

std::string DesignAnalysis::vtStem(const std::string& name) const {
    for (const auto& suffix : opts_.vt_suffixes) {
        if (name.size() > suffix.size() &&
            name.compare(name.size() - suffix.size(), suffix.size(), suffix) == 0) {
            return name.substr(0, name.size() - suffix.size());
        }
    }
    return {};
}

bool DesignAnalysis::isCompatibleVtPair(odb::dbMaster* from, odb::dbMaster* to) const {
    if (!from || !to) {
        return false;
    }
    const auto* ca = network_->libertyCell(network_->dbToSta(from));
    const auto* cb = network_->libertyCell(network_->dbToSta(to));
    if (!ca || !cb) {
        return false;
    }
    const auto* la = ca->libertyLibrary();
    const auto* lb = cb->libertyLibrary();
    if (!la || !lb) {
        return false;
    }
    if (la == lb) {
        return true;
    }
    if (!samePvt(la, lb)) {
        return false;
    }
    if (!opts_.vt_suffixes.empty()) {
        return !vtStem(from->getName()).empty() && !vtStem(to->getName()).empty();
    }
    return vt_groups_.count > 1 && vt_groups_.rank.contains(la->name()) &&
           vt_groups_.rank.contains(lb->name());
}

bool DesignAnalysis::isVtSwap(odb::dbMaster* from, odb::dbMaster* to) const {
    if (!from || !to || from == to || from->getWidth() != to->getWidth() ||
        from->getHeight() != to->getHeight()) {
        return false;
    }
    const auto* ca = network_->libertyCell(network_->dbToSta(from));
    const auto* cb = network_->libertyCell(network_->dbToSta(to));
    if (!ca || !cb) {
        return false;
    }
    const auto* la = ca->libertyLibrary();
    const auto* lb = cb->libertyLibrary();
    if (!samePvt(la, lb)) {
        return false;
    }
    if (!opts_.vt_suffixes.empty()) {
        const auto a = vtStem(from->getName()), b = vtStem(to->getName());
        return !a.empty() && a == b;
    }
    if (vt_groups_.count <= 1) {
        return false;
    }
    const auto ra = vt_groups_.rank.find(la->name());
    const auto rb = vt_groups_.rank.find(lb->name());
    if (ra == vt_groups_.rank.end() || rb == vt_groups_.rank.end() ||
        ra->second == rb->second) {
        return false;
    }
    const auto fa = family_id_.find(from);
    const auto fb = family_id_.find(to);
    if (fa != family_id_.end() && fb != family_id_.end()) {
        if (fa->second != fb->second) {
            return false;
        }
        const auto ka = drive_keys_.find(from);
        const auto kb = drive_keys_.find(to);
        return ka != drive_keys_.end() && kb != drive_keys_.end() &&
               ka->second == kb->second;
    }
    return sta::equivCellsArcs(ca, cb) && area(from) == area(to);
}

bool DesignAnalysis::protectedInputs(odb::dbInst* inst, bool allow_clock_input) const {
    for (auto* pin : inst->getITerms()) {
        if (pin->getSigType() == odb::dbSigType::POWER ||
            pin->getSigType() == odb::dbSigType::GROUND) {
            continue;
        }
        auto* net = pin->getNet();
        if (!net || pin->getIoType() == odb::dbIoType::INOUT || net->isDoNotTouch() ||
            net->isSpecial()) {
            return true;
        }
        if (sta_->isClock(network_->dbToSta(net), sta_->cmdMode())) {
            const auto* port = network_->libertyPort(network_->dbToSta(pin));
            if (!(allow_clock_input && pin->getIoType() == odb::dbIoType::INPUT &&
                  port && port->isClock())) {
                return true;
            }
        }
    }
    return false;
}

std::optional<NetState> DesignAnalysis::analyzeNet(odb::dbNet* net,
                                                   DesignMetrics& metrics) {
    if (net->isSpecial() || net->isDoNotTouch() ||
        net->getSigType() != odb::dbSigType::SIGNAL ||
        sta_->isClock(network_->dbToSta(net), sta_->cmdMode())) {
        ++metrics.skipped_nets;
        return std::nullopt;
    }
    NetState state;
    state.net = net;
    unsigned drivers = 0;
    bool protected_net = false;
    for (auto* pin : net->getITerms()) {
        auto* inst = pin->getInst();
        if (inst->isDoNotTouch() || excluded_.contains(inst)) {
            protected_net = true;
        }
        if (pin->getIoType() == odb::dbIoType::INOUT) {
            protected_net = true;
        }
        if (pin->getIoType() == odb::dbIoType::OUTPUT) {
            ++drivers;
            state.driver = pin;
        } else if (pin->getIoType() == odb::dbIoType::INPUT) {
            int x, y;
            inst->getLocation(x, y);
            auto* port = network_->libertyPort(network_->dbToSta(pin));
            state.loads.push_back(
                {pin, port ? port->capacitance(sta::MinMax::max()) : 0.0f, x, y});
        }
    }
    for (auto* pin : net->getBTerms()) {
        if (pin->getIoType() == odb::dbIoType::INPUT) {
            ++drivers;
        } else if (pin->getIoType() == odb::dbIoType::INOUT) {
            protected_net = true;
        } else if (pin->getIoType() == odb::dbIoType::OUTPUT) {
            auto box = pin->getBBox();
            state.loads.push_back({pin, 0, box.xCenter(), box.yCenter()});
        }
    }
    // Input-port drive modelling is left to a later stage. Never split
    // multi-driver/inout nets or move a protected load across nets.
    if (protected_net || drivers != 1 || !state.driver || state.loads.empty()) {
        ++metrics.skipped_nets;
        return std::nullopt;
    }
    auto* driver_pin = network_->dbToSta(state.driver);
    const sta::RiseFall* rf = nullptr;
    const sta::Scene* scene = nullptr;
    float cap, limit, slack;
    sta_->checkCapacitance(driver_pin, sta_->scenes(), sta::MinMax::max(), cap, limit,
                           slack, rf, scene);
    state.capacitance = sta_->graphDelayCalc()->loadCap(driver_pin, sta_->cmdScene(),
                                                        sta::MinMax::max());
    if (scene && limit > 0) {
        state.cap_ratio = cap / limit;
    }
    auto check_slew = [&](sta::Pin* pin) {
        sta::Slew slew;
        const sta::Scene* slew_scene = nullptr;
        float slew_limit, slew_slack;
        sta_->checkSlew(pin, sta_->scenes(), sta::MinMax::max(), false, slew,
                        slew_limit, slew_slack, rf, slew_scene);
        if (slew_scene && slew_limit > 0 && std::isfinite(slew_limit)) {
            state.slew_ratio = std::max(state.slew_ratio, slew / slew_limit);
            state.slew_limit = std::min(state.slew_limit, slew_limit);
            state.slew = std::max(state.slew, float(slew));
        }
    };
    check_slew(driver_pin);
    for (auto& load : state.loads) {
        check_slew(network_->dbToSta(load.term));
    }
    float fanout, fanout_limit, fanout_slack;
    sta_->checkFanout(driver_pin, sta_->cmdMode(), sta::MinMax::max(), fanout,
                      fanout_limit, fanout_slack);
    state.fanout_ratio = float(state.loads.size()) / opts_.max_fanout;
    if (fanout_limit > 0) {
        state.fanout_ratio = std::max(state.fanout_ratio, fanout / fanout_limit);
    }
    metrics.fanout_nets += state.fanout_ratio > 1;
    metrics.capacitance_nets += state.cap_ratio > 1;
    metrics.slew_nets += state.slew_ratio > 1;
    metrics.severity += std::max(0.0f, state.fanout_ratio - 1) +
                        std::max(0.0f, state.cap_ratio - 1) +
                        std::max(0.0f, state.slew_ratio - 1);
    {
        for (auto* input : state.driver->getInst()->getITerms()) {
            if (input->getIoType() != odb::dbIoType::INPUT) {
                continue;
            }
            auto* vertex = sta_->graph()->pinLoadVertex(network_->dbToSta(input));
            if (vertex) {
                const auto [sr, sf] = vertexMaxSlews(vertex);
                state.input_slew =
                    std::max(state.input_slew, std::max(sr, sf));
            }
            sta::Slew input_slew;
            const sta::Scene* input_scene = nullptr;
            float input_limit, input_slack;
            sta_->checkSlew(network_->dbToSta(input), sta_->scenes(),
                            sta::MinMax::max(), false, input_slew, input_limit,
                            input_slack, rf, input_scene);
            if (input_scene && input_limit > 0 && input_slew > input_limit) {
                state.propagated_slew = true;
            }
        }
    }
    return state;
}

DesignMetrics DesignAnalysis::pinCounts(const sta::Instance* inst) {
    DesignMetrics result;
    const auto& scenes = sta_->scenes();
    const bool single_scene = (scenes.size() == 1u);
    sta::SceneSeq one_scene;
    if (!single_scene) {
        one_scene.resize(1u);
    }
    std::unique_ptr<sta::InstancePinIterator> pins(network_->pinIterator(inst));
    while (pins->hasNext()) {
        const auto* pin = pins->next();
        const sta::RiseFall* rf = nullptr;
        const sta::Scene* scene = nullptr;
        sta::Slew slew;
        float value, limit, slack;
        // Global slew counts include clocks, unlike candidate NetState.
        sta_->checkSlew(pin, scenes, sta::MinMax::max(), true, slew, limit,
                        slack, rf, scene);
        result.total_slew_violations += scene && slack < 0;
        if (!network_->isDriver(pin)) {
            continue;
        }
        // Check each scene before selecting a violation, matching STA's
        // fuzzy comparison even if another scene is just above zero.
        bool cap_violation = false;
        if (single_scene) {
            sta_->checkCapacitance(pin, scenes, sta::MinMax::max(), value,
                                   limit, slack, rf, scene);
            cap_violation = scene && sta::fuzzyLess(slack, 0.0f);
        } else {
            for (const auto* check_scene : scenes) {
                one_scene[0] = const_cast<sta::Scene*>(check_scene);
                sta_->checkCapacitance(pin, one_scene, sta::MinMax::max(),
                                       value, limit, slack, rf, scene);
                cap_violation |= scene && sta::fuzzyLess(slack, 0.0f);
            }
        }
        result.total_cap_violations += cap_violation;
        for (const auto* mode : sta_->modes()) {
            sta_->checkFanout(pin, mode, sta::MinMax::max(), value, limit, slack);
            result.total_fanout_violations += slack < 0;
        }
    }
    return result;
}

} // namespace ecc::detail

namespace ecc {
std::vector<sta::Vertex*> timingCone(sta::dbSta* sta,
                                     const std::unordered_set<odb::dbNet*>& nets) {
    auto* graph = sta->ensureGraph();
    auto* network = sta->getDbNetwork();
    std::vector<uint8_t> visited(
        graph ? static_cast<size_t>(graph->vertexCount()) : 0u, 0u);
    std::vector<sta::Vertex*> queue;
    queue.reserve(std::max<size_t>(nets.size() * 8u, 64u));
    const auto add = [&](sta::Vertex* vertex) {
        if (!vertex) {
            return;
        }
        const size_t vid = static_cast<size_t>(graph->id(vertex));
        if (vid >= visited.size()) {
            visited.resize(vid + 1u, 0u);
        }
        if (!visited[vid]) {
            visited[vid] = 1u;
            queue.push_back(vertex);
        }
    };
    const auto pin_vertices = [&](const sta::Pin* pin) {
        sta::Vertex *load = nullptr, *driver = nullptr;
        graph->pinVertices(pin, load, driver);
        add(load);
        add(driver);
    };
    for (auto* net : nets) {
        for (auto* pin : net->getITerms()) {
            pin_vertices(network->dbToSta(pin));
        }
        for (auto* pin : net->getBTerms()) {
            pin_vertices(network->dbToSta(pin));
        }
    }
    // add() appends to this work queue. Re-read size() on each iteration and
    // avoid iterators/references that vector growth would invalidate.
    // NOLINTNEXTLINE(modernize-loop-convert)
    for (size_t i = 0; i < queue.size(); ++i) {
        sta::VertexOutEdgeIterator edges(queue[i], graph);
        while (edges.hasNext()) {
            auto* edge = edges.next();
            if (!edge->role()->isTimingCheck()) {
                add(edge->to(graph));
            }
        }
    }
    return queue;
}
} // namespace ecc
