// SPDX-FileCopyrightText: 2026 ICT, CAS
// SPDX-License-Identifier: Apache-2.0
#include "algorithms/van_ginneken.h"
#include "algorithms/cell_candidates.h"
#include "algorithms/delay_penalty.h"
#include "repair/config.h"
#include "algorithms/vg_cuda.h"

#include "actions/netlist.h"
#include "design_analysis.h"

#include "BufferedNet.hh"
#include "est/EstimateParasitics.h"
#include "rsz/Resizer.hh"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <optional>
#include <stdexcept>
#include <unordered_set>

#include "db_sta/dbNetwork.hh"
#include "db_sta/dbSta.hh"
#include "odb/db.h"
#include "sta/Liberty.hh"

namespace ecc {
namespace vg_detail {

using detail::NetState;

struct Plan {
    odb::dbNet* net = nullptr;
    odb::dbMaster* master = nullptr;
    std::vector<odb::dbObject*> loads;
    BufferLocation location;
    float gain = 0;
};

struct VgCandidate {
    rsz::BufferedNetPtr tree;
    double cap = 0;
    double slack = 0;
};

struct VgSolution {
    odb::dbNet* net = nullptr;
    rsz::BufferedNetPtr tree;
    std::optional<CellReplacement> driver_replacement;
    double score = -std::numeric_limits<double>::infinity();
};

// Score the unchanged RC tree with the same linear model as VG. Keep this
// baseline separately: cap/RAT pruning need not retain its traceback.
std::pair<double, double> unchangedVg(const rsz::BufferedNetPtr& node,
                                      rsz::Resizer* resizer, const sta::Scene* scene) {
    if (node->type() == rsz::BufferedNetType::load) {
        return {node->cap(), 0};
    }
    auto left = unchangedVg(node->ref(), resizer, scene);
    if (node->type() == rsz::BufferedNetType::junction) {
        auto right = unchangedVg(node->ref2(), resizer, scene);
        return {left.first + right.first, std::min(left.second, right.second)};
    }
    if (node->type() != rsz::BufferedNetType::wire) {
        throw std::invalid_argument("VG unchanged score requires a placement RC tree");
    }
    double resistance = 0, capacitance = 0;
    node->wireRC(scene, resizer, resizer->getEstimateParasitics(), resistance,
                 capacitance);
    const double length = resizer->dbuToMeters(node->length());
    return {left.first + length * capacitance,
            left.second -
                length * resistance * (left.first + length * capacitance / 2)};
}

std::vector<Plan> collectPlans(detail::DesignAnalysis& analysis,
                               std::span<const NetState> states,
                               const VgOptions& options, unsigned& nets_collected) {
    std::vector<Plan> plans;
    const unsigned group_limit = options.max_group_loads == 0
                                     ? options.common.max_fanout
                                     : options.max_group_loads;
    if (group_limit < 2) {
        return plans;
    }
    for (const auto& state : states) {
        if (state.loads.size() < 2) {
            continue;
        }
        ++nets_collected;
        std::vector<detail::Load> loads = state.loads;
        std::stable_sort(loads.begin(), loads.end(), [](const auto& a, const auto& b) {
            return a.x != b.x ? a.x < b.x : a.y < b.y;
        });
        const float input_slew =
            std::isfinite(state.slew_limit)
                ? state.slew_limit * options.common.recovered_slew_fraction
                : state.slew;
        const float pin_sum =
            std::accumulate(loads.begin(), loads.end(), 0.0f,
                            [](float total, const detail::Load& load) {
                                return total + load.capacitance;
                            });
        const float extra = std::max(0.0f, state.capacitance - pin_sum) /
                            std::max<size_t>(1, loads.size());
        for (size_t begin = 0; begin < loads.size();) {
            size_t end = begin;
            float cap = 0;
            const detail::CellModel* selected = nullptr;
            while (end < loads.size() && end - begin < group_limit) {
                const float next_cap = cap + loads[end].capacitance + extra;
                const auto* candidate =
                    analysis.select(next_cap, state.slew_limit, input_slew);
                if (candidate == nullptr) {
                    break;
                }
                cap = next_cap;
                selected = candidate;
                ++end;
            }
            if (selected == nullptr || end - begin < 2) {
                ++begin;
                continue;
            }
            Plan plan;
            plan.net = state.net;
            plan.master = selected->master;
            long long x = 0, y = 0;
            for (size_t i = begin; i < end; ++i) {
                plan.loads.push_back(loads[i].term);
                x += loads[i].x;
                y += loads[i].y;
            }
            plan.location = {int(x / plan.loads.size()), int(y / plan.loads.size())};
            plan.gain =
                std::max(state.fanout_ratio - 1.0f,
                         std::max(state.cap_ratio - 1.0f, state.slew_ratio - 1.0f));
            if (plan.gain >= options.min_gain) {
                plans.push_back(std::move(plan));
            }
            begin = end;
        }
    }
    std::stable_sort(plans.begin(), plans.end(),
                     [](const Plan& a, const Plan& b) { return a.gain > b.gain; });
    return plans;
}

// CPU Van Ginneken dynamic programming over the placement Steiner tree.  The
// tree is supplied by OpenROAD's estimator, while candidates and traceback
// remain owned by this module.
void pruneVg(std::vector<VgCandidate>& options) {
    auto max_buffer = std::max_element(
        options.begin(), options.end(), [](const auto& a, const auto& b) {
            return a.tree->bufferCount() < b.tree->bufferCount();
        });
    std::shared_ptr<rsz::BufferedNet> preserve;
    if (max_buffer != options.end()) {
        preserve = max_buffer->tree;
    }
    std::stable_sort(options.begin(), options.end(), [](const auto& a, const auto& b) {
        return a.cap != b.cap ? a.cap < b.cap : a.slack > b.slack;
    });
    std::vector<VgCandidate> frontier;
    double best_slack = -std::numeric_limits<double>::infinity();
    for (auto& option : options) {
        if (option.slack > best_slack + 1e-18) {
            best_slack = option.slack;
            frontier.push_back(std::move(option));
        }
    }
    if (preserve &&
        std::none_of(frontier.begin(), frontier.end(),
                     [&](const auto& option) { return option.tree == preserve; })) {
        for (auto& option : options) {
            if (option.tree == preserve) {
                frontier.push_back(std::move(option));
                break;
            }
        }
    }
    options.swap(frontier);
}

std::vector<VgCandidate> runVg(const rsz::BufferedNetPtr& node, rsz::Resizer* resizer,
                               const sta::Scene* scene, const sta::MinMax* min_max,
                               const VgOptions& options,
                               const DesignConstraints& constraints) {
    if (!node) {
        return {};
    }
    switch (node->type()) {
    case rsz::BufferedNetType::load:
        return {{node, node->cap(), 0}};
    case rsz::BufferedNetType::wire: {
        auto child = runVg(node->ref(), resizer, scene, min_max, options, constraints);
        std::vector<VgCandidate> result;
        double wire_res = 0, wire_cap = 0;
        node->wireRC(scene, resizer, resizer->getEstimateParasitics(), wire_res,
                     wire_cap);
        const double length = resizer->dbuToMeters(node->length());
        const double total_wire_cap = length * wire_cap;
        sta::LibertyCellSeq buffers;
        resizer->getBufferList(buffers);
        if (buffers.empty()) {
            auto* network = resizer->dbNetwork();
            auto* block = resizer->block();
            for (auto* lib : block->getDataBase()->getLibs()) {
                for (auto* master : lib->getMasters()) {
                    auto* cell = network->libertyCell(network->dbToSta(master));
                    if (cell && cell->isBuffer()) {
                        buffers.push_back(cell);
                    }
                }
            }
        }
        for (const auto& option : child) {
            auto wire = std::make_shared<rsz::BufferedNet>(
                rsz::BufferedNetType::wire, node->location(), node->layer(),
                option.tree, scene, resizer, resizer->getEstimateParasitics());
            const double cap = option.cap + total_wire_cap;
            const double delay =
                length * wire_res * (option.cap + total_wire_cap / 2.0);
            result.push_back({wire, cap, option.slack - delay});
            for (auto* buffer : buffers) {
                if (!buffer || !buffer->isBuffer()) {
                    continue;
                }
                auto* master = resizer->dbNetwork()->staToDb(buffer);
                if (!master || isDelayCellName(master->getName()) ||
                    std::find(constraints.excluded_masters.begin(),
                              constraints.excluded_masters.end(),
                              master) != constraints.excluded_masters.end()) {
                    continue;
                }
                sta::LibertyPort* input = nullptr;
                sta::LibertyPort* output = nullptr;
                buffer->bufferPorts(input, output);
                if (!input || !output) {
                    continue;
                }
                const auto intrinsic = output->intrinsicDelay(resizer->sta());
                const double input_cap = resizer->portCapacitance(input, scene);
                const double buffer_delay =
                    static_cast<double>(intrinsic) + output->driveResistance() * cap;
                if (!std::isfinite(buffer_delay) || !std::isfinite(input_cap)) {
                    continue;
                }
                auto buffered = std::make_shared<rsz::BufferedNet>(
                    rsz::BufferedNetType::buffer, node->location(), buffer, wire, scene,
                    resizer, resizer->getEstimateParasitics());
                result.push_back(
                    {buffered, input_cap, option.slack - delay - buffer_delay});
            }
        }
        pruneVg(result);
        return result;
    }
    case rsz::BufferedNetType::junction: {
        auto left = runVg(node->ref(), resizer, scene, min_max, options, constraints);
        auto right = runVg(node->ref2(), resizer, scene, min_max, options, constraints);
        std::vector<VgCandidate> result;
        result.reserve(left.size() * right.size());
        for (const auto& l : left) {
            for (const auto& r : right) {
                auto junction = std::make_shared<rsz::BufferedNet>(
                    rsz::BufferedNetType::junction, node->location(), l.tree, r.tree,
                    resizer);
                result.push_back({junction, l.cap + r.cap, std::min(l.slack, r.slack)});
            }
        }
        pruneVg(result);
        return result;
    }
    case rsz::BufferedNetType::buffer:
    case rsz::BufferedNetType::via:
        return {};
    }
    return {};
}

// Flat postorder snapshot. Only this adapter knows about OpenROAD types.
struct VgForest {
    std::vector<VgCudaNode> nodes;
    std::vector<rsz::BufferedNetPtr> originals;
    std::vector<VgCudaBuffer> buffers;
    sta::LibertyCellSeq cells;
    std::vector<int> roots;
    std::vector<double> resistance;
};

int flattenVg(const rsz::BufferedNetPtr& node, VgForest& forest, rsz::Resizer* resizer,
              const sta::Scene* scene) {
    if (!node) {
        throw std::runtime_error("VG CUDA null tree node");
    }
    VgCudaNode flat;
    switch (node->type()) {
    case rsz::BufferedNetType::load:
        flat.cap = node->cap();
        break;
    case rsz::BufferedNetType::wire: {
        flat.type = VgCudaNodeType::wire;
        flat.left = flattenVg(node->ref(), forest, resizer, scene);
        double resistance = 0, capacitance = 0;
        node->wireRC(scene, resizer, resizer->getEstimateParasitics(), resistance,
                     capacitance);
        const double length = resizer->dbuToMeters(node->length());
        flat.cap = length * capacitance;
        flat.resistance = length * resistance;
        break;
    }
    case rsz::BufferedNetType::junction:
        flat.type = VgCudaNodeType::junction;
        flat.left = flattenVg(node->ref(), forest, resizer, scene);
        flat.right = flattenVg(node->ref2(), forest, resizer, scene);
        break;
    default:
        throw std::runtime_error("VG CUDA unsupported Steiner node");
    }
    if (forest.nodes.size() >= static_cast<size_t>(std::numeric_limits<int>::max())) {
        throw std::runtime_error("VG CUDA tree index overflow");
    }
    forest.nodes.push_back(flat);
    forest.originals.push_back(node);
    return static_cast<int>(forest.nodes.size() - 1);
}

void collectCudaBuffers(VgForest& forest, rsz::Resizer* resizer,
                        const sta::Scene* scene, const VgOptions& options,
                        const DesignConstraints& constraints) {
    sta::LibertyCellSeq cells;
    resizer->getBufferList(cells);
    if (cells.empty()) {
        auto* network = resizer->dbNetwork();
        for (auto* lib : resizer->block()->getDataBase()->getLibs()) {
            for (auto* master : lib->getMasters()) {
                auto* cell = network->libertyCell(network->dbToSta(master));
                if (cell && cell->isBuffer()) {
                    cells.push_back(cell);
                }
            }
        }
    }
    for (auto* cell : cells) {
        if (!cell || !cell->isBuffer()) {
            continue;
        }
        auto* master = resizer->dbNetwork()->staToDb(cell);
        if (!master || isDelayCellName(master->getName()) ||
            std::find(constraints.excluded_masters.begin(),
                      constraints.excluded_masters.end(),
                      master) != constraints.excluded_masters.end()) {
            continue;
        }
        sta::LibertyPort *input = nullptr, *output = nullptr;
        cell->bufferPorts(input, output);
        if (!input || !output) {
            continue;
        }
        VgCudaBuffer model{resizer->portCapacitance(input, scene),
                           static_cast<double>(output->intrinsicDelay(resizer->sta())),
                           output->driveResistance()};
        if (!std::isfinite(model.cap) || !std::isfinite(model.intrinsic) ||
            !std::isfinite(model.resistance)) {
            continue;
        }
        forest.buffers.push_back(model);
        forest.cells.push_back(cell);
    }
}

rsz::BufferedNetPtr tracebackVg(int id, int selected, const VgForest& forest,
                                const VgCudaForestResult& result, rsz::Resizer* resizer,
                                const sta::Scene* scene) {
    const auto& node = forest.nodes.at(id);
    const auto& candidate = result.frontiers.at(id).at(selected);
    const auto& original = forest.originals.at(id);
    if (node.type == VgCudaNodeType::load) {
        return original;
    }
    auto left = tracebackVg(node.left, candidate.left, forest, result, resizer, scene);
    if (node.type == VgCudaNodeType::junction) {
        auto right =
            tracebackVg(node.right, candidate.right, forest, result, resizer, scene);
        return std::make_shared<rsz::BufferedNet>(
            rsz::BufferedNetType::junction, original->location(), left, right, resizer);
    }
    auto wire = std::make_shared<rsz::BufferedNet>(
        rsz::BufferedNetType::wire, original->location(), original->layer(), left,
        scene, resizer, resizer->getEstimateParasitics());
    if (candidate.buffer < 0) {
        return wire;
    }
    return std::make_shared<rsz::BufferedNet>(
        rsz::BufferedNetType::buffer, original->location(),
        forest.cells.at(candidate.buffer), wire, scene, resizer,
        resizer->getEstimateParasitics());
}

double vgDriverInputCap(odb::dbInst* inst, sta::LibertyCell* cell) {
    if (!inst || !cell) {
        return 0.0;
    }
    double max_non_clk = 0.0;
    double max_any = 0.0;
    for (auto* term : inst->getITerms()) {
        if (term->getSigType() == odb::dbSigType::POWER ||
            term->getSigType() == odb::dbSigType::GROUND ||
            term->getIoType() != odb::dbIoType::INPUT) {
            continue;
        }
        auto* port = cell->findLibertyPort(term->getMTerm()->getConstName());
        if (!port) {
            continue;
        }
        const double c = static_cast<double>(port->capacitance(sta::MinMax::max()));
        if (!std::isfinite(c) || c <= 0.0) {
            continue;
        }
        max_any = std::max(max_any, c);
        if (!port->isClock()) {
            max_non_clk = std::max(max_non_clk, c);
        }
    }
    return max_non_clk > 0.0 ? max_non_clk : max_any;
}

std::vector<VgSolution> collectVgSolutions(odb::dbBlock* block,
                                           std::span<const NetState> states,
                                           rsz::Resizer* resizer, sta::dbSta* sta,
                                           const VgOptions& options,
                                           VgSolutions& report,
                                           const DesignConstraints& constraints) {
    std::vector<VgSolution> solutions;
    if (!resizer) {
        return solutions;
    }
    resizer->initBlock();
    const auto* scene = sta->cmdScene();
    auto* network = sta->getDbNetwork();

    std::optional<detail::DesignAnalysis> analysis;
    std::optional<detail::CellCandidates> cell_candidates;
    DelayPenaltyTable dap_table;
    double dbu_per_micron = 1.0;
    if (block) {
        const double dbu = double(block->getDbUnitsPerMicron());
        if (std::isfinite(dbu) && dbu > 0.0) {
            dbu_per_micron = dbu;
        }
    }
    const double dbu_sq = dbu_per_micron * dbu_per_micron;
    constexpr double kVgDapAreaWeightPsPerUm2 = 1.0;
    if (options.common.actions.resize) {
        analysis.emplace(block, sta, options.common, constraints);
        cell_candidates.emplace(*analysis, sta, options.common);
        dap_table = buildDelayPenaltyTable(*analysis, dbu_per_micron);
    }

    struct VgDriverOption {
        odb::dbMaster* master = nullptr;
        detail::CellModel model{};
        double resistance = 0.0;
        double intrinsic = 0.0;
        double max_cap = detail::kInf;
        double dap_penalty = 0.0;
        bool is_original = false;
    };
    struct Input {
        const NetState* state = nullptr;
        odb::dbNet* net = nullptr;
        rsz::BufferedNetPtr tree;
        double resistance = 0.0;
        double unchanged_cap = 0.0;
        double unchanged_slack = 0.0;
        double unchanged_score = 0.0;
        std::vector<VgDriverOption> drivers;
    };

    const auto eval_driver_delay = [&](const Input& input,
                                       const VgDriverOption& drv,
                                       double cap) -> double {
        if (analysis.has_value() && drv.model.cell && drv.model.output) {
            const float d = analysis->predictedDelay(
                drv.model, static_cast<float>(cap), input.state->input_slew);
            if (std::isfinite(d)) {
                return static_cast<double>(d);
            }
        }
        return drv.intrinsic + drv.resistance * cap;
    };

    std::vector<Input> inputs;
    for (const auto& state : states) {
        auto* driver_pin = network->dbToSta(state.driver);
        auto tree = resizer->makeBufferedNetSteiner(driver_pin, scene);
        if (!tree) {
            continue;
        }
        ++report.nets_collected;
        auto* port = network->libertyPort(driver_pin);
        if (!port) {
            continue;
        }
        const auto original = unchangedVg(tree, resizer, scene);
        const double resistance = port->driveResistance();
        const double intrinsic = static_cast<double>(port->intrinsicDelay(sta));
        Input input;
        input.state = &state;
        input.net = state.net;
        input.tree = tree;
        input.resistance = resistance;
        input.unchanged_cap = original.first;
        input.unchanged_slack = original.second;
        input.unchanged_score = original.second - resistance * original.first;

        auto* driver_inst = state.driver->getInst();
        VgDriverOption orig_drv;
        orig_drv.master = driver_inst->getMaster();
        orig_drv.resistance = resistance;
        orig_drv.intrinsic = std::isfinite(intrinsic) ? intrinsic : 0.0;
        orig_drv.is_original = true;
        if (analysis.has_value()) {
            orig_drv.model = analysis->driverModel(state);
        }
        input.drivers.push_back(orig_drv);

        if (options.common.actions.resize && analysis.has_value() &&
            cell_candidates.has_value()) {
            const char* port_name = state.driver->getMTerm()->getConstName();
            const double c_p0 = vgDriverInputCap(driver_inst, orig_drv.model.cell);
            const double area_p0_um2 = orig_drv.model.area / dbu_sq;
            const int orig_vt_rank = analysis->vtRank(orig_drv.model.cell);
            for (const auto* cand :
                 cell_candidates->jointResize(state, /*allow_downsize=*/false,
                                              /*check_load=*/false)) {
                if (analysis->hasVtGroups() &&
                    analysis->vtRank(cand->cell) < orig_vt_rank) {
                    continue;
                }
                detail::CellModel eval_model = *cand;
                eval_model.input = nullptr;
                auto* out_port = cand->cell->findLibertyPort(port_name);
                if (out_port) {
                    eval_model.output = out_port;
                } else {
                    out_port = eval_model.output;
                }
                if (!out_port) {
                    continue;
                }
                const double r_p = out_port->driveResistance();
                const double t0_p = static_cast<double>(out_port->intrinsicDelay(sta));
                if (!std::isfinite(r_p)) {
                    continue;
                }
                float cap_lim = detail::kInf;
                bool cap_exists = false;
                out_port->capacitanceLimit(sta::MinMax::max(), cap_lim, cap_exists);
                if (!cap_exists) {
                    cand->cell->libertyLibrary()->defaultMaxCapacitance(cap_lim,
                                                                        cap_exists);
                }
                if (!cap_exists) {
                    cap_lim = detail::kInf;
                }
                const double c_p = vgDriverInputCap(driver_inst, cand->cell);
                const double area_p_um2 = cand->area / dbu_sq;
                const double penalty = std::max(
                    0.0, dap_table.penaltyDelta(c_p, c_p0, area_p_um2, area_p0_um2,
                                                kVgDapAreaWeightPsPerUm2));
                VgDriverOption opt;
                opt.master = cand->master;
                opt.model = eval_model;
                opt.resistance = r_p;
                opt.intrinsic = std::isfinite(t0_p) ? t0_p : 0.0;
                opt.max_cap = cap_lim * (1.0 - options.common.margin);
                opt.dap_penalty = penalty;
                opt.is_original = false;
                input.drivers.push_back(std::move(opt));
            }
            // Baseline score uses the same driver delay model as resized options.
            input.unchanged_score =
                input.unchanged_slack -
                eval_driver_delay(input, input.drivers.front(), input.unchanged_cap);
        }
        inputs.push_back(std::move(input));
    }

    // Evaluate root frontier point (cap, slack) across original + equivalent
    // (Drive, VT) driver candidates with DAP penalty.
    const auto evaluate_root =
        [&](const Input& input, double cap, double slack, bool is_unchanged,
            std::optional<CellReplacement>& best_repl) -> double {
        double best_score =
            options.common.actions.resize
                ? (slack - eval_driver_delay(input, input.drivers.front(), cap))
                : (slack - input.resistance * cap);
        best_repl.reset();
        if (!options.common.actions.resize || input.drivers.size() <= 1) {
            return best_score;
        }
        auto* driver_inst = input.state->driver->getInst();
        for (size_t d = 1; d < input.drivers.size(); ++d) {
            const auto& drv = input.drivers[d];
            if (is_unchanged && options.require_drv_non_regression &&
                cap > drv.max_cap) {
                continue;
            }
            const double delay = eval_driver_delay(input, drv, cap);
            if (!std::isfinite(delay)) {
                continue;
            }
            const double score = slack - delay - drv.dap_penalty;
            if (score > best_score + 1e-15) {
                best_score = score;
                best_repl = CellReplacement{driver_inst, drv.master};
            }
        }
        return best_score;
    };

    std::vector<VgSolution> best(inputs.size());
    bool used_cuda = false;
    if (options.backend == ecc::VgBackend::Cuda) {
        try {
            VgForest forest;
            collectCudaBuffers(forest, resizer, scene, options, constraints);
            for (const auto& input : inputs) {
                forest.roots.push_back(flattenVg(input.tree, forest, resizer, scene));
                forest.resistance.push_back(input.resistance);
            }
            const auto result = vgCudaSolve(
                forest.nodes, forest.buffers, forest.roots, forest.resistance,
                size_t(options.cuda_max_memory_mb) * 1024 * 1024);
            for (size_t i = 0; i < inputs.size(); ++i) {
                int selected = -1;
                std::optional<CellReplacement> selected_repl;
                double best_score =
                    options.scope == ecc::VgScope::Setup
                        ? inputs[i].unchanged_score
                        : -std::numeric_limits<double>::infinity();
                if (options.scope == ecc::VgScope::Setup &&
                    options.common.actions.resize) {
                    std::optional<CellReplacement> unbuf_repl;
                    const double unbuf_score = evaluate_root(
                        inputs[i], inputs[i].unchanged_cap,
                        inputs[i].unchanged_slack, true, unbuf_repl);
                    if (unbuf_repl.has_value() && unbuf_score > best_score) {
                        best_score = unbuf_score;
                        selected_repl = unbuf_repl;
                    }
                }
                const auto& frontier = result.frontiers[forest.roots[i]];
                if (!options.common.actions.resize &&
                    options.scope != ecc::VgScope::Setup) {
                    selected = result.selected[i];
                    if (selected >= 0) {
                        const auto& c = frontier[selected];
                        best_score = c.slack - inputs[i].resistance * c.cap;
                    }
                } else {
                    for (size_t j = 0; j < frontier.size(); ++j) {
                        const auto& c = frontier[j];
                        if (!c.buffers) {
                            continue;
                        }
                        std::optional<CellReplacement> repl;
                        const double score =
                            evaluate_root(inputs[i], c.cap, c.slack, false, repl);
                        if (score > best_score) {
                            best_score = score;
                            selected = int(j);
                            selected_repl = std::move(repl);
                        }
                    }
                }
                if (selected < 0 && !selected_repl.has_value()) {
                    continue;
                }
                best[i].net = inputs[i].net;
                best[i].score = best_score;
                best[i].driver_replacement = std::move(selected_repl);
                if (selected >= 0) {
                    best[i].tree = tracebackVg(forest.roots[i], selected, forest,
                                               result, resizer, scene);
                }
            }
            used_cuda = true;
            report.backend_used = "cuda";
        } catch (const std::exception& error) {
            report.cuda_fallback = error.what();
            best.assign(inputs.size(), VgSolution{});
        }
    }
    if (!used_cuda) {
        report.backend_used = "cpu";
        for (size_t i = 0; i < inputs.size(); ++i) {
            auto candidates = runVg(inputs[i].tree, resizer, scene, sta::MinMax::max(),
                                    options, constraints);
            best[i].net = inputs[i].net;
            if (options.scope == ecc::VgScope::Setup) {
                best[i].score = inputs[i].unchanged_score;
                if (options.common.actions.resize) {
                    std::optional<CellReplacement> unbuf_repl;
                    const double unbuf_score = evaluate_root(
                        inputs[i], inputs[i].unchanged_cap,
                        inputs[i].unchanged_slack, true, unbuf_repl);
                    if (unbuf_repl.has_value() && unbuf_score > best[i].score) {
                        best[i].score = unbuf_score;
                        best[i].driver_replacement = std::move(unbuf_repl);
                    }
                }
            }
            for (auto& candidate : candidates) {
                if (candidate.tree->bufferCount() == 0) {
                    continue;
                }
                std::optional<CellReplacement> repl;
                const double score = evaluate_root(inputs[i], candidate.cap,
                                                   candidate.slack, false, repl);
                if (score > best[i].score) {
                    best[i].score = score;
                    best[i].tree = std::move(candidate.tree);
                    best[i].driver_replacement = std::move(repl);
                }
            }
        }
    }
    for (auto& solution : best) {
        if ((solution.tree && solution.tree->bufferCount()) ||
            solution.driver_replacement.has_value()) {
            solutions.push_back(std::move(solution));
        }
    }
    return solutions;
}

// Decode solver topology without touching OpenDB. A returned bundle denotes
// direct terminals and already-decoded child buffers still on the source net.
BufferTreeNode decodeVgNode(const rsz::BufferedNetPtr& node, BufferTreePlan& plan,
                            sta::dbNetwork* network) {
    if (!node) {
        throw std::runtime_error("VG returned a null tree node");
    }
    switch (node->type()) {
    case rsz::BufferedNetType::load: {
        auto* object = network->staToDb(node->loadPin());
        if (!object) {
            throw std::runtime_error("VG tree load has no OpenDB terminal");
        }
        return {.loads = {object}};
    }
    case rsz::BufferedNetType::wire:
    case rsz::BufferedNetType::via:
        return decodeVgNode(node->ref(), plan, network);
    case rsz::BufferedNetType::junction: {
        auto left = decodeVgNode(node->ref(), plan, network);
        auto right = decodeVgNode(node->ref2(), plan, network);
        left.loads.insert(left.loads.end(), right.loads.begin(), right.loads.end());
        left.children.insert(left.children.end(), right.children.begin(),
                             right.children.end());
        return left;
    }
    case rsz::BufferedNetType::buffer: {
        auto buffer = decodeVgNode(node->ref(), plan, network);
        buffer.master = network->staToDb(node->bufferCell());
        buffer.location = {node->location().x(), node->location().y()};
        plan.nodes.push_back(std::move(buffer));
        return {.children = {plan.nodes.size() - 1}};
    }
    }
    throw std::runtime_error("VG returned an unsupported node");
}

} // namespace vg_detail

VgSolutions VanGinneken::solve(odb::dbBlock* block, sta::dbSta* sta,
                               std::span<const detail::NetState> states,
                               rsz::Resizer* resizer, const VgOptions& options,
                               const DesignConstraints& constraints) {
    using namespace vg_detail;
    options.validate();
    if (!block || !sta || sta->getDbNetwork()->block() != block ||
        sta->scenes().size() != 1 || (resizer && resizer->sta() != sta)) {
        throw std::invalid_argument("VG solve requires one live OpenDB/STA scene");
    }
    if (options.scope == VgScope::Setup && !resizer) {
        throw std::invalid_argument("VG setup scope requires the Steiner-tree solver");
    }
    std::unordered_set<odb::dbNet*> seen;
    for (const auto& state : states) {
        if (!state.net || state.net->getBlock() != block || !state.driver ||
            state.driver->getNet() != state.net || !seen.insert(state.net).second) {
            throw std::invalid_argument(
                "VG solve requires unique current net snapshots");
        }
    }
    VgSolutions result;
    if (states.empty()) {
        return result;
    }
    if (resizer) {
        auto solutions = collectVgSolutions(block, states, resizer, sta, options,
                                            result, constraints);
        for (const auto& solution : solutions) {
            BufferTreePlan plan;
            plan.net = solution.net;
            if (solution.tree && solution.tree->bufferCount()) {
                decodeVgNode(solution.tree, plan, sta->getDbNetwork());
            }
            plan.driver_replacement = solution.driver_replacement;
            result.plans.push_back(std::move(plan));
        }
    } else {
        detail::DesignAnalysis analysis(block, sta, options.common, constraints);
        for (auto& candidate :
             collectPlans(analysis, states, options, result.nets_collected)) {
            BufferTreePlan plan;
            plan.net = candidate.net;
            plan.nodes.push_back(
                {candidate.master, candidate.location, std::move(candidate.loads), {}});
            result.plans.push_back(std::move(plan));
        }
    }
    return result;
}

namespace {

struct DpTreeNode {
    enum class Kind : uint8_t { Load, Wire, Junction };
    Kind kind = Kind::Load;
    int x = 0;
    int y = 0;
    int load_idx = -1; // valid when Kind::Load
    int left = -1;     // child for Wire, left child for Junction
    int right = -1;    // right child for Junction
    int wire_len_dbu = 0;
    bool near_root = false;
};

struct DpState {
    double cap = 0.0;
    double req = -std::numeric_limits<double>::infinity();
    double req_r = -std::numeric_limits<double>::infinity();
    double req_f = -std::numeric_limits<double>::infinity();
    double sh_req_r = -std::numeric_limits<double>::infinity();
    double sh_req_f = -std::numeric_limits<double>::infinity();
    double area = 0.0;
    double stage_weight = 0.0; // BUF counts as 1.0 stage, INV as 0.5 stage
    uint16_t buf_count = 0;
    uint16_t direct_loads = 0;
    uint8_t depth = 0;
    uint8_t polarity = 0; // 0 = non-inverted (+), 1 = inverted (-)
    bool just_buffered = false;
    int tree_node = -1;
    int repeater_idx = -1; // >=0 when a repeater is inserted at tree_node
    int left_state = -1;   // index into child's dp_pool_
    int right_state = -1;  // index into right child's dp_pool_ (for Junction)
};

int buildSpatialFallbackTree(const std::vector<DualPolarityLoad>& loads,
                             std::vector<int>& idxs, int parent_x, int parent_y,
                             std::vector<DpTreeNode>& nodes) {
    if (idxs.empty()) {
        return -1;
    }
    if (idxs.size() == 1) {
        const auto& ld = loads[idxs[0]];
        const int lnode = static_cast<int>(nodes.size());
        nodes.push_back(DpTreeNode{DpTreeNode::Kind::Load, ld.x, ld.y, idxs[0],
                                   -1, -1, 0, false});
        const int dist = std::abs(ld.x - parent_x) + std::abs(ld.y - parent_y);
        if (dist == 0) {
            return lnode;
        }
        const int wnode = static_cast<int>(nodes.size());
        nodes.push_back(DpTreeNode{DpTreeNode::Kind::Wire, parent_x, parent_y,
                                   -1, lnode, -1, dist, false});
        return wnode;
    }

    int min_x = std::numeric_limits<int>::max();
    int max_x = std::numeric_limits<int>::min();
    int min_y = std::numeric_limits<int>::max();
    int max_y = std::numeric_limits<int>::min();
    long long sx = 0, sy = 0;
    for (int id : idxs) {
        min_x = std::min(min_x, loads[id].x);
        max_x = std::max(max_x, loads[id].x);
        min_y = std::min(min_y, loads[id].y);
        max_y = std::max(max_y, loads[id].y);
        sx += loads[id].x;
        sy += loads[id].y;
    }
    // Steiner junction placed at median/clamped projection toward parent.
    const int jx = std::clamp(parent_x, min_x, max_x);
    const int jy = std::clamp(parent_y, min_y, max_y);

    const bool split_x = (max_x - min_x) >= (max_y - min_y);
    std::sort(idxs.begin(), idxs.end(), [&](int a, int b) {
        return split_x ? (loads[a].x != loads[b].x ? loads[a].x < loads[b].x
                                                   : loads[a].y < loads[b].y)
                       : (loads[a].y != loads[b].y ? loads[a].y < loads[b].y
                                                   : loads[a].x < loads[b].x);
    });
    const size_t mid = idxs.size() / 2;
    std::vector<int> left_ids(idxs.begin(), idxs.begin() + mid);
    std::vector<int> right_ids(idxs.begin() + mid, idxs.end());

    const int lchild =
        buildSpatialFallbackTree(loads, left_ids, jx, jy, nodes);
    const int rchild =
        buildSpatialFallbackTree(loads, right_ids, jx, jy, nodes);
    const int jnode = static_cast<int>(nodes.size());
    nodes.push_back(DpTreeNode{DpTreeNode::Kind::Junction, jx, jy, -1, lchild,
                               rchild, 0, false});
    const int dist = std::abs(jx - parent_x) + std::abs(jy - parent_y);
    if (dist == 0) {
        return jnode;
    }
    const int wnode = static_cast<int>(nodes.size());
    nodes.push_back(DpTreeNode{DpTreeNode::Kind::Wire, parent_x, parent_y, -1,
                               jnode, -1, dist, false});
    return wnode;
}

double loadMinReq(const DualPolarityLoad& ld) {
    const double r = std::isfinite(ld.required_rise)
                         ? double(ld.required_rise)
                         : double(ld.required_slack);
    const double f = std::isfinite(ld.required_fall)
                         ? double(ld.required_fall)
                         : double(ld.required_slack);
    return std::min(r, f);
}

struct ChildFoldItem {
    int node_idx = -1;
    double min_req = std::numeric_limits<double>::infinity();
    int8_t pol_hint = -1; // 0 = +, 1 = -, -1 = mixed
};

// Stratify multi-degree children into non-critical (min_req > global_min_req +
// nc_slack_margin) and critical groups. Each group is folded as a polarity-grouped
// balanced binary tree (preventing deep serial caterpillars), with the entire
// non-critical subtree joined below the critical subtree and the single most
// critical child merged last at the top so a single isolation repeater can
// shield all non-critical loads from the critical path.
ChildFoldItem foldChildrenBySlack(std::vector<ChildFoldItem>& children, int x,
                                  int y, double global_min_req,
                                  double nc_slack_margin,
                                  std::vector<DpTreeNode>& nodes) {
    if (children.empty()) {
        return {};
    }
    if (children.size() == 1) {
        return children[0];
    }

    auto makeJunction = [&](const ChildFoldItem& a,
                            const ChildFoldItem& b) -> ChildFoldItem {
        const int jnode = static_cast<int>(nodes.size());
        nodes.push_back(DpTreeNode{DpTreeNode::Kind::Junction, x, y, -1,
                                   a.node_idx, b.node_idx, 0, false});
        return {jnode, std::min(a.min_req, b.min_req),
                (a.pol_hint == b.pol_hint) ? a.pol_hint : int8_t(-1)};
    };

    auto buildBalanced = [&](auto& self, const std::vector<ChildFoldItem>& arr,
                             size_t begin, size_t end) -> ChildFoldItem {
        const size_t n = end - begin;
        if (n == 1) {
            return arr[begin];
        }
        const size_t mid = begin + n / 2;
        const ChildFoldItem l = self(self, arr, begin, mid);
        const ChildFoldItem r = self(self, arr, mid, end);
        return makeJunction(l, r);
    };

    std::vector<ChildFoldItem> nc_items;
    std::vector<ChildFoldItem> crit_items;
    for (const auto& c : children) {
        if (c.min_req > global_min_req + nc_slack_margin) {
            nc_items.push_back(c);
        } else {
            crit_items.push_back(c);
        }
    }

    auto polSlackOrder = [](const ChildFoldItem& a, const ChildFoldItem& b) {
        if (a.pol_hint != b.pol_hint) {
            return a.pol_hint < b.pol_hint;
        }
        if (a.min_req != b.min_req) {
            return a.min_req > b.min_req;
        }
        return a.node_idx < b.node_idx;
    };

    std::optional<ChildFoldItem> acc;
    if (!nc_items.empty()) {
        std::sort(nc_items.begin(), nc_items.end(), polSlackOrder);
        acc = buildBalanced(buildBalanced, nc_items, 0, nc_items.size());
    }

    if (!crit_items.empty()) {
        std::sort(crit_items.begin(), crit_items.end(),
                  [](const ChildFoldItem& a, const ChildFoldItem& b) {
                      if (a.min_req != b.min_req) {
                          return a.min_req > b.min_req; // most critical LAST
                      }
                      return a.node_idx < b.node_idx;
                  });
        if (crit_items.size() <= 3u) {
            for (const auto& c : crit_items) {
                acc = acc ? makeJunction(*acc, c) : c;
            }
        } else {
            const ChildFoldItem top_crit = crit_items.back();
            crit_items.pop_back();
            std::sort(crit_items.begin(), crit_items.end(), polSlackOrder);
            const ChildFoldItem mid_crit =
                buildBalanced(buildBalanced, crit_items, 0, crit_items.size());
            acc = acc ? makeJunction(*acc, mid_crit) : mid_crit;
            acc = makeJunction(*acc, top_crit);
        }
    }
    return *acc;
}

int buildFluteBinaryTreeSubset(const DualPolarityVgInput& input,
                               const std::vector<int>& subset,
                               double global_min_req, double nc_slack_margin,
                               est::EstimateParasitics* estimator,
                               std::vector<DpTreeNode>& nodes) {
    if (subset.empty()) {
        return -1;
    }
    if (subset.size() == 1) {
        const int li = subset[0];
        const auto& ld = input.loads[li];
        const int lnode = static_cast<int>(nodes.size());
        nodes.push_back(DpTreeNode{DpTreeNode::Kind::Load, ld.x, ld.y, li, -1,
                                   -1, 0, false});
        const int dist =
            std::abs(ld.x - input.root_x) + std::abs(ld.y - input.root_y);
        if (dist == 0) {
            return lnode;
        }
        const int wnode = static_cast<int>(nodes.size());
        nodes.push_back(DpTreeNode{DpTreeNode::Kind::Wire, input.root_x,
                                   input.root_y, -1, lnode, -1, dist, true});
        return wnode;
    }
    if (!estimator) {
        std::vector<int> idxs = subset;
        return buildSpatialFallbackTree(input.loads, idxs, input.root_x,
                                        input.root_y, nodes);
    }

    std::vector<odb::Point> sink_pts;
    sink_pts.reserve(subset.size());
    for (int li : subset) {
        sink_pts.emplace_back(input.loads[li].x, input.loads[li].y);
    }
    std::unique_ptr<est::SteinerTree> st(estimator->makeSteinerTree(
        odb::Point(input.root_x, input.root_y), sink_pts));
    if (!st || st->branchCount() <= 0) {
        std::vector<int> idxs = subset;
        return buildSpatialFallbackTree(input.loads, idxs, input.root_x,
                                        input.root_y, nodes);
    }

    const int bcount = st->branchCount();
    int max_pt = -1;
    std::vector<std::vector<std::pair<int, int>>> adj;
    std::vector<odb::Point> pt_loc;
    for (int i = 0; i < bcount; ++i) {
        odb::Point p1, p2;
        int s1 = -1, s2 = -1, wl = 0;
        st->branch(i, p1, s1, p2, s2, wl);
        if (s1 < 0 || s2 < 0) {
            continue;
        }
        max_pt = std::max(max_pt, std::max(s1, s2));
        if (static_cast<int>(adj.size()) <= max_pt) {
            adj.resize(max_pt + 1);
            pt_loc.resize(max_pt + 1);
        }
        pt_loc[s1] = p1;
        pt_loc[s2] = p2;
        if (s1 != s2) {
            adj[s1].emplace_back(s2, wl);
            adj[s2].emplace_back(s1, wl);
        }
    }
    if (max_pt < 0) {
        std::vector<int> idxs = subset;
        return buildSpatialFallbackTree(input.loads, idxs, input.root_x,
                                        input.root_y, nodes);
    }

    // Locate root Steiner point closest to (root_x, root_y).
    int root_sp = 0;
    long long best_root_dist = std::numeric_limits<long long>::max();
    for (int p = 0; p <= max_pt; ++p) {
        const long long d =
            std::llabs(long(pt_loc[p].x()) - long(input.root_x)) +
            std::llabs(long(pt_loc[p].y()) - long(input.root_y));
        if (d < best_root_dist) {
            best_root_dist = d;
            root_sp = p;
        }
    }

    // Assign every subset load to the nearest Steiner point.
    std::vector<std::vector<int>> sp_loads(max_pt + 1);
    for (int li : subset) {
        int best_sp = root_sp;
        long long best_d = std::numeric_limits<long long>::max();
        for (int p = 0; p <= max_pt; ++p) {
            const long long d =
                std::llabs(long(pt_loc[p].x()) - long(input.loads[li].x)) +
                std::llabs(long(pt_loc[p].y()) - long(input.loads[li].y));
            if (d < best_d) {
                best_d = d;
                best_sp = p;
                if (d == 0) {
                    break;
                }
            }
        }
        sp_loads[best_sp].push_back(li);
    }

    // DFS from root_sp to build a slack-ordered binary DP tree.
    std::vector<bool> visited(max_pt + 1, false);
    auto dfs = [&](auto& self, int u) -> ChildFoldItem {
        visited[u] = true;
        std::vector<ChildFoldItem> children;
        for (int li : sp_loads[u]) {
            const int lnode = static_cast<int>(nodes.size());
            nodes.push_back(DpTreeNode{DpTreeNode::Kind::Load, input.loads[li].x,
                                       input.loads[li].y, li, -1, -1, 0, false});
            children.push_back(
                {lnode, loadMinReq(input.loads[li]),
                 input.loads[li].inverted ? int8_t(1) : int8_t(0)});
        }
        for (const auto& [v, wl] : adj[u]) {
            if (visited[v]) {
                continue;
            }
            const ChildFoldItem sub = self(self, v);
            if (sub.node_idx < 0) {
                continue;
            }
            if (wl > 0) {
                const int wnode = static_cast<int>(nodes.size());
                nodes.push_back(DpTreeNode{DpTreeNode::Kind::Wire, pt_loc[u].x(),
                                           pt_loc[u].y(), -1, sub.node_idx, -1,
                                           wl, false});
                children.push_back({wnode, sub.min_req, sub.pol_hint});
            } else {
                children.push_back(sub);
            }
        }
        return foldChildrenBySlack(children, pt_loc[u].x(), pt_loc[u].y(),
                                   global_min_req, nc_slack_margin, nodes);
    };

    int root_idx = dfs(dfs, root_sp).node_idx;
    if (root_idx < 0) {
        std::vector<int> idxs = subset;
        return buildSpatialFallbackTree(input.loads, idxs, input.root_x,
                                        input.root_y, nodes);
    }
    if (best_root_dist > 0) {
        const int wnode = static_cast<int>(nodes.size());
        nodes.push_back(DpTreeNode{DpTreeNode::Kind::Wire, input.root_x,
                                   input.root_y, -1, root_idx, -1,
                                   static_cast<int>(best_root_dist), true});
        root_idx = wnode;
    }
    return root_idx;
}

// Timing-driven adaptive Prim-Dijkstra Steiner tree (Topology S2):
// critical loads use high alpha (~0.85) to route directly from root without
// detours, while slack-rich loads use low alpha (~0.20) to minimize wirelength.
int buildPrimDijkstraTree(const DualPolarityVgInput& input,
                          double global_min_req, double req_span,
                          double ref_fo4_delay,
                          std::vector<DpTreeNode>& nodes) {
    const int n = static_cast<int>(input.loads.size());
    if (n <= 0) {
        return -1;
    }
    const int total = n + 1; // 0 = root, 1..n = loads 0..n-1
    std::vector<int> px(total), py(total);
    std::vector<double> alpha(total, 0.20);
    std::vector<double> req(total, global_min_req);
    px[0] = input.root_x;
    py[0] = input.root_y;
    const double denom = std::max(req_span, 2.50 * ref_fo4_delay);
    const double nc_mix_margin = 1.00 * ref_fo4_delay;
    const double nc_fold_margin = 0.67 * ref_fo4_delay;
    for (int i = 0; i < n; ++i) {
        px[i + 1] = input.loads[i].x;
        py[i + 1] = input.loads[i].y;
        req[i + 1] = loadMinReq(input.loads[i]);
        const double urgency =
            std::clamp(1.0 - (req[i + 1] - global_min_req) / denom, 0.0, 1.0);
        alpha[i + 1] = 0.20 + 0.65 * urgency;
    }

    auto manhattan = [&](int a, int b) -> long long {
        return std::llabs(long(px[a]) - long(px[b])) +
               std::llabs(long(py[a]) - long(py[b]));
    };

    std::vector<bool> in_tree(total, false);
    std::vector<long long> root_dist(total, 0);
    std::vector<int> parent(total, -1);
    std::vector<std::vector<int>> tree_children(total);
    in_tree[0] = true;

    for (int step = 0; step < n; ++step) {
        int best_u = -1;
        int best_v = -1;
        double best_cost = std::numeric_limits<double>::infinity();
        for (int v = 1; v < total; ++v) {
            if (in_tree[v]) {
                continue;
            }
            for (int u = 0; u < total; ++u) {
                if (!in_tree[u]) {
                    continue;
                }
                const long long d_uv = manhattan(u, v);
                double cost =
                    alpha[v] * double(root_dist[u]) + double(d_uv);
                // Discourage attaching a critical sink downstream of a
                // much less critical sink (prevents mixing heavy non-critical
                // loads onto the critical trunk).
                if (u != 0 && req[u] > req[v] + nc_mix_margin) {
                    cost += 0.45 * double(root_dist[u] + d_uv);
                }
                if (cost < best_cost) {
                    best_cost = cost;
                    best_u = u;
                    best_v = v;
                }
            }
        }
        if (best_v < 0) {
            break;
        }
        in_tree[best_v] = true;
        parent[best_v] = best_u;
        root_dist[best_v] = root_dist[best_u] + manhattan(best_u, best_v);
        tree_children[best_u].push_back(best_v);
    }

    auto dfs = [&](auto& self, int u) -> ChildFoldItem {
        std::vector<ChildFoldItem> children;
        if (u >= 1) {
            const int li = u - 1;
            const int lnode = static_cast<int>(nodes.size());
            nodes.push_back(DpTreeNode{DpTreeNode::Kind::Load, input.loads[li].x,
                                       input.loads[li].y, li, -1, -1, 0, false});
            children.push_back(
                {lnode, req[u],
                 input.loads[li].inverted ? int8_t(1) : int8_t(0)});
        }
        for (int v : tree_children[u]) {
            const ChildFoldItem sub = self(self, v);
            if (sub.node_idx < 0) {
                continue;
            }
            const int wl = static_cast<int>(
                std::min<long long>(std::numeric_limits<int>::max(),
                                    manhattan(u, v)));
            if (wl > 0) {
                const int wnode = static_cast<int>(nodes.size());
                nodes.push_back(DpTreeNode{DpTreeNode::Kind::Wire, px[u], py[u],
                                           -1, sub.node_idx, -1, wl, u == 0});
                children.push_back({wnode, sub.min_req, sub.pol_hint});
            } else {
                children.push_back(sub);
            }
        }
        return foldChildrenBySlack(children, px[u], py[u], global_min_req,
                                   nc_fold_margin, nodes);
    };

    return dfs(dfs, 0).node_idx;
}

// Critical / non-critical root-split tree (Topology S3): builds dedicated
// FLUTE Steiner subtrees for critical and non-critical loads rooted at the
// driver so DP can isolate the entire non-critical subtree at the root with a
// single buffer while leaving the critical subtree minimal and unobstructed.
int buildCritSplitRootTree(const DualPolarityVgInput& input,
                           double global_min_req, double req_span,
                           double ref_fo4_delay,
                           est::EstimateParasitics* estimator,
                           std::vector<DpTreeNode>& nodes) {
    const double nc_fold_margin = 0.67 * ref_fo4_delay;
    if (req_span <= nc_fold_margin || input.loads.size() < 3) {
        return -1;
    }
    const double crit_thresh =
        global_min_req + std::min(1.25 * ref_fo4_delay, 0.45 * req_span);
    std::vector<int> crit_ids;
    std::vector<int> nc_ids;
    for (int i = 0; i < static_cast<int>(input.loads.size()); ++i) {
        if (loadMinReq(input.loads[i]) <= crit_thresh) {
            crit_ids.push_back(i);
        } else {
            nc_ids.push_back(i);
        }
    }
    if (crit_ids.empty() || nc_ids.empty()) {
        return -1;
    }
    const int nc_root = buildFluteBinaryTreeSubset(
        input, nc_ids, global_min_req, nc_fold_margin, estimator, nodes);
    const int crit_root = buildFluteBinaryTreeSubset(
        input, crit_ids, global_min_req, nc_fold_margin, estimator, nodes);
    if (nc_root < 0 || crit_root < 0) {
        return -1;
    }
    const int jnode = static_cast<int>(nodes.size());
    nodes.push_back(DpTreeNode{DpTreeNode::Kind::Junction, input.root_x,
                               input.root_y, -1, nc_root, crit_root, 0, true});
    return jnode;
}

// Subdivide long wire segments into intermediate candidate repeater locations
// (including near-driver fractional taps 0.15, 0.35, 0.65 on root-adjacent
// long edges).
int subdivideWires(int idx, bool is_root_adjacent, int max_step_dbu,
                   int min_step_dbu, std::vector<DpTreeNode>& nodes) {
    if (idx < 0) {
        return -1;
    }
    const auto kind = nodes[idx].kind;
    if (kind == DpTreeNode::Kind::Load) {
        return idx;
    }
    if (kind == DpTreeNode::Kind::Junction) {
        const int l = subdivideWires(nodes[idx].left, is_root_adjacent,
                                     max_step_dbu, min_step_dbu, nodes);
        const int r = subdivideWires(nodes[idx].right, is_root_adjacent,
                                     max_step_dbu, min_step_dbu, nodes);
        nodes[idx].left = l;
        nodes[idx].right = r;
        return idx;
    }
    // Wire node: first recurse into child.
    const int child_idx =
        subdivideWires(nodes[idx].left, false, max_step_dbu, min_step_dbu, nodes);
    nodes[idx].left = child_idx;

    const int ux = nodes[idx].x;
    const int uy = nodes[idx].y;
    const int vx = nodes[child_idx].x;
    const int vy = nodes[child_idx].y;
    const int total_len = nodes[idx].wire_len_dbu;
    const int eff_step = std::max(std::max(1, min_step_dbu), max_step_dbu);

    std::vector<double> fracs; // strictly inside (0, 1), ordered child -> parent
    if (is_root_adjacent && total_len > eff_step / 2) {
        fracs = {0.65, 0.35, 0.15};
    } else if (total_len > eff_step) {
        const int segs = std::min(6, (total_len + eff_step - 1) / eff_step);
        for (int s = segs - 1; s >= 1; --s) {
            fracs.push_back(double(s) / double(segs));
        }
    }
    if (fracs.empty()) {
        return idx;
    }

    // Build chain from child_idx upward to (ux, uy).
    int cur_child = child_idx;
    int prev_x = vx;
    int prev_y = vy;
    double prev_frac = 1.0;
    for (double f : fracs) {
        const int px = static_cast<int>(std::llround(ux + f * (vx - ux)));
        const int py = static_cast<int>(std::llround(uy + f * (vy - uy)));
        const int seg_len = std::max(
            1, static_cast<int>(std::llround(total_len * (prev_frac - f))));
        const int wnode = static_cast<int>(nodes.size());
        nodes.push_back(DpTreeNode{DpTreeNode::Kind::Wire, px, py, -1,
                                   cur_child, -1, seg_len, false});
        cur_child = wnode;
        prev_x = px;
        prev_y = py;
        prev_frac = f;
    }
    (void)prev_x;
    (void)prev_y;
    nodes[idx].left = cur_child;
    nodes[idx].wire_len_dbu =
        std::max(1, static_cast<int>(std::llround(total_len * prev_frac)));
    return idx;
}

void pruneDualPolarityFrontier(std::vector<int>& frontier,
                               const std::vector<DpState>& pool,
                               unsigned max_frontier,
                               double stage_cost_sec,
                               double ref_fo4_delay,
                               double noncrit_req_ceil) {
    if (frontier.size() <= 1) {
        return;
    }
    auto cappedVal = [noncrit_req_ceil](double v) {
        return std::min(v, noncrit_req_ceil);
    };
    auto cappedReq = [noncrit_req_ceil](const DpState& s) {
        return std::min(s.req, noncrit_req_ceil);
    };
    std::sort(frontier.begin(), frontier.end(), [&](int a, int b) {
        const auto& sa = pool[a];
        const auto& sb = pool[b];
        if (sa.cap != sb.cap) {
            return sa.cap < sb.cap;
        }
        const double ra = cappedReq(sa);
        const double rb = cappedReq(sb);
        if (ra != rb) {
            return ra > rb;
        }
        const double rsum_a = cappedVal(sa.req_r) + cappedVal(sa.req_f);
        const double rsum_b = cappedVal(sb.req_r) + cappedVal(sb.req_f);
        if (rsum_a != rsum_b) {
            return rsum_a > rsum_b;
        }
        if (sa.stage_weight != sb.stage_weight) {
            return sa.stage_weight < sb.stage_weight;
        }
        if (sa.direct_loads != sb.direct_loads) {
            return sa.direct_loads < sb.direct_loads;
        }
        return sa.buf_count < sb.buf_count;
    });

    // True 2D (req_r, req_f) Pareto dominance in ascending cap order:
    // State `s` is pruned ONLY if an already-kept smaller-or-equal-cap state `k`
    // dominates BOTH `req_r` AND `req_f` simultaneously (as well as fanout load
    // count and stage budget). Preserves asymmetric R/F states that become
    // globally optimal after an upstream inverter swap or asymmetric root driver!
    std::vector<int> kept;
    kept.reserve(frontier.size());
    double best_req = -std::numeric_limits<double>::infinity();
    const double base_stage_band =
        std::max(0.033 * ref_fo4_delay, 2.5 * std::max(0.0, stage_cost_sec));
    for (int id : frontier) {
        const auto& s = pool[id];
        const double sr = cappedVal(s.req_r);
        const double sf = cappedVal(s.req_f);
        const double cr = cappedReq(s);
        const double depth_decay =
            TechDesignScale::depthBandFactor(s.depth) * 0.10;
        const double keep_stage_slack_band = base_stage_band * depth_decay;
        const bool stage_competitive = (cr >= best_req - keep_stage_slack_band);

        bool dominated = false;
        for (int kid : kept) {
            const auto& k = pool[kid];
            // Because `frontier` is sorted by ascending cap, k.cap <= s.cap.
            if (cappedVal(k.req_r) + 1e-18 >= sr &&
                cappedVal(k.req_f) + 1e-18 >= sf &&
                k.direct_loads <= s.direct_loads &&
                (!stage_competitive || k.stage_weight <= s.stage_weight + 0.49)) {
                dominated = true;
                break;
            }
        }
        if (!dominated) {
            kept.push_back(id);
            if (cr > best_req) {
                best_req = cr;
            }
        }
    }
    if (kept.size() > max_frontier && max_frontier >= 4) {
        // Preserve key 2D Pareto anchors: min-cap (0), max-cap (back),
        // max-min(req_r,req_f), max-req_r, and max-req_f; uniformly thin middle.
        size_t idx_best_min = 0;
        size_t idx_best_r = 0;
        size_t idx_best_f = 0;
        for (size_t i = 1; i < kept.size(); ++i) {
            const auto& si = pool[kept[i]];
            if (cappedReq(si) > cappedReq(pool[kept[idx_best_min]])) {
                idx_best_min = i;
            }
            if (cappedVal(si.req_r) > cappedVal(pool[kept[idx_best_r]].req_r)) {
                idx_best_r = i;
            }
            if (cappedVal(si.req_f) > cappedVal(pool[kept[idx_best_f]].req_f)) {
                idx_best_f = i;
            }
        }
        std::vector<bool> pick(kept.size(), false);
        pick[0] = true;
        pick[kept.size() - 1] = true;
        pick[idx_best_min] = true;
        pick[idx_best_r] = true;
        pick[idx_best_f] = true;
        unsigned picked_cnt = 0;
        for (bool b : pick) {
            if (b) {
                ++picked_cnt;
            }
        }
        if (picked_cnt < max_frontier) {
            const unsigned rem = max_frontier - picked_cnt;
            const double step = double(kept.size() - 1) / double(rem + 1);
            for (unsigned k = 1; k <= rem; ++k) {
                const size_t pos = std::min<size_t>(
                    kept.size() - 1,
                    static_cast<size_t>(std::llround(k * step)));
                pick[pos] = true;
            }
        }
        std::vector<int> thinned;
        thinned.reserve(max_frontier);
        for (size_t i = 0; i < kept.size(); ++i) {
            if (pick[i]) {
                thinned.push_back(kept[i]);
            }
        }
        kept.swap(thinned);
    }
    frontier.swap(kept);
}

struct DecodedSubtree {
    std::vector<odb::dbObject*> loads;
    std::vector<std::size_t> children;
};

DecodedSubtree decodeDualPolarityState(int state_id,
                                       const std::vector<DpState>& pool,
                                       const std::vector<DpTreeNode>& nodes,
                                       const std::vector<int>& snapped_x,
                                       const std::vector<int>& snapped_y,
                                       const DualPolarityVgInput& input,
                                       BufferTreePlan& plan) {
    const auto& st = pool[state_id];
    const auto& tn = nodes[st.tree_node];
    if (st.repeater_idx >= 0) {
        DecodedSubtree sub = decodeDualPolarityState(
            st.left_state, pool, nodes, snapped_x, snapped_y, input, plan);
        BufferTreeNode btn;
        btn.master = input.repeaters[st.repeater_idx].master;
        const int bx = (st.tree_node >= 0 &&
                        st.tree_node < static_cast<int>(snapped_x.size()))
                           ? snapped_x[st.tree_node]
                           : tn.x;
        const int by = (st.tree_node >= 0 &&
                        st.tree_node < static_cast<int>(snapped_y.size()))
                           ? snapped_y[st.tree_node]
                           : tn.y;
        btn.location = {bx, by};
        btn.loads = std::move(sub.loads);
        btn.children = std::move(sub.children);
        plan.nodes.push_back(std::move(btn));
        return {{}, {plan.nodes.size() - 1}};
    }
    if (tn.kind == DpTreeNode::Kind::Load) {
        return {{input.loads[tn.load_idx].term}, {}};
    }
    if (tn.kind == DpTreeNode::Kind::Wire) {
        return decodeDualPolarityState(st.left_state, pool, nodes, snapped_x,
                                       snapped_y, input, plan);
    }
    auto left = decodeDualPolarityState(st.left_state, pool, nodes, snapped_x,
                                        snapped_y, input, plan);
    auto right = decodeDualPolarityState(st.right_state, pool, nodes, snapped_x,
                                         snapped_y, input, plan);
    left.loads.insert(left.loads.end(), right.loads.begin(), right.loads.end());
    left.children.insert(left.children.end(), right.children.begin(),
                         right.children.end());
    return left;
}

} // namespace

DualPolarityVgResult
VanGinneken::solveDualPolarity(const DualPolarityVgInput& input,
                               est::EstimateParasitics* estimator) {
    DualPolarityVgResult out;
    if (!input.root_net || input.loads.empty() || input.repeaters.empty()) {
        return out;
    }

    const double dbu_to_m =
        1.0 / (std::max(1, input.dbu_per_micron) * 1.0e6);
    const double r_per_m = std::max(0.0, input.wire_res_per_meter);
    const double c_per_m = std::max(0.0, input.wire_cap_per_meter);

    // Derive process physical anchors (d_ref, c_ref, r_ref, row_h, wire_step)
    // from caller-supplied TechDesignScale or directly from input repeaters &
    // wire RC so standalone DP calls remain completely technology-independent.
    auto medianVec = [](std::vector<double>& v) -> double {
        if (v.empty()) {
            return 0.0;
        }
        const size_t mid = v.size() / 2;
        std::nth_element(v.begin(), v.begin() + mid, v.end());
        return v[mid];
    };
    std::vector<double> rep_caps;
    std::vector<double> rep_res;
    std::vector<double> rep_fo4;
    rep_caps.reserve(input.repeaters.size());
    rep_res.reserve(input.repeaters.size());
    rep_fo4.reserve(input.repeaters.size());
    for (const auto& rep : input.repeaters) {
        if (rep.input_cap > 0.0f && std::isfinite(rep.input_cap)) {
            rep_caps.push_back(double(rep.input_cap));
        }
        const double r =
            std::isfinite(rep.drive_res_rise) && std::isfinite(rep.drive_res_fall)
                ? 0.5 * (double(rep.drive_res_rise) + double(rep.drive_res_fall))
                : double(rep.drive_res);
        const double intr =
            std::isfinite(rep.intrinsic_rise) && std::isfinite(rep.intrinsic_fall)
                ? 0.5 * (double(rep.intrinsic_rise) + double(rep.intrinsic_fall))
                : double(rep.intrinsic_delay);
        if (r > 0.0 && std::isfinite(r)) {
            rep_res.push_back(r);
        }
        if (rep.input_cap > 0.0f && r > 0.0 && std::isfinite(intr)) {
            const double d = intr + r * 4.0 * double(rep.input_cap);
            if (d > 0.0 && std::isfinite(d)) {
                rep_fo4.push_back(d);
            }
        }
    }
    double c_ref = (input.ref_input_cap > 0.0f && std::isfinite(input.ref_input_cap))
                       ? double(input.ref_input_cap)
                       : medianVec(rep_caps);
    if (!(c_ref > 0.0)) {
        std::vector<double> ld_caps;
        ld_caps.reserve(input.loads.size());
        for (const auto& ld : input.loads) {
            if (ld.capacitance > 0.0f && std::isfinite(ld.capacitance)) {
                ld_caps.push_back(double(ld.capacitance));
            }
        }
        c_ref = medianVec(ld_caps);
    }
    double r_ref = medianVec(rep_res);
    if (!(r_ref > 0.0) && input.driver_res > 0.0f && std::isfinite(input.driver_res)) {
        r_ref = double(input.driver_res);
    }
    double d_ref = (input.ref_fo4_delay > 0.0f && std::isfinite(input.ref_fo4_delay))
                       ? double(input.ref_fo4_delay)
                       : medianVec(rep_fo4);
    if (!(d_ref > 0.0)) {
        const double drv_d = double(input.driver_intrinsic) +
                             double(input.driver_res) * 4.0 * std::max(0.0, c_ref);
        d_ref = (std::isfinite(drv_d) && drv_d > 0.0) ? drv_d : 1.0e-11;
    }
    const int row_h_dbu =
        (input.ref_row_height_dbu > 0)
            ? input.ref_row_height_dbu
            : std::max(1, input.dbu_per_micron);
    const int min_wire_step_dbu = std::max(1, 4 * row_h_dbu);
    int eff_wire_step_dbu = input.max_wire_step_dbu;
    if (eff_wire_step_dbu <= 0) {
        if (r_per_m > 0.0 && c_per_m > 0.0 && r_ref > 0.0 && c_ref > 0.0) {
            const double l_opt_dbu =
                std::sqrt(2.0 * r_ref * c_ref / (r_per_m * c_per_m)) * 1.0e6 *
                double(std::max(1, input.dbu_per_micron));
            eff_wire_step_dbu = static_cast<int>(
                std::clamp(0.18 * l_opt_dbu, double(8 * row_h_dbu),
                           double(120 * row_h_dbu)));
        } else {
            eff_wire_step_dbu = 30 * row_h_dbu;
        }
    }
    const double stage_cost =
        (input.stage_cost_sec >= 0.0f && std::isfinite(input.stage_cost_sec))
            ? double(input.stage_cost_sec)
            : (0.042 * d_ref);
    const double eff_min_exposed_cap =
        (input.min_exposed_cap_margin >= 0.0f &&
         std::isfinite(input.min_exposed_cap_margin))
            ? double(input.min_exposed_cap_margin)
            : (1.5 * c_ref);
    const double stage2_cap_margin = 4.5 * c_ref;
    const double single_load_large_cap = 9.0 * c_ref;
    const double nc_fold_margin = 0.67 * d_ref;

    // Compute load required-time spread and polarity mix for timing-driven
    // topology builders and surplus-slack Pareto pruning.
    double global_min_req = std::numeric_limits<double>::infinity();
    double global_max_req = -std::numeric_limits<double>::infinity();
    bool has_pos_load = false;
    bool has_inv_load = false;
    for (const auto& ld : input.loads) {
        if (ld.inverted) {
            has_inv_load = true;
        } else {
            has_pos_load = true;
        }
        const double r = loadMinReq(ld);
        if (std::isfinite(r)) {
            global_min_req = std::min(global_min_req, r);
            global_max_req = std::max(global_max_req, r);
        }
    }
    if (!std::isfinite(global_min_req)) {
        global_min_req = 0.0;
        global_max_req = 0.0;
    }
    const double req_span = std::max(0.0, global_max_req - global_min_req);
    const double noncrit_req_ceil = global_min_req + 2.33 * d_ref;
    const bool has_mixed_polarity = has_pos_load && has_inv_load;
    const unsigned eff_max_depth = std::max(1u, input.max_depth);

    // Prepare driver candidates for joint (Driver Resize x Repeater Tree) root
    // Pareto frontier selection.
    std::vector<DualPolarityDriverCandidate> drv_cands;
    if (!input.driver_candidates.empty()) {
        drv_cands = input.driver_candidates;
    } else {
        DualPolarityDriverCandidate fallback;
        fallback.master =
            input.driver_inst ? input.driver_inst->getMaster() : nullptr;
        fallback.intrinsic_rise = input.driver_intrinsic;
        fallback.intrinsic_fall = input.driver_intrinsic;
        fallback.drive_res_rise = input.driver_res;
        fallback.drive_res_fall = input.driver_res;
        fallback.max_cap = input.driver_max_cap;
        fallback.upstream_delay_penalty = 0.0f;
        drv_cands.push_back(fallback);
    }

    auto computeSlewCapPenalty = [&](double res_r, double res_f, double intr_r,
                                     double intr_f, double cap,
                                     double max_cap) -> double {
        double pen = 0.0;
        const double max_res = std::max(res_r, res_f);
        const double max_intr = std::max(intr_r, intr_f);
        if (std::isfinite(input.slew_limit) && input.slew_limit > 0.0f) {
            const double slew_est = 1.6 * max_res * cap + 0.35 * max_intr;
            const double soft_slew = 0.74 * double(input.slew_limit);
            if (slew_est > soft_slew) {
                pen += 0.35 * (slew_est - soft_slew);
            }
            const double hard_slew = 0.95 * double(input.slew_limit);
            if (slew_est > hard_slew) {
                pen += 1.5 * (slew_est - hard_slew);
            }
        }
        if (std::isfinite(max_cap) && cap > 0.80 * max_cap) {
            pen += 0.15 * max_res * (cap - 0.80 * max_cap);
        }
        return pen;
    };

    double global_best_score = -std::numeric_limits<double>::infinity();

    auto solveOnTree = [&](int root_idx, std::vector<DpTreeNode>& nodes,
                           unsigned topo_id) {
        if (root_idx < 0) {
            return;
        }
        root_idx = subdivideWires(root_idx, /*is_root_adjacent=*/true,
                                  eff_wire_step_dbu, min_wire_step_dbu, nodes);

        // Precompute dual-state spatial feasibility per tree node:
        //   node_place_ok[u] == false blocks repeater insertion at dense hotspot u
        //   while keeping wire-only DP states flowing through u!
        std::vector<uint8_t> node_place_ok(nodes.size(), 1u);
        std::vector<int> node_snap_x(nodes.size(), 0);
        std::vector<int> node_snap_y(nodes.size(), 0);
        for (size_t ni = 0; ni < nodes.size(); ++ni) {
            node_snap_x[ni] = nodes[ni].x;
            node_snap_y[ni] = nodes[ni].y;
            if (input.resolve_buffer_site) {
                int sx = nodes[ni].x;
                int sy = nodes[ni].y;
                if (input.resolve_buffer_site(nodes[ni].x, nodes[ni].y, sx,
                                              sy)) {
                    node_snap_x[ni] = sx;
                    node_snap_y[ni] = sy;
                } else {
                    node_place_ok[ni] = 0u;
                }
            }
        }

        std::vector<DpState> pool;
        pool.reserve(nodes.size() * 32 + 256);

        auto addState = [&](DpState s) -> int {
            const int id = static_cast<int>(pool.size());
            pool.push_back(s);
            return id;
        };

        auto tryInsertRepeaters =
            [&](int node_idx, std::array<std::vector<int>, 2>& frontiers) {
                if (node_idx < 0 ||
                    node_idx >= static_cast<int>(node_place_ok.size()) ||
                    node_place_ok[node_idx] == 0u) {
                    return;
                }
                std::array<std::vector<int>, 2> added;
                for (int p = 0; p < 2; ++p) {
                    for (int sid : frontiers[p]) {
                        const DpState base = pool[sid];
                        if (base.buf_count >= input.max_buffers ||
                            base.direct_loads > input.max_fanout) {
                            continue;
                        }
                        for (int ri = 0;
                             ri < static_cast<int>(input.repeaters.size());
                             ++ri) {
                            const auto& rep = input.repeaters[ri];
                            if (!rep.master) {
                                continue;
                            }
                            const bool bypass_for_polarity_fix =
                                rep.is_inverter && (base.polarity == 1u);
                            const uint8_t new_pol =
                                rep.is_inverter ? uint8_t(1u - base.polarity)
                                                : base.polarity;
                            // Strict depth bound: never exceed eff_max_depth,
                            // and never enter polarity 1 at the last allowed
                            // depth (which could never return to polarity 0).
                            if (base.depth >= eff_max_depth) {
                                continue;
                            }
                            if (new_pol == 1u &&
                                base.depth + 1u >= eff_max_depth) {
                                continue;
                            }
                            // Prevent zero-wire back-to-back repeaters.
                            if (base.just_buffered && !bypass_for_polarity_fix) {
                                continue;
                            }
                            const double min_cap_thresh =
                                (base.depth >= 1u)
                                    ? std::max(double(rep.input_cap) +
                                                   stage2_cap_margin,
                                               2.2 * double(rep.input_cap))
                                    : std::max(double(rep.input_cap) +
                                                   eff_min_exposed_cap,
                                               1.3 * double(rep.input_cap));
                            if (!bypass_for_polarity_fix &&
                                base.cap < min_cap_thresh &&
                                base.direct_loads <= input.max_fanout / 2) {
                                continue;
                            }
                            if (std::isfinite(rep.max_cap) &&
                                base.cap > double(rep.max_cap) * 0.92) {
                                continue;
                            }
                            const double intr_r =
                                std::isfinite(rep.intrinsic_rise)
                                    ? double(rep.intrinsic_rise)
                                    : double(rep.intrinsic_delay);
                            const double intr_f =
                                std::isfinite(rep.intrinsic_fall)
                                    ? double(rep.intrinsic_fall)
                                    : double(rep.intrinsic_delay);
                            const double res_r =
                                std::isfinite(rep.drive_res_rise)
                                    ? double(rep.drive_res_rise)
                                    : double(rep.drive_res);
                            const double res_f =
                                std::isfinite(rep.drive_res_fall)
                                    ? double(rep.drive_res_fall)
                                    : double(rep.drive_res);
                            const double d_r = intr_r + res_r * base.cap;
                            const double d_f = intr_f + res_f * base.cap;
                            if (!std::isfinite(d_r) || !std::isfinite(d_f)) {
                                continue;
                            }
                            const double slew_pen = computeSlewCapPenalty(
                                res_r, res_f, intr_r, intr_f, base.cap,
                                double(rep.max_cap));
                            DpState ns;
                            ns.cap = double(rep.input_cap);
                            const double eff_base_r =
                                std::isfinite(base.sh_req_r) ? base.sh_req_r
                                                             : base.req_r;
                            const double eff_base_f =
                                std::isfinite(base.sh_req_f) ? base.sh_req_f
                                                             : base.req_f;
                            if (rep.is_inverter) {
                                // Negative unate: cross-swap rise/fall reqs.
                                ns.req_r = eff_base_f - d_f - slew_pen;
                                ns.req_f = eff_base_r - d_r - slew_pen;
                            } else {
                                ns.req_r = eff_base_r - d_r - slew_pen;
                                ns.req_f = eff_base_f - d_f - slew_pen;
                            }
                            // Shielded bonus is already realized by this repeater;
                            // upstream repeaters must not double-count it.
                            ns.sh_req_r = ns.req_r;
                            ns.sh_req_f = ns.req_f;
                            ns.req = std::min(ns.req_r, ns.req_f);
                            ns.area = base.area + rep.area;
                            ns.stage_weight =
                                base.stage_weight +
                                (rep.is_inverter ? 0.5 : 1.0);
                            ns.buf_count =
                                static_cast<uint16_t>(base.buf_count + 1u);
                            ns.direct_loads = 1u;
                            ns.depth = static_cast<uint8_t>(
                                std::min<unsigned>(255u, base.depth + 1u));
                            ns.polarity = new_pol;
                            ns.just_buffered = true;
                            ns.tree_node = node_idx;
                            ns.repeater_idx = ri;
                            ns.left_state = sid;
                            ns.right_state = -1;
                            added[new_pol].push_back(addState(ns));
                        }
                    }
                }
                for (int p = 0; p < 2; ++p) {
                    if (!added[p].empty()) {
                        frontiers[p].insert(frontiers[p].end(),
                                            added[p].begin(), added[p].end());
                        pruneDualPolarityFrontier(frontiers[p], pool,
                                                  input.max_frontier,
                                                  stage_cost, d_ref,
                                                  noncrit_req_ceil);
                    }
                }
            };

        auto solveNode = [&](auto& self,
                             int node_idx) -> std::array<std::vector<int>, 2> {
            std::array<std::vector<int>, 2> res;
            const auto& tn = nodes[node_idx];
            if (tn.kind == DpTreeNode::Kind::Load) {
                const auto& ld = input.loads[tn.load_idx];
                const uint8_t pol = ld.inverted ? 1u : 0u;
                DpState st;
                st.cap = std::max(0.0, double(ld.capacitance));
                st.req_r = std::isfinite(ld.required_rise)
                               ? double(ld.required_rise)
                               : double(ld.required_slack);
                st.req_f = std::isfinite(ld.required_fall)
                               ? double(ld.required_fall)
                               : double(ld.required_slack);
                const double bonus_r =
                    std::isfinite(ld.buffered_slew_bonus_rise)
                        ? std::max(0.0, double(ld.buffered_slew_bonus_rise))
                        : 0.0;
                const double bonus_f =
                    std::isfinite(ld.buffered_slew_bonus_fall)
                        ? std::max(0.0, double(ld.buffered_slew_bonus_fall))
                        : 0.0;
                st.sh_req_r = st.req_r + bonus_r;
                st.sh_req_f = st.req_f + bonus_f;
                st.req = std::min(st.req_r, st.req_f);
                st.area = 0.0;
                st.stage_weight = 0.0;
                st.buf_count = 0;
                st.direct_loads = 1;
                st.polarity = pol;
                st.tree_node = node_idx;
                res[pol].push_back(addState(st));
                // At an individual load pin, only allow repeater insertion when
                // required for polarity matching (inverted load or mixed-polarity
                // tree) or for an unusually large single-pin load (> 9 * c_ref).
                if (ld.inverted || has_mixed_polarity ||
                    (single_load_large_cap > 0.0 &&
                     double(ld.capacitance) > single_load_large_cap)) {
                    tryInsertRepeaters(node_idx, res);
                }
                return res;
            }
            if (tn.kind == DpTreeNode::Kind::Wire) {
                auto child = self(self, tn.left);
                const double len_m =
                    double(std::max(0, tn.wire_len_dbu)) * dbu_to_m;
                const double w_cap = len_m * c_per_m;
                const double w_res = len_m * r_per_m;
                for (int p = 0; p < 2; ++p) {
                    res[p].reserve(child[p].size());
                    for (int cid : child[p]) {
                        const DpState cs = pool[cid];
                        const double elmore = w_res * (cs.cap + 0.5 * w_cap);
                        DpState ws;
                        ws.cap = cs.cap + w_cap;
                        ws.req_r = cs.req_r - elmore;
                        ws.req_f = cs.req_f - elmore;
                        ws.sh_req_r = cs.sh_req_r - elmore;
                        ws.sh_req_f = cs.sh_req_f - elmore;
                        ws.req = std::min(ws.req_r, ws.req_f);
                        ws.area = cs.area;
                        ws.stage_weight = cs.stage_weight;
                        ws.buf_count = cs.buf_count;
                        ws.direct_loads = cs.direct_loads;
                        ws.depth = cs.depth;
                        ws.polarity = cs.polarity;
                        ws.just_buffered =
                            cs.just_buffered && (tn.wire_len_dbu == 0);
                        ws.tree_node = node_idx;
                        ws.repeater_idx = -1;
                        ws.left_state = cid;
                        res[p].push_back(addState(ws));
                    }
                    pruneDualPolarityFrontier(res[p], pool, input.max_frontier,
                                              stage_cost, d_ref,
                                              noncrit_req_ceil);
                }
                tryInsertRepeaters(node_idx, res);
                return res;
            }
            // Junction: merge matching polarities across left and right.
            auto left = self(self, tn.left);
            auto right = self(self, tn.right);
            for (int p = 0; p < 2; ++p) {
                if (left[p].empty() || right[p].empty()) {
                    continue;
                }
                for (int lid : left[p]) {
                    const DpState ls = pool[lid];
                    for (int rid : right[p]) {
                        const DpState rs = pool[rid];
                        if (ls.buf_count + rs.buf_count > input.max_buffers) {
                            continue;
                        }
                        if (ls.direct_loads + rs.direct_loads >
                            input.max_fanout) {
                            continue;
                        }
                        DpState js;
                        js.cap = ls.cap + rs.cap;
                        js.req_r = std::min(ls.req_r, rs.req_r);
                        js.req_f = std::min(ls.req_f, rs.req_f);
                        js.sh_req_r = std::min(ls.sh_req_r, rs.sh_req_r);
                        js.sh_req_f = std::min(ls.sh_req_f, rs.sh_req_f);
                        js.req = std::min(js.req_r, js.req_f);
                        js.area = ls.area + rs.area;
                        js.stage_weight = ls.stage_weight + rs.stage_weight;
                        js.buf_count =
                            static_cast<uint16_t>(ls.buf_count + rs.buf_count);
                        js.direct_loads = static_cast<uint16_t>(
                            ls.direct_loads + rs.direct_loads);
                        js.depth = std::max(ls.depth, rs.depth);
                        js.polarity = static_cast<uint8_t>(p);
                        js.just_buffered = false;
                        js.tree_node = node_idx;
                        js.repeater_idx = -1;
                        js.left_state = lid;
                        js.right_state = rid;
                        res[p].push_back(addState(js));
                    }
                }
                pruneDualPolarityFrontier(res[p], pool, input.max_frontier,
                                          stage_cost, d_ref, noncrit_req_ceil);
            }
            tryInsertRepeaters(node_idx, res);
            return res;
        };

        auto root_frontiers = solveNode(solveNode, root_idx);
        if (root_frontiers[0].empty()) {
            return;
        }

        // Joint root (driver_master x root Pareto frontier[0]) selection.
        // Try strict cap margin (0.92) first; fall back to 0.98 if needed.
        int best_sid = -1;
        int best_drv = -1;
        double best_score = -std::numeric_limits<double>::infinity();
        double best_eff_slack = -std::numeric_limits<double>::infinity();

        for (double cap_frac : {0.92, 0.98}) {
            for (int di = 0; di < static_cast<int>(drv_cands.size()); ++di) {
                const auto& drv = drv_cands[di];
                for (int sid : root_frontiers[0]) {
                    const auto& s = pool[sid];
                    if (s.direct_loads > input.max_fanout) {
                        continue;
                    }
                    if (std::isfinite(drv.max_cap) &&
                        s.cap > double(drv.max_cap) * cap_frac) {
                        continue;
                    }
                    const double d_r =
                        double(drv.intrinsic_rise) +
                        double(drv.drive_res_rise) * s.cap;
                    const double d_f =
                        double(drv.intrinsic_fall) +
                        double(drv.drive_res_fall) * s.cap;
                    if (!std::isfinite(d_r) || !std::isfinite(d_f)) {
                        continue;
                    }
                    const double eff_slack =
                        std::min(s.req_r - d_r, s.req_f - d_f) -
                        double(drv.upstream_delay_penalty);
                    const double root_pen = computeSlewCapPenalty(
                        double(drv.drive_res_rise), double(drv.drive_res_fall),
                        double(drv.intrinsic_rise), double(drv.intrinsic_fall),
                        s.cap, double(drv.max_cap));
                    const double score =
                        eff_slack - root_pen - stage_cost * s.stage_weight;
                    if (score > best_score) {
                        best_score = score;
                        best_eff_slack = eff_slack;
                        best_sid = sid;
                        best_drv = di;
                    }
                }
            }
            if (best_sid >= 0) {
                break;
            }
        }

        if (best_sid < 0 || best_score <= global_best_score) {
            return;
        }

        global_best_score = best_score;
        DualPolarityVgResult cand;
        cand.valid = true;
        cand.plan.net = input.root_net;
        const auto& best = pool[best_sid];
        cand.root_cap = best.cap;
        cand.root_slack = best_eff_slack;
        cand.repeater_count = best.buf_count;
        cand.topology_used = topo_id;
        if (input.driver_inst && best_drv >= 0 &&
            drv_cands[best_drv].master &&
            drv_cands[best_drv].master != input.driver_inst->getMaster()) {
            cand.plan.driver_replacement = CellReplacement{
                input.driver_inst, drv_cands[best_drv].master};
        }
        decodeDualPolarityState(best_sid, pool, nodes, node_snap_x, node_snap_y,
                                input, cand.plan);
        out = std::move(cand);
    };

    std::vector<int> all_ids(input.loads.size());
    std::iota(all_ids.begin(), all_ids.end(), 0);

    // Topology S1: FLUTE rectilinear Steiner tree + slack-ordered binarization.
    {
        std::vector<DpTreeNode> nodes;
        nodes.reserve(input.loads.size() * 6 + 16);
        const int r1 = buildFluteBinaryTreeSubset(
            input, all_ids, global_min_req, nc_fold_margin, estimator, nodes);
        solveOnTree(r1, nodes, /*topo_id=*/0);
    }

    if (input.try_timing_driven_topologies && input.loads.size() >= 3) {
        // Topology S2: Timing-driven adaptive Prim-Dijkstra tree.
        {
            std::vector<DpTreeNode> nodes;
            nodes.reserve(input.loads.size() * 6 + 16);
            const int r2 = buildPrimDijkstraTree(input, global_min_req,
                                                 req_span, d_ref, nodes);
            solveOnTree(r2, nodes, /*topo_id=*/1);
        }
        // Topology S3: Critical / non-critical root-split FLUTE subtrees.
        if (req_span > nc_fold_margin) {
            std::vector<DpTreeNode> nodes;
            nodes.reserve(input.loads.size() * 6 + 16);
            const int r3 = buildCritSplitRootTree(
                input, global_min_req, req_span, d_ref, estimator, nodes);
            solveOnTree(r3, nodes, /*topo_id=*/2);
        }
    }

    return out;
}

} // namespace ecc
