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

} // namespace ecc
