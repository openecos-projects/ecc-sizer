// SPDX-FileCopyrightText: 2026 ICT, CAS
// SPDX-License-Identifier: Apache-2.0

#include "actions/netlist.h"
#include "algorithms/cell_candidates.h"
#include "algorithms/delay_penalty.h"
#include "design_analysis.h"
#include "BufferedNet.hh"
#include "est/EstimateParasitics.h"
#include "rsz/Resizer.hh"
#include "sta/Graph.hh"
#include "sta/Sdc.hh"
#include "sta/Mode.hh"
#include "sta/Liberty.hh"
#include "algorithms/path.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <functional>
#include <iterator>
#include <limits>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <map>
#include <set>
#include <tuple>
#include <unordered_map>
#include <unordered_set>

#include "db_sta/dbNetwork.hh"
#include "db_sta/dbSta.hh"
#include "odb/db.h"
#include "sta/PathExpanded.hh"
#include "sta/PathEnd.hh"
#include "sta/TimingRole.hh"

namespace ecc {
namespace path_detail {
using detail::NetState;
BufferTreePlan bufferPlan(const PathBufferCandidate& candidate) {
    BufferTreePlan plan;
    plan.net = candidate.net;
    plan.driver_replacement = candidate.driver_replacement;
    if (candidate.tree) {
        for (const auto& source : candidate.tree->nodes) {
            BufferTreeNode node;
            node.master = candidate.master;
            node.location = source.location;
            node.children = source.children;
            for (auto i : source.loads) {
                node.loads.push_back(candidate.tree->terminals.at(i));
            }
            plan.nodes.push_back(std::move(node));
        }
    } else if (candidate.master) {
        plan.nodes.push_back(
            {candidate.master, candidate.location, candidate.loads, {}});
    }
    return plan;
}

double candidateAddedArea(const PathBufferCandidate& candidate) {
    double delta = candidate.master
                       ? double(candidate.bufferCount()) * detail::area(candidate.master)
                       : 0.0;
    if (candidate.driver_replacement && candidate.driver_replacement->instance &&
        candidate.driver_replacement->master) {
        delta += detail::area(candidate.driver_replacement->master) -
                 detail::area(candidate.driver_replacement->instance->getMaster());
    }
    return delta;
}

// Match OpenSTA's fanout-load semantics: output ports do not contribute;
// Liberty input weights override the library default, and a missing Liberty
// pin contributes one. A missing weight on an existing Liberty pin is zero.
float fanoutWeight(sta::dbNetwork* network, odb::dbObject* term) {
    auto* pin = network->dbToSta(term);
    if (!network->isLoad(pin) || network->isTopLevelPort(pin)) {
        return 0;
    }
    auto* port = network->libertyPort(pin);
    if (!port) {
        return 1;
    }
    float weight = 0;
    bool exists = false;
    port->fanoutLoad(weight, exists);
    if (!exists) {
        port->libertyLibrary()->defaultFanoutLoad(weight, exists);
    }
    return exists ? weight : 0;
}

float bufferFanoutLimit(sta::dbSta* sta, const detail::CellModel& buffer) {
    auto* network = sta->getDbNetwork();
    float limit = detail::kInf, value;
    bool exists;
    const auto merge = [&]() {
        if (exists) {
            limit = std::min(limit, value);
        }
    };
    for (auto* mode : sta->modes()) {
        mode->sdc()->fanoutLimit(network->cell(network->topInstance()),
                                 sta::MinMax::max(), value, exists);
        merge();
        mode->sdc()->fanoutLimit(network->dbToSta(buffer.master), sta::MinMax::max(),
                                 value, exists);
        merge();
    }
    buffer.output->fanoutLimit(sta::MinMax::max(), value, exists);
    if (!exists) {
        buffer.cell->libertyLibrary()->defaultMaxFanout(value, exists);
    }
    merge();
    return limit;
}

float bufferCapLimit(sta::dbSta* sta, const detail::CellModel& buffer) {
    auto* network = sta->getDbNetwork();
    float limit = buffer.max_cap, value;
    bool exists;
    for (auto* mode : sta->modes()) {
        mode->sdc()->capacitanceLimit(network->cell(network->topInstance()),
                                      sta::MinMax::max(), value, exists);
        if (exists) {
            limit = std::min(limit, value);
        }
        mode->sdc()->capacitanceLimit(network->dbToSta(buffer.master),
                                      sta::MinMax::max(), value, exists);
        if (exists) {
            limit = std::min(limit, value);
        }
    }
    return limit;
}

float bufferSlewLimit(sta::dbSta* sta, const detail::CellModel& buffer) {
    float limit = detail::kInf, value;
    bool exists = false;
    buffer.output->slewLimit(sta::MinMax::max(), value, exists);
    if (!exists) {
        buffer.cell->libertyLibrary()->defaultMaxSlew(value, exists);
    }
    if (exists) {
        limit = std::min(limit, value);
    }
    auto* network = sta->getDbNetwork();
    for (auto* mode : sta->modes()) {
        mode->sdc()->slewLimit(network->cell(network->topInstance()),
                               sta::MinMax::max(), value, exists);
        if (exists) {
            limit = std::min(limit, value);
        }
        mode->sdc()->slewLimit(network->dbToSta(buffer.master), sta::MinMax::max(),
                               value, exists);
        if (exists) {
            limit = std::min(limit, value);
        }
    }
    return limit;
}

float libertyFanoutWeight(sta::LibertyPort* port) {
    float weight;
    bool exists;
    port->fanoutLoad(weight, exists);
    if (!exists) {
        port->libertyLibrary()->defaultFanoutLoad(weight, exists);
    }
    return exists ? weight : 0;
}

// Spatial packing uses Liberty/SDC electrical limits, with no group-size or
// depth budget. Strict reduction of the frontier guarantees termination.
PathTree planPathTree(const NetState& state, const detail::CellModel& buffer,
                      sta::dbSta* sta, BufferLocation root_location,
                      double cap_per_length, float cap_limit, float fanout_limit) {
    PathTree tree;
    struct Item {
        size_t index;
        bool leaf;
        int x, y;
        double cap, weight;
    };
    std::vector<Item> frontier;
    for (size_t i = 0; i < state.loads.size(); ++i) {
        const auto& load = state.loads[i];
        const float weight = fanoutWeight(sta->getDbNetwork(), load.term);
        if (!std::isfinite(weight) || weight < 0 || weight > fanout_limit ||
            load.capacitance > cap_limit) {
            return {};
        }
        frontier.push_back({i, true, load.x, load.y, load.capacitance, weight});
        tree.terminals.push_back(load.term);
    }
    const auto center = [](const std::vector<Item>& items) {
        long long x = 0, y = 0;
        for (const auto& item : items) {
            x += item.x;
            y += item.y;
        }
        return BufferLocation{int(x / items.size()), int(y / items.size())};
    };
    const auto cap = [&](const std::vector<Item>& items, BufferLocation p) {
        double c = 0;
        for (const auto& item : items) {
            c += item.cap + cap_per_length * (std::abs(double(p.x) - item.x) +
                                              std::abs(double(p.y) - item.y));
        }
        return c;
    };
    const auto fits = [&](const std::vector<Item>& items, BufferLocation p) {
        double weight = 0;
        for (const auto& item : items) {
            weight += item.weight;
        }
        return weight <= fanout_limit && cap(items, p) <= cap_limit;
    };
    const auto append = [&](const std::vector<Item>& items, BufferLocation p) {
        PathTreeNode node;
        node.location = p;
        node.cap = cap(items, p);
        for (const auto& item : items) {
            (item.leaf ? node.loads : node.children).push_back(item.index);
        }
        tree.nodes.push_back(std::move(node));
        return Item{tree.nodes.size() - 1,
                    false,
                    p.x,
                    p.y,
                    buffer.input->capacitance(),
                    libertyFanoutWeight(buffer.input)};
    };
    while (!frontier.empty()) {
        if (fits(frontier, root_location)) {
            append(frontier, root_location);
            return tree;
        }
        int min_x = frontier.front().x, max_x = min_x;
        int min_y = frontier.front().y, max_y = min_y;
        for (const auto& item : frontier) {
            min_x = std::min(min_x, item.x);
            max_x = std::max(max_x, item.x);
            min_y = std::min(min_y, item.y);
            max_y = std::max(max_y, item.y);
        }
        const bool axis_x = double(max_x) - min_x >= double(max_y) - min_y;
        std::sort(frontier.begin(), frontier.end(), [&](const auto& a, const auto& b) {
            return std::make_tuple(axis_x ? a.x : a.y, axis_x ? a.y : a.x, a.index) <
                   std::make_tuple(axis_x ? b.x : b.y, axis_x ? b.y : b.x, b.index);
        });
        std::vector<Item> next, group;
        for (const auto& item : frontier) {
            group.push_back(item);
            if (!fits(group, center(group))) {
                group.pop_back();
                if (group.empty()) {
                    return {};
                }
                next.push_back(append(group, center(group)));
                group = {item};
                if (!fits(group, center(group))) {
                    return {};
                }
            }
        }
        if (!group.empty()) {
            next.push_back(append(group, center(group)));
        }
        // First-level singleton groups may replace heavy sinks by lighter
        // buffer inputs. On subsequent levels no reduction means infeasible.
        if (!frontier.front().leaf && next.size() >= frontier.size()) {
            return {};
        }
        frontier = std::move(next);
    }
    return {};
}

struct PathTreeTiming {
    std::vector<float> delay, slew;
    double max_slew = 0, max_cap = 0;
};
PathTreeTiming predictPathTree(detail::DesignAnalysis& analysis, const NetState& state,
                               const detail::CellModel& buffer, const PathTree& tree,
                               float driver_slew, double upstream_delay,
                               double resistance_per_length) {
    PathTreeTiming result;
    result.delay.resize(state.loads.size());
    result.slew.resize(state.loads.size());
    std::vector<double> arrivals(tree.nodes.size()), slews(tree.nodes.size());
    arrivals.back() = upstream_delay;
    // 10–90% transition of a first-order RC: ln(9) * Elmore.
    const auto wire_slew = [](double slew, double elmore) {
        return std::hypot(slew, std::log(9.0) * elmore);
    };
    slews.back() = wire_slew(driver_slew, upstream_delay);
    for (size_t i = tree.nodes.size(); i-- > 0;) {
        const auto& node = tree.nodes[i];
        const auto [delay, slew] = analysis.predictedTiming(buffer, node.cap, slews[i]);
        result.max_slew = std::max({result.max_slew, slews[i], double(slew)});
        result.max_cap = std::max(result.max_cap, double(node.cap));
        const double arrival = arrivals[i] + delay;
        const auto wire = [&](int x, int y) {
            return resistance_per_length * node.cap *
                   (std::abs(double(node.location.x) - x) +
                    std::abs(double(node.location.y) - y));
        };
        for (auto child : node.children) {
            const auto p = tree.nodes[child].location;
            const double elmore = wire(p.x, p.y);
            arrivals[child] = arrival + elmore;
            slews[child] = wire_slew(slew, elmore);
        }
        for (auto load : node.loads) {
            const double elmore = wire(state.loads[load].x, state.loads[load].y);
            result.delay[load] = arrival + elmore;
            result.slew[load] = wire_slew(slew, elmore);
            result.max_slew = std::max(result.max_slew, double(result.slew[load]));
        }
    }
    return result;
}

// Recovery constraints change with the asynchronous input transition. This
// ranking estimate uses the real Liberty check arcs and fixed clock slew;
// actual polarity/path competition is still resolved by post-ECO STA.
float recoveryConstraintGain(sta::dbSta* sta, odb::dbObject* term, float new_slew) {
    if (term->getObjectType() != odb::dbITermObj) {
        return 0;
    }
    auto* input = static_cast<odb::dbITerm*>(term);
    auto* network = sta->getDbNetwork();
    auto* pin = network->dbToSta(input);
    auto* port = network->libertyPort(pin);
    if (!port) {
        return 0;
    }
    auto* vertex = sta->graph()->pinLoadVertex(pin);
    if (!vertex) {
        return 0;
    }
    const float old_slew = float(sta->slew(vertex, sta::RiseFallBoth::riseFall(),
                                           sta->scenes(), sta::MinMax::max()));
    const auto* pvt = sta->cmdMode()->sdc()->operatingConditions(sta::MinMax::max());
    float old_check = -detail::kInf, new_check = -detail::kInf;
    for (auto* set : port->libertyCell()->timingArcSets()) {
        if (set->to() != port || set->role() != sta::TimingRole::recovery() ||
            !set->from()) {
            continue;
        }
        auto* clock = input->getInst()->findITerm(set->from()->name().c_str());
        if (!clock) {
            continue;
        }
        auto* clock_vertex = sta->graph()->pinLoadVertex(network->dbToSta(clock));
        if (!clock_vertex) {
            continue;
        }
        const float clock_slew =
            float(sta->slew(clock_vertex, sta::RiseFallBoth::riseFall(), sta->scenes(),
                            sta::MinMax::max()));
        for (auto* arc : set->arcs()) {
            auto* model = arc->checkModel(sta->cmdScene(), sta::MinMax::max());
            if (!model) {
                continue;
            }
            old_check =
                std::max(old_check,
                         float(model->checkDelay(pvt, clock_slew, old_slew, 0,
                                                 sta::MinMax::max(), sta->pocvMode())));
            new_check =
                std::max(new_check,
                         float(model->checkDelay(pvt, clock_slew, new_slew, 0,
                                                 sta::MinMax::max(), sta->pocvMode())));
        }
    }
    return std::isfinite(old_check) && std::isfinite(new_check) ? old_check - new_check
                                                                : 0;
}

struct SampledPath {
    float slack;
    size_t start;
    std::vector<const sta::Pin*> pins;
};

std::vector<SampledPath> samplePaths(sta::dbSta* sta, const PathSearchOptions& options,
                                     bool recovery) {
    sta::StringSeq groups;
    const auto ends = sta->findPathEnds(
        nullptr, nullptr, nullptr, false, sta->scenes(), sta::MinMaxAll::max(),
        options.max_paths, options.paths_per_endpoint, true, false, -detail::kInf, 0,
        true, groups, !recovery, false, recovery, false, false, false);
    // STA slack queries may invalidate PathEnd and PathExpanded objects. Copy
    // every path before evaluating candidates or querying endpoint slack.
    std::vector<SampledPath> paths;
    unsigned path_count = 0;
    for (auto* end : ends) {
        if (path_count++ >= options.max_paths) {
            break;
        }
        const float slack = float(end->slack(sta));
        if (slack >= 0) {
            continue;
        }

        sta::PathExpanded expanded(end->path(), sta);
        SampledPath path{slack, expanded.startIndex(), {}};
        path.pins.reserve(expanded.size());
        for (size_t i = 0; i < expanded.size(); ++i) {
            path.pins.push_back(expanded.path(i)->pin(sta));
        }
        paths.push_back(std::move(path));
    }
    return paths;
}

// The model is a ranking heuristic. Real placement, RC and global STA remain
// the acceptance authority; a negative estimate does not prune an ECO.
struct PathUse {
    size_t endpoint;
    odb::dbObject* load;
    float slack;
    size_t path = 0;
    bool recovery = false;
};

std::vector<odb::dbInst*> downstreamCone(odb::dbNet* net, sta::dbNetwork* network) {
    std::vector<odb::dbNet*> queue{net};
    std::unordered_set<odb::dbNet*> visited;
    std::unordered_set<odb::dbInst*> instances;
    for (auto* pin : net->getITerms()) {
        if (pin->getIoType() == odb::dbIoType::OUTPUT) {
            instances.insert(pin->getInst());
        }
    }
    while (!queue.empty()) {
        auto* current = queue.back();
        queue.pop_back();
        if (!visited.insert(current).second) {
            continue;
        }
        for (auto* pin : current->getITerms()) {
            if (pin->getIoType() != odb::dbIoType::INPUT) {
                continue;
            }
            auto* inst = pin->getInst();
            instances.insert(inst);
            auto* cell = network->libertyCell(inst);
            if (!cell || cell->hasSequentials() || cell->isClockGate()) {
                continue;
            }
            for (auto* output : inst->getITerms()) {
                if (output->getIoType() == odb::dbIoType::OUTPUT && output->getNet() &&
                    !output->getNet()->isSpecial()) {
                    queue.push_back(output->getNet());
                }
            }
        }
    }
    return {instances.begin(), instances.end()};
}

// One committed STA snapshot shared by every candidate forecast. Own no
// Path/PathEnd pointers: querying slack can rebuild STA's path groups.
struct PathSamples {
    std::unordered_map<odb::dbNet*, std::vector<PathUse>> uses;
    std::vector<const sta::Pin*> endpoint_pins;
    std::vector<path_detail::PathForecast> sampled_paths;
    std::map<size_t, double> actual_endpoint_slacks;
    std::unordered_map<
        odb::dbNet*,
        std::unordered_map<odb::dbObject*, path_detail::EndpointSlackProfile>>
        endpoint_profiles;
    PathSamples(sta::dbSta* sta, const PathSearchOptions& options) {
        auto* network = sta->getDbNetwork();
        std::unordered_map<const sta::Pin*, size_t> endpoints;
        // Preserve each sampled path, including competing checks/paths at the
        // same endpoint. Generate physical actions once for their union.
        for (bool recovery : {false, true}) {
            if (recovery && !options.recovery) {
                continue;
            }
            for (const auto& path : samplePaths(sta, options, recovery)) {
                const float slack = path.slack;
                if (!std::isfinite(slack) || path.pins.empty()) {
                    continue;
                }
                const auto* endpoint = path.pins.back();
                const auto [it, added] = endpoints.emplace(endpoint, endpoints.size());
                if (added) {
                    endpoint_pins.push_back(endpoint);
                }
                const auto path_index = sampled_paths.size();
                sampled_paths.push_back({it->second, slack, slack, false});
                for (size_t i = path.start; i + 1 < path.pins.size(); ++i) {
                    auto* output = network->staToDb(path.pins[i]);
                    auto* load = network->staToDb(path.pins[i + 1]);
                    if (!output || output->getObjectType() != odb::dbITermObj ||
                        !load) {
                        continue;
                    }
                    auto* driver = static_cast<odb::dbITerm*>(output);
                    if (driver->getIoType() != odb::dbIoType::OUTPUT ||
                        !driver->getNet()) {
                        continue;
                    }
                    auto* load_net = load->getObjectType() == odb::dbITermObj
                                         ? static_cast<odb::dbITerm*>(load)->getNet()
                                     : load->getObjectType() == odb::dbBTermObj
                                         ? static_cast<odb::dbBTerm*>(load)->getNet()
                                         : nullptr;
                    if (load_net == driver->getNet()) {
                        uses[load_net].push_back(
                            {it->second, load, slack, path_index, recovery});
                    }
                }
            }
        }
        if (endpoint_pins.empty()) {
            return;
        }
        // Slack queries may rebuild OpenSTA path groups. Do not issue them while
        // iterating the PathEnd objects returned by findPathEnds().
        for (size_t i = 0; i < endpoint_pins.size(); ++i) {
            actual_endpoint_slacks.emplace(
                i, std::min(0.0, double(sta->slack(
                                     endpoint_pins[i], sta::RiseFallBoth::riseFall(),
                                     sta->scenes(), sta::MinMax::max()))));
        }
        collectEndpointProfiles(sta, options);
    }

    void collectEndpointProfiles(sta::dbSta* sta, const PathSearchOptions& options) {
        auto* network = sta->getDbNetwork();
        // Index the CURRENT worst max path of every endpoint once per committed
        // design, retaining only nets already chosen by the critical-path search.
        // This does not expand the candidate-net search or the acceptance scope.
        // Each endpoint contributes at most once per net, including reconvergence.
        // It is a scheduling forecast: competing paths after the ECO still require
        // global STA, and these profiles are never used to skip a trial.
        if (options.endpoint_coverage &&
            options.gain_scope != ecc::PathGainScope::Endpoints) {
            sta->findRequireds();
            std::unordered_map<const sta::Pin*, sta::Path*> worst_paths;
            for (auto* vertex : sta->endpoints()) {
                auto* path = sta->vertexWorstSlackPath(vertex, sta::MinMax::max());
                if (!path || !std::isfinite(double(path->slack(sta))) ||
                    std::abs(double(path->slack(sta))) >= detail::kInf) {
                    continue;
                }
                auto [it, added] = worst_paths.emplace(vertex->pin(), path);
                if (!added && path->slack(sta) < it->second->slack(sta)) {
                    it->second = path;
                }
            }
            for (const auto& [endpoint, worst] : worst_paths) {
                sta::PathExpanded path(worst, sta);
                std::unordered_set<odb::dbNet*> seen;
                for (size_t i = path.startIndex(); i + 1 < path.size(); ++i) {
                    auto* output = network->staToDb(path.path(i)->pin(sta));
                    auto* load = network->staToDb(path.path(i + 1)->pin(sta));
                    if (!output || output->getObjectType() != odb::dbITermObj ||
                        !load) {
                        continue;
                    }
                    auto* driver = static_cast<odb::dbITerm*>(output);
                    auto* net = driver->getNet();
                    if (driver->getIoType() != odb::dbIoType::OUTPUT ||
                        !uses.contains(net)) {
                        continue;
                    }
                    auto* load_net = load->getObjectType() == odb::dbITermObj
                                         ? static_cast<odb::dbITerm*>(load)->getNet()
                                     : load->getObjectType() == odb::dbBTermObj
                                         ? static_cast<odb::dbBTerm*>(load)->getNet()
                                         : nullptr;
                    if (load_net == net && seen.insert(net).second) {
                        endpoint_profiles[net][load].add(double(worst->slack(sta)));
                    }
                }
            }
            for (auto& [net, profiles] : endpoint_profiles) {
                for (auto& [load, profile] : profiles) {
                    profile.finish();
                }
            }
        }
    }
};

struct GrTreeCut {
    BufferLocation location;
    std::vector<size_t> loads;
    double upstream_r = 0.0;      // Ohms from driver to cut (wire + via)
    double upstream_c = 0.0;      // Farads wire C along path from driver to cut
    double downstream_c = 0.0;    // Farads exact routed subtree cap (wire + pins)
    double upstream_elmore = 0.0; // Seconds Elmore delay from driver to cut
    bool is_junction = false;
    bool has_critical = false;
};

struct GrRouteInfo {
    bool valid = false;
    double total_wire_cap = 0.0;
    double total_wire_len_dbu = 0.0;
    double total_wire_res = 0.0;
    double cap_per_dbu = 0.0;
    double res_per_dbu = 0.0;
    std::vector<double> load_elmore; // Seconds from driver to each state.loads[i]
    std::map<std::vector<size_t>, std::vector<GrTreeCut>> cuts_by_group;
    std::vector<BufferLocation> trunk_points;
};

GrRouteInfo extractGrRouteInfo(const NetState& state,
                               const std::unordered_map<odb::dbObject*, size_t>& index,
                               const std::vector<float>& slacks,
                               rsz::Resizer* resizer, sta::dbSta* sta) {
    GrRouteInfo info;
    if (!resizer || !sta || !state.driver) {
        return info;
    }
    auto* ep = resizer->getEstimateParasitics();
    if (!ep) {
        return info;
    }
    const auto src = ep->getParasiticsSrc();
    if (src != est::ParasiticsSrc::kGlobalRouting &&
        src != est::ParasiticsSrc::kDetailedRouting) {
        return info;
    }
    auto* network = sta->getDbNetwork();
    const auto* scene = sta->cmdScene();
    auto* drvr_pin = network->dbToSta(state.driver);
    rsz::BufferedNetPtr root;
    try {
        root = resizer->makeBufferedNet(drvr_pin, scene);
    } catch (const std::exception&) {
        return info;
    }
    if (!root) {
        return info;
    }

    struct NodeMeta {
        std::vector<size_t> loads;
        double cap = 0.0;
        double edge_r = 0.0;
        double edge_c = 0.0;
        bool has_critical = false;
    };
    std::unordered_map<const rsz::BufferedNet*, NodeMeta> meta;
    info.load_elmore.assign(state.loads.size(), 0.0);

    std::function<void(const rsz::BufferedNetPtr&)> bottom_up =
        [&](const rsz::BufferedNetPtr& node) {
            if (!node) {
                return;
            }
            NodeMeta m;
            switch (node->type()) {
            case rsz::BufferedNetType::load: {
                auto* obj = network->staToDb(node->loadPin());
                const auto it = index.find(obj);
                if (it != index.end()) {
                    m.loads.push_back(it->second);
                    m.cap = state.loads[it->second].capacitance;
                    m.has_critical = slacks[it->second] < 0.0f;
                } else {
                    m.cap = std::max(0.0f, node->cap());
                }
                break;
            }
            case rsz::BufferedNetType::wire: {
                if (!node->ref()) {
                    break;
                }
                bottom_up(node->ref());
                const auto& child = meta[node->ref().get()];
                double r_per_m = 0.0, c_per_m = 0.0;
                node->wireRC(scene, resizer, ep, r_per_m, c_per_m);
                const int len_dbu = node->length();
                const double len_m = resizer->dbuToMeters(len_dbu);
                if (std::isfinite(r_per_m) && std::isfinite(c_per_m) && len_m > 0.0) {
                    m.edge_r = std::max(0.0, len_m * r_per_m);
                    m.edge_c = std::max(0.0, len_m * c_per_m);
                    info.total_wire_cap += m.edge_c;
                    info.total_wire_len_dbu += double(len_dbu);
                    info.total_wire_res += m.edge_r;
                }
                m.loads = child.loads;
                m.cap = child.cap + m.edge_c;
                m.has_critical = child.has_critical;
                break;
            }
            case rsz::BufferedNetType::via: {
                if (!node->ref()) {
                    break;
                }
                bottom_up(node->ref());
                const auto& child = meta[node->ref().get()];
                const double via_r = node->viaResistance(scene, resizer, ep);
                if (std::isfinite(via_r) && via_r > 0.0) {
                    m.edge_r = via_r;
                    info.total_wire_res += m.edge_r;
                }
                m.loads = child.loads;
                m.cap = child.cap;
                m.has_critical = child.has_critical;
                break;
            }
            case rsz::BufferedNetType::junction: {
                if (!node->ref() || !node->ref2()) {
                    break;
                }
                bottom_up(node->ref());
                bottom_up(node->ref2());
                const auto& left = meta[node->ref().get()];
                const auto& right = meta[node->ref2().get()];
                m.loads.reserve(left.loads.size() + right.loads.size());
                std::merge(left.loads.begin(), left.loads.end(),
                           right.loads.begin(), right.loads.end(),
                           std::back_inserter(m.loads));
                m.loads.erase(std::unique(m.loads.begin(), m.loads.end()),
                              m.loads.end());
                m.cap = left.cap + right.cap;
                m.has_critical = left.has_critical || right.has_critical;
                break;
            }
            case rsz::BufferedNetType::buffer: {
                bottom_up(node->ref());
                if (node->ref()) {
                    m = meta[node->ref().get()];
                }
                break;
            }
            }
            meta.emplace(node.get(), std::move(m));
        };
    bottom_up(root);

    std::map<std::vector<size_t>, std::vector<GrTreeCut>> raw_cuts;
    std::vector<std::pair<double, BufferLocation>> critical_trunk_nodes;
    std::function<void(const rsz::BufferedNetPtr&, double, double, double)> top_down =
        [&](const rsz::BufferedNetPtr& node, double up_r, double up_c,
            double up_elmore) {
            if (!node) {
                return;
            }
            const auto& m = meta[node.get()];
            const auto pt = node->location();
            if (!m.loads.empty() &&
                (node->type() == rsz::BufferedNetType::junction ||
                 node->type() == rsz::BufferedNetType::wire)) {
                raw_cuts[m.loads].push_back(
                    {{pt.x(), pt.y()},
                     m.loads,
                     up_r,
                     up_c,
                     m.cap,
                     up_elmore,
                     node->type() == rsz::BufferedNetType::junction,
                     m.has_critical});
                if (m.has_critical) {
                    critical_trunk_nodes.push_back({up_r, {pt.x(), pt.y()}});
                }
            }
            switch (node->type()) {
            case rsz::BufferedNetType::load: {
                for (size_t idx : m.loads) {
                    info.load_elmore[idx] = std::max(info.load_elmore[idx], up_elmore);
                }
                break;
            }
            case rsz::BufferedNetType::wire: {
                if (!node->ref()) {
                    break;
                }
                const auto& child = meta[node->ref().get()];
                if (node->length() > 0 && !child.loads.empty()) {
                    const auto cpt = node->ref()->location();
                    const int mx = int((static_cast<long long>(pt.x()) + cpt.x()) / 2);
                    const int my = int((static_cast<long long>(pt.y()) + cpt.y()) / 2);
                    const double half_r = 0.5 * m.edge_r;
                    const double half_c = 0.5 * m.edge_c;
                    const double mid_down_c = child.cap + half_c;
                    const double mid_elmore =
                        up_elmore + half_r * (mid_down_c + 0.5 * half_c);
                    raw_cuts[child.loads].push_back(
                        {{mx, my},
                         child.loads,
                         up_r + half_r,
                         up_c + half_c,
                         mid_down_c,
                         mid_elmore,
                         false,
                         child.has_critical});
                    if (child.has_critical) {
                        critical_trunk_nodes.push_back({up_r + half_r, {mx, my}});
                    }
                }
                const double next_elmore =
                    up_elmore + m.edge_r * (child.cap + 0.5 * m.edge_c);
                top_down(node->ref(), up_r + m.edge_r, up_c + m.edge_c, next_elmore);
                break;
            }
            case rsz::BufferedNetType::via: {
                if (!node->ref()) {
                    break;
                }
                const auto& child = meta[node->ref().get()];
                top_down(node->ref(), up_r + m.edge_r, up_c,
                         up_elmore + m.edge_r * child.cap);
                break;
            }
            case rsz::BufferedNetType::junction: {
                top_down(node->ref(), up_r, up_c, up_elmore);
                top_down(node->ref2(), up_r, up_c, up_elmore);
                break;
            }
            case rsz::BufferedNetType::buffer: {
                top_down(node->ref(), up_r, up_c, up_elmore);
                break;
            }
            }
        };
    top_down(root, 0.0, 0.0, 0.0);

    // Subsample up to 3 well-spaced routed locations per load group (deduplicated
    // by coordinate and ordered by upstream resistance along the 3D trunk).
    for (auto& [group, cuts] : raw_cuts) {
        std::sort(cuts.begin(), cuts.end(), [](const GrTreeCut& a, const GrTreeCut& b) {
            if (a.upstream_r != b.upstream_r) {
                return a.upstream_r < b.upstream_r;
            }
            return std::make_tuple(a.location.x, a.location.y) <
                   std::make_tuple(b.location.x, b.location.y);
        });
        std::vector<GrTreeCut> unique;
        std::set<std::pair<int, int>> seen_pts;
        for (auto& cut : cuts) {
            if (seen_pts.insert({cut.location.x, cut.location.y}).second) {
                unique.push_back(std::move(cut));
            }
        }
        if (unique.size() <= 3) {
            info.cuts_by_group.emplace(group, std::move(unique));
        } else {
            std::vector<GrTreeCut> sampled;
            sampled.push_back(unique.front());
            sampled.push_back(unique[unique.size() / 2]);
            sampled.push_back(unique.back());
            info.cuts_by_group.emplace(group, std::move(sampled));
        }
    }

    if (!critical_trunk_nodes.empty()) {
        std::sort(critical_trunk_nodes.begin(), critical_trunk_nodes.end(),
                  [](const auto& a, const auto& b) { return a.first < b.first; });
        std::vector<BufferLocation> unique_pts;
        std::set<std::pair<int, int>> seen_pts;
        for (const auto& [r, loc] : critical_trunk_nodes) {
            if (seen_pts.insert({loc.x, loc.y}).second) {
                unique_pts.push_back(loc);
            }
        }
        if (unique_pts.size() <= 3) {
            info.trunk_points = std::move(unique_pts);
        } else {
            info.trunk_points.push_back(unique_pts[unique_pts.size() / 4]);
            info.trunk_points.push_back(unique_pts[unique_pts.size() / 2]);
            info.trunk_points.push_back(unique_pts[(3 * unique_pts.size()) / 4]);
        }
    }

    if (info.total_wire_len_dbu > 0.0) {
        info.cap_per_dbu = info.total_wire_cap / info.total_wire_len_dbu;
        info.res_per_dbu = info.total_wire_res / info.total_wire_len_dbu;
        info.valid = true;
    }
    return info;
}

std::string criticalDriverInputPort(sta::dbSta* sta, odb::dbInst* inst) {
    if (!sta || !inst) {
        return {};
    }
    auto* network = sta->getDbNetwork();
    std::string best_non_clk;
    float best_non_clk_slack = detail::kInf;
    std::string best_any;
    float best_any_slack = detail::kInf;
    for (auto* term : inst->getITerms()) {
        if (term->getSigType() == odb::dbSigType::POWER ||
            term->getSigType() == odb::dbSigType::GROUND ||
            term->getIoType() != odb::dbIoType::INPUT || !term->getNet()) {
            continue;
        }
        auto* pin = network->dbToSta(term);
        auto* port = network->libertyPort(pin);
        const float slack = float(sta->slack(pin, sta::RiseFallBoth::riseFall(),
                                             sta->scenes(), sta::MinMax::max()));
        const float s = std::isfinite(slack) ? slack : detail::kInf;
        const bool is_clk = port && port->isClock();
        if (!is_clk && (best_non_clk.empty() || s < best_non_clk_slack)) {
            best_non_clk = term->getMTerm()->getConstName();
            best_non_clk_slack = s;
        }
        if (best_any.empty() || s < best_any_slack) {
            best_any = term->getMTerm()->getConstName();
            best_any_slack = s;
        }
    }
    return !best_non_clk.empty() ? best_non_clk : best_any;
}

double driverInputCap(odb::dbInst* inst, sta::LibertyCell* cell,
                      const std::string& critical_port) {
    if (!cell) {
        return 0.0;
    }
    if (!critical_port.empty()) {
        if (auto* port = cell->findLibertyPort(critical_port.c_str())) {
            const double c =
                static_cast<double>(port->capacitance(sta::MinMax::max()));
            if (std::isfinite(c) && c > 0.0) {
                return c;
            }
        }
    }
    double max_non_clk = 0.0;
    double max_any = 0.0;
    if (inst) {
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
            const double c =
                static_cast<double>(port->capacitance(sta::MinMax::max()));
            if (!std::isfinite(c) || c <= 0.0) {
                continue;
            }
            max_any = std::max(max_any, c);
            if (!port->isClock()) {
                max_non_clk = std::max(max_non_clk, c);
            }
        }
    }
    return max_non_clk > 0.0 ? max_non_clk : max_any;
}

CandidateCollection generatePathCandidates(detail::DesignAnalysis& analysis,
                                           sta::dbSta* sta,
                                           const std::vector<NetState>& states,
                                           const PathSearchOptions& options,
                                           const DesignMetrics& metrics,
                                           PathPolicy& feedback,
                                           rsz::Resizer* resizer) {
    analysis.beginTimingPredictionEpoch();
    struct PredictionEpoch {
        detail::DesignAnalysis& analysis;
        ~PredictionEpoch() { analysis.endTimingPredictionEpoch(); }
    } prediction_epoch{analysis};
    CandidateCollection collection;
    feedback.beginCollection();
    auto* network = sta->getDbNetwork();
    const auto sample_start = std::chrono::steady_clock::now();
    const PathSamples samples(sta, options);
    collection.sampling_ms = std::chrono::duration<double, std::milli>(
        std::chrono::steady_clock::now() - sample_start).count();
    const auto& [uses, endpoint_pins, sampled_paths, actual_endpoint_slacks,
                 endpoint_profiles] = samples;
    if (endpoint_pins.empty()) {
        return collection;
    }
    std::unordered_map<odb::dbInst*, const NetState*> driven;
    for (const auto& state : states) {
        if (state.driver) {
            driven.emplace(state.driver->getInst(), &state);
        }
    }
    if (resizer) {
        auto* ep = resizer->getEstimateParasitics();
        const bool gr_mode =
            ep && (ep->getParasiticsSrc() == est::ParasiticsSrc::kGlobalRouting ||
                   ep->getParasiticsSrc() == est::ParasiticsSrc::kDetailedRouting);
        if (gr_mode && !resizer->block()) {
            resizer->initBlock();
        }
    }
    double dbu_per_micron = 1.0;
    if (auto* block = network->block()) {
        const double dbu = double(block->getDbUnitsPerMicron());
        if (std::isfinite(dbu) && dbu > 0.0) {
            dbu_per_micron = dbu;
        }
    }
    const double dbu_sq = dbu_per_micron * dbu_per_micron;
    const DelayPenaltyTable* dap =
        options.use_dap ? &feedback.dapTable(analysis, dbu_per_micron) : nullptr;
    std::optional<detail::CellCandidates> cell_candidates;
    if (options.use_dap && options.common.actions.resize) {
        cell_candidates.emplace(analysis, sta, options.common);
    }
    // Cell limits are invariant throughout this STA snapshot.
    std::vector<std::tuple<float, float, float>> buffer_limits;
    for (const auto& buffer : analysis.bufferChoices()) {
        buffer_limits.emplace_back(
            bufferCapLimit(sta, buffer) * (1 - options.common.margin),
            bufferFanoutLimit(sta, buffer), bufferSlewLimit(sta, buffer));
    }
    for (const auto& source : states) {
        const auto use_it = uses.find(source.net);
        if (!source.driver || use_it == uses.end()) {
            continue;
        }
        // ECO reconnects can reorder OpenDB's terminal lists. Canonicalize the
        // selected net before spatial splits/tree packing use load indices as
        // tie breakers; the same committed design must yield the same groups.
        auto state = source;
        std::sort(state.loads.begin(), state.loads.end(), [](const auto& a, const auto& b) {
            return std::make_tuple(a.term->getObjectType(), a.term->getId()) <
                   std::make_tuple(b.term->getObjectType(), b.term->getId());
        });
        const auto& net_uses = use_it->second;
        auto* driver_inst = state.driver->getInst();
        int dx, dy;
        driver_inst->getLocation(dx, dy);
        const auto distance = [](int ax, int ay, int bx, int by) {
            return std::abs(double(ax) - bx) + std::abs(double(ay) - by);
        };
        const auto model = analysis.driverModel(state);
        const auto [before_delay, before_slew] =
            analysis.predictedTiming(model, state.capacitance, state.input_slew);
        if (!std::isfinite(before_delay)) {
            continue;
        }
        std::unordered_map<odb::dbObject*, size_t> index;
        std::vector<float> slacks, elmore;
        double total_length = 0, pin_cap = 0;
        for (size_t i = 0; i < state.loads.size(); ++i) {
            const auto& load = state.loads[i];
            index[load.term] = i;
            pin_cap += load.capacitance;
            total_length += distance(dx, dy, load.x, load.y);
            auto* pin = network->dbToSta(load.term);
            slacks.push_back(float(sta->slack(pin, sta::RiseFallBoth::riseFall(),
                                              sta->scenes(), sta::MinMax::max())));
            float wire_delay = 0;
            for (const auto* rf : {sta::RiseFall::rise(), sta::RiseFall::fall()}) {
                float delay = 0;
                bool exists = false;
                sta->findElmore(network->dbToSta(state.driver), pin, rf,
                                sta::MinMax::max(), delay, exists);
                if (exists && std::isfinite(delay)) {
                    wire_delay = std::max(wire_delay, delay);
                }
            }
            elmore.push_back(wire_delay);
        }
        // Keep sampled path loads critical even if the pin slack is
        // unavailable.
        for (const auto& use : net_uses) {
            if (index.contains(use.load)) {
                slacks[index.at(use.load)] =
                    std::min(slacks[index.at(use.load)], use.slack);
            }
        }
        const GrRouteInfo gr_info =
            extractGrRouteInfo(state, index, slacks, resizer, sta);
        const double wire_cap = std::max(0.0, double(state.capacitance) - pin_cap);
        const double cap_per_length =
            (gr_info.valid && gr_info.cap_per_dbu > 0.0)
                ? gr_info.cap_per_dbu
                : (total_length > 0 ? wire_cap / total_length : 0);
        std::set<std::vector<size_t>> load_groups;
        const auto add_group = [&](std::vector<size_t> group) {
            if (group.empty()) {
                return;
            }
            std::sort(group.begin(), group.end());
            if (!load_groups.insert(std::move(group)).second) {
                ++collection.duplicate_candidates;
            }
        };
        std::vector<size_t> all, side, critical;
        for (size_t i = 0; i < state.loads.size(); ++i) {
            all.push_back(i);
            (slacks[i] < 0 ? critical : side).push_back(i);
        }
        add_group(all);
        add_group(side);
        add_group(critical);
        for (const auto& use : net_uses) {
            if (!index.contains(use.load)) {
                continue;
            }
            std::vector<size_t> others;
            for (auto i : all) {
                if (i != index.at(use.load)) {
                    others.push_back(i);
                }
            }
            add_group(std::move(others));
            add_group({index.at(use.load)});
        }
        // Spatial splits preserve coherent branches; no tuned distance
        // threshold.
        for (bool axis_x : {true, false}) {
            auto ordered = all;
            std::stable_sort(ordered.begin(), ordered.end(), [&](size_t a, size_t b) {
                return axis_x ? state.loads[a].x < state.loads[b].x
                              : state.loads[a].y < state.loads[b].y;
            });
            const auto middle = ordered.begin() + ordered.size() / 2;
            add_group({ordered.begin(), middle});
            add_group({middle, ordered.end()});
        }
        // Under GR-RC, include real 3D global-route junction subtrees (capped to
        // the top 8 highest-capacitance/critical proper subtrees).
        if (gr_info.valid) {
            struct RankedGrGroup {
                bool has_critical = false;
                double downstream_c = 0.0;
                const std::vector<size_t>* loads = nullptr;
            };
            std::vector<RankedGrGroup> gr_groups;
            for (const auto& [grp, cuts] : gr_info.cuts_by_group) {
                if (grp.empty() || grp.size() >= state.loads.size() || cuts.empty()) {
                    continue;
                }
                const bool is_junc = std::any_of(
                    cuts.begin(), cuts.end(),
                    [](const GrTreeCut& c) { return c.is_junction; });
                if (!is_junc) {
                    continue;
                }
                gr_groups.push_back(
                    {cuts.front().has_critical, cuts.front().downstream_c, &grp});
            }
            std::sort(gr_groups.begin(), gr_groups.end(),
                      [](const RankedGrGroup& a, const RankedGrGroup& b) {
                          if (a.has_critical != b.has_critical) {
                              return a.has_critical > b.has_critical;
                          }
                          if (a.downstream_c != b.downstream_c) {
                              return a.downstream_c > b.downstream_c;
                          }
                          return *a.loads < *b.loads;
                      });
            const size_t limit = std::min<size_t>(gr_groups.size(), 8);
            for (size_t k = 0; k < limit; ++k) {
                add_group(*gr_groups[k].loads);
            }
        }
        struct GateResponse {
            detail::CellModel model{};
            detail::DesignAnalysis::DelayPrediction delay;
            const NetState* state = nullptr;
            float before = 0;
            std::unordered_map<float, float> delay_cache;
        };
        std::vector<GateResponse> gate_responses(state.loads.size());
        std::vector<double> wire_resistance(state.loads.size());
        for (size_t i = 0; i < state.loads.size(); ++i) {
            const auto& load = state.loads[i];
            const double length = distance(dx, dy, load.x, load.y);
            wire_resistance[i] = length > 0 && state.capacitance > 0
                                     ? elmore[i] / (length * state.capacitance)
                                     : (gr_info.valid ? gr_info.res_per_dbu : 0.0);
            if (load.term->getObjectType() != odb::dbITermObj) {
                continue;
            }
            auto* sink_inst = static_cast<odb::dbITerm*>(load.term)->getInst();
            auto* sink_cell = network->libertyCell(sink_inst);
            if (sink_cell && sink_cell->hasSequentials()) {
                continue;
            }
            const auto next = driven.find(sink_inst);
            if (next == driven.end()) {
                continue;
            }
            auto& response = gate_responses[i];
            response.state = next->second;
            response.model = analysis.driverModel(*response.state);
            response.delay = analysis.prepareDelayPrediction(
                response.model, response.state->capacitance);
            response.before = response.delay(response.state->input_slew);
        }
        struct DriverCandidate {
            odb::dbMaster* master = nullptr;
            detail::CellModel model{};
            double dap_penalty = 0.0; // seconds
            bool is_original = false;
            std::unordered_map<float, std::pair<float, float>> cache;
        };
        std::vector<DriverCandidate> driver_candidates;
        {
            DriverCandidate orig;
            orig.master = driver_inst->getMaster();
            orig.model = model;
            orig.dap_penalty = 0.0;
            orig.is_original = true;
            driver_candidates.push_back(std::move(orig));
        }
        if (cell_candidates) {
            const std::string crit_port = criticalDriverInputPort(sta, driver_inst);
            const double c_p0 = driverInputCap(driver_inst, model.cell, crit_port);
            const double area_p0_um2 = model.area / dbu_sq;
            const char* driver_port_name = state.driver->getMTerm()->getConstName();
            const auto resized = cell_candidates->jointResize(
                state, /*allow_downsize=*/true, /*check_load=*/false);
            for (const auto* cand : resized) {
                detail::CellModel eval_model = *cand;
                eval_model.input = nullptr;
                if (auto* out_port = cand->cell->findLibertyPort(driver_port_name)) {
                    eval_model.output = out_port;
                }
                if (!eval_model.output) {
                    continue;
                }
                const double c_p =
                    driverInputCap(driver_inst, eval_model.cell, crit_port);
                const double area_p_um2 = eval_model.area / dbu_sq;
                const double penalty =
                    dap ? dap->penaltyDelta(c_p, c_p0, area_p_um2, area_p0_um2,
                                            options.dap_area_weight)
                        : 0.0;
                DriverCandidate dc;
                dc.master = eval_model.master;
                dc.model = eval_model;
                dc.dap_penalty = penalty;
                dc.is_original = false;
                driver_candidates.push_back(std::move(dc));
            }
        }
        const auto driver_timing = [&](DriverCandidate& drv,
                                       float cap) -> std::pair<float, float> {
            auto [it, uncached] =
                drv.cache.emplace(cap, std::pair<float, float>{});
            if (uncached) {
                it->second =
                    analysis.predictedTiming(drv.model, cap, state.input_slew);
            }
            return it->second;
        };

        std::ostringstream boundary;
        // SOFT transfer between structurally identical families. Global
        // legalization and RC extraction can perturb numerical boundaries
        // after any ECO; treating those as entirely new families repeatedly
        // forgets measured failures. Fresh forecasts include the new RC/
        // slew/placement state and can reopen an improved opportunity.
        // Cross-generation evidence NEVER skips the final STA trial.
        boundary << terminalKey(state.driver) << ':'
                 << driver_inst->getMaster()->getName();
        std::vector<std::string> topology_loads;
        for (const auto& load : state.loads) {
            std::string entry = terminalKey(load.term);
            if (load.term->getObjectType() == odb::dbITermObj) {
                entry += '/' + std::string(static_cast<odb::dbITerm*>(load.term)
                                               ->getInst()
                                               ->getMaster()
                                               ->getName());
            }
            topology_loads.push_back(std::move(entry));
        }
        std::sort(topology_loads.begin(), topology_loads.end());
        for (const auto& entry : topology_loads) {
            boundary << ':' << entry.size() << ':' << entry;
        }

        // This is a dependency hint for deferring retries, not proof that all
        // global timing/placement dependencies are unchanged across commits.
        const auto boundary_key = std::make_shared<const std::string>(boundary.str());
        // Endpoint membership is a property of this net's sampled path uses,
        // independent of buffer strength, position and selected load group.
        std::vector<bool> affected(endpoint_pins.size(), false);
        for (const auto& use : net_uses) {
            if (index.contains(use.load)) {
                affected[use.endpoint] = true;
            }
        }
        std::vector<std::pair<const sta::Pin*, float>> net_endpoints;
        double objective_wns = 0, objective_tns = 0;
        for (size_t i = 0; i < endpoint_pins.size(); ++i) {
            if (affected[i]) {
                const float slack = actual_endpoint_slacks.at(i);
                net_endpoints.emplace_back(endpoint_pins[i], slack);
                objective_wns = std::min(objective_wns, double(slack));
                objective_tns += slack;
            }
        }
        const bool recovery = std::any_of(net_uses.begin(), net_uses.end(),
                                          [](const auto& use) { return use.recovery; });
        std::vector<PathBufferCandidate> variants;

        const auto finalize_candidate =
            [&](PathBufferCandidate& candidate, const std::vector<float>& gains,
                const std::function<float(size_t)>& load_slew,
                double side_wns_after, double electrical_excess,
                const std::string& group_key, const std::string& load_group_key) {
                auto forecasts = sampled_paths;
                for (const auto& use : net_uses) {
                    if (!index.contains(use.load)) {
                        continue;
                    }
                    const auto i = index.at(use.load);
                    const float constraint_gain =
                        use.recovery
                            ? recoveryConstraintGain(sta, state.loads[i].term,
                                                     load_slew(i))
                            : 0;
                    const double slack = use.slack + gains[i] + constraint_gain;
                    auto& path = forecasts.at(use.path);
                    path.after =
                        path.affected ? std::min(path.after, slack) : slack;
                    path.affected = true;
                }
                const auto forecast = path_detail::forecastObjective(
                    forecasts, actual_endpoint_slacks, metrics.setup_wns,
                    options.gain_scope == ecc::PathGainScope::Endpoints);
                candidate.predicted_wns_gain = forecast.wns_gain;
                candidate.quality.path_gain = forecast.path_gain;
                candidate.quality.electrical_excess = electrical_excess;
                // A side branch outside the sampled endpoints can still
                // predict a global regression. Preserve this risk signal
                // for ordering only; it is not a pruning proof.
                if (options.gain_scope != ecc::PathGainScope::Endpoints &&
                    side_wns_after < metrics.setup_wns) {
                    candidate.predicted_wns_gain =
                        std::min(double(candidate.predicted_wns_gain),
                                 side_wns_after - metrics.setup_wns);
                }
                candidate.predicted_tns_gain = forecast.tns_gain;
                candidate.covered_tns_gain = forecast.tns_gain;
                const auto profiles = endpoint_profiles.find(state.net);
                if (profiles != endpoint_profiles.end()) {
                    candidate.covered_tns_gain = 0;
                    for (size_t i = 0; i < state.loads.size(); ++i) {
                        const auto profile =
                            profiles->second.find(state.loads[i].term);
                        if (profile == profiles->second.end()) {
                            continue;
                        }
                        const float constraint_gain =
                            candidate.recovery
                                ? recoveryConstraintGain(sta, state.loads[i].term,
                                                         load_slew(i))
                                : 0;
                        candidate.covered_tns_gain +=
                            profile->second.gain(gains[i] + constraint_gain);
                        candidate.covered_endpoints += profile->second.size();
                    }
                }
                candidate.affected_endpoints = forecast.affected_endpoints;
                candidate.endpoints = net_endpoints;
                candidate.objective_wns = objective_wns;
                candidate.objective_tns = objective_tns;
                candidate.feedback_key = actionKey(candidate);
                candidate.feedback_context = boundary_key;
                candidate.group_key = group_key;
                candidate.load_group_key = load_group_key;
                variants.push_back(std::move(candidate));
            };

        // DAP Pure Driver Resize / VT Swap (no buffer inserted).
        if (options.use_dap && options.common.actions.resize &&
            driver_candidates.size() > 1) {
            const std::string resize_group_key =
                path_detail::actionFingerprint(std::to_string(state.net->getId()),
                                               {}, false) +
                "@resize";
            for (size_t d = 1; d < driver_candidates.size(); ++d) {
                auto& drv = driver_candidates[d];
                float drv_cap_limit = detail::kInf;
                bool cap_exists = false;
                drv.model.output->capacitanceLimit(sta::MinMax::max(), drv_cap_limit,
                                                   cap_exists);
                if (!cap_exists) {
                    drv.model.cell->libertyLibrary()->defaultMaxCapacitance(
                        drv_cap_limit, cap_exists);
                }
                if (!cap_exists) {
                    drv_cap_limit = detail::kInf;
                }
                const float eff_cap_limit = drv_cap_limit * (1 - options.common.margin);
                if (options.common.tolerances.check_drv &&
                    state.capacitance > eff_cap_limit) {
                    continue;
                }
                const auto [drv_delay, drv_slew] =
                    driver_timing(drv, state.capacitance);
                if (!std::isfinite(drv_delay) || !std::isfinite(drv_slew)) {
                    continue;
                }
                const double net_driver_gain =
                    double(before_delay) - double(drv_delay) - drv.dap_penalty;
                PathBufferCandidate candidate;
                candidate.net = state.net;
                candidate.recovery = recovery;
                candidate.master = nullptr;
                candidate.location = {dx, dy};
                candidate.slack = metrics.setup_wns;
                candidate.predicted_gain = float(net_driver_gain);
                candidate.driver_replacement = CellReplacement{driver_inst, drv.master};
                std::vector<float> gains(state.loads.size());
                double side_wns_after = 0;
                for (size_t i = 0; i < state.loads.size(); ++i) {
                    double gain = net_driver_gain;
                    auto& gate = gate_responses[i];
                    if (gate.state) {
                        const float new_input = std::max(
                            0.0f, gate.state->input_slew + drv_slew - before_slew);
                        auto [gate_it, uncached_gate] =
                            gate.delay_cache.emplace(new_input, 0);
                        if (uncached_gate) {
                            gate_it->second = gate.delay(new_input);
                        }
                        if (std::isfinite(gate.before) &&
                            std::isfinite(gate_it->second)) {
                            gain += gate.before - gate_it->second;
                        }
                    }
                    gains[i] = float(gain);
                    if (std::isfinite(slacks[i])) {
                        side_wns_after =
                            std::min(side_wns_after, double(slacks[i]) + gains[i]);
                    }
                }
                const double drv_excess = std::max(
                    {0.0,
                     state.slew_limit > 0 && std::isfinite(state.slew_limit)
                         ? double(drv_slew) / state.slew_limit - 1.0
                         : 0.0,
                     std::isfinite(eff_cap_limit) && eff_cap_limit > 0
                         ? double(state.capacitance) / eff_cap_limit - 1.0
                         : 0.0});
                finalize_candidate(
                    candidate, gains, [&](size_t) { return drv_slew; },
                    side_wns_after, drv_excess, resize_group_key, resize_group_key);
            }
        }

        if (options.common.actions.buffer) {
        for (const auto& group : load_groups) {
            std::vector<bool> selected(state.loads.size(), false);
            std::vector<odb::dbObject*> group_loads;
            double selected_cap = 0, removed_length = 0, weight = 0;
            long long x = 0, y = 0;
            for (auto i : group) {
                selected[i] = true;
                group_loads.push_back(state.loads[i].term);
                selected_cap += state.loads[i].capacitance;
                weight += fanoutWeight(network, state.loads[i].term);
                removed_length += distance(dx, dy, state.loads[i].x, state.loads[i].y);
                x += state.loads[i].x;
                y += state.loads[i].y;
            }
            std::sort(group_loads.begin(), group_loads.end(), [](auto* a, auto* b) {
                return std::less<const void*>{}(a, b);
            });
            path_detail::ActionNode load_group;
            for (auto* load : group_loads) {
                load_group.terminals.push_back(terminalKey(load));
            }
            const auto load_group_key = path_detail::actionFingerprint(
                std::to_string(state.net->getId()), {load_group}, false);
            const int cx = int(x / group.size()), cy = int(y / group.size());
            std::set<std::pair<int, int>> locations{
                {cx, cy},
                {dx, dy},
                {int((static_cast<long long>(dx) + cx) / 2),
                 int((static_cast<long long>(dy) + cy) / 2)}};
            std::map<std::pair<int, int>, const GrTreeCut*> gr_cuts_at_loc;
            if (gr_info.valid) {
                if (const auto it = gr_info.cuts_by_group.find(group);
                    it != gr_info.cuts_by_group.end()) {
                    for (const auto& cut : it->second) {
                        locations.insert({cut.location.x, cut.location.y});
                        gr_cuts_at_loc[{cut.location.x, cut.location.y}] = &cut;
                    }
                }
                if (group.size() == state.loads.size()) {
                    for (const auto& pt : gr_info.trunk_points) {
                        locations.insert({pt.x, pt.y});
                    }
                }
            }
            for (const auto& [bx, by] : locations) {
                const GrTreeCut* gr_cut = nullptr;
                if (const auto it = gr_cuts_at_loc.find({bx, by});
                    it != gr_cuts_at_loc.end()) {
                    gr_cut = it->second;
                }
                const double upstream_length = distance(dx, dy, bx, by);
                double downstream_length = 0;
                for (auto i : group) {
                    downstream_length +=
                        distance(bx, by, state.loads[i].x, state.loads[i].y);
                }
                const float buffer_cap =
                    gr_cut ? float(gr_cut->downstream_c)
                           : float(selected_cap + cap_per_length * downstream_length);
                size_t buffer_index = 0;
                for (const auto& buffer : analysis.bufferChoices()) {
                    const auto [cap_limit, fanout_limit, cell_slew_limit] =
                        buffer_limits[buffer_index++];
                    std::shared_ptr<const PathTree> tree;
                    // Whole-net trees are a separate physical candidate. Other
                    // load groups retain the existing single-buffer search.
                    if (options.tree_candidates && group.size() == state.loads.size() &&
                        (buffer_cap > cap_limit || weight > fanout_limit)) {
                        const auto tree_start = std::chrono::steady_clock::now();
                        auto plan =
                            planPathTree(state, buffer, sta, {bx, by}, cap_per_length,
                                         cap_limit, fanout_limit);
                        collection.tree_ms += std::chrono::duration<double, std::milli>(
                            std::chrono::steady_clock::now() - tree_start).count();
                        if (plan.nodes.empty()) {
                            if (options.common.tolerances.check_drv) {
                                continue;
                            }
                        } else {
                            tree = std::make_shared<PathTree>(std::move(plan));
                        }
                    } else if (options.common.tolerances.check_drv &&
                               buffer_cap > cap_limit) {
                        continue;
                    }
                    const double buf_cin = double(buffer.input->capacitance());
                    const float new_cap =
                        gr_cut
                            ? float(std::max(0.0, double(state.capacitance) -
                                                      gr_cut->downstream_c) +
                                    buf_cin)
                            : float(std::max(0.0, double(state.capacitance) -
                                                      selected_cap -
                                                      removed_length * cap_per_length) +
                                    buf_cin + upstream_length * cap_per_length);

                    // Choose driver candidates to pair with this buffer plan:
                    // always original driver, plus (when DAP enabled) up to top 2
                    // resized drivers that beat original on (driver_delay + dap_penalty).
                    std::vector<size_t> active_drivers{0};
                    const auto [orig_drv_delay, orig_drv_slew] =
                        driver_timing(driver_candidates[0], new_cap);
                    if (options.use_dap && options.common.actions.resize &&
                        driver_candidates.size() > 1 &&
                        std::isfinite(orig_drv_delay)) {
                        struct RankedDriver {
                            size_t idx = 0;
                            double cost = 0.0;
                        };
                        std::vector<RankedDriver> better_drivers;
                        for (size_t d = 1; d < driver_candidates.size(); ++d) {
                            const auto [dd, ds] =
                                driver_timing(driver_candidates[d], new_cap);
                            if (!std::isfinite(dd) || !std::isfinite(ds)) {
                                continue;
                            }
                            const double cost =
                                double(dd) + driver_candidates[d].dap_penalty;
                            if (cost + 1e-15 < double(orig_drv_delay)) {
                                better_drivers.push_back({d, cost});
                            }
                        }
                        std::sort(better_drivers.begin(), better_drivers.end(),
                                  [](const RankedDriver& a, const RankedDriver& b) {
                                      if (a.cost != b.cost) {
                                          return a.cost < b.cost;
                                      }
                                      return a.idx < b.idx;
                                  });
                        const size_t keep = std::min<size_t>(better_drivers.size(), 2);
                        for (size_t k = 0; k < keep; ++k) {
                            active_drivers.push_back(better_drivers[k].idx);
                        }
                    }

                    const double extra_buf_area_um2 =
                        double(tree ? tree->nodes.size() : 1) *
                        (buffer.area / dbu_sq);
                    const double buf_area_penalty =
                        options.use_dap
                            ? (options.dap_area_weight * 1e-12) * extra_buf_area_um2
                            : 0.0;

                    for (const size_t drv_idx : active_drivers) {
                        auto& drv = driver_candidates[drv_idx];
                        const auto [driver_delay, driver_slew] =
                            driver_timing(drv, new_cap);
                        const auto [buffer_delay, buffer_slew] =
                            analysis.predictedTiming(
                                buffer, tree ? tree->nodes.back().cap : buffer_cap,
                                driver_slew);
                        if (!std::isfinite(driver_delay) ||
                            !std::isfinite(buffer_delay) ||
                            !std::isfinite(buffer_slew) ||
                            !std::isfinite(driver_slew)) {
                            continue;
                        }
                        const double total_dap_penalty =
                            drv.dap_penalty + buf_area_penalty;
                        PathBufferCandidate candidate;
                        candidate.net = state.net;
                        candidate.recovery = recovery;
                        candidate.loads = group_loads;
                        candidate.tree = tree;
                        candidate.master = buffer.master;
                        candidate.location = {bx, by};
                        candidate.slack = metrics.setup_wns;
                        candidate.predicted_gain =
                            float(double(before_delay) - double(driver_delay) -
                                  total_dap_penalty);
                        if (!drv.is_original) {
                            candidate.driver_replacement =
                                CellReplacement{driver_inst, drv.master};
                        }
                        std::vector<float> gains(state.loads.size());
                        double side_wns_after = 0;
                        PathTreeTiming tree_timing;
                        if (tree) {
                            const auto tree_start = std::chrono::steady_clock::now();
                            double r = 0;
                            for (double value : wire_resistance) {
                                r += value;
                            }
                            r /= std::max(size_t(1), wire_resistance.size());
                            const double tree_up_delay =
                                gr_cut ? std::max(0.0,
                                                  gr_cut->upstream_elmore -
                                                      gr_cut->upstream_r *
                                                          (gr_cut->downstream_c -
                                                           buf_cin))
                                       : r * upstream_length * new_cap;
                            tree_timing = predictPathTree(
                                analysis, state, buffer, *tree, driver_slew,
                                tree_up_delay, r);
                            collection.tree_ms +=
                                std::chrono::duration<double, std::milli>(
                                    std::chrono::steady_clock::now() - tree_start)
                                    .count();
                            if (std::any_of(tree_timing.delay.begin(),
                                            tree_timing.delay.end(),
                                            [](float v) { return !std::isfinite(v); }) ||
                                std::any_of(tree_timing.slew.begin(),
                                            tree_timing.slew.end(),
                                            [](float v) { return !std::isfinite(v); })) {
                                continue;
                            }
                        }
                        const double gr_up_elmore =
                            gr_cut
                                ? std::max(0.0,
                                           gr_cut->upstream_elmore -
                                               gr_cut->upstream_r *
                                                   (gr_cut->downstream_c - buf_cin))
                                : 0.0;
                        for (size_t i = 0; i < state.loads.size(); ++i) {
                            const auto& load = state.loads[i];
                            // Effective branch R is calibrated from extracted
                            // Elmore (or 3D GR wire+via RC when available).
                            const double resistance_per_length = wire_resistance[i];
                            double new_wire_delay =
                                elmore[i] *
                                (state.capacitance > 0 ? new_cap / state.capacitance
                                                       : 1);
                            if (selected[i]) {
                                if (gr_cut) {
                                    const double down_elmore = std::max(
                                        0.0, gr_info.load_elmore[i] -
                                                 gr_cut->upstream_elmore);
                                    new_wire_delay = gr_up_elmore + down_elmore;
                                } else {
                                    new_wire_delay =
                                        resistance_per_length *
                                        (upstream_length * new_cap +
                                         distance(bx, by, load.x, load.y) * buffer_cap);
                                }
                            }
                            gains[i] =
                                candidate.predicted_gain + elmore[i] -
                                (tree ? tree_timing.delay[i]
                                      : new_wire_delay +
                                            (selected[i] ? buffer_delay : 0));
                            // Include the first downstream gate's slew response.
                            auto& gate = gate_responses[i];
                            if (gate.state) {
                                const float new_input =
                                    std::max(0.0f, gate.state->input_slew +
                                                       (tree          ? tree_timing.slew[i]
                                                        : selected[i] ? buffer_slew
                                                                      : driver_slew) -
                                                       before_slew);
                                auto [gate_it, uncached_gate] =
                                    gate.delay_cache.emplace(new_input, 0);
                                if (uncached_gate) {
                                    gate_it->second = gate.delay(new_input);
                                }
                                if (std::isfinite(gate.before) &&
                                    std::isfinite(gate_it->second)) {
                                    gains[i] += gate.before - gate_it->second;
                                }
                            }
                            if (std::isfinite(slacks[i])) {
                                side_wns_after = std::min(
                                    side_wns_after, double(slacks[i]) + gains[i]);
                            }
                        }
                        const double slew_limit =
                            std::min(cell_slew_limit, state.slew_limit);
                        const double peak_slew =
                            tree ? tree_timing.max_slew
                                 : std::max(driver_slew, buffer_slew);
                        const double peak_cap =
                            tree ? tree_timing.max_cap : buffer_cap;
                        const double elec_excess = std::max(
                            {0.0, slew_limit > 0 ? peak_slew / slew_limit - 1 : 0,
                             cap_limit > 0 ? peak_cap / cap_limit - 1 : 0});
                        const std::string group_key =
                            (tree || candidate.driver_replacement)
                                ? actionKey(candidate, false)
                                : load_group_key;
                        finalize_candidate(
                            candidate, gains,
                            [&](size_t i) {
                                return tree          ? tree_timing.slew[i]
                                       : selected[i] ? buffer_slew
                                                     : driver_slew;
                            },
                            side_wns_after, elec_excess, group_key, load_group_key);
                    }
                }
            }
        }
        }
        feedback.select(variants);
        const auto cone = options.batch_size > 1 ? downstreamCone(state.net, network)
                                                 : std::vector<odb::dbInst*>{};
        for (size_t i = 0; i < variants.size(); ++i) {
            variants[i].variant_rank = i;
            variants[i].cone = cone;
            collection.candidates.push_back(std::move(variants[i]));
        }
    }
    // Diversify nets before retrying another cell/location on the same net.
    std::stable_sort(collection.candidates.begin(), collection.candidates.end(),
                     PathPolicy::order);
    return collection;
}

CandidateCollection collectCandidates(detail::DesignAnalysis& analysis, sta::dbSta* sta,
                                      const std::vector<NetState>& states,
                                      const PathSearchOptions& options,
                                      const DesignMetrics& metrics,
                                      PathPolicy& feedback,
                                      rsz::Resizer* resizer) {
    auto result = generatePathCandidates(analysis, sta, states, options, metrics,
                                         feedback, resizer);
    // Keep the best-ranked objective for an identical physical action. Pins
    // from either query remain valid; PathEnd pointers would not survive it.
    std::unordered_set<std::string> actions;
    auto end = std::remove_if(result.candidates.begin(), result.candidates.end(),
                              [&](const auto& c) {
                                  if (actions.insert(c.feedback_key).second) {
                                      return false;
                                  }
                                  ++result.duplicate_candidates;
                                  return true;
                              });
    result.candidates.erase(end, result.candidates.end());
    return result;
}

} // namespace path_detail

std::vector<PathCandidate>
PathSearch::generateCandidates(odb::dbBlock* block, sta::dbSta* sta,
                               const PathSearchOptions& options,
                               const DesignConstraints& constraints,
                               rsz::Resizer* resizer) {
    using namespace path_detail;
    options.validate();
    if (!block || !sta || sta->getDbNetwork()->block() != block ||
        sta->scenes().size() != 1) {
        throw std::invalid_argument(
            "Path candidates require one live OpenDB/STA scene");
    }
    detail::DesignAnalysis analysis(block, sta, options.common, constraints);
    DesignMetrics metrics;
    const auto states = analysis.analyze(metrics, true);
    unsigned inserted_buffers = 0;
    PathSearchStatistics statistics;
    PathSearchState snapshot{metrics, metrics, inserted_buffers, statistics};
    PathPolicy policy{options, snapshot};
    const auto candidates = policy.collect(analysis, sta, states, metrics, resizer);
    std::vector<PathCandidate> result;
    result.reserve(candidates.candidates.size());
    for (const auto& candidate : candidates.candidates) {
        result.push_back({bufferPlan(candidate), candidate.slack,
                          candidate.predicted_wns_gain, candidate.predicted_tns_gain,
                          candidate.recovery});
    }
    return result;
}

} // namespace ecc

namespace ecc::path_detail {
std::string terminalKey(odb::dbObject* term) {
    return std::to_string(int(term->getObjectType())) + '/' +
           std::to_string(term->getId());
}

std::string actionKey(const PathBufferCandidate& candidate, bool physical) {
    const std::string master =
        candidate.master
            ? (std::to_string(candidate.master->getLib()->getId()) + '/' +
               std::to_string(candidate.master->getId()))
            : std::string{};
    std::vector<path_detail::ActionNode> nodes;
    if (candidate.tree) {
        for (const auto& node : candidate.tree->nodes) {
            path_detail::ActionNode out{
                master, node.location.x, node.location.y, {}, node.children};
            for (auto index : node.loads) {
                out.terminals.push_back(
                    terminalKey(candidate.tree->terminals.at(index)));
            }
            nodes.push_back(std::move(out));
        }
    } else if (candidate.master) {
        path_detail::ActionNode out{
            master, candidate.location.x, candidate.location.y, {}, {}};
        for (auto* load : candidate.loads) {
            out.terminals.push_back(terminalKey(load));
        }
        nodes.push_back(std::move(out));
    }
    std::string key = path_detail::actionFingerprint(
        std::to_string(candidate.net->getId()), nodes, physical);
    if (candidate.driver_replacement && candidate.driver_replacement->master) {
        if (physical) {
            auto* drv_master = candidate.driver_replacement->master;
            key += "@drv=" + std::to_string(drv_master->getLib()->getId()) + '/' +
                   std::to_string(drv_master->getId());
        } else {
            key += "@drv";
        }
    }
    return key;
}

const DesignMetrics& globalGainReference(const PathSearchOptions& options,
                                         const DesignMetrics& initial,
                                         const DesignMetrics& current) {
    return options.gain_scope == ecc::PathGainScope::CurrentGlobal ? current : initial;
}

PathGainThreshold gainThreshold(const PathSearchOptions& options,
                                const DesignMetrics& initial,
                                const DesignMetrics& current, double endpoint_wns,
                                double endpoint_tns) {
    const auto& reference = globalGainReference(options, initial, current);
    const bool local = options.gain_scope == PathGainScope::Endpoints;
    const auto floor = [&](double value) {
        return std::max(double(options.min_improvement),
                        std::abs(value) * options.min_relative_improvement);
    };
    return {std::max(floor(local ? endpoint_wns : double(reference.setup_wns)),
                     double(options.common.tolerances.wns_absolute)),
            std::max(floor(local ? endpoint_tns : double(reference.setup_tns)),
                     double(detail::tnsTolerance(
                         local ? float(endpoint_tns) : current.setup_tns,
                         options.common.tolerances)))};
}

PathGainThreshold rankingScale(const PathSearchOptions& options,
                               const DesignMetrics& initial,
                               const DesignMetrics& current, double endpoint_wns,
                               double endpoint_tns) {
    const auto& reference = globalGainReference(options, initial, current);
    const bool local = options.gain_scope == PathGainScope::Endpoints;
    // Preserve the historical ranking weights independently of acceptance.
    // These units normalize predictions; they are not minimum accepted gains.
    const auto scale = [](double value) { return std::max(1e-13, std::abs(value) * .001); };
    return {scale(local ? endpoint_wns : reference.setup_wns),
            scale(local ? endpoint_tns : reference.setup_tns)};
}

bool setupImproved(PathGainThreshold floor,
                   double before_wns, double before_tns, double after_wns,
                   double after_tns, bool allow_closure) {
    const bool closed = allow_closure && before_wns < 0 && after_wns >= 0 &&
                        after_tns >= 0;
    return closed || after_wns > before_wns + floor.wns ||
           after_tns > before_tns + floor.tns;
}

PathProgress::PathProgress(const PathSearchOptions& options,
                           const DesignMetrics& initial)
    : options_(options), reference_wns_(initial.setup_wns),
      reference_tns_(initial.setup_tns),
      remaining_(options.search_patience.value_or(0)) {}

void PathProgress::observe(const DesignMetrics& committed, bool accepted) {
    if (!options_.search_patience) {
        return;
    }
    remaining_ -= 1;
    if (!accepted) {
        return;
    }
    if (committed.setup_wns >= 0 && committed.setup_tns >= 0) {
        remaining_ = *options_.search_patience;
        return;
    }
    const auto& tolerance = options_.common.tolerances;
    const PathGainThreshold required{
        std::max(std::abs(reference_wns_) * options_.progress_fraction,
                 double(tolerance.wns_absolute)),
        std::max(std::abs(reference_tns_) * options_.progress_fraction,
                 double(detail::tnsTolerance(float(reference_tns_), tolerance)))};
    const auto credit = [](double before, double after, double scale) {
        if (after <= before) {
            return 0.0;
        }
        return scale > 0 ? (after - before) / scale
                         : std::numeric_limits<double>::infinity();
    };
    remaining_ = std::min(double(*options_.search_patience),
                         remaining_ + std::max(
                             credit(reference_wns_, committed.setup_wns, required.wns),
                             credit(reference_tns_, committed.setup_tns, required.tns)));
    // Numerical non-regression tolerances may permit a tiny loss. Recovering
    // that loss must not earn the same progress twice.
    reference_wns_ = std::max(reference_wns_, double(committed.setup_wns));
    reference_tns_ = std::max(reference_tns_, double(committed.setup_tns));
}

bool PathProgress::exhausted() const {
    return options_.search_patience && remaining_ < 1;
}

bool gainOrder(const PathBufferCandidate& a, const PathBufferCandidate& b) {
    if (a.predicted_wns_gain != b.predicted_wns_gain) {
        return a.predicted_wns_gain > b.predicted_wns_gain;
    }
    if (a.predicted_tns_gain != b.predicted_tns_gain) {
        return a.predicted_tns_gain > b.predicted_tns_gain;
    }
    // Competing unchanged paths can cap both endpoint forecasts at the same
    // value. Preserve the affected-path margin before comparing edit cost;
    // equal capped forecasts do not imply equal timing benefit.
    if (a.quality.path_gain != b.quality.path_gain) {
        return a.quality.path_gain > b.quality.path_gain;
    }
    if (a.quality.electrical_excess != b.quality.electrical_excess) {
        return a.quality.electrical_excess < b.quality.electrical_excess;
    }
    const auto count_a = a.bufferCount();
    const auto count_b = b.bufferCount();
    if (count_a != count_b) {
        return count_a < count_b;
    }
    const double area_a = candidateAddedArea(a);
    const double area_b = candidateAddedArea(b);
    if (area_a != area_b) {
        return area_a < area_b;
    }
    const std::string master_a = a.master ? a.master->getName() : std::string{};
    const std::string master_b = b.master ? b.master->getName() : std::string{};
    const std::string drv_a =
        (a.driver_replacement && a.driver_replacement->master)
            ? a.driver_replacement->master->getName()
            : std::string{};
    const std::string drv_b =
        (b.driver_replacement && b.driver_replacement->master)
            ? b.driver_replacement->master->getName()
            : std::string{};
    return std::make_tuple(a.net->getName(), master_a, drv_a, a.location.x,
                           a.location.y, a.loads) <
           std::make_tuple(b.net->getName(), master_b, drv_b, b.location.x,
                           b.location.y, b.loads);
}

PathPolicy::PathPolicy(const PathSearchOptions& policy, PathSearchState statistics)
    : options(policy), result(statistics) {
}
PathPolicy::~PathPolicy() = default;

bool PathPolicy::reuseRejections() const {
    return options.reuse_rejections && options.failure_cache && options.batch_size == 1;
}

CandidateCollection PathPolicy::collect(detail::DesignAnalysis& analysis,
                                        sta::dbSta* sta,
                                        const std::vector<detail::NetState>& states,
                                        const DesignMetrics& metrics,
                                        rsz::Resizer* resizer) {
    auto collected =
        collectCandidates(analysis, sta, states, options, metrics, *this, resizer);
    result.statistics.sampling_ms += collected.sampling_ms;
    result.statistics.tree_ms += collected.tree_ms;
    return collected;
}

const DelayPenaltyTable& PathPolicy::dapTable(const detail::DesignAnalysis& analysis,
                                              double dbu_per_micron) {
    if (!dap_table.has_value()) {
        dap_table = buildDelayPenaltyTable(analysis, dbu_per_micron);
    }
    return *dap_table;
}

void PathPolicy::beginCollection() {
    electrical_reserve.clear();
}
bool PathPolicy::hasFailure(const PathBufferCandidate& candidate) const {
    return failures.find(candidate.feedback_key) != nullptr;
}
unsigned PathPolicy::generationIndex() const {
    return generation;
}

double PathPolicy::tnsEstimate(const PathBufferCandidate& c) const {
    return options.endpoint_coverage &&
                   options.gain_scope != ecc::PathGainScope::Endpoints
               ? c.covered_tns_gain
               : c.predicted_tns_gain;
}

path_detail::ExplorationFrontier::Decision
PathPolicy::explore(const PathBufferCandidate& c) {
    using Decision = path_detail::ExplorationFrontier::Decision;
    if (!options.adaptive_search || options.batch_size != 1) {
        return Decision::Explore;
    }
    const bool local = options.gain_scope == ecc::PathGainScope::Endpoints;
    const auto floor = gainThreshold(options, result.before, result.after,
                                     c.objective_wns, c.objective_tns);
    const double wns_floor = floor.wns;
    const double tns_floor = std::max(
        floor.tns,
        double(detail::tnsTolerance(local ? c.objective_tns : result.after.setup_tns,
                                    options.common.tolerances)));
    return frontiers[c.group_key].decide({c.predicted_wns_gain, c.predicted_tns_gain},
                                         {wns_floor, tns_floor});
}

void PathPolicy::committed() {
    ++generation;
    // Even a distant commit can change an alternative path or placement.
    // Reopen every frontier rather than treating a structural hint as an
    // exact cross-generation dependency certificate.
    frontiers.clear();
}

void PathPolicy::rank(PathBufferCandidate& candidate, bool count) {
    candidate.family_attempts =
        options.diversify ? (options.group_schedule
                                 ? group_coverage.attempts(candidate.load_group_key,
                                                           *candidate.feedback_context)
                                 : coverage.attempts(candidate.group_key, generation))
                          : 0;
    candidate.ranked_wns_gain = candidate.predicted_wns_gain;
    candidate.ranked_tns_gain = tnsEstimate(candidate);
    if (options.calibrate) {
        const auto found = models.find(candidate.group_key);
        if (found != models.end() &&
            found->second.context == *candidate.feedback_context) {
            candidate.ranked_wns_gain =
                found->second.wns.predict(candidate.predicted_wns_gain);
            candidate.ranked_tns_gain =
                found->second.tns.predict(tnsEstimate(candidate));
            if (count) {
                ++result.statistics.calibrated_candidates;
            }
        }
    }
    const auto [wns_scale, tns_scale] =
        rankingScale(options, result.before, result.after, candidate.objective_wns,
                     candidate.objective_tns);
    candidate.rank_score = std::max(candidate.ranked_wns_gain / wns_scale,
                                    candidate.ranked_tns_gain / tns_scale);
    const auto [wns_floor, tns_floor] =
        gainThreshold(options, result.before, result.after, candidate.objective_wns,
                      candidate.objective_tns);
    candidate.deferred_retry =
        options.failure_cache &&
        failures.status(candidate.feedback_key, *candidate.feedback_context,
                        generation) == path_detail::Retry::Deferred &&
        !failures.opportunityChanged(
            candidate.feedback_key, candidate.predicted_wns_gain,
            candidate.predicted_tns_gain, wns_floor, tns_floor);
    const bool regression =
        candidate.ranked_wns_gain < -options.common.tolerances.wns_absolute ||
        candidate.ranked_tns_gain <
            -detail::tnsTolerance(result.after.setup_tns, options.common.tolerances);
    candidate.feedback_priority =
        (candidate.deferred_retry ? 2 : 0) + unsigned(regression);
}
bool PathPolicy::order(const PathBufferCandidate& a, const PathBufferCandidate& b) {
    if (a.feedback_priority != b.feedback_priority) {
        return a.feedback_priority < b.feedback_priority;
    }
    if (a.electrical_retry != b.electrical_retry) {
        return a.electrical_retry;
    }
    if (a.family_attempts != b.family_attempts) {
        return a.family_attempts < b.family_attempts;
    }
    if (a.rank_score != b.rank_score) {
        return a.rank_score > b.rank_score;
    }
    if (a.ranked_wns_gain != b.ranked_wns_gain) {
        return a.ranked_wns_gain > b.ranked_wns_gain;
    }
    if (a.ranked_tns_gain != b.ranked_tns_gain) {
        return a.ranked_tns_gain > b.ranked_tns_gain;
    }
    return gainOrder(a, b);
}
void PathPolicy::select(std::vector<PathBufferCandidate>& variants) {
    std::unordered_set<std::string> actions;
    const auto end = std::remove_if(variants.begin(), variants.end(), [&](auto& c) {
        if (!actions.insert(c.feedback_key).second) {
            ++result.statistics.duplicate_candidates;
            return true;
        }
        if (options.failure_cache) {
            const auto retry =
                failures.status(c.feedback_key, *c.feedback_context, generation);
            if (retry == path_detail::Retry::Duplicate) {
                ++result.statistics.failure_cache_hits;
                return true;
            }
            if (retry == path_detail::Retry::Invalidated) {
                ++result.statistics.invalidated_failures;
            }
        }
        rank(c, true);
        if (c.deferred_retry) {
            ++result.statistics.deferred_candidates;
        }
        return false;
    });
    variants.erase(end, variants.end());
    std::stable_sort(variants.begin(), variants.end(), order);
    if (options.diversify) {
        std::unordered_map<std::string, unsigned> wave;
        for (auto& c : variants) {
            c.variant_rank =
                wave[options.group_schedule ? c.load_group_key : c.group_key]++;
        }
        std::stable_sort(variants.begin(), variants.end(),
                         [](const auto& a, const auto& b) {
                             if (a.feedback_priority != b.feedback_priority) {
                                 return a.feedback_priority < b.feedback_priority;
                             }
                             if (a.variant_rank != b.variant_rank) {
                                 return a.variant_rank < b.variant_rank;
                             }
                             return order(a, b);
                         });
    }
    // Beam selection happens after feedback and family diversification.
    // Retain deferred, previously tested actions as a final validation
    // queue even if the active beam is full. They are never blacklisted.
    unsigned active = 0;
    std::unordered_set<std::string> strengths;
    std::vector<PathBufferCandidate> selected;
    for (auto& c : variants) {
        std::string strength = c.load_group_key;
        if (c.master) {
            strength += '/' + std::to_string(c.master->getLib()->getId()) + '/' +
                        std::to_string(c.master->getId());
        }
        if (c.driver_replacement && c.driver_replacement->master) {
            strength +=
                "@d" +
                std::to_string(c.driver_replacement->master->getLib()->getId()) +
                '/' + std::to_string(c.driver_replacement->master->getId());
        }
        const bool new_strength = strengths.insert(strength).second;
        if (c.deferred_retry || active++ < options.max_candidates) {
            selected.push_back(std::move(c));
        } else if (new_strength) {
            electrical_reserve.push_back(std::move(c));
        }
    }
    variants = std::move(selected);
    std::stable_sort(variants.begin(), variants.end(), order);
}
void PathPolicy::recoverElectrical(const PathBufferCandidate& failed,
                                   const PathObservation& trial,
                                   std::vector<PathBufferCandidate>& pending,
                                   size_t next) {
    if (trial.rejection_reasons.empty() || !trial.metrics_complete ||
        !path_detail::needsFullVerification(trial.rejection_reasons)) {
        return;
    }
    PathBufferCandidate* best = nullptr;
    size_t reserve_index = electrical_reserve.size();
    const auto consider = [&](PathBufferCandidate& c) {
        if (c.load_group_key != failed.load_group_key || c.deferred_retry ||
            failures.status(c.feedback_key, *c.feedback_context, generation) ==
                path_detail::Retry::Duplicate ||
            !path_detail::betterElectricalAlternative(c.quality, failed.quality)) {
            return false;
        }
        if (!best ||
            path_detail::betterElectricalAlternative(c.quality, best->quality) ||
            (!path_detail::betterElectricalAlternative(best->quality, c.quality) &&
             order(c, *best))) {
            best = &c;
            return true;
        }
        return false;
    };
    for (size_t i = next; i < pending.size(); ++i) {
        consider(pending[i]);
    }
    for (size_t i = 0; i < electrical_reserve.size(); ++i) {
        if (consider(electrical_reserve[i])) {
            reserve_index = i;
        }
    }
    if (!best) {
        return;
    }
    best->electrical_retry = true;
    if (reserve_index != electrical_reserve.size()) {
        pending.push_back(std::move(electrical_reserve[reserve_index]));
        electrical_reserve.erase(electrical_reserve.begin() + reserve_index);
    }
}
void PathPolicy::covered(const PathBufferCandidate& plan) {
    coverage.observe(plan.group_key, generation);
    group_coverage.observe(plan.load_group_key, *plan.feedback_context);
}
void PathPolicy::observe(const PathBufferCandidate& plan,
                         const PathObservation& trial) {
    covered(plan);
    const bool local = options.gain_scope == ecc::PathGainScope::Endpoints;
    const double wns = local ? trial.objective_wns_gain : trial.wns_gain;
    const double tns = local ? trial.objective_tns_gain : trial.tns_gain;
    if (options.adaptive_search) {
        frontiers[plan.group_key].observe(
            {plan.predicted_wns_gain, plan.predicted_tns_gain}, {wns, tns},
            !trial.rejection_reasons.empty(), trial.frontier_audit);
    }
    if (options.calibrate) {
        auto& model = models[plan.group_key];
        if (model.context != *plan.feedback_context) {
            model = {*plan.feedback_context, {}, {}};
        }
        model.wns.observe(plan.predicted_wns_gain, wns);
        model.tns.observe(tnsEstimate(plan), tns);
        ++result.statistics.feedback_updates;
    }
    if (!trial.rejection_reasons.empty() && options.failure_cache) {
        failures.record(plan.feedback_key,
                        {*plan.feedback_context, trial.rejection_reasons, generation,
                         wns, tns, plan.predicted_wns_gain, plan.predicted_tns_gain});
    }
}

void PathPolicy::screen(std::vector<PathBufferCandidate>& candidates) {
    if (options.min_relative_improvement > 0) {
        const auto end = std::remove_if(
            candidates.begin(), candidates.end(), [&](const auto& candidate) {
                const bool local = options.gain_scope == ecc::PathGainScope::Endpoints;
                const auto [candidate_wns_floor, candidate_tns_floor] =
                    gainThreshold(options, result.before, result.after,
                                  candidate.objective_wns, candidate.objective_tns);
                // The largest possible improvement is reaching
                // zero negative slack. Sampled forecasts are
                // NOT upper bounds and must not prune actions.
                const double wns_bound = std::abs(
                    local ? candidate.objective_wns : double(result.after.setup_wns));
                const double tns_bound = std::abs(
                    local ? candidate.objective_tns : double(result.after.setup_tns));
                return !(wns_bound > candidate_wns_floor ||
                         tns_bound > candidate_tns_floor);
            });
        result.statistics.screened_candidates += std::distance(end, candidates.end());
        candidates.erase(end, candidates.end());
    }
}

PathSchedule::PathSchedule(std::vector<PathBufferCandidate> candidates,
                           const PathSearchOptions& policy, PathSearchState statistics,
                           PathPolicy& learning)
    : plans(std::move(candidates)), options(policy), result(statistics),
      policy(learning), width(std::min(size_t(options.batch_size), plans.size())) {
}

std::string PathSchedule::topologyKey(const PathBufferCandidate& plan) {
    auto copy = plan;
    copy.location = {0, 0};
    return actionKey(copy);
}

void PathSchedule::fanoutRejected(const PathBufferCandidate& plan) {
    // Fanout feasibility does not change with buffer position on this snapshot.
    infeasible_topologies.insert(topologyKey(plan));
}

void PathSchedule::reopen() {
    const auto end =
        std::remove_if(suspended.begin(), suspended.end(), [&](auto& plan) {
            if (policy.explore(plan) == ExplorationFrontier::Decision::Suspend) {
                return false;
            }
            plans.push_back(std::move(plan));
            ++result.statistics.frontier_reopened;
            return true;
        });
    suspended.erase(end, suspended.end());
}

void PathSchedule::rerank() {
    if (!hasNext()) {
        return;
    }
    for (size_t i = cursor; i < plans.size(); ++i) {
        policy.rank(plans[i]);
    }
    std::stable_sort(plans.begin() + cursor, plans.end(), PathPolicy::order);
}

void PathSchedule::backoff() {
    if (width > 1) {
        // Rejecting an aggregate says nothing about each member. Retry singles
        // directly, rather than spending STA trials on 8 -> 4 -> 2 subsets.
        width = 1;
        single_candidate_mode = true;
    } else {
        ++cursor;
        if (hasNext()) {
            width = single_candidate_mode
                        ? 1
                        : std::min(size_t(options.batch_size), plans.size() - cursor);
        }
    }
}

void PathSchedule::skipBatch() {
    cursor += width;
    if (hasNext()) {
        width = std::min(size_t(options.batch_size), plans.size() - cursor);
    }
}

bool PathSchedule::prepareNext() {
    frontier_audit = false;
    if (width == 1) {
        const auto decision = policy.explore(plans[cursor]);
        if (decision == ExplorationFrontier::Decision::Suspend) {
            ++result.statistics.frontier_suspended;
            suspended.push_back(std::move(plans[cursor]));
            backoff();
            return false;
        }
        frontier_audit = decision == ExplorationFrontier::Decision::Audit;
    }
    return true;
}

PathBatch PathSchedule::selectBatch(double area_limit) {
    PathBatch batch;
    std::unordered_set<odb::dbNet*> touched_nets;
    std::unordered_set<odb::dbInst*> touched_cone;

    for (size_t i = cursor; i < std::min(cursor + width, plans.size()); ++i) {
        const auto& plan = plans[i];
        const unsigned count = plan.bufferCount();
        const double plan_area = candidateAddedArea(plan);
        if (options.fanout_repair && options.common.tolerances.check_drv &&
            count > 0 && infeasible_topologies.contains(topologyKey(plan))) {
            ++result.statistics.fanout_precheck_rejections;
            continue;
        }
        const bool conflict =
            std::any_of(plan.cone.begin(), plan.cone.end(),
                        [&](auto* inst) { return touched_cone.contains(inst); });
        if (conflict || touched_nets.contains(plan.net) ||
            result.after.area + batch.area + plan_area > area_limit ||
            (count > 0 &&
             batch.buffers + count >
                 remainingBufferBudget(options.max_inserted_buffers,
                                       result.inserted_buffers))) {
            continue;
        }
        batch.indices.push_back(i);
        touched_nets.insert(plan.net);
        touched_cone.insert(plan.cone.begin(), plan.cone.end());
        batch.area += plan_area;
        batch.buffers += count;
    }
    return batch;
}

void PathSchedule::observe(const PathBatch& batch, const PathObservation& trial) {
    // Aggregate gains cannot be attributed to individual candidates.
    if (batch.indices.size() == 1) {
        policy.observe(plans[batch.indices.front()], trial);
    }
}

void PathSchedule::recoverElectrical(const PathBatch& batch,
                                     const PathObservation& trial) {
    if (batch.indices.size() == 1) {
        policy.recoverElectrical(plans[batch.indices.front()], trial, plans,
                                 cursor + 1);
    }
}

void PathSchedule::rejected() {
    backoff();
    // An underestimated probe may reopen earlier suspended siblings, even
    // when the active queue has just become empty.
    reopen();
    rerank();
}

} // namespace ecc::path_detail

namespace ecc::path_detail {
void EndpointSlackProfile::add(double slack) {
    if (std::isfinite(slack)) {
        slacks_.push_back(slack);
    }
}

void EndpointSlackProfile::finish() {
    std::sort(slacks_.begin(), slacks_.end());
    prefix_.assign(slacks_.size() + 1, 0);
    for (size_t i = 0; i < slacks_.size(); ++i) {
        prefix_[i + 1] = prefix_[i] + slacks_[i];
    }
    before_ = negativeSum(0);
}

double EndpointSlackProfile::gain(double delay_gain) const {
    return negativeSum(delay_gain) - before_;
}

size_t EndpointSlackProfile::size() const {
    return slacks_.size();
}

double EndpointSlackProfile::negativeSum(double gain) const {
    const auto count =
        std::lower_bound(slacks_.begin(), slacks_.end(), -gain) - slacks_.begin();
    return prefix_.at(count) + count * gain;
}

unsigned ContextCoverage::attempts(const std::string& family,
                                   const std::string& context) const {
    const auto it = counts_.find(family);
    return it != counts_.end() && it->second.context == context ? it->second.attempts
                                                                : 0;
}

void ContextCoverage::observe(const std::string& family, const std::string& context) {
    auto& count = counts_[family];
    if (count.context != context) {
        count = {context, 0};
    }
    ++count.attempts;
}

void GainCalibration::observe(double predicted, double measured) {
    if (!std::isfinite(predicted) || !std::isfinite(measured)) {
        return;
    }
    xx += predicted * predicted;
    xy += predicted * measured;
    measured_sum += measured;
    ++samples;
}

double GainCalibration::predict(double raw) const {
    return xx > 0 ? raw * xy / xx : samples ? measured_sum / samples : raw;
}

ExplorationFrontier::Decision ExplorationFrontier::decide(Gains predicted,
                                                          Gains floor) const {
    if (!finite(predicted) || !finite(floor)) {
        return Decision::Explore;
    }
    const bool dominated =
        std::any_of(rejected_.begin(), rejected_.end(), [&](Gains p) {
            return p.wns >= predicted.wns && p.tns >= predicted.tns;
        });
    if (!dominated || predicted.wns + error_.wns > floor.wns ||
        predicted.tns + error_.tns > floor.tns) {
        return Decision::Explore;
    }
    return audited_ ? Decision::Suspend : Decision::Audit;
}

void ExplorationFrontier::observe(Gains predicted, Gains actual, bool rejected,
                                  bool audit) {
    if (!finite(predicted) || !finite(actual)) {
        audited_ = false;
        return;
    }
    const Gains next{std::max(error_.wns, actual.wns - predicted.wns),
                     std::max(error_.tns, actual.tns - predicted.tns)};
    const bool expanded = next.wns > error_.wns || next.tns > error_.tns;
    error_ = next;
    if (expanded || !rejected) {
        audited_ = false;
    } else if (audit) {
        audited_ = true;
    }
    if (rejected) {
        // Keep the Pareto frontier rather than every near-identical probe.
        if (std::any_of(rejected_.begin(), rejected_.end(), [&](Gains p) {
                return p.wns >= predicted.wns && p.tns >= predicted.tns;
            })) {
            return;
        }
        rejected_.erase(std::remove_if(rejected_.begin(), rejected_.end(),
                                       [&](Gains p) {
                                           return predicted.wns >= p.wns &&
                                                  predicted.tns >= p.tns;
                                       }),
                        rejected_.end());
        rejected_.push_back(predicted);
    }
}

bool ExplorationFrontier::finite(Gains p) {
    return std::isfinite(p.wns) && std::isfinite(p.tns);
}

unsigned FamilyCoverage::attempts(const std::string& family,
                                  unsigned generation) const {
    const auto it = counts_.find(family);
    return it != counts_.end() && it->second.generation == generation
               ? it->second.attempts
               : 0;
}

void FamilyCoverage::observe(const std::string& family, unsigned generation) {
    auto& count = counts_[family];
    if (count.generation != generation) {
        count = {generation, 0};
    }
    ++count.attempts;
}

Retry FailureHistory::status(const std::string& action, const std::string& context,
                             unsigned generation) const {
    const auto found = records_.find(action);
    if (found == records_.end()) {
        return Retry::Fresh;
    }
    if (found->second.context != context) {
        return Retry::Invalidated;
    }
    if (found->second.generation == generation) {
        return Retry::Duplicate;
    }
    // Matching sampled boundaries do not prove that global STA or an
    // arbitrary placement callback is unchanged. Defer across commits,
    // but require a fresh STA trial before declaring the search exhausted.
    return Retry::Deferred;
}

void FailureHistory::record(std::string action, FailureEvidence evidence) {
    records_[std::move(action)] = std::move(evidence);
}

const FailureEvidence* FailureHistory::find(const std::string& action) const {
    const auto found = records_.find(action);
    return found == records_.end() ? nullptr : &found->second;
}

bool FailureHistory::opportunityChanged(const std::string& action, double wns,
                                        double tns, double wns_floor,
                                        double tns_floor) const {
    const auto* evidence = find(action);
    return evidence && (wns > evidence->predicted_wns_gain + wns_floor ||
                        tns > evidence->predicted_tns_gain + tns_floor);
}

void DependencyFailures::record(const std::string& action, Cone cone, float before,
                                float after) {
    record(action, std::make_shared<const Cone>(std::move(cone)), before, after);
}

void DependencyFailures::record(const std::string& action,
                                std::shared_ptr<const Cone> cone, float before,
                                float after) {
    if (std::isfinite(before) && std::isfinite(after) && after < before) {
        failures_[action] = {std::move(cone), before, after};
    }
}

bool DependencyFailures::rejects(const std::string& action, float current,
                                 double tolerance) const {
    const auto it = failures_.find(action);
    if (it == failures_.end() || !std::isfinite(current)) {
        return false;
    }
    const auto& f = it->second;
    const double loss = double(f.before) - f.after;
    // Whole-design TNS is stored as a float. Allow outward rounding of
    // both recorded totals and both replayed totals, not a tuned margin.
    const auto ulp = [](float value) {
        return double(std::nextafter(std::abs(value),
                                     std::numeric_limits<float>::infinity())) -
               std::abs(value);
    };
    const double uncertainty =
        ulp(f.before) + ulp(f.after) + ulp(current) + ulp(float(current - loss));
    return loss > tolerance + uncertainty;
}

void DependencyFailures::committed(const Cone& changed) {
    std::unordered_map<const Cone*, bool> invalidated;
    for (auto it = failures_.begin(); it != failures_.end();) {
        const auto& cone = *it->second.cone;
        auto [memo, fresh] = invalidated.emplace(&cone, false);
        if (fresh) {
            const auto& smaller = cone.size() < changed.size() ? cone : changed;
            const auto& larger = cone.size() < changed.size() ? changed : cone;
            memo->second =
                std::any_of(smaller.begin(), smaller.end(),
                            [&](unsigned id) { return larger.contains(id); });
        }
        if (memo->second) {
            it = failures_.erase(it);
        } else {
            ++it;
        }
    }
}

void EndpointFailures::record(const std::string& action,
                              std::shared_ptr<const Cone> fanin, float slack) {
    if (std::isfinite(slack)) {
        failures_[action] = {std::move(fanin), slack};
    }
}

bool EndpointFailures::rejects(const std::string& action, float current_wns,
                               double tolerance) const {
    const auto it = failures_.find(action);
    if (it == failures_.end() || !std::isfinite(current_wns)) {
        return false;
    }
    const auto slack = it->second.slack;
    const auto ulp = [](float v) {
        return double(std::nextafter(std::abs(v),
                                     std::numeric_limits<float>::infinity())) -
               std::abs(v);
    };
    return double(current_wns) - slack > tolerance + ulp(current_wns) + ulp(slack);
}

void EndpointFailures::committed(unsigned edited_net) {
    for (auto it = failures_.begin(); it != failures_.end();) {
        if (it->second.fanin->contains(edited_net)) {
            it = failures_.erase(it);
        } else {
            ++it;
        }
    }
}

bool needsFullVerification(const std::vector<std::string>& reasons) {
    return std::all_of(reasons.begin(), reasons.end(), [](const auto& reason) {
        return reason == "slew" || reason == "cap" || reason == "fanout" ||
               reason == "drv_severity";
    });
}

std::string actionFingerprint(const std::string& net,
                              const std::vector<ActionNode>& nodes, bool physical) {
    std::vector<std::string> encoded;
    for (const auto& node : nodes) {
        auto terminals = node.terminals;
        std::sort(terminals.begin(), terminals.end());
        std::vector<std::string> children;
        children.reserve(node.children.size());
        for (auto child : node.children) {
            children.push_back(encoded.at(child));
        }
        std::sort(children.begin(), children.end());
        std::ostringstream out;
        out << '(';
        if (physical) {
            out << node.master.size() << ':' << node.master << '@' << node.x << ','
                << node.y;
        }
        out << '[';
        for (const auto& term : terminals) {
            out << term.size() << ':' << term;
        }
        out << ']';
        for (const auto& child : children) {
            out << child.size() << ':' << child;
        }
        out << ')';
        encoded.push_back(out.str());
    }
    return std::to_string(net.size()) + ':' + net +
           (encoded.empty() ? "()" : encoded.back());
}

bool betterElectricalAlternative(const CandidateQuality& a, const CandidateQuality& b) {
    return a.electrical_excess < b.electrical_excess ||
           (a.electrical_excess == b.electrical_excess && a.path_gain > b.path_gain);
}

ObjectiveForecast forecastObjective(const std::vector<PathForecast>& paths,
                                    const std::map<size_t, double>& endpoint_slacks,
                                    double global_wns, bool local) {
    struct Endpoint {
        double before = 0, after = 0;
        bool initialized = false, affected = false;
    };
    std::map<size_t, Endpoint> endpoints;
    for (const auto& path : paths) {
        auto& end = endpoints[path.endpoint];
        if (!end.initialized) {
            end.before = path.before;
            end.after = path.after;
            end.initialized = true;
        } else {
            end.before = std::min(end.before, path.before);
            end.after = std::min(end.after, path.after);
        }
        end.affected |= path.affected;
    }
    ObjectiveForecast result;
    double affected_before = INFINITY, affected_after = INFINITY;
    for (const auto& path : paths) {
        if (path.affected) {
            affected_before = std::min(affected_before, path.before);
            affected_after = std::min(affected_after, path.after);
        }
    }
    if (std::isfinite(affected_before) && std::isfinite(affected_after)) {
        result.path_gain = affected_after - affected_before;
    }
    double before_wns = 0, after_wns = 0, sampled_wns = 0;
    for (auto& [id, end] : endpoints) {
        const auto found = endpoint_slacks.find(id);
        if (found != endpoint_slacks.end() && found->second < end.before) {
            // Another check/path at this endpoint is already more critical
            // than our samples: preserve that competing slack.
            end.before = found->second;
            end.after = std::min(end.after, found->second);
        }
        sampled_wns = std::min(sampled_wns, end.before);
        if (local && !end.affected) {
            continue;
        }
        before_wns = std::min(before_wns, end.before);
        after_wns = std::min(after_wns, end.after);
        if (end.affected) {
            ++result.affected_endpoints;
            result.tns_gain += std::min(0.0, end.after) - std::min(0.0, end.before);
        }
    }
    if (!local) {
        before_wns = std::min(0.0, global_wns);
        if (global_wns < sampled_wns) {
            after_wns = std::min(after_wns, global_wns);
        }
    }
    result.wns_gain = after_wns - before_wns;
    return result;
}
} // namespace ecc::path_detail
