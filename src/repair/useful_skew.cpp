// SPDX-License-Identifier: Apache-2.0
#include "repair/useful_skew.h"

#include "actions/incremental_abacus.h"
#include "actions/netlist.h"
#include "design_session.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <deque>
#include <limits>
#include <queue>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#include "db_sta/dbNetwork.hh"
#include "db_sta/dbSta.hh"
#include "dpl/Opendp.h"
#include "est/EstimateParasitics.h"
#include "ord/Design.h"
#include "rsz/Resizer.hh"
#include "spdlog/spdlog.h"
#include "sta/ClkNetwork.hh"
#include "sta/Clock.hh"
#include "sta/Delay.hh"
#include "sta/Graph.hh"
#include "sta/GraphDelayCalc.hh"
#include "sta/Liberty.hh"
#include "sta/MinMax.hh"
#include "sta/Mode.hh"
#include "sta/Scene.hh"
#include "sta/Sdc.hh"
#include "sta/TimingArc.hh"
#include "sta/TimingModel.hh"
#include "sta/TimingRole.hh"

namespace ecc {
namespace {

constexpr double kInf = 1e30;
constexpr double kStaValidBound = 1e10;

struct DelayCell {
    odb::dbMaster* master = nullptr;
    sta::LibertyCell* lcell_typ = nullptr;
    sta::LibertyCell* lcell_min = nullptr;
    double d_typ = 0.0;
    double d_min = 0.0;
    double s_typ = 0.0;
    double alpha = 0.7;
    double cap_lim = kInf;
    double slew_lim = kInf;
    int width_dbu = 0;
};

struct FFNode {
    odb::dbInst* inst = nullptr;
    odb::dbITerm* ck_iterm = nullptr;
    const sta::Clock* clock = nullptr;
    std::vector<sta::Vertex*> d_verts;
    std::vector<sta::Vertex*> q_verts;
    double init_setup_slack = kInf;
    double init_hold_typ = kInf;
    double init_hold_min = kInf;
    bool pushable = false;
};

struct DiffEdge {
    int from = 0;
    int to = 0;
    double weight = 0.0;
    bool is_setup = false;
    int setup_idx = -1;
};

struct SetupConstraint {
    int u = 0; // 0 = external/PI, 1..N = active FF
    int v = 0; // 0 = external/PO, 1..N = active FF
    double slack = kInf;
    bool pinned = false;
    double pin_w = 0.0;
};

bool isFiniteSta(double v) {
    return std::isfinite(v) && std::abs(v) < kStaValidBound;
}

bool isCombEdge(const sta::Edge* e, sta::Graph* graph, sta::dbSta* sta,
                const sta::Mode* cmd_mode) {
    if (!e || e->isDisabledLoop()) {
        return false;
    }
    if (e->isWire()) {
        return true;
    }
    const auto* role = e->role();
    if (!role || role->isTimingCheck() ||
        role == sta::TimingRole::regClkToQ() ||
        role == sta::TimingRole::regSetClr() ||
        role->isLatchEnToQ() || role->isLatchDtoQ()) {
        return false;
    }
    const sta::Vertex* u = e->from(graph);
    const sta::Vertex* v = e->to(graph);
    if (!u || !v || !u->pin() || !v->pin()) {
        return false;
    }
    if (sta->isClock(u->pin(), cmd_mode) || sta->isClock(v->pin(), cmd_mode)) {
        return false;
    }
    return true;
}

double edgeDelay(sta::dbSta* sta, sta::Edge* e, sta::DcalcAPIndex ap_idx,
                 bool is_max) {
    auto* arc_set = e->timingArcSet();
    if (!arc_set) {
        return is_max ? -kInf : kInf;
    }
    double best = is_max ? -kInf : kInf;
    bool found = false;
    for (sta::TimingArc* arc : arc_set->arcs()) {
        const double d = double(sta::delayAsFloat(sta->arcDelay(e, arc, ap_idx)));
        if (!isFiniteSta(d)) {
            continue;
        }
        if (!found || (is_max ? (d > best) : (d < best))) {
            best = d;
            found = true;
        }
    }
    return found ? std::max(0.0, best) : (is_max ? -kInf : kInf);
}

sta::LibertyCell* findCellInScene(const sta::Scene* scene,
                                  const sta::MinMax* min_max,
                                  const char* name) {
    if (!scene || !name) {
        return nullptr;
    }
    for (auto* lib : scene->libertyLibraries(min_max)) {
        if (!lib) {
            continue;
        }
        if (auto* cell = lib->findLibertyCell(name)) {
            return cell;
        }
    }
    return nullptr;
}

bool evalCellArcDelay(sta::LibertyCell* lcell, const char* in_name,
                      const char* out_name, const sta::Pvt* pvt, float in_slew,
                      float load_cap, double& out_delay, double& out_slew) {
    if (!lcell || !in_name || !out_name) {
        return false;
    }
    sta::LibertyPort* in_port = lcell->findLibertyPort(in_name);
    sta::LibertyPort* out_port = lcell->findLibertyPort(out_name);
    if (!in_port || !out_port) {
        return false;
    }
    double max_d = 0.0;
    double max_s = 0.0;
    int cnt = 0;
    for (auto* arc_set : lcell->timingArcSets(in_port, out_port)) {
        if (!arc_set) {
            continue;
        }
        for (auto* arc : arc_set->arcs()) {
            auto* model = dynamic_cast<const sta::GateTimingModel*>(arc->model());
            if (!model) {
                continue;
            }
            float d = 0.0f;
            float s = 0.0f;
            model->gateDelay(pvt, in_slew, load_cap, d, s);
            if (std::isfinite(d) && std::isfinite(s) && d > 0.0f && s >= 0.0f) {
                max_d = std::max(max_d, double(d));
                max_s = std::max(max_s, double(s));
                ++cnt;
            }
        }
    }
    if (cnt == 0) {
        return false;
    }
    out_delay = max_d;
    out_slew = max_s;
    return true;
}

bool evalBufferDelay(sta::LibertyCell* lcell, const sta::Pvt* pvt,
                     float in_slew, float load_cap, double& out_delay,
                     double& out_slew) {
    if (!lcell) {
        return false;
    }
    sta::LibertyPort* in_port = nullptr;
    sta::LibertyPort* out_port = nullptr;
    lcell->bufferPorts(in_port, out_port);
    if (!in_port || !out_port) {
        return false;
    }
    double sum_d = 0.0;
    double max_s = 0.0;
    int cnt = 0;
    for (auto* arc_set : lcell->timingArcSets(in_port, out_port)) {
        if (!arc_set) {
            continue;
        }
        for (auto* arc : arc_set->arcs()) {
            auto* model = dynamic_cast<const sta::GateTimingModel*>(arc->model());
            if (!model) {
                continue;
            }
            float d = 0.0f;
            float s = 0.0f;
            model->gateDelay(pvt, in_slew, load_cap, d, s);
            if (std::isfinite(d) && std::isfinite(s) && d > 0.0f && s >= 0.0f) {
                sum_d += double(d);
                max_s = std::max(max_s, double(s));
                ++cnt;
            }
        }
    }
    if (cnt == 0) {
        return false;
    }
    out_delay = sum_d / double(cnt);
    out_slew = max_s;
    return true;
}

// Calibrate PDK reference FO4 buffer delay (seconds) directly from the loaded
// Liberty libraries via self-consistent FO4 iteration on non-delay buffers.
double calibrateFo4Delay(odb::dbBlock* block, sta::dbNetwork* network,
                         rsz::Resizer* resizer, sta::Scene* setup_scene,
                         double fallback_cap) {
    const sta::Pvt* pvt_typ =
        setup_scene->sdc()
            ? setup_scene->sdc()->operatingConditions(sta::MinMax::max())
            : nullptr;
    std::vector<double> fo4_delays;
    for (auto* lib : block->getDataBase()->getLibs()) {
        for (auto* master : lib->getMasters()) {
            if (!master || !master->isCore()) {
                continue;
            }
            auto* lcell = findCellInScene(setup_scene, sta::MinMax::max(),
                                          master->getName().c_str());
            if (!lcell) {
                lcell = network->libertyCell(network->dbToSta(master));
            }
            if (!lcell || !lcell->isBuffer() || lcell->isClockGate() ||
                lcell->dontUse() || (resizer && resizer->dontUse(lcell))) {
                continue;
            }
            sta::LibertyPort* in_p = nullptr;
            sta::LibertyPort* out_p = nullptr;
            lcell->bufferPorts(in_p, out_p);
            if (!in_p || !out_p) {
                continue;
            }
            const float cin = in_p->capacitance();
            const float c_fo4 =
                (std::isfinite(cin) && cin > 0.0f)
                    ? (4.0f * cin)
                    : static_cast<float>(std::max(fallback_cap, 1e-18));
            // 3-step self-consistent FO4 slew convergence from zero initial slew.
            float slew = 0.0f;
            double d = 0.0, s = 0.0;
            bool ok = true;
            for (int iter = 0; iter < 3; ++iter) {
                if (!evalBufferDelay(lcell, pvt_typ, slew, c_fo4, d, s)) {
                    ok = false;
                    break;
                }
                slew = static_cast<float>(s);
            }
            if (ok && d > 0.0 && std::isfinite(d)) {
                fo4_delays.push_back(d);
            }
        }
    }
    if (fo4_delays.empty()) {
        return 0.0;
    }
    std::sort(fo4_delays.begin(), fo4_delays.end());
    // Lower-quartile buffer FO4 filters out dedicated slow delay cells.
    return fo4_delays[fo4_delays.size() / 4];
}

std::vector<DelayCell> buildDelayPalette(
    odb::dbBlock* block, sta::dbSta* sta, sta::dbNetwork* network,
    rsz::Resizer* resizer, sta::Scene* setup_scene, sta::Scene* hold_scene,
    double ref_ck_cap, double ref_ck_slew, double d_fo4, double max_push,
    double max_allowed_slew, std::vector<DelayCell>& all_valid_cells) {
    all_valid_cells.clear();
    const bool dual_corner = (hold_scene && hold_scene != setup_scene);
    int site_h = 0;
    odb::dbSite* block_site = nullptr;
    for (auto* row : block->getRows()) {
        if (row && row->getSite()) {
            block_site = row->getSite();
            site_h = static_cast<int>(block_site->getHeight());
            break;
        }
    }
    const sta::Pvt* pvt_typ =
        setup_scene->sdc()
            ? setup_scene->sdc()->operatingConditions(sta::MinMax::max())
            : nullptr;
    const sta::Pvt* pvt_min =
        (hold_scene && hold_scene->sdc())
            ? hold_scene->sdc()->operatingConditions(sta::MinMax::min())
            : nullptr;

    const float cap_f = static_cast<float>(std::max(ref_ck_cap, 1e-18));
    const float slew_typ_f = static_cast<float>(
        std::clamp(ref_ck_slew, 0.1 * d_fo4, 4.0 * d_fo4));
    const float slew_min_f = slew_typ_f * 0.7f;
    const double min_cell_delay = 0.20 * d_fo4;
    const double max_cell_delay = std::max(max_push * 1.15, 10.0 * d_fo4);
    const double bucket_step = std::max(1e-15, 0.20 * d_fo4);

    std::vector<DelayCell> raw;
    for (auto* lib : block->getDataBase()->getLibs()) {
        for (auto* master : lib->getMasters()) {
            if (!master || !master->isCore()) {
                continue;
            }
            if (site_h > 0 && static_cast<int>(master->getHeight()) != site_h) {
                continue;
            }
            if (block_site && master->getSite() != block_site) {
                continue;
            }
            auto* lcell_typ = findCellInScene(
                setup_scene, sta::MinMax::max(), master->getName().c_str());
            if (!lcell_typ) {
                lcell_typ = network->libertyCell(network->dbToSta(master));
            }
            if (!lcell_typ || !lcell_typ->isBuffer() ||
                lcell_typ->isClockGate() || lcell_typ->dontUse() ||
                (resizer && resizer->dontUse(lcell_typ))) {
                continue;
            }
            sta::LibertyPort* in_port = nullptr;
            sta::LibertyPort* out_port = nullptr;
            lcell_typ->bufferPorts(in_port, out_port);
            if (!in_port || !out_port) {
                continue;
            }
            float cap_lim = 0.0f;
            bool cap_lim_exists = false;
            out_port->capacitanceLimit(sta::MinMax::max(), cap_lim,
                                       cap_lim_exists);
            if (cap_lim_exists && cap_lim < 4.0f * cap_f) {
                continue;
            }

            double d_typ = 0.0;
            double s_typ = 0.0;
            if (!evalBufferDelay(lcell_typ, pvt_typ, slew_typ_f, cap_f, d_typ,
                                 s_typ)) {
                continue;
            }
            if (d_typ < min_cell_delay || d_typ > max_cell_delay ||
                s_typ > max_allowed_slew) {
                continue;
            }
            float slew_lim = 0.0f;
            bool slew_lim_exists = false;
            out_port->slewLimit(sta::MinMax::max(), slew_lim, slew_lim_exists);
            if (slew_lim_exists && s_typ > 0.50 * double(slew_lim)) {
                continue;
            }

            double d_min = d_typ;
            sta::LibertyCell* lcell_min = lcell_typ;
            if (dual_corner) {
                lcell_min = findCellInScene(hold_scene, sta::MinMax::min(),
                                            master->getName().c_str());
                double s_min = 0.0;
                if (!lcell_min ||
                    !evalBufferDelay(lcell_min, pvt_min, slew_min_f, cap_f,
                                     d_min, s_min)) {
                    continue;
                }
            }
            const double alpha = std::clamp(d_min / d_typ, 0.35, 1.25);
            raw.push_back(DelayCell{
                master, lcell_typ, lcell_min, d_typ, d_min, s_typ, alpha,
                cap_lim_exists ? double(cap_lim) : kInf,
                slew_lim_exists ? double(slew_lim) : kInf,
                static_cast<int>(master->getWidth())});
        }
    }

    if (raw.empty()) {
        return {};
    }
    all_valid_cells = raw;

    // Bucket by 0.20*d_fo4 steps, picking smallest width (tie-break: lowest slew).
    std::unordered_map<int, DelayCell> buckets;
    for (const auto& c : raw) {
        const int b = static_cast<int>(std::llround(c.d_typ / bucket_step));
        auto it = buckets.find(b);
        if (it == buckets.end() || c.width_dbu < it->second.width_dbu ||
            (c.width_dbu == it->second.width_dbu && c.s_typ < it->second.s_typ)) {
            buckets[b] = c;
        }
    }
    std::vector<DelayCell> palette;
    palette.reserve(buckets.size());
    for (auto& kv : buckets) {
        palette.push_back(kv.second);
    }
    std::sort(palette.begin(), palette.end(),
              [](const DelayCell& a, const DelayCell& b) {
                  return a.d_typ < b.d_typ;
              });
    return palette;
}

// Build a load-calibrated 1-cell (strongly preferred) or 2-cell buffer chain
// for a cluster of K FFs with total output load `load_cap_f`.
bool selectClusterChain(
    double target_s, double max_safe_s, float in_slew_f, float load_cap_f,
    double d_fo4, double max_allowed_slew, const sta::Pvt* pvt_typ,
    const std::vector<DelayCell>& all_valid_cells,
    std::vector<odb::dbMaster*>& out_masters, double& out_delay) {
    out_masters.clear();
    out_delay = 0.0;
    if (all_valid_cells.empty() || d_fo4 <= 0.0) {
        return false;
    }

    const double bucket_step = std::max(1e-15, 0.20 * d_fo4);
    const double min_cell_delay = 0.20 * d_fo4;
    struct CalibCell {
        const DelayCell* base = nullptr;
        double d_load = 0.0;
        double s_load = 0.0;
    };
    std::unordered_map<int, CalibCell> buckets;
    for (const auto& c : all_valid_cells) {
        if (double(load_cap_f) * 2.0 > c.cap_lim) {
            continue;
        }
        double d = 0.0, s = 0.0;
        if (!evalBufferDelay(c.lcell_typ, pvt_typ, in_slew_f, load_cap_f, d, s)) {
            continue;
        }
        if (d < min_cell_delay || s > max_allowed_slew || s > 0.55 * c.slew_lim) {
            continue;
        }
        const int b = static_cast<int>(std::llround(d / bucket_step));
        auto it = buckets.find(b);
        if (it == buckets.end() ||
            c.width_dbu < it->second.base->width_dbu ||
            (c.width_dbu == it->second.base->width_dbu &&
             s < it->second.s_load)) {
            buckets[b] = CalibCell{&c, d, s};
        }
    }
    if (buckets.empty()) {
        return false;
    }
    std::vector<CalibCell> cands;
    cands.reserve(buckets.size());
    for (auto& kv : buckets) {
        cands.push_back(kv.second);
    }
    std::sort(cands.begin(), cands.end(),
              [](const CalibCell& a, const CalibCell& b) {
                  return a.d_load < b.d_load;
              });

    if (target_s < 0.65 * cands.front().d_load ||
        max_safe_s < 0.85 * cands.front().d_load) {
        return false;
    }
    const double upper =
        std::min(max_safe_s + 0.10 * d_fo4, target_s + 0.40 * d_fo4);
    const double extra_cell_pen = 0.60 * d_fo4;
    double best_score = kInf;

    auto consider = [&](const std::vector<odb::dbMaster*>& chain,
                        double total_d, int total_w) {
        if (total_d > upper || total_d < 0.55 * target_s) {
            return;
        }
        const double err = std::abs(total_d - target_s);
        const double overshoot = std::max(0.0, total_d - target_s);
        // Strongly prefer 1 single cell over 2-cell chains (+0.60*d_fo4).
        const double score =
            err + 0.6 * overshoot + extra_cell_pen * double(chain.size() - 1) +
            1e-6 * d_fo4 * double(total_w);
        if (score < best_score) {
            best_score = score;
            out_masters = chain;
            out_delay = total_d;
        }
    };

    const size_t n = cands.size();
    for (size_t i = 0; i < n; ++i) {
        consider({cands[i].base->master}, cands[i].d_load,
                 cands[i].base->width_dbu);
    }
    for (size_t i = 0; i < n; ++i) {
        for (size_t j = 0; j < n; ++j) {
            consider({cands[i].base->master, cands[j].base->master},
                     cands[i].base->d_typ + cands[j].d_load,
                     cands[i].base->width_dbu + cands[j].base->width_dbu);
        }
    }
    return !out_masters.empty();
}

// SPFA difference-constraint solver for x_v - x_u <= w (with x_i = -s_i).
// Returns true if feasible (filling x[0..N]); returns false if a negative cycle
// exists and fills neg_cycle_setup_indices with setup constraint indices on it.
bool solveDiffConstraintsSPFA(
    int num_nodes, const std::vector<DiffEdge>& edges, std::vector<double>& x,
    std::vector<int>* neg_cycle_setup_indices = nullptr) {
    std::vector<std::vector<int>> adj(num_nodes);
    for (int ei = 0; ei < static_cast<int>(edges.size()); ++ei) {
        adj[edges[ei].from].push_back(ei);
    }

    x.assign(num_nodes, kInf);
    x[0] = 0.0;
    std::vector<int> parent_node(num_nodes, -1);
    std::vector<int> parent_edge(num_nodes, -1);
    std::vector<int> relax_cnt(num_nodes, 0);
    std::vector<uint8_t> in_q(num_nodes, 0);
    std::deque<int> q;
    q.push_back(0);
    in_q[0] = 1;

    constexpr double kEps = 1e-14;
    const size_t max_pops =
        std::max<size_t>(50000, static_cast<size_t>(num_nodes) * 64);
    size_t pops = 0;
    size_t next_cycle_check = std::max<size_t>(256, num_nodes * 2);
    std::vector<int> mark(num_nodes, 0);
    int mark_gen = 0;

    auto extractCycle = [&](int start_hint) -> bool {
        ++mark_gen;
        int cur = start_hint;
        while (cur >= 0 && mark[cur] != mark_gen) {
            mark[cur] = mark_gen;
            cur = parent_node[cur];
        }
        if (cur < 0) {
            return false;
        }
        if (neg_cycle_setup_indices) {
            neg_cycle_setup_indices->clear();
            const int cyc_start = cur;
            int guard = 0;
            do {
                const int pe = parent_edge[cur];
                if (pe >= 0 && edges[pe].is_setup && edges[pe].setup_idx >= 0) {
                    neg_cycle_setup_indices->push_back(edges[pe].setup_idx);
                }
                cur = parent_node[cur];
            } while (cur >= 0 && cur != cyc_start && ++guard <= num_nodes);
        }
        return true;
    };

    while (!q.empty()) {
        if (++pops > max_pops) {
            return false;
        }
        const int u = q.front();
        q.pop_front();
        in_q[u] = 0;
        if (pops >= next_cycle_check) {
            next_cycle_check += std::max<size_t>(256, num_nodes * 2);
            if (extractCycle(u)) {
                return false;
            }
        }
        const double du = x[u];
        for (int ei : adj[u]) {
            const auto& e = edges[ei];
            const double cand = du + e.weight;
            if (cand + kEps < x[e.to]) {
                x[e.to] = cand;
                parent_node[e.to] = u;
                parent_edge[e.to] = ei;
                if (!in_q[e.to]) {
                    if (++relax_cnt[e.to] > num_nodes) {
                        extractCycle(e.to);
                        return false;
                    }
                    // Small-label-first (SLF) deque heuristic speeds up SPFA.
                    if (!q.empty() && cand < x[q.front()]) {
                        q.push_front(e.to);
                    } else {
                        q.push_back(e.to);
                    }
                    in_q[e.to] = 1;
                }
            }
        }
    }
    return true;
}

void measureCornerMetrics(sta::dbSta* sta, sta::Scene* setup_scene,
                          sta::Scene* hold_scene, double& setup_wns,
                          double& setup_tns, double& hold_min_wns,
                          double& hold_typ_wns, unsigned& slew_viol,
                          unsigned& cap_viol) {
    sta::Slack s_wns = 0.0f;
    sta::Vertex* ignored = nullptr;
    sta->worstSlack(setup_scene, sta::MinMax::max(), s_wns, ignored);
    setup_wns = double(s_wns);
    setup_tns = double(sta->totalNegativeSlack(setup_scene, sta::MinMax::max()));

    sta::Slack h_typ = 0.0f;
    sta->worstSlack(setup_scene, sta::MinMax::min(), h_typ, ignored);
    hold_typ_wns = double(h_typ);

    sta::Slack h_min = 0.0f;
    sta->worstSlack(hold_scene, sta::MinMax::min(), h_min, ignored);
    hold_min_wns = double(h_min);

    sta->checkSlewsPreamble();
    sta->checkCapacitancesPreamble(sta->scenes());
    slew_viol = sta->maxSlewViolationCount();
    cap_viol = sta->maxCapacitanceViolationCount();
}

} // namespace

UsefulSkewResult runDualCornerUsefulSkew(
    DesignSession& session, const UsefulSkewSettings& settings,
    IncrementalAbacus* abacus,
    const std::vector<odb::dbInst*>& protected_instances,
    bool gr_mode) {
    UsefulSkewResult result;
    auto* block = session.block();
    auto* sta = session.timing();
    if (!settings.enabled || !block || !sta || !abacus || !abacus->active()) {
        return result;
    }
    auto* network = sta->getDbNetwork();
    auto* resizer = session.design().getResizer();
    auto* cmd_mode = sta->cmdMode();
    if (!network || !cmd_mode) {
        return result;
    }

    sta::Scene* setup_scene = sta->findScene("typ");
    if (!setup_scene) {
        setup_scene = sta->cmdScene();
    }
    if (!setup_scene && !sta->scenes().empty()) {
        setup_scene = sta->scenes().front();
    }
    sta::Scene* hold_scene = sta->findScene("min");
    if (!hold_scene) {
        hold_scene = setup_scene;
    }
    if (!setup_scene || !hold_scene) {
        return result;
    }
    const bool dual_corner = (hold_scene != setup_scene);

    sta->ensureGraph();
    sta->ensureClkNetwork(cmd_mode);
    sta->ensureLevelized();

    unsigned slew_before = 0, cap_before = 0;
    double hold_typ_before = 0.0;
    measureCornerMetrics(sta, setup_scene, hold_scene,
                         result.setup_wns_before_s, result.setup_tns_before_s,
                         result.hold_wns_before_s, hold_typ_before, slew_before,
                         cap_before);
    result.setup_wns_after_s = result.setup_wns_before_s;
    result.setup_tns_after_s = result.setup_tns_before_s;
    result.hold_wns_after_s = result.hold_wns_before_s;

    // Determine minimum active clock period for proportional bounds.
    double min_clk_period = kInf;
    if (auto* sdc = setup_scene->sdc()) {
        for (const sta::Clock* clk : sdc->clocks()) {
            if (clk && clk->period() > 0.0f) {
                min_clk_period = std::min(min_clk_period, double(clk->period()));
            }
        }
    }
    if (!std::isfinite(min_clk_period) || min_clk_period >= kInf * 0.5) {
        return result;
    }

    const std::unordered_set<odb::dbInst*> protected_set(
        protected_instances.begin(), protected_instances.end());
    const sta::SceneSeq typ_scenes{setup_scene};
    const sta::SceneSeq min_scenes{hold_scene};

    // Measure median FF CK capacitance, clock slew, and standard-cell row height.
    std::vector<double> ck_caps;
    std::vector<double> ck_slews;
    auto* graph = sta->graph();
    if (!graph) {
        return result;
    }
    int row_h_dbu = abacus->siteHeight();
    if (row_h_dbu <= 0) {
        for (auto* row : block->getRows()) {
            if (row && row->getSite() && row->getSite()->getHeight() > 0) {
                row_h_dbu = static_cast<int>(row->getSite()->getHeight());
                break;
            }
        }
    }
    if (row_h_dbu <= 0) {
        return result;
    }

    for (auto* inst : block->getInsts()) {
        if (!inst || !inst->getMaster() || inst->getMaster()->isBlock()) {
            continue;
        }
        auto* lcell = network->libertyCell(inst);
        if (!lcell || !lcell->hasSequentials() || lcell->isClockGate()) {
            continue;
        }
        for (auto* iterm : inst->getITerms()) {
            if (!iterm || !iterm->getNet()) {
                continue;
            }
            const sta::Pin* pin = network->dbToSta(iterm);
            auto* lport = pin ? network->libertyPort(pin) : nullptr;
            if (lport && lport->isClock() &&
                sta->isPropagatedClock(pin, cmd_mode)) {
                const float c = lport->capacitance();
                if (std::isfinite(c) && c > 0.0f) {
                    ck_caps.push_back(double(c));
                }
                if (auto* v = graph->pinLoadVertex(pin)) {
                    const double sl = double(sta::delayAsFloat(sta->slew(
                        v, sta::RiseFallBoth::riseFall(), typ_scenes,
                        sta::MinMax::max())));
                    if (isFiniteSta(sl) && sl > 0.0) {
                        ck_slews.push_back(sl);
                    }
                }
                break;
            }
        }
    }
    if (ck_caps.empty()) {
        // No propagated clock flip-flops in this design (e.g. ideal-clock test).
        return result;
    }
    std::sort(ck_caps.begin(), ck_caps.end());
    const double med_ck_cap = ck_caps[ck_caps.size() / 2];

    // Calibrate PDK FO4 delay anchor directly from Liberty (zero ps hardcodes).
    const double d_fo4 =
        calibrateFo4Delay(block, network, resizer, setup_scene, med_ck_cap);
    if (d_fo4 <= 0.0 || !std::isfinite(d_fo4)) {
        return result;
    }
    const double neg_slack_eps = std::max(0.10 * d_fo4, 1e-4 * min_clk_period);
    if (!isFiniteSta(result.setup_wns_before_s) ||
        result.setup_wns_before_s >= -neg_slack_eps) {
        return result;
    }

    const double max_push = std::min(
        settings.max_push_fo4 * d_fo4,
        settings.max_push_period_ratio * min_clk_period);
    if (max_push < 0.75 * d_fo4) {
        return result;
    }

    double med_ck_slew = 1.5 * d_fo4;
    if (!ck_slews.empty()) {
        std::sort(ck_slews.begin(), ck_slews.end());
        med_ck_slew = ck_slews[ck_slews.size() / 2];
    }
    const float slew_typ_f = static_cast<float>(
        std::clamp(med_ck_slew, 0.1 * d_fo4, 4.0 * d_fo4));
    const double max_allowed_slew =
        std::max(2.5 * d_fo4, 2.0 * double(slew_typ_f));

    // Query process wire capacitance per meter from OpenROAD estimator.
    const double dbu = std::max(1.0, double(block->getDbUnitsPerMicron()));
    const double dbu_to_m = 1e-6 / dbu;
    double wire_cap_per_m = 0.0;
    if (auto* est = session.parasiticsEstimator()) {
        const double wc = est->wireSignalCapacitance(setup_scene);
        if (std::isfinite(wc) && wc > 0.0) {
            wire_cap_per_m = wc;
        }
    }
    if (wire_cap_per_m <= 0.0) {
        // Fallback scaled from measured CK pin cap over 20 row heights.
        wire_cap_per_m = med_ck_cap / std::max(1e-9, 20.0 * double(row_h_dbu) * dbu_to_m);
    }

    std::vector<DelayCell> all_valid_cells;
    const auto palette = buildDelayPalette(block, sta, network, resizer,
                                           setup_scene, hold_scene, med_ck_cap,
                                           med_ck_slew, d_fo4, max_push,
                                           max_allowed_slew, all_valid_cells);
    if (palette.empty()) {
        spdlog::warn("useful-skew: no usable delay buffer cells found");
        return result;
    }
    const sta::Pvt* pvt_typ =
        setup_scene->sdc()
            ? setup_scene->sdc()->operatingConditions(sta::MinMax::max())
            : nullptr;
    double alpha_hold = 1.0;
    if (dual_corner) {
        double max_alpha = 0.0;
        for (const auto& c : palette) {
            max_alpha = std::max(max_alpha, c.alpha);
        }
        alpha_hold = std::clamp(max_alpha, 0.55, 1.15);
    }
    spdlog::info(
        "useful-skew: dual_corner={} d_fo4={:.1f}ps clk={:.3f}ns "
        "max_push={:.3f}ns palette={} ({:.0f}..{:.0f}ps, alpha_hold={:.2f})",
        dual_corner, d_fo4 * 1e12, min_clk_period * 1e9, max_push * 1e9,
        palette.size(), palette.front().d_typ * 1e12,
        palette.back().d_typ * 1e12, alpha_hold);

    const double hold_target =
        settings.hold_margin_s + settings.hold_guard_fo4 * d_fo4;
    const double min_wns_gain = 0.25 * d_fo4;
    const double prune_pad = 0.75 * d_fo4;
    const double hold_floor_tol = 0.50 * d_fo4;
    unsigned total_bufs_inserted = 0;
    std::unordered_map<odb::dbInst*, double> cumulative_push;

    for (unsigned round = 0; round < settings.max_rounds; ++round) {
        if (total_bufs_inserted >= settings.max_buffers) {
            break;
        }
        sta->ensureGraph();
        sta->ensureClkNetwork(cmd_mode);
        sta->ensureLevelized();
        graph = sta->graph();

        double cur_setup_wns = 0.0, cur_setup_tns = 0.0;
        double cur_hold_min = 0.0, cur_hold_typ = 0.0;
        unsigned cur_slew = 0, cur_cap = 0;
        measureCornerMetrics(sta, setup_scene, hold_scene, cur_setup_wns,
                             cur_setup_tns, cur_hold_min, cur_hold_typ,
                             cur_slew, cur_cap);
        if (!isFiniteSta(cur_setup_wns) || cur_setup_wns >= -neg_slack_eps) {
            break;
        }

        const sta::DcalcAPIndex typ_max_ap =
            setup_scene->dcalcAnalysisPtIndex(sta::MinMax::max());
        const sta::DcalcAPIndex typ_min_ap =
            setup_scene->dcalcAnalysisPtIndex(sta::MinMax::min());
        const sta::DcalcAPIndex min_min_ap =
            hold_scene->dcalcAnalysisPtIndex(sta::MinMax::min());

        // 1. Collect all sequential flip-flops and map D/Q vertices -> ff_id.
        std::vector<FFNode> ffs;
        ffs.reserve(block->getInsts().size() / 4 + 64);
        std::unordered_map<sta::VertexId, int> d_vert_to_ff;
        std::unordered_map<sta::VertexId, int> q_vert_to_ff;

        for (auto* inst : block->getInsts()) {
            if (!inst || !inst->getMaster() || inst->getMaster()->isBlock()) {
                continue;
            }
            auto* lcell = network->libertyCell(inst);
            if (!lcell || !lcell->hasSequentials() || lcell->isClockGate()) {
                continue;
            }
            odb::dbITerm* ck_iterm = nullptr;
            int ck_cnt = 0;
            for (auto* iterm : inst->getITerms()) {
                if (!iterm || !iterm->getNet()) {
                    continue;
                }
                const sta::Pin* pin = network->dbToSta(iterm);
                auto* lport = pin ? network->libertyPort(pin) : nullptr;
                if (lport && lport->isClock()) {
                    ck_iterm = iterm;
                    ++ck_cnt;
                }
            }
            if (ck_cnt != 1 || !ck_iterm) {
                continue;
            }
            const sta::Pin* ck_pin = network->dbToSta(ck_iterm);
            if (!ck_pin || !sta->isPropagatedClock(ck_pin, cmd_mode)) {
                continue;
            }
            auto* ck_v = graph->pinLoadVertex(ck_pin);
            if (!ck_v) {
                continue;
            }

            FFNode node;
            node.inst = inst;
            node.ck_iterm = ck_iterm;

            // Identify clock domain (require unique clock for safe pushing).
            const sta::ClockSet* clks = cmd_mode->clkNetwork()->clocks(ck_pin);
            if (clks && clks->size() == 1) {
                node.clock = *clks->begin();
            }

            // Collect Q vertices (regClkToQ out-edges from ck_v) and D vertices
            // (timing-check out-edges from ck_v).
            std::unordered_set<sta::VertexId> seen_d, seen_q;
            sta::VertexOutEdgeIterator ck_out(ck_v, graph);
            while (ck_out.hasNext()) {
                sta::Edge* e = ck_out.next();
                if (!e || e->isWire() || !e->role()) {
                    continue;
                }
                sta::Vertex* to = e->to(graph);
                if (!to) {
                    continue;
                }
                const sta::VertexId tid = graph->id(to);
                if (e->role() == sta::TimingRole::regClkToQ()) {
                    if (seen_q.insert(tid).second) {
                        node.q_verts.push_back(to);
                    }
                } else if (e->role()->isTimingCheckBetween() &&
                           !e->role()->isAsyncTimingCheck()) {
                    if (seen_d.insert(tid).second) {
                        node.d_verts.push_back(to);
                    }
                }
            }
            if (node.d_verts.empty() && node.q_verts.empty()) {
                continue;
            }

            for (sta::Vertex* dv : node.d_verts) {
                const double ss = double(sta::delayAsFloat(sta->slack(
                    dv, sta::RiseFallBoth::riseFall(), typ_scenes,
                    sta::MinMax::max())));
                if (isFiniteSta(ss)) {
                    node.init_setup_slack = std::min(node.init_setup_slack, ss);
                }
                const double ht = double(sta::delayAsFloat(sta->slack(
                    dv, sta::RiseFallBoth::riseFall(), typ_scenes,
                    sta::MinMax::min())));
                if (isFiniteSta(ht)) {
                    node.init_hold_typ = std::min(node.init_hold_typ, ht);
                }
                const double hm = double(sta::delayAsFloat(sta->slack(
                    dv, sta::RiseFallBoth::riseFall(), min_scenes,
                    sta::MinMax::min())));
                if (isFiniteSta(hm)) {
                    node.init_hold_min = std::min(node.init_hold_min, hm);
                }
            }

            auto* ck_net = ck_iterm->getNet();
            node.pushable =
                (node.clock != nullptr) && ck_net && !ck_net->isSpecial() &&
                !ck_net->isDoNotTouch() && !inst->isDoNotTouch() &&
                !protected_set.contains(inst);

            const int ff_id = static_cast<int>(ffs.size());
            for (sta::Vertex* dv : node.d_verts) {
                d_vert_to_ff[graph->id(dv)] = ff_id;
            }
            for (sta::Vertex* qv : node.q_verts) {
                q_vert_to_ff[graph->id(qv)] = ff_id;
            }
            ffs.push_back(std::move(node));
        }

        // 2. Build active FF set S focused strictly on the WNS critical band:
        //    only FFs within `max_push` of current WNS can limit the new WNS!
        const size_t max_seeds =
            std::clamp<size_t>(ffs.size() / 4, 250, 600);
        const size_t max_active_ffs =
            std::clamp<size_t>(ffs.size() / 2, 450, 900);
        constexpr size_t kMaxPerFfVisits = 25000;
        std::vector<int> active_ffs;
        std::unordered_map<int, int> ff_to_node; // ff_id -> 1..N
        auto addActive = [&](int ff_id) -> int {
            auto it = ff_to_node.find(ff_id);
            if (it != ff_to_node.end()) {
                return it->second;
            }
            if (active_ffs.size() >= max_active_ffs) {
                return -1;
            }
            const int nid = static_cast<int>(active_ffs.size()) + 1;
            active_ffs.push_back(ff_id);
            ff_to_node.emplace(ff_id, nid);
            return nid;
        };

        const double crit_band_cutoff =
            std::min(-neg_slack_eps, cur_setup_wns + max_push + 0.50 * d_fo4);
        std::vector<int> violating_ffs;
        for (int i = 0; i < static_cast<int>(ffs.size()); ++i) {
            if (ffs[i].init_setup_slack < crit_band_cutoff) {
                violating_ffs.push_back(i);
            }
        }
        if (violating_ffs.empty()) {
            break;
        }
        std::sort(violating_ffs.begin(), violating_ffs.end(),
                  [&](int a, int b) {
                      return ffs[a].init_setup_slack < ffs[b].init_setup_slack;
                  });
        std::vector<int> frontier;
        for (int i : violating_ffs) {
            if (frontier.size() >= max_seeds) {
                break;
            }
            if (addActive(i) > 0) {
                frontier.push_back(i);
            }
        }

        // Pruned forward setup DP helper from one FF u: finds tight outgoing
        // setup slacks to downstream FFs and POs.
        const size_t vcount = graph->vertexCount() + 1;
        std::vector<uint32_t> visit_gen(vcount, 0);
        std::vector<double> best_val(vcount, 0.0);
        uint32_t cur_gen = 0;

        struct HeapItem {
            int level;
            sta::Vertex* v;
        };
        struct MinLevelCmp {
            bool operator()(const HeapItem& a, const HeapItem& b) const {
                return a.level > b.level;
            }
        };
        struct MaxLevelCmp {
            bool operator()(const HeapItem& a, const HeapItem& b) const {
                return a.level < b.level;
            }
        };

        // Since target W <= min(0, cur_setup_wns + max_push), an outgoing edge
        // (u -> w) can only constrain s_u <= max_push if slack(u,w) <= max_push + W_hi.
        const double max_achievable_w = std::min(0.0, cur_setup_wns + max_push);
        const double fwd_prune_margin = max_push + max_achievable_w + prune_pad;

        auto runForwardSetup = [&](int ff_u,
                                   std::unordered_map<int, double>& to_ff_slack,
                                   double& to_fixed_bound) {
            const auto& fu = ffs[ff_u];
            if (fu.q_verts.empty()) {
                return;
            }
            const uint32_t gen = ++cur_gen;
            std::priority_queue<HeapItem, std::vector<HeapItem>, MinLevelCmp> pq;
            const double prune_margin = fwd_prune_margin;

            for (sta::Vertex* qv : fu.q_verts) {
                const double arr = double(sta::delayAsFloat(sta->arrival(
                    qv, sta::RiseFallBoth::riseFall(), typ_scenes,
                    sta::MinMax::max())));
                if (!isFiniteSta(arr)) {
                    continue;
                }
                const double req = double(sta::delayAsFloat(sta->required(
                    qv, sta::RiseFallBoth::riseFall(), typ_scenes,
                    sta::MinMax::max())));
                if (!isFiniteSta(req) || req - arr > prune_margin) {
                    continue;
                }
                const size_t qid = static_cast<size_t>(graph->id(qv));
                if (qid < vcount) {
                    visit_gen[qid] = gen;
                    best_val[qid] = arr;
                    pq.push({sta->vertexLevel(qv), qv});
                }
            }

            size_t visits = 0;
            bool truncated = false;
            while (!pq.empty()) {
                if (++visits > kMaxPerFfVisits) {
                    truncated = true;
                    break;
                }
                sta::Vertex* v = pq.top().v;
                pq.pop();
                const size_t vid = static_cast<size_t>(graph->id(v));
                const double arr_v = best_val[vid];

                // Check if v is a sequential data input endpoint.
                if (const auto dit = d_vert_to_ff.find(graph->id(v));
                    dit != d_vert_to_ff.end()) {
                    const int ff_w = dit->second;
                    const double req_v = double(sta::delayAsFloat(sta->required(
                        v, sta::RiseFallBoth::riseFall(), typ_scenes,
                        sta::MinMax::max())));
                    if (isFiniteSta(req_v)) {
                        double sl = req_v - arr_v;
                        // Clamp against exact OpenSTA slack to ignore false paths.
                        if (isFiniteSta(ffs[ff_w].init_setup_slack)) {
                            sl = std::max(sl, ffs[ff_w].init_setup_slack);
                        }
                        if (fu.clock && ffs[ff_w].clock == fu.clock) {
                            auto it = to_ff_slack.find(ff_w);
                            if (it == to_ff_slack.end() || sl < it->second) {
                                to_ff_slack[ff_w] = sl;
                            }
                        } else {
                            to_fixed_bound = std::min(to_fixed_bound, sl);
                        }
                    }
                    continue;
                }

                // Check if v is a top-level output port (PO).
                if (v->pin() && network->isTopLevelPort(v->pin()) &&
                    !v->isDriver(network)) {
                    const double req_v = double(sta::delayAsFloat(sta->required(
                        v, sta::RiseFallBoth::riseFall(), typ_scenes,
                        sta::MinMax::max())));
                    if (isFiniteSta(req_v)) {
                        const double sl = req_v - arr_v;
                        to_fixed_bound = std::min(to_fixed_bound, sl);
                    }
                    continue;
                }

                sta::VertexOutEdgeIterator out_it(v, graph);
                while (out_it.hasNext()) {
                    sta::Edge* e = out_it.next();
                    if (!isCombEdge(e, graph, sta, cmd_mode)) {
                        continue;
                    }
                    sta::Vertex* to = e->to(graph);
                    if (!to) {
                        continue;
                    }
                    const double d = edgeDelay(sta, e, typ_max_ap, /*is_max=*/true);
                    if (!isFiniteSta(d)) {
                        continue;
                    }
                    const double cand = arr_v + d;
                    const double req_to = double(sta::delayAsFloat(sta->required(
                        to, sta::RiseFallBoth::riseFall(), typ_scenes,
                        sta::MinMax::max())));
                    if (!isFiniteSta(req_to) || req_to - cand > prune_margin) {
                        continue;
                    }
                    const size_t tid = static_cast<size_t>(graph->id(to));
                    if (tid >= vcount) {
                        continue;
                    }
                    if (visit_gen[tid] != gen) {
                        visit_gen[tid] = gen;
                        best_val[tid] = cand;
                        pq.push({sta->vertexLevel(to), to});
                    } else if (cand > best_val[tid]) {
                        best_val[tid] = cand;
                    }
                }
            }
            if (truncated) {
                // Sound fallback: cap outgoing setup bound by exact STA slack at Q.
                for (sta::Vertex* qv : fu.q_verts) {
                    const double q_sl = double(sta::delayAsFloat(sta->slack(
                        qv, sta::RiseFallBoth::riseFall(), typ_scenes,
                        sta::MinMax::max())));
                    if (isFiniteSta(q_sl)) {
                        to_fixed_bound = std::min(to_fixed_bound, q_sl);
                    }
                }
            }
        };

        // Expand active FF set downstream up to 2 sequential hops.
        std::unordered_map<int, std::unordered_map<int, double>> fwd_setup_cache;
        std::unordered_map<int, double> fwd_fixed_cache;
        for (int hop = 0; hop < 2 && !frontier.empty(); ++hop) {
            std::vector<int> next_frontier;
            for (int ff_u : frontier) {
                if (fwd_setup_cache.contains(ff_u)) {
                    continue;
                }
                std::unordered_map<int, double> to_ff;
                double to_fixed = kInf;
                runForwardSetup(ff_u, to_ff, to_fixed);
                if (hop < 1) {
                    for (const auto& [ff_w, sl] : to_ff) {
                        if (sl < fwd_prune_margin &&
                            !ff_to_node.contains(ff_w)) {
                            if (addActive(ff_w) > 0) {
                                next_frontier.push_back(ff_w);
                            }
                        }
                    }
                }
                fwd_setup_cache.emplace(ff_u, std::move(to_ff));
                fwd_fixed_cache[ff_u] = to_fixed;
            }
            frontier = std::move(next_frontier);
        }
        // Ensure all active FFs have forward setup computed.
        for (int ff_u : active_ffs) {
            if (!fwd_setup_cache.contains(ff_u)) {
                std::unordered_map<int, double> to_ff;
                double to_fixed = kInf;
                runForwardSetup(ff_u, to_ff, to_fixed);
                fwd_setup_cache.emplace(ff_u, std::move(to_ff));
                fwd_fixed_cache[ff_u] = to_fixed;
            }
        }

        const int N = static_cast<int>(active_ffs.size());
        std::vector<SetupConstraint> setup_cons;
        std::vector<double> hold_ub(N + 1, kInf);
        // Keyed by (u_node << 20) | v_node -> min hold allowance (s_v - s_u <= allow)
        std::unordered_map<uint64_t, double> hold_pair_allow;
        auto pairKey = [](int u, int v) -> uint64_t {
            return (static_cast<uint64_t>(u) << 20) | static_cast<uint64_t>(v);
        };

        // 3a. Add forward setup constraints from active FFs.
        std::unordered_map<uint64_t, size_t> setup_pair_idx;
        auto addSetupCon = [&](int u_node, int v_node, double sl) {
            if (!isFiniteSta(sl)) {
                return;
            }
            const uint64_t key = pairKey(u_node, v_node);
            auto it = setup_pair_idx.find(key);
            if (it == setup_pair_idx.end()) {
                setup_pair_idx.emplace(key, setup_cons.size());
                setup_cons.push_back(SetupConstraint{u_node, v_node, sl, false, 0.0});
            } else if (sl < setup_cons[it->second].slack) {
                setup_cons[it->second].slack = sl;
            }
        };

        for (int idx = 0; idx < N; ++idx) {
            const int ff_u = active_ffs[idx];
            const int u_node = idx + 1;
            const double to_fixed = fwd_fixed_cache[ff_u];
            if (isFiniteSta(to_fixed)) {
                addSetupCon(u_node, 0, to_fixed);
            }
            for (const auto& [ff_w, sl] : fwd_setup_cache[ff_u]) {
                auto it = ff_to_node.find(ff_w);
                if (it != ff_to_node.end()) {
                    addSetupCon(u_node, it->second, sl);
                } else {
                    // Downstream FF outside active set has s_w = 0.
                    addSetupCon(u_node, 0, sl);
                }
            }
        }

        // 3b. Backward setup into WNS-band active FFs to capture incoming setup
        //     from non-active FFs / PIs (u_node = 0).
        for (int idx = 0; idx < N; ++idx) {
            const int ff_v = active_ffs[idx];
            const auto& fv = ffs[ff_v];
            if (fv.init_setup_slack >= crit_band_cutoff) {
                continue;
            }
            const int v_node = idx + 1;
            const double prune_margin =
                std::min(prune_pad, max_achievable_w + prune_pad);

            for (sta::Vertex* dv : fv.d_verts) {
                const double dv_sl = double(sta::delayAsFloat(sta->slack(
                    dv, sta::RiseFallBoth::riseFall(), typ_scenes,
                    sta::MinMax::max())));
                if (!isFiniteSta(dv_sl) || dv_sl >= crit_band_cutoff) {
                    continue;
                }
                const double req_dv = double(sta::delayAsFloat(sta->required(
                    dv, sta::RiseFallBoth::riseFall(), typ_scenes,
                    sta::MinMax::max())));
                if (!isFiniteSta(req_dv)) {
                    continue;
                }

                const uint32_t gen = ++cur_gen;
                std::priority_queue<HeapItem, std::vector<HeapItem>, MaxLevelCmp> pq;
                const size_t dvid = static_cast<size_t>(graph->id(dv));
                visit_gen[dvid] = gen;
                best_val[dvid] = 0.0;
                pq.push({sta->vertexLevel(dv), dv});

                size_t visits = 0;
                bool truncated = false;
                bool found_crit_src = false;
                while (!pq.empty()) {
                    if (++visits > kMaxPerFfVisits) {
                        truncated = true;
                        break;
                    }
                    sta::Vertex* y = pq.top().v;
                    pq.pop();
                    const size_t yid = static_cast<size_t>(graph->id(y));
                    const double d_to_d = best_val[yid];

                    if (y != dv) {
                        if (const auto qit = q_vert_to_ff.find(graph->id(y));
                            qit != q_vert_to_ff.end()) {
                            const int ff_k = qit->second;
                            const double arr_k = double(sta::delayAsFloat(
                                sta->arrival(y, sta::RiseFallBoth::riseFall(),
                                             typ_scenes, sta::MinMax::max())));
                            if (isFiniteSta(arr_k)) {
                                double sl =
                                    std::max(dv_sl, req_dv - (arr_k + d_to_d));
                                if (sl <= dv_sl + 0.15 * d_fo4) {
                                    found_crit_src = true;
                                }
                                auto nit = ff_to_node.find(ff_k);
                                if (nit != ff_to_node.end() &&
                                    ffs[ff_k].clock == fv.clock) {
                                    addSetupCon(nit->second, v_node, sl);
                                } else {
                                    addSetupCon(0, v_node, sl);
                                }
                            }
                            continue;
                        }
                        if (y->pin() && network->isTopLevelPort(y->pin()) &&
                            y->isDriver(network)) {
                            const double arr_pi = double(sta::delayAsFloat(
                                sta->arrival(y, sta::RiseFallBoth::riseFall(),
                                             typ_scenes, sta::MinMax::max())));
                            if (isFiniteSta(arr_pi)) {
                                const double sl =
                                    std::max(dv_sl, req_dv - (arr_pi + d_to_d));
                                if (sl <= dv_sl + 0.15 * d_fo4) {
                                    found_crit_src = true;
                                }
                                addSetupCon(0, v_node, sl);
                            }
                            continue;
                        }
                    }

                    sta::VertexInEdgeIterator in_it(y, graph);
                    while (in_it.hasNext()) {
                        sta::Edge* e = in_it.next();
                        if (!isCombEdge(e, graph, sta, cmd_mode)) {
                            continue;
                        }
                        sta::Vertex* x = e->from(graph);
                        if (!x) {
                            continue;
                        }
                        const double d =
                            edgeDelay(sta, e, typ_max_ap, /*is_max=*/true);
                        if (!isFiniteSta(d)) {
                            continue;
                        }
                        const double cand_dist = d_to_d + d;
                        const double arr_x = double(sta::delayAsFloat(
                            sta->arrival(x, sta::RiseFallBoth::riseFall(),
                                         typ_scenes, sta::MinMax::max())));
                        if (!isFiniteSta(arr_x) ||
                            req_dv - (arr_x + cand_dist) > prune_margin) {
                            continue;
                        }
                        const size_t xid = static_cast<size_t>(graph->id(x));
                        if (xid >= vcount) {
                            continue;
                        }
                        if (visit_gen[xid] != gen) {
                            visit_gen[xid] = gen;
                            best_val[xid] = cand_dist;
                            pq.push({sta->vertexLevel(x), x});
                        } else if (cand_dist > best_val[xid]) {
                            best_val[xid] = cand_dist;
                        }
                    }
                }
                if (truncated || !found_crit_src) {
                    // Sound fallback when large cone (e.g. multiplier tree) hits
                    // visit cap: bind exact STA endpoint slack against fixed launch.
                    addSetupCon(0, v_node, dv_sl);
                }
            }
        }

        // 3c. Backward hold constraints into every active FF across BOTH typ
        //     and min scenes! Use best-first (min lower-bound hold slack)
        //     ordering so short paths (including self-loops) are resolved first,
        //     and any visit-cap truncation uses the exact lower bound
        //     `top.lb_slack` on unexplored paths rather than falsely clamping
        //     on an already-skipped self-loop's `dv_hsl`.
        struct HoldHeapItem {
            double lb_slack = 0.0;
            double dist = 0.0;
            sta::Vertex* v = nullptr;
        };
        struct MinHoldLbCmp {
            bool operator()(const HoldHeapItem& a,
                            const HoldHeapItem& b) const {
                return a.lb_slack > b.lb_slack;
            }
        };
        auto scanHoldScene = [&](const sta::SceneSeq& scenes,
                                 sta::DcalcAPIndex min_ap,
                                 double scale_divisor) {
            const double prune_margin =
                max_push * scale_divisor + hold_target + prune_pad;
            for (int idx = 0; idx < N; ++idx) {
                const int ff_v = active_ffs[idx];
                const auto& fv = ffs[ff_v];
                if (!fv.pushable) {
                    continue;
                }
                const int v_node = idx + 1;
                for (sta::Vertex* dv : fv.d_verts) {
                    const double dv_hsl = double(sta::delayAsFloat(sta->slack(
                        dv, sta::RiseFallBoth::riseFall(), scenes,
                        sta::MinMax::min())));
                    if (!isFiniteSta(dv_hsl) || dv_hsl > prune_margin) {
                        continue;
                    }
                    const double req_dv = double(sta::delayAsFloat(sta->required(
                        dv, sta::RiseFallBoth::riseFall(), scenes,
                        sta::MinMax::min())));
                    if (!isFiniteSta(req_dv)) {
                        continue;
                    }

                    const uint32_t gen = ++cur_gen;
                    std::priority_queue<HoldHeapItem, std::vector<HoldHeapItem>,
                                        MinHoldLbCmp>
                        pq;
                    const size_t dvid = static_cast<size_t>(graph->id(dv));
                    visit_gen[dvid] = gen;
                    best_val[dvid] = 0.0;
                    pq.push(HoldHeapItem{dv_hsl, 0.0, dv});

                    size_t visits = 0;
                    bool truncated = false;
                    double trunc_lb_hsl = dv_hsl;
                    while (!pq.empty()) {
                        const HoldHeapItem top = pq.top();
                        const size_t yid =
                            static_cast<size_t>(graph->id(top.v));
                        if (top.dist > best_val[yid] + 1e-15) {
                            pq.pop();
                            continue;
                        }
                        if (++visits > kMaxPerFfVisits) {
                            truncated = true;
                            trunc_lb_hsl = std::max(dv_hsl, top.lb_slack);
                            break;
                        }
                        pq.pop();
                        sta::Vertex* y = top.v;
                        const double d_to_d = top.dist;

                        if (y != dv) {
                            if (const auto qit = q_vert_to_ff.find(graph->id(y));
                                qit != q_vert_to_ff.end()) {
                                const int ff_k = qit->second;
                                const double arr_k = double(sta::delayAsFloat(
                                    sta->arrival(y, sta::RiseFallBoth::riseFall(),
                                                 scenes, sta::MinMax::min())));
                                if (isFiniteSta(arr_k)) {
                                    const double hsl = std::max(
                                        dv_hsl, (arr_k + d_to_d) - req_dv);
                                    const double allow = std::max(
                                        0.0, (hsl - hold_target) / scale_divisor);
                                    auto nit = ff_to_node.find(ff_k);
                                    if (nit != ff_to_node.end() &&
                                        ffs[ff_k].clock == fv.clock) {
                                        if (nit->second != v_node) {
                                            const uint64_t key =
                                                pairKey(nit->second, v_node);
                                            auto it = hold_pair_allow.find(key);
                                            if (it == hold_pair_allow.end() ||
                                                allow < it->second) {
                                                hold_pair_allow[key] = allow;
                                            }
                                        }
                                    } else {
                                        hold_ub[v_node] =
                                            std::min(hold_ub[v_node], allow);
                                    }
                                }
                                continue;
                            }
                            if (y->pin() && network->isTopLevelPort(y->pin()) &&
                                y->isDriver(network)) {
                                const double arr_pi = double(sta::delayAsFloat(
                                    sta->arrival(y, sta::RiseFallBoth::riseFall(),
                                                 scenes, sta::MinMax::min())));
                                if (isFiniteSta(arr_pi)) {
                                    const double hsl = std::max(
                                        dv_hsl, (arr_pi + d_to_d) - req_dv);
                                    const double allow = std::max(
                                        0.0, (hsl - hold_target) / scale_divisor);
                                    hold_ub[v_node] =
                                        std::min(hold_ub[v_node], allow);
                                }
                                continue;
                            }
                        }

                        sta::VertexInEdgeIterator in_it(y, graph);
                        while (in_it.hasNext()) {
                            sta::Edge* e = in_it.next();
                            if (!isCombEdge(e, graph, sta, cmd_mode)) {
                                continue;
                            }
                            sta::Vertex* x = e->from(graph);
                            if (!x) {
                                continue;
                            }
                            const double d =
                                edgeDelay(sta, e, min_ap, /*is_max=*/false);
                            if (!isFiniteSta(d)) {
                                continue;
                            }
                            const double cand_dist = d_to_d + d;
                            const double arr_x = double(sta::delayAsFloat(
                                sta->arrival(x, sta::RiseFallBoth::riseFall(),
                                             scenes, sta::MinMax::min())));
                            const double lb_x = (arr_x + cand_dist) - req_dv;
                            if (!isFiniteSta(arr_x) || lb_x > prune_margin) {
                                continue;
                            }
                            const size_t xid = static_cast<size_t>(graph->id(x));
                            if (xid >= vcount) {
                                continue;
                            }
                            if (visit_gen[xid] != gen ||
                                cand_dist + 1e-15 < best_val[xid]) {
                                visit_gen[xid] = gen;
                                best_val[xid] = cand_dist;
                                pq.push(HoldHeapItem{lb_x, cand_dist, x});
                            }
                        }
                    }
                    if (truncated) {
                        const double allow = std::max(
                            0.0, (trunc_lb_hsl - hold_target) / scale_divisor);
                        hold_ub[v_node] = std::min(hold_ub[v_node], allow);
                    }
                }
            }
        };

        scanHoldScene(typ_scenes, typ_min_ap, 1.0);
        if (dual_corner) {
            scanHoldScene(min_scenes, min_min_ap, alpha_hold);
        }

        // 4. Binary search target W with SPFA (and bottleneck-cycle relaxation
        //    so a single self-loop never blocks secondary paths / TNS recovery).
        auto remainingPushCap = [&](int ff_id) -> double {
            const double used = cumulative_push[ffs[ff_id].inst];
            return std::max(0.0, max_push - used);
        };

        auto buildEdgesForW = [&](double target_w) {
            std::vector<DiffEdge> edges;
            edges.reserve(2 * N + hold_pair_allow.size() + setup_cons.size());
            for (int i = 1; i <= N; ++i) {
                const int ff_id = active_ffs[i - 1];
                // s_i >= 0  <=>  x_i - x_0 <= 0
                edges.push_back(DiffEdge{0, i, 0.0, false, -1});
                // s_i <= ub_i  <=>  x_0 - x_i <= ub_i
                const double ub =
                    ffs[ff_id].pushable
                        ? std::min(remainingPushCap(ff_id), hold_ub[i])
                        : 0.0;
                edges.push_back(DiffEdge{i, 0, ub, false, -1});
            }
            for (const auto& [key, allow] : hold_pair_allow) {
                const int u = static_cast<int>(key >> 20);
                const int v = static_cast<int>(key & ((1ULL << 20) - 1));
                // s_v - s_u <= allow  <=>  x_u - x_v <= allow
                edges.push_back(DiffEdge{v, u, allow, false, -1});
            }
            for (int si = 0; si < static_cast<int>(setup_cons.size()); ++si) {
                const auto& sc = setup_cons[si];
                const double w = sc.pinned ? sc.pin_w : target_w;
                // s_u - s_v <= slack - w  <=>  x_v - x_u <= slack - w
                edges.push_back(
                    DiffEdge{sc.u, sc.v, sc.slack - w, true, si});
            }
            return edges;
        };

        // Pin any self-loops (u == v) immediately to their own slack so they
        // never trigger false infeasibility when target_w > sc.slack.
        double worst_unpinned = cur_setup_wns;
        for (auto& sc : setup_cons) {
            if (sc.u == sc.v && sc.slack < 0.0) {
                sc.pinned = true;
                sc.pin_w = sc.slack;
            }
            if (!sc.pinned) {
                worst_unpinned = std::min(worst_unpinned, sc.slack);
            }
        }

        // 4. Pure WNS-focused binary search with SPFA (minimum-perturbation
        //    x_i = -s_i). Stop immediately if global WNS cannot improve >15ps
        //    so we never insert hundreds of buffers for negligible WNS gain.
        std::vector<double> best_x(N + 1, 0.0);
        double solved_w = cur_setup_wns;
        bool solved_any = false;
        {
            double lo = cur_setup_wns;
            double hi = max_achievable_w;
            std::vector<double> cur_x;
            if (!solveDiffConstraintsSPFA(N + 1, buildEdgesForW(lo), cur_x)) {
                lo = std::min(lo, worst_unpinned - 1e-12);
                if (solveDiffConstraintsSPFA(N + 1, buildEdgesForW(lo), cur_x)) {
                    best_x = cur_x;
                    solved_w = lo;
                    solved_any = true;
                }
            } else {
                best_x = cur_x;
                solved_w = lo;
                solved_any = true;
            }
            if (solved_any) {
                for (int bs = 0; bs < 14; ++bs) {
                    const double mid = 0.5 * (lo + hi);
                    std::vector<double> trial_x;
                    if (solveDiffConstraintsSPFA(N + 1, buildEdgesForW(mid),
                                                 trial_x)) {
                        lo = mid;
                        best_x = std::move(trial_x);
                        solved_w = mid;
                    } else {
                        hi = mid;
                    }
                }
            }
        }

        if (!solved_any || solved_w <= cur_setup_wns + min_wns_gain) {
            break;
        }

        // 5. Collect FFs needing push and group nearby FFs on the SAME clk_net
        //    with similar target delay into shared clock buffer clusters.
        struct PushReq {
            int ff_id = -1;
            odb::dbNet* ck_net = nullptr;
            double target_s = 0.0;
            double ub_s = 0.0;
            int x = 0;
            int y = 0;
        };
        std::vector<PushReq> reqs;
        for (int i = 1; i <= N; ++i) {
            const int ff_id = active_ffs[i - 1];
            if (!ffs[ff_id].pushable) {
                continue;
            }
            const double s_i = -best_x[i];
            if (s_i < 0.65 * palette.front().d_typ) {
                continue;
            }
            const double ub_i = std::min(remainingPushCap(ff_id), hold_ub[i]);
            if (ub_i < 0.85 * palette.front().d_typ) {
                continue;
            }
            int fx = 0, fy = 0;
            ffs[ff_id].inst->getLocation(fx, fy);
            reqs.push_back(PushReq{ff_id, ffs[ff_id].ck_iterm->getNet(), s_i,
                                   ub_i, fx, fy});
        }
        if (reqs.empty()) {
            break;
        }

        const int max_cluster_hpwl_dbu = static_cast<int>(
            std::llround(settings.max_cluster_hpwl_rows * double(row_h_dbu)));
        const size_t max_cluster_fanout =
            std::max<size_t>(1, settings.max_cluster_fanout);
        const double cluster_delay_spread = 0.55 * d_fo4;
        const double ub_slack_tol = 0.12 * d_fo4;

        // Group requests by clk_net, then greedily cluster spatially + by delay.
        std::unordered_map<odb::dbNet*, std::vector<size_t>> by_net;
        for (size_t ri = 0; ri < reqs.size(); ++ri) {
            by_net[reqs[ri].ck_net].push_back(ri);
        }

        struct PushCluster {
            odb::dbNet* ck_net = nullptr;
            std::vector<size_t> members; // indices into reqs
            double target_s = 0.0;
            double min_ub_s = kInf;
            int cx = 0;
            int cy = 0;
            double hpwl_um = 0.0;
            std::vector<odb::dbMaster*> chain;
            double chain_d = 0.0;
        };

        auto finalizeCluster = [&](odb::dbNet* ck_net,
                                   const std::vector<size_t>& mems,
                                   std::vector<PushCluster>& out_clusters) {
            if (mems.empty()) {
                return;
            }
            // Recursively halve cluster if load slew is too high for current K.
            std::vector<std::vector<size_t>> stack;
            stack.push_back(mems);
            while (!stack.empty()) {
                auto cur = std::move(stack.back());
                stack.pop_back();
                if (cur.empty()) {
                    continue;
                }
                const size_t k_cnt = cur.size();
                double max_t = 0.0;
                double min_ub = kInf;
                long long sx = 0, sy = 0;
                int xmin = reqs[cur[0]].x;
                int xmax = xmin;
                int ymin = reqs[cur[0]].y;
                int ymax = ymin;
                for (size_t idx : cur) {
                    max_t = std::max(max_t, reqs[idx].target_s);
                    min_ub = std::min(min_ub, reqs[idx].ub_s);
                    sx += reqs[idx].x;
                    sy += reqs[idx].y;
                    xmin = std::min(xmin, reqs[idx].x);
                    xmax = std::max(xmax, reqs[idx].x);
                    ymin = std::min(ymin, reqs[idx].y);
                    ymax = std::max(ymax, reqs[idx].y);
                }
                const int cx =
                    static_cast<int>(sx / static_cast<long long>(k_cnt));
                const int cy =
                    static_cast<int>(sy / static_cast<long long>(k_cnt));
                const double hpwl_dbu = double((xmax - xmin) + (ymax - ymin));
                const double hpwl_um = hpwl_dbu / dbu;
                const double est_load =
                    double(k_cnt) * med_ck_cap + hpwl_dbu * dbu_to_m * wire_cap_per_m;
                const double tgt = std::min(max_t, min_ub);
                std::vector<odb::dbMaster*> chain;
                double chain_d = 0.0;
                if (selectClusterChain(tgt, min_ub, slew_typ_f,
                                       static_cast<float>(est_load), d_fo4,
                                       max_allowed_slew, pvt_typ,
                                       all_valid_cells, chain, chain_d)) {
                    out_clusters.push_back(PushCluster{
                        ck_net, std::move(cur), tgt, min_ub, cx, cy, hpwl_um,
                        std::move(chain), chain_d});
                } else if (k_cnt > 1) {
                    // Split spatially along longer axis.
                    const bool split_x = (xmax - xmin) >= (ymax - ymin);
                    std::sort(cur.begin(), cur.end(), [&](size_t a, size_t b) {
                        return split_x ? (reqs[a].x < reqs[b].x)
                                       : (reqs[a].y < reqs[b].y);
                    });
                    const size_t mid = k_cnt / 2;
                    stack.emplace_back(cur.begin() + mid, cur.end());
                    stack.emplace_back(cur.begin(), cur.begin() + mid);
                }
            }
        };

        std::vector<PushCluster> clusters;
        for (auto& [ck_net, idxs] : by_net) {
            std::sort(idxs.begin(), idxs.end(), [&](size_t a, size_t b) {
                return reqs[a].target_s > reqs[b].target_s;
            });
            std::vector<uint8_t> used(idxs.size(), 0);
            for (size_t i = 0; i < idxs.size(); ++i) {
                if (used[i]) {
                    continue;
                }
                used[i] = 1;
                const auto& r0 = reqs[idxs[i]];
                std::vector<size_t> mems{idxs[i]};
                double min_t = r0.target_s;
                double max_t = r0.target_s;
                double min_ub = r0.ub_s;
                int xmin = r0.x, xmax = r0.x, ymin = r0.y, ymax = r0.y;

                for (size_t j = i + 1;
                     j < idxs.size() && mems.size() < max_cluster_fanout; ++j) {
                    if (used[j]) {
                        continue;
                    }
                    const auto& rj = reqs[idxs[j]];
                    const double nt_min = std::min(min_t, rj.target_s);
                    const double nt_max = std::max(max_t, rj.target_s);
                    const double nub = std::min(min_ub, rj.ub_s);
                    if (nt_max - nt_min > cluster_delay_spread ||
                        nt_max > nub + ub_slack_tol) {
                        continue;
                    }
                    const int nxmin = std::min(xmin, rj.x);
                    const int nxmax = std::max(xmax, rj.x);
                    const int nymin = std::min(ymin, rj.y);
                    const int nymax = std::max(ymax, rj.y);
                    if ((nxmax - nxmin) + (nymax - nymin) >
                        max_cluster_hpwl_dbu) {
                        continue;
                    }
                    used[j] = 1;
                    mems.push_back(idxs[j]);
                    min_t = nt_min;
                    max_t = nt_max;
                    min_ub = nub;
                    xmin = nxmin;
                    xmax = nxmax;
                    ymin = nymin;
                    ymax = nymax;
                }
                finalizeCluster(ck_net, mems, clusters);
            }
        }
        if (clusters.empty()) {
            break;
        }

        // Prioritize clusters with largest target push / most FFs saved per buffer.
        std::sort(clusters.begin(), clusters.end(),
                  [&](const PushCluster& a, const PushCluster& b) {
                      if (std::abs(a.target_s - b.target_s) > 0.20 * d_fo4) {
                          return a.target_s > b.target_s;
                      }
                      return a.members.size() > b.members.size();
                  });

        // 6. Apply shared clock delay chains inside EcoTransaction + IncrementalAbacus.
        EcoTransaction tx(block);
        abacus->beginTx();
        std::vector<odb::dbInst*> new_bufs;
        unsigned pushed_this_round = 0;
        bool eco_ok = true;

        const unsigned buf_cap = std::min(
            settings.max_buffers,
            std::max<unsigned>(48u, static_cast<unsigned>(ffs.size()) / 12u));
        std::vector<std::pair<odb::dbInst*, double>> applied_pushes;
        for (const auto& cl : clusters) {
            if (total_bufs_inserted + new_bufs.size() + cl.chain.size() >
                buf_cap) {
                break;
            }
            std::vector<odb::dbObject*> loads;
            loads.reserve(cl.members.size());
            for (size_t ri : cl.members) {
                loads.push_back(ffs[reqs[ri].ff_id].ck_iterm);
            }
            odb::dbNet* cur_net = cl.ck_net;
            bool cl_ok = true;
            for (odb::dbMaster* master : cl.chain) {
                BufferInsertionOptions bopts;
                bopts.location = BufferLocation{cl.cx, cl.cy};
                bopts.buffer_name_prefix = "uskew_buf";
                bopts.net_name_prefix = "uskew_net";
                auto ins = OpenDbBufferInserter::insertBufferBeforeLoads(
                    cur_net, loads, master, bopts);
                if (!ins.ok() || !ins.buffer || !ins.output_net) {
                    cl_ok = false;
                    break;
                }
                ins.output_net->setSigType(odb::dbSigType::CLOCK);
                if (!abacus->insertCell(ins.buffer, cl.cx, cl.cy)) {
                    cl_ok = false;
                    break;
                }
                new_bufs.push_back(ins.buffer);
                cur_net = ins.output_net;
            }
            if (!cl_ok) {
                eco_ok = false;
                break;
            }
            for (size_t ri : cl.members) {
                applied_pushes.emplace_back(ffs[reqs[ri].ff_id].inst, cl.chain_d);
            }
            pushed_this_round += static_cast<unsigned>(cl.members.size());
        }

        std::vector<odb::dbInst*> moved_insts;
        if (eco_ok && !new_bufs.empty()) {
            abacus->applyPendingToDb(&moved_insts);
            eco_ok = abacus->verifyLegal();
        }
        if (eco_ok && !new_bufs.empty()) {
            try {
                session.design().getOpendp()->checkPlacement(false);
            } catch (const std::exception& err) {
                spdlog::warn("useful-skew: check_placement failed ({}); rolling back",
                             err.what());
                eco_ok = false;
            }
        }

        if (!eco_ok || new_bufs.empty()) {
            abacus->rollbackTx();
            tx.rollback();
            break;
        }

        session.reconnectSupplies();
        sta->clkPinsInvalid(cmd_mode);
        sta->ensureClkNetwork(cmd_mode);
        std::vector<odb::dbNet*> round_ecc_nets;
        if (gr_mode) {
            round_ecc_nets = session.collectEccGrNetsForInstances(moved_insts);
            session.markInstancesDirtyForIncrementalGr(moved_insts);
        }
        tx.suspend();
        session.refresh();

        double after_setup_wns = 0.0, after_setup_tns = 0.0;
        double after_hold_min = 0.0, after_hold_typ = 0.0;
        unsigned after_slew = 0, after_cap = 0;
        measureCornerMetrics(sta, setup_scene, hold_scene, after_setup_wns,
                             after_setup_tns, after_hold_min, after_hold_typ,
                             after_slew, after_cap);

        const double wns_gain = after_setup_wns - cur_setup_wns;
        const double tns_dip_lim =
            std::max(2.0 * d_fo4, 0.015 * std::abs(cur_setup_tns));
        const bool tns_ok = (after_setup_tns >= cur_setup_tns - tns_dip_lim);
        const double hold_floor =
            std::min(cur_hold_min, settings.hold_margin_s) - hold_floor_tol;
        const bool hold_ok = (after_hold_min >= hold_floor) &&
                             (after_hold_typ >=
                              std::min(cur_hold_typ, settings.hold_margin_s) -
                                  hold_floor_tol);
        const bool drv_ok =
            (after_slew <= cur_slew + 2) && (after_cap <= cur_cap + 2);
        // Process-normalized high-ROI WNS gate:
        //   - Standard: WNS gain >= 0.25*d_fo4 with >= 0.03*d_fo4/buf (or <=24 bufs)
        //   - Array breakthrough: large WNS gain >= 2.0*d_fo4 with >= 0.012*d_fo4/buf
        //     and added buffers <= 1% of chip instances (e.g. distributed MAC arrays).
        const double gain_per_buf =
            wns_gain / std::max(1.0, double(new_bufs.size()));
        const double ps_per_buf = gain_per_buf * 1e12;
        const size_t array_buf_lim =
            std::max<size_t>(48u, block->getInsts().size() / 100u);
        const bool array_breakthrough =
            (wns_gain >= 2.0 * d_fo4) &&
            (gain_per_buf >= 0.012 * d_fo4) &&
            (new_bufs.size() <= array_buf_lim);
        const bool timing_gain =
            (wns_gain >= min_wns_gain) &&
            (gain_per_buf >= 0.03 * d_fo4 || new_bufs.size() <= 24 ||
             array_breakthrough);

        if (timing_gain && tns_ok && hold_ok && drv_ok) {
            abacus->commitTx();
            tx.commit();
            for (const auto& [inst_ptr, pushed_d] : applied_pushes) {
                cumulative_push[inst_ptr] += pushed_d;
            }
            ++result.rounds_accepted;
            result.ffs_pushed += pushed_this_round;
            result.buffers_inserted += static_cast<unsigned>(new_bufs.size());
            total_bufs_inserted += static_cast<unsigned>(new_bufs.size());
            result.setup_wns_after_s = after_setup_wns;
            result.setup_tns_after_s = after_setup_tns;
            result.hold_wns_after_s = after_hold_min;
            result.placement_legalized = true;
            spdlog::info(
                "useful-skew round {}: ACCEPTED (active_ffs={}, pushed={} FFs, "
                "bufs=+{}, {:.1f}ps/buf, moved={}, max_disp={:.2f}um) | typ "
                "setup WNS {:.3f}->{:.3f}ns ({:+.1f}ps) TNS {:.1f}->{:.1f}ns | "
                "min hold {:.3f}->{:.3f}ns | drv {}/{}->{}/{}",
                round + 1, N, pushed_this_round, new_bufs.size(), ps_per_buf,
                moved_insts.size(), abacus->maxDisplacementDbu() / dbu,
                cur_setup_wns * 1e9, after_setup_wns * 1e9, wns_gain * 1e12,
                cur_setup_tns * 1e9, after_setup_tns * 1e9, cur_hold_min * 1e9,
                after_hold_min * 1e9, cur_slew, cur_cap, after_slew, after_cap);
        } else {
            spdlog::info(
                "useful-skew round {}: ROLLED BACK (pushed={}, bufs=+{}, "
                "wns {:+.1f}ps, hold_min {:.3f}->{:.3f}ns, drv {}/{}->{}/{})",
                round + 1, pushed_this_round, new_bufs.size(), wns_gain * 1e12,
                cur_hold_min * 1e9, after_hold_min * 1e9, cur_slew, cur_cap,
                after_slew, after_cap);
            std::unordered_set<odb::dbInst*> created_set(new_bufs.begin(),
                                                         new_bufs.end());
            std::vector<odb::dbInst*> surviving_moved;
            surviving_moved.reserve(moved_insts.size());
            for (auto* inst : moved_insts) {
                if (!created_set.contains(inst)) {
                    surviving_moved.push_back(inst);
                }
            }
            abacus->rollbackTx();
            tx.rollback();
            sta->clkPinsInvalid(cmd_mode);
            sta->ensureClkNetwork(cmd_mode);
            if (gr_mode) {
                const auto restored = session.restoreEccGrNets(round_ecc_nets);
                std::vector<odb::dbNet*> non_restored;
                std::unordered_set<odb::dbNet*> seen_nr;
                for (auto* inst : surviving_moved) {
                    if (!inst) {
                        continue;
                    }
                    for (auto* it : inst->getITerms()) {
                        auto* n = it->getNet();
                        if (n && !restored.contains(n->getId()) &&
                            seen_nr.insert(n).second) {
                            non_restored.push_back(n);
                        }
                    }
                }
                if (!non_restored.empty()) {
                    session.markNetsDirtyForIncrementalGr(non_restored);
                }
            }
            session.refresh();
            break;
        }
    }

    // Ultra-lightweight dual-corner Top-WNS VT/Resize polish: after useful skew
    // shifts the critical path onto a previously secondary cone, clean up any
    // remaining undersized or high-VT combinational gates on the new Top-WNS
    // band while strictly guarding dual-corner hold and DRV.
    if (result.rounds_accepted > 0 &&
        result.setup_wns_after_s < -neg_slack_eps && abacus->active()) {
        sta::LibertyLibrarySeq equiv_libs;
        for (auto* lib : setup_scene->libertyLibraries(sta::MinMax::max())) {
            if (lib) {
                equiv_libs.push_back(lib);
            }
        }
        if (!equiv_libs.empty()) {
            sta->makeEquivCells(&equiv_libs, nullptr);
        }
        unsigned total_polished = 0;
        const unsigned max_polish_passes = gr_mode ? 2u : 4u;
        for (unsigned ppass = 0; ppass < max_polish_passes; ++ppass) {
            sta->ensureGraph();
            graph = sta->graph();
            double cur_wns = 0.0, cur_tns = 0.0;
            double cur_hmin = 0.0, cur_htyp = 0.0;
            unsigned cur_slew = 0, cur_cap = 0;
            measureCornerMetrics(sta, setup_scene, hold_scene, cur_wns, cur_tns,
                                 cur_hmin, cur_htyp, cur_slew, cur_cap);
            if (!isFiniteSta(cur_wns) || cur_wns >= -neg_slack_eps) {
                break;
            }
            const double band_cut = cur_wns + 2.5 * d_fo4;

            struct PolishCand {
                odb::dbInst* inst = nullptr;
                odb::dbMaster* master = nullptr;
                double est_save = 0.0;
            };
            std::vector<PolishCand> cands;

            for (auto* inst : block->getInsts()) {
                if (!inst || !inst->getMaster() || inst->isFixed() ||
                    inst->isDoNotTouch() || protected_set.contains(inst) ||
                    !inst->getMaster()->isCore()) {
                    continue;
                }
                auto* orig_lcell = network->libertyCell(inst);
                if (!orig_lcell || orig_lcell->hasSequentials() ||
                    orig_lcell->isClockGate()) {
                    continue;
                }

                // Find the worst-slack combinational output pin on this gate.
                odb::dbITerm* crit_out = nullptr;
                sta::Vertex* crit_out_v = nullptr;
                double worst_out_slk = kInf;
                for (auto* iterm : inst->getITerms()) {
                    if (!iterm || !iterm->getNet() ||
                        iterm->getIoType() != odb::dbIoType::OUTPUT) {
                        continue;
                    }
                    const sta::Pin* pin = network->dbToSta(iterm);
                    if (!pin || sta->isClock(pin, cmd_mode)) {
                        continue;
                    }
                    auto* ov = graph->pinDrvrVertex(pin);
                    if (!ov) {
                        continue;
                    }
                    const double sl = double(sta::delayAsFloat(sta->slack(
                        ov, sta::RiseFallBoth::riseFall(), typ_scenes,
                        sta::MinMax::max())));
                    if (isFiniteSta(sl) && sl < worst_out_slk) {
                        worst_out_slk = sl;
                        crit_out = iterm;
                        crit_out_v = ov;
                    }
                }
                if (!crit_out || !crit_out_v || worst_out_slk > band_cut) {
                    continue;
                }

                // Dual-corner hold slack at this output pin.
                const double out_hmin = double(sta::delayAsFloat(sta->slack(
                    crit_out_v, sta::RiseFallBoth::riseFall(), min_scenes,
                    sta::MinMax::min())));
                const double out_htyp = double(sta::delayAsFloat(sta->slack(
                    crit_out_v, sta::RiseFallBoth::riseFall(), typ_scenes,
                    sta::MinMax::min())));
                if ((isFiniteSta(out_hmin) && out_hmin < hold_target + 0.25 * d_fo4) ||
                    (isFiniteSta(out_htyp) && out_htyp < hold_target + 0.25 * d_fo4)) {
                    continue;
                }

                // Find worst-slack input pin driving crit_out_v.
                odb::dbITerm* crit_in = nullptr;
                sta::Vertex* crit_in_v = nullptr;
                double worst_in_slk = kInf;
                for (auto* iterm : inst->getITerms()) {
                    if (!iterm || !iterm->getNet() ||
                        iterm->getIoType() != odb::dbIoType::INPUT) {
                        continue;
                    }
                    const sta::Pin* pin = network->dbToSta(iterm);
                    auto* iv = pin ? graph->pinLoadVertex(pin) : nullptr;
                    if (!iv) {
                        continue;
                    }
                    const double sl = double(sta::delayAsFloat(sta->slack(
                        iv, sta::RiseFallBoth::riseFall(), typ_scenes,
                        sta::MinMax::max())));
                    if (isFiniteSta(sl) && sl < worst_in_slk) {
                        worst_in_slk = sl;
                        crit_in = iterm;
                        crit_in_v = iv;
                    }
                }
                if (!crit_in || !crit_in_v) {
                    continue;
                }

                const sta::Pin* sta_out = network->dbToSta(crit_out);
                const float out_cap = sta->graphDelayCalc()->loadCap(
                    sta_out, setup_scene, sta::MinMax::max());
                const float in_slew = sta::delayAsFloat(sta->slew(
                    crit_in_v, sta::RiseFallBoth::riseFall(), typ_scenes,
                    sta::MinMax::max()));
                if (!std::isfinite(out_cap) || out_cap <= 0.0f ||
                    !std::isfinite(in_slew) || in_slew < 0.0f) {
                    continue;
                }
                const std::string in_name_s = crit_in->getMTerm()->getName();
                const std::string out_name_s = crit_out->getMTerm()->getName();
                const char* in_name = in_name_s.c_str();
                const char* out_name = out_name_s.c_str();
                double orig_d = 0.0, orig_s = 0.0;
                if (!evalCellArcDelay(orig_lcell, in_name, out_name, pvt_typ,
                                      in_slew, out_cap, orig_d, orig_s)) {
                    continue;
                }
                auto* orig_in_lp = orig_lcell->findLibertyPort(in_name);
                const double orig_cin =
                    (orig_in_lp && orig_in_lp->capacitance() > 0.0f)
                        ? double(orig_in_lp->capacitance())
                        : med_ck_cap;
                auto* orig_master = inst->getMaster();
                const double orig_w = std::max(1.0, double(orig_master->getWidth()));

                auto* eq_cells = sta->equivCells(orig_lcell);
                if (!eq_cells) {
                    continue;
                }
                odb::dbMaster* best_master = nullptr;
                double best_obj = kInf;
                double best_save = 0.0;
                for (sta::LibertyCell* clc : *eq_cells) {
                    if (!clc || clc == orig_lcell || clc->dontUse() ||
                        (resizer && resizer->dontUse(clc))) {
                        continue;
                    }
                    odb::dbMaster* cm = network->staToDb(clc);
                    if (!cm || cm == orig_master ||
                        !compatibleCellMasters(orig_master, cm)) {
                        continue;
                    }
                    auto* c_in_lp = clc->findLibertyPort(in_name);
                    if (c_in_lp &&
                        double(c_in_lp->capacitance()) >
                            std::max(5.0 * orig_cin, orig_cin + 4.0 * med_ck_cap)) {
                        continue;
                    }
                    double cd = 0.0, cs = 0.0;
                    if (!evalCellArcDelay(clc, in_name, out_name, pvt_typ,
                                          in_slew, out_cap, cd, cs)) {
                        continue;
                    }
                    const double save =
                        (orig_d - cd) + 0.25 * (orig_s - cs);
                    if (save < 0.25 * d_fo4) {
                        continue;
                    }
                    if ((isFiniteSta(out_hmin) &&
                         out_hmin < hold_target + 0.85 * save) ||
                        (isFiniteSta(out_htyp) &&
                         out_htyp < hold_target + save)) {
                        continue;
                    }
                    const double w_ratio = double(cm->getWidth()) / orig_w;
                    const double obj =
                        cd + 0.25 * cs + 0.08 * d_fo4 * std::max(0.0, w_ratio - 1.0);
                    if (obj < best_obj) {
                        best_obj = obj;
                        best_master = cm;
                        best_save = save;
                    }
                }
                if (best_master) {
                    cands.push_back(PolishCand{inst, best_master, best_save});
                }
            }

            if (cands.empty()) {
                break;
            }
            std::sort(cands.begin(), cands.end(),
                      [](const PolishCand& a, const PolishCand& b) {
                          return a.est_save > b.est_save;
                      });
            if (cands.size() > 24) {
                cands.resize(24);
            }

            EcoTransaction ptx(block);
            abacus->beginTx();
            std::vector<odb::dbInst*> resized_insts;
            bool pok = true;
            for (const auto& c : cands) {
                if (!replaceCell(CellReplacement{c.inst, c.master}) ||
                    !abacus->resizeCell(
                        c.inst, static_cast<int>(c.master->getWidth()))) {
                    pok = false;
                    break;
                }
                resized_insts.push_back(c.inst);
            }
            std::vector<odb::dbInst*> pmoved;
            if (pok && !resized_insts.empty()) {
                abacus->applyPendingToDb(&pmoved);
                pok = abacus->verifyLegal();
            }
            if (pok && !resized_insts.empty()) {
                try {
                    session.design().getOpendp()->checkPlacement(false);
                } catch (const std::exception&) {
                    pok = false;
                }
            }
            if (!pok || resized_insts.empty()) {
                abacus->rollbackTx();
                ptx.rollback();
                break;
            }

            session.reconnectSupplies();
            std::vector<odb::dbNet*> polish_ecc_nets;
            if (gr_mode) {
                std::vector<odb::dbInst*> dirty = pmoved;
                dirty.insert(dirty.end(), resized_insts.begin(),
                             resized_insts.end());
                polish_ecc_nets = session.collectEccGrNetsForInstances(dirty);
                session.markInstancesDirtyForIncrementalGr(dirty);
            }
            ptx.suspend();
            session.refresh();

            double awns = 0.0, atns = 0.0, ahmin = 0.0, ahtyp = 0.0;
            unsigned aslew = 0, acap = 0;
            measureCornerMetrics(sta, setup_scene, hold_scene, awns, atns,
                                 ahmin, ahtyp, aslew, acap);
            const double wg = awns - cur_wns;
            const double tg = atns - cur_tns;
            const double ptns_lim =
                std::max(1.5 * d_fo4, 0.01 * std::abs(cur_tns));
            const bool p_hold_ok =
                (ahmin >= std::min(cur_hmin, settings.hold_margin_s) -
                              hold_floor_tol) &&
                (ahtyp >= std::min(cur_htyp, settings.hold_margin_s) -
                              hold_floor_tol);
            const bool p_drv_ok =
                (aslew <= cur_slew) && (acap <= cur_cap);
            const bool p_gain_ok =
                (wg >= 0.10 * d_fo4 && atns >= cur_tns - ptns_lim) ||
                (wg >= -0.02 * d_fo4 && tg >= 1.0 * d_fo4);

            if (p_gain_ok && p_hold_ok && p_drv_ok) {
                abacus->commitTx();
                ptx.commit();
                total_polished += static_cast<unsigned>(resized_insts.size());
                result.setup_wns_after_s = awns;
                result.setup_tns_after_s = atns;
                result.hold_wns_after_s = ahmin;
                result.placement_legalized = true;
                spdlog::info(
                    "useful-skew polish {}: ACCEPTED (resized={}, moved={}) | "
                    "typ setup WNS {:.3f}->{:.3f}ns ({:+.1f}ps) TNS "
                    "{:.1f}->{:.1f}ns | min hold {:.3f}->{:.3f}ns | drv "
                    "{}/{}->{}/{}",
                    ppass + 1, resized_insts.size(), pmoved.size(),
                    cur_wns * 1e9, awns * 1e9, wg * 1e12, cur_tns * 1e9,
                    atns * 1e9, cur_hmin * 1e9, ahmin * 1e9, cur_slew, cur_cap,
                    aslew, acap);
            } else {
                spdlog::info(
                    "useful-skew polish {}: ROLLED BACK (resized={}, wns "
                    "{:+.1f}ps, tns {:+.1f}ps, hold_min {:.3f}->{:.3f}ns, drv "
                    "{}/{}->{}/{})",
                    ppass + 1, resized_insts.size(), wg * 1e12, tg * 1e12,
                    cur_hmin * 1e9, ahmin * 1e9, cur_slew, cur_cap, aslew, acap);
                abacus->rollbackTx();
                ptx.rollback();
                if (gr_mode) {
                    const auto restored =
                        session.restoreEccGrNets(polish_ecc_nets);
                    std::vector<odb::dbInst*> dirty = pmoved;
                    dirty.insert(dirty.end(), resized_insts.begin(),
                                 resized_insts.end());
                    std::vector<odb::dbNet*> non_restored;
                    std::unordered_set<odb::dbNet*> seen_nr;
                    for (auto* inst : dirty) {
                        if (!inst) {
                            continue;
                        }
                        for (auto* it : inst->getITerms()) {
                            auto* n = it->getNet();
                            if (n && !restored.contains(n->getId()) &&
                                seen_nr.insert(n).second) {
                                non_restored.push_back(n);
                            }
                        }
                    }
                    if (!non_restored.empty()) {
                        session.markNetsDirtyForIncrementalGr(non_restored);
                    }
                }
                session.refresh();
                break;
            }
        }
        (void)total_polished;
    }

    return result;
}

ZeroDispPolishResult runZeroDispSameFootprintPolish(
    DesignSession& session, double hold_margin_s,
    const std::vector<odb::dbInst*>& protected_instances) {
    using Clock = std::chrono::steady_clock;
    const auto t0 = Clock::now();
    ZeroDispPolishResult res;
    auto* block = session.block();
    auto* sta = session.timing();
    if (!block || !sta) {
        return res;
    }
    auto* network = sta->getDbNetwork();
    auto* resizer = session.design().getResizer();
    auto* estimator = session.parasiticsEstimator();
    auto* cmd_mode = sta->cmdMode();
    if (!network || !cmd_mode) {
        return res;
    }

    sta::Scene* setup_scene = sta->findScene("typ");
    if (!setup_scene && !sta->scenes().empty()) {
        setup_scene = sta->scenes().front();
    }
    sta::Scene* hold_scene = sta->findScene("min");
    if (!hold_scene) {
        hold_scene = setup_scene;
    }
    if (!setup_scene || !hold_scene) {
        return res;
    }

    sta::SceneSeq typ_scenes{setup_scene};
    sta::SceneSeq min_scenes{hold_scene};
    const sta::Pvt* pvt_typ = setup_scene->sdc()->operatingConditions(sta::MinMax::max());

    sta::LibertyLibrarySeq equiv_libs;
    for (auto* lib : setup_scene->libertyLibraries(sta::MinMax::max())) {
        if (lib) {
            equiv_libs.push_back(lib);
        }
    }
    if (!equiv_libs.empty()) {
        sta->makeEquivCells(&equiv_libs, nullptr);
    }

    std::unordered_set<odb::dbInst*> protected_set(
        protected_instances.begin(), protected_instances.end());

    sta->ensureGraph();
    sta->updateTiming(false);
    sta->findRequireds();

    double cur_wns = 0.0, cur_tns = 0.0, cur_hmin = 0.0, cur_htyp = 0.0;
    unsigned cur_slew = 0, cur_cap = 0;
    measureCornerMetrics(sta, setup_scene, hold_scene, cur_wns, cur_tns,
                         cur_hmin, cur_htyp, cur_slew, cur_cap);
    res.setup_wns_before_s = cur_wns;
    res.setup_tns_before_s = cur_tns;
    res.hold_wns_before_s = cur_hmin;
    res.slew_before = cur_slew;
    res.cap_before = cur_cap;
    res.setup_wns_after_s = cur_wns;
    res.setup_tns_after_s = cur_tns;
    res.hold_wns_after_s = cur_hmin;
    res.slew_after = cur_slew;
    res.cap_after = cur_cap;

    auto invalidateInstNets = [&](const std::vector<odb::dbInst*>& insts) {
        std::unordered_set<const sta::Net*> seen_nets;
        for (auto* inst : insts) {
            if (!inst) {
                continue;
            }
            for (auto* iterm : inst->getITerms()) {
                auto* db_net = iterm->getNet();
                if (!db_net || db_net->isSpecial() ||
                    db_net->getSigType().isSupply()) {
                    continue;
                }
                const sta::Net* sta_net = network->dbToSta(db_net);
                if (!sta_net || !seen_nets.insert(sta_net).second) {
                    continue;
                }
                if (estimator && estimator->isSpefNet(sta_net)) {
                    estimator->spefNetMasterSwapped(sta_net);
                }
                sta->delaysInvalidFromFanin(sta_net);
            }
        }
    };

    // Pause GR/ODB move observers so strictly zero-displacement same-footprint
    // master swaps never trigger FastRoute reroutes or evict ECC GR parasitics.
    session.setLocalEvalPaused(true);

    // Calibrate timing thresholds from Liberty FO4 delay (zero fixed-ps hardcodes).
    const double d_fo4 =
        calibrateFo4Delay(block, network, resizer, setup_scene, 0.0);
    const double fo4_scale = (std::isfinite(d_fo4) && d_fo4 > 0.0) ? d_fo4 : 50e-12;
    const double wns_done_eps = std::max(0.5e-12, 0.02 * fo4_scale);
    const double hold_floor_tol = std::max(1.0e-12, 0.04 * fo4_scale);
    const double min_save_s = std::max(1.0e-12, 0.06 * fo4_scale);
    const double hold_guard_pad = 0.20 * fo4_scale;
    const double drv_bonus_s = 1.0 * fo4_scale;
    const double wns_eps = std::max(0.25e-12, 0.01 * fo4_scale);
    const double tns_tol = 0.20 * fo4_scale;
    const double tns_gain = 0.30 * fo4_scale;
    constexpr unsigned kMaxWaves = 16;

    double min_clk_period_s = 20.0 * fo4_scale;
    if (setup_scene && setup_scene->sdc()) {
        double mc = std::numeric_limits<double>::infinity();
        for (sta::Clock* clk : setup_scene->sdc()->clocks()) {
            if (!clk || clk->isVirtual()) {
                continue;
            }
            const double p = double(clk->period());
            if (std::isfinite(p) && p > 0.0) {
                mc = std::min(mc, p);
            }
        }
        if (std::isfinite(mc) && mc > 0.0) {
            min_clk_period_s = mc;
        }
    }

    for (unsigned wave = 0; wave < kMaxWaves; ++wave) {
        if ((!isFiniteSta(cur_wns) || cur_wns >= -wns_done_eps) &&
            cur_slew == 0 && cur_cap == 0) {
            break;
        }
        sta->ensureGraph();
        auto* graph = sta->graph();
        sta->checkSlewsPreamble();
        sta->checkCapacitancesPreamble(sta->scenes());

        struct SwapCand {
            odb::dbInst* inst = nullptr;
            odb::dbMaster* master = nullptr;
            bool is_drv = false;
            double worst_slk = 0.0;
            double est_save = 0.0;
        };
        std::vector<SwapCand> cands;

        for (auto* inst : block->getInsts()) {
            if (!inst || !inst->getMaster() || inst->isFixed() ||
                inst->isDoNotTouch() || protected_set.contains(inst) ||
                !inst->getMaster()->isCore()) {
                continue;
            }
            auto* orig_lcell = network->libertyCell(inst);
            if (!orig_lcell || orig_lcell->hasSequentials() ||
                orig_lcell->isClockGate()) {
                continue;
            }

            odb::dbITerm* crit_out = nullptr;
            sta::Vertex* crit_out_v = nullptr;
            double worst_out_slk = kInf;
            bool has_drv_viol = false;
            for (auto* iterm : inst->getITerms()) {
                if (!iterm || !iterm->getNet() ||
                    iterm->getIoType() != odb::dbIoType::OUTPUT) {
                    continue;
                }
                const sta::Pin* pin = network->dbToSta(iterm);
                if (!pin || sta->isClock(pin, cmd_mode)) {
                    continue;
                }
                auto* ov = graph->pinDrvrVertex(pin);
                if (!ov) {
                    continue;
                }
                const double sl = double(sta::delayAsFloat(sta->slack(
                    ov, sta::RiseFallBoth::riseFall(), typ_scenes,
                    sta::MinMax::max())));
                bool pin_drv = false;
                {
                    float cap = 0.0f, cap_lim = 0.0f, cap_slk = 0.0f;
                    const sta::RiseFall* rf = nullptr;
                    const sta::Scene* sc = nullptr;
                    sta->checkCapacitance(pin, typ_scenes, sta::MinMax::max(),
                                          cap, cap_lim, cap_slk, rf, sc);
                    if (sc && cap_lim > 0.0f && cap_slk < 0.0f) {
                        pin_drv = true;
                    }
                    sta::Slew slew = 0.0f;
                    float slew_lim = 0.0f, slew_slk = 0.0f;
                    const sta::Scene* ssc = nullptr;
                    sta->checkSlew(pin, typ_scenes, sta::MinMax::max(), false,
                                   slew, slew_lim, slew_slk, rf, ssc);
                    if (ssc && slew_lim > 0.0f && slew_slk < 0.0f) {
                        pin_drv = true;
                    }
                }
                if (pin_drv) {
                    has_drv_viol = true;
                }
                if ((pin_drv && !crit_out) ||
                    (isFiniteSta(sl) && sl < worst_out_slk)) {
                    worst_out_slk = isFiniteSta(sl) ? sl : 0.0;
                    crit_out = iterm;
                    crit_out_v = ov;
                }
            }
            if (!crit_out || !crit_out_v) {
                continue;
            }
            if (!has_drv_viol && worst_out_slk >= -wns_done_eps) {
                continue;
            }

            const double out_hmin = double(sta::delayAsFloat(sta->slack(
                crit_out_v, sta::RiseFallBoth::riseFall(), min_scenes,
                sta::MinMax::min())));
            const double out_htyp = double(sta::delayAsFloat(sta->slack(
                crit_out_v, sta::RiseFallBoth::riseFall(), typ_scenes,
                sta::MinMax::min())));
            if (!has_drv_viol &&
                ((isFiniteSta(out_hmin) &&
                  out_hmin < hold_margin_s + hold_guard_pad) ||
                 (isFiniteSta(out_htyp) &&
                  out_htyp < hold_margin_s + hold_guard_pad))) {
                continue;
            }

            odb::dbITerm* crit_in = nullptr;
            sta::Vertex* crit_in_v = nullptr;
            double worst_in_slk = kInf;
            for (auto* iterm : inst->getITerms()) {
                if (!iterm || !iterm->getNet() ||
                    iterm->getIoType() != odb::dbIoType::INPUT) {
                    continue;
                }
                const sta::Pin* pin = network->dbToSta(iterm);
                auto* iv = pin ? graph->pinLoadVertex(pin) : nullptr;
                if (!iv) {
                    continue;
                }
                const double sl = double(sta::delayAsFloat(sta->slack(
                    iv, sta::RiseFallBoth::riseFall(), typ_scenes,
                    sta::MinMax::max())));
                if (isFiniteSta(sl) && sl < worst_in_slk) {
                    worst_in_slk = sl;
                    crit_in = iterm;
                    crit_in_v = iv;
                }
            }
            if (!crit_in || !crit_in_v) {
                continue;
            }

            const sta::Pin* sta_out = network->dbToSta(crit_out);
            const float out_cap = sta->graphDelayCalc()->loadCap(
                sta_out, setup_scene, sta::MinMax::max());
            const float in_slew = sta::delayAsFloat(sta->slew(
                crit_in_v, sta::RiseFallBoth::riseFall(), typ_scenes,
                sta::MinMax::max()));
            if (!std::isfinite(out_cap) || out_cap <= 0.0f ||
                !std::isfinite(in_slew) || in_slew < 0.0f) {
                continue;
            }
            const std::string in_name_s = crit_in->getMTerm()->getName();
            const std::string out_name_s = crit_out->getMTerm()->getName();
            const char* in_name = in_name_s.c_str();
            const char* out_name = out_name_s.c_str();
            double orig_d = 0.0, orig_s = 0.0;
            if (!evalCellArcDelay(orig_lcell, in_name, out_name, pvt_typ,
                                  in_slew, out_cap, orig_d, orig_s)) {
                continue;
            }
            auto* orig_in_lp = orig_lcell->findLibertyPort(in_name);
            auto* orig_out_lp = orig_lcell->findLibertyPort(out_name);
            const double orig_cin =
                (orig_in_lp && orig_in_lp->capacitance() > 0.0f)
                    ? double(orig_in_lp->capacitance())
                    : 1e-15;
            float orig_cap_lim = 0.0f;
            bool orig_has_cap_lim = false;
            if (orig_out_lp) {
                orig_out_lp->capacitanceLimit(sta::MinMax::max(), orig_cap_lim,
                                              orig_has_cap_lim);
            }
            auto* orig_master = inst->getMaster();

            auto* eq_cells = sta->equivCells(orig_lcell);
            if (!eq_cells) {
                continue;
            }
            odb::dbMaster* best_master = nullptr;
            double best_score = 0.0;
            double best_save = 0.0;
            for (sta::LibertyCell* clc : *eq_cells) {
                if (!clc || clc == orig_lcell || clc->dontUse() ||
                    (resizer && resizer->dontUse(clc))) {
                    continue;
                }
                odb::dbMaster* cm = network->staToDb(clc);
                if (!cm || cm == orig_master ||
                    cm->getWidth() > orig_master->getWidth() ||
                    cm->getHeight() != orig_master->getHeight() ||
                    !compatibleCellMasters(orig_master, cm)) {
                    continue;
                }
                auto* c_in_lp = clc->findLibertyPort(in_name);
                if (!has_drv_viol && c_in_lp &&
                    double(c_in_lp->capacitance()) > 3.5 * orig_cin) {
                    continue;
                }
                double cd = 0.0, cs = 0.0;
                if (!evalCellArcDelay(clc, in_name, out_name, pvt_typ,
                                      in_slew, out_cap, cd, cs)) {
                    continue;
                }
                const double save = (orig_d - cd) + 0.30 * (orig_s - cs);
                float c_cap_lim = 0.0f;
                bool c_has_cap_lim = false;
                if (auto* c_out_lp = clc->findLibertyPort(out_name)) {
                    c_out_lp->capacitanceLimit(sta::MinMax::max(), c_cap_lim,
                                               c_has_cap_lim);
                }
                const bool cap_lim_better =
                    has_drv_viol && c_has_cap_lim &&
                    (!orig_has_cap_lim || c_cap_lim > orig_cap_lim * 1.02f);
                if (!cap_lim_better && save < min_save_s) {
                    continue;
                }
                if (!has_drv_viol &&
                    ((isFiniteSta(out_hmin) &&
                      out_hmin < hold_margin_s + 0.85 * std::max(0.0, save)) ||
                     (isFiniteSta(out_htyp) &&
                      out_htyp < hold_margin_s + std::max(0.0, save)))) {
                    continue;
                }
                const double score = save + (cap_lim_better ? drv_bonus_s : 0.0);
                if (score > best_score) {
                    best_score = score;
                    best_master = cm;
                    best_save = save;
                }
            }
            if (best_master) {
                cands.push_back(SwapCand{inst, best_master, has_drv_viol,
                                         worst_out_slk, best_save});
            }
        }

        if (cands.empty()) {
            break;
        }
        std::sort(cands.begin(), cands.end(),
                  [](const SwapCand& a, const SwapCand& b) {
                      if (a.is_drv != b.is_drv) {
                          return a.is_drv > b.is_drv;
                      }
                      if (a.est_save != b.est_save) {
                          return a.est_save > b.est_save;
                      }
                      return a.worst_slk < b.worst_slk;
                  });
        if (cands.size() > 128) {
            cands.resize(128);
        }

        auto tryBatch = [&](const std::vector<SwapCand>& batch,
                            bool allow_neutral_timing = false) -> bool {
            if (batch.empty()) {
                return false;
            }
            EcoTransaction tx(block);
            std::vector<odb::dbInst*> touched;
            touched.reserve(batch.size());
            for (const auto& c : batch) {
                c.inst->swapMaster(c.master);
                touched.push_back(c.inst);
            }
            tx.suspend();
            invalidateInstNets(touched);
            sta->updateTiming(false);
            sta->findRequireds();

            double awns = 0.0, atns = 0.0, ahmin = 0.0, ahtyp = 0.0;
            unsigned aslew = 0, acap = 0;
            measureCornerMetrics(sta, setup_scene, hold_scene, awns, atns,
                                 ahmin, ahtyp, aslew, acap);
            const bool hold_ok =
                (ahmin >= std::min(cur_hmin, hold_margin_s) - hold_floor_tol) &&
                (ahtyp >= std::min(cur_htyp, hold_margin_s) - hold_floor_tol);
            const unsigned cur_drv = cur_slew + cur_cap;
            const unsigned after_drv = aslew + acap;
            const bool drv_ok =
                (after_drv <= cur_drv) &&
                (aslew <= cur_slew || after_drv < cur_drv);
            const bool wns_no_regress =
                awns >= cur_wns - std::max(2.0 * wns_eps, 5.0e-12);
            const bool progress =
                allow_neutral_timing
                    ? (wns_no_regress && atns >= cur_tns - tns_tol)
                    : ((after_drv < cur_drv && wns_no_regress) ||
                       (awns > cur_wns + wns_eps &&
                        atns >= cur_tns - tns_tol) ||
                       (awns >= cur_wns - wns_eps &&
                        atns > cur_tns + tns_gain));

            if (hold_ok && drv_ok && progress) {
                tx.commit();
                res.swapped += static_cast<unsigned>(batch.size());
                if (after_drv < cur_drv) {
                    res.drv_fixed += (cur_drv - after_drv);
                }
                cur_wns = awns;
                cur_tns = atns;
                cur_hmin = ahmin;
                cur_htyp = ahtyp;
                cur_slew = aslew;
                cur_cap = acap;
                return true;
            }
            tx.rollback();
            invalidateInstNets(touched);
            sta->updateTiming(false);
            sta->findRequireds();
            return false;
        };

        if (tryBatch(cands)) {
            continue;
        }
        // Individual fallback on top-24 candidates so one bad gate never blocks
        // high-ROI DRV/HVT swaps (e.g. a single HVT cell on the worst path).
        unsigned ind_accepted = 0;
        const size_t limit = std::min<size_t>(24u, cands.size());
        for (size_t i = 0; i < limit; ++i) {
            if (tryBatch({cands[i]})) {
                ++ind_accepted;
            }
        }
        if (ind_accepted == 0) {
            break;
        }
    }

    // Phase 2: Zero-Displacement Anti-Detour Weak-Driver Polish.
    // Even on paths with small positive pre-route slack (< 18% clock period),
    // slow-VT / weak-drive cells with high output resistance can blow up under
    // post-route wire detour capacitance. Upgrade same-footprint equivalents
    // (0 displacement, 0 area growth) when detour-projected stage delay at
    // 1.5x load cap drops meaningfully while strictly preserving Hold.
    {
        const double near_crit_band = 0.18 * min_clk_period_s;
        for (unsigned wave = 0; wave < 4u; ++wave) {
            sta->ensureGraph();
            auto* graph = sta->graph();
            struct DetourCand {
                odb::dbInst* inst = nullptr;
                odb::dbMaster* master = nullptr;
                double worst_slk = 0.0;
                double detour_save = 0.0;
            };
            std::vector<DetourCand> dcands;
            for (auto* inst : block->getInsts()) {
                if (!inst || !inst->getMaster() || inst->isFixed() ||
                    inst->isDoNotTouch() || protected_set.contains(inst) ||
                    !inst->getMaster()->isCore()) {
                    continue;
                }
                auto* orig_lcell = network->libertyCell(inst);
                if (!orig_lcell || orig_lcell->hasSequentials() ||
                    orig_lcell->isClockGate()) {
                    continue;
                }
                odb::dbITerm* crit_out = nullptr;
                sta::Vertex* crit_out_v = nullptr;
                double worst_out_slk = kInf;
                for (auto* iterm : inst->getITerms()) {
                    if (!iterm || !iterm->getNet() ||
                        iterm->getIoType() != odb::dbIoType::OUTPUT) {
                        continue;
                    }
                    const sta::Pin* pin = network->dbToSta(iterm);
                    if (!pin || sta->isClock(pin, cmd_mode)) {
                        continue;
                    }
                    auto* ov = graph->pinDrvrVertex(pin);
                    if (!ov) {
                        continue;
                    }
                    const double sl = double(sta::delayAsFloat(sta->slack(
                        ov, sta::RiseFallBoth::riseFall(), typ_scenes,
                        sta::MinMax::max())));
                    if (isFiniteSta(sl) && sl < worst_out_slk) {
                        worst_out_slk = sl;
                        crit_out = iterm;
                        crit_out_v = ov;
                    }
                }
                if (!crit_out || !crit_out_v ||
                    !isFiniteSta(worst_out_slk) ||
                    worst_out_slk >= near_crit_band) {
                    continue;
                }
                const double out_hmin = double(sta::delayAsFloat(sta->slack(
                    crit_out_v, sta::RiseFallBoth::riseFall(), min_scenes,
                    sta::MinMax::min())));
                const double out_htyp = double(sta::delayAsFloat(sta->slack(
                    crit_out_v, sta::RiseFallBoth::riseFall(), typ_scenes,
                    sta::MinMax::min())));
                if ((isFiniteSta(out_hmin) &&
                     out_hmin < hold_margin_s + hold_guard_pad) ||
                    (isFiniteSta(out_htyp) &&
                     out_htyp < hold_margin_s + hold_guard_pad)) {
                    continue;
                }
                odb::dbITerm* crit_in = nullptr;
                sta::Vertex* crit_in_v = nullptr;
                double worst_in_slk = kInf;
                for (auto* iterm : inst->getITerms()) {
                    if (!iterm || !iterm->getNet() ||
                        iterm->getIoType() != odb::dbIoType::INPUT) {
                        continue;
                    }
                    const sta::Pin* pin = network->dbToSta(iterm);
                    auto* iv = pin ? graph->pinLoadVertex(pin) : nullptr;
                    if (!iv) {
                        continue;
                    }
                    const double sl = double(sta::delayAsFloat(sta->slack(
                        iv, sta::RiseFallBoth::riseFall(), typ_scenes,
                        sta::MinMax::max())));
                    if (isFiniteSta(sl) && sl < worst_in_slk) {
                        worst_in_slk = sl;
                        crit_in = iterm;
                        crit_in_v = iv;
                    }
                }
                if (!crit_in || !crit_in_v) {
                    continue;
                }
                const sta::Pin* sta_out = network->dbToSta(crit_out);
                const float out_cap = sta->graphDelayCalc()->loadCap(
                    sta_out, setup_scene, sta::MinMax::max());
                const float in_slew = sta::delayAsFloat(sta->slew(
                    crit_in_v, sta::RiseFallBoth::riseFall(), typ_scenes,
                    sta::MinMax::max()));
                if (!std::isfinite(out_cap) || out_cap <= 0.0f ||
                    !std::isfinite(in_slew) || in_slew < 0.0f) {
                    continue;
                }
                const float detour_cap = 1.5f * out_cap;
                const std::string in_name_s = crit_in->getMTerm()->getName();
                const std::string out_name_s = crit_out->getMTerm()->getName();
                double orig_d = 0.0, orig_s = 0.0;
                if (!evalCellArcDelay(orig_lcell, in_name_s.c_str(),
                                      out_name_s.c_str(), pvt_typ, in_slew,
                                      detour_cap, orig_d, orig_s)) {
                    continue;
                }
                // Only target cells with meaningful detour-projected stage delay
                if (orig_d < 1.5 * fo4_scale) {
                    continue;
                }
                auto* orig_in_lp =
                    orig_lcell->findLibertyPort(in_name_s.c_str());
                const double orig_cin =
                    (orig_in_lp && orig_in_lp->capacitance() > 0.0f)
                        ? double(orig_in_lp->capacitance())
                        : 1e-15;
                auto* orig_master = inst->getMaster();
                auto* eq_cells = sta->equivCells(orig_lcell);
                if (!eq_cells) {
                    continue;
                }
                odb::dbMaster* best_m = nullptr;
                double best_dsave = 0.0;
                for (sta::LibertyCell* clc : *eq_cells) {
                    if (!clc || clc == orig_lcell || clc->dontUse() ||
                        (resizer && resizer->dontUse(clc))) {
                        continue;
                    }
                    odb::dbMaster* cm = network->staToDb(clc);
                    if (!cm || cm == orig_master ||
                        cm->getWidth() > orig_master->getWidth() ||
                        cm->getHeight() != orig_master->getHeight() ||
                        !compatibleCellMasters(orig_master, cm)) {
                        continue;
                    }
                    if (auto* c_in_lp =
                            clc->findLibertyPort(in_name_s.c_str())) {
                        if (double(c_in_lp->capacitance()) > 2.0 * orig_cin) {
                            continue;
                        }
                    }
                    double cd = 0.0, cs = 0.0;
                    if (!evalCellArcDelay(clc, in_name_s.c_str(),
                                          out_name_s.c_str(), pvt_typ, in_slew,
                                          detour_cap, cd, cs)) {
                        continue;
                    }
                    const double dsave = (orig_d - cd) + 0.25 * (orig_s - cs);
                    if (dsave < 2.0 * min_save_s || cd > 0.88 * orig_d) {
                        continue;
                    }
                    if ((isFiniteSta(out_hmin) &&
                         out_hmin < hold_margin_s + 0.90 * dsave) ||
                        (isFiniteSta(out_htyp) &&
                         out_htyp < hold_margin_s + dsave)) {
                        continue;
                    }
                    if (dsave > best_dsave) {
                        best_dsave = dsave;
                        best_m = cm;
                    }
                }
                if (best_m) {
                    dcands.push_back(
                        {inst, best_m, worst_out_slk, best_dsave});
                }
            }
            if (dcands.empty()) {
                break;
            }
            std::sort(dcands.begin(), dcands.end(),
                      [](const DetourCand& a, const DetourCand& b) {
                          if (a.detour_save != b.detour_save) {
                              return a.detour_save > b.detour_save;
                          }
                          return a.worst_slk < b.worst_slk;
                      });
            if (dcands.size() > 128) {
                dcands.resize(128);
            }
            EcoTransaction tx(block);
            std::vector<odb::dbInst*> touched;
            touched.reserve(dcands.size());
            for (const auto& dc : dcands) {
                dc.inst->swapMaster(dc.master);
                touched.push_back(dc.inst);
            }
            tx.suspend();
            invalidateInstNets(touched);
            sta->updateTiming(false);
            sta->findRequireds();
            double awns = 0.0, atns = 0.0, ahmin = 0.0, ahtyp = 0.0;
            unsigned aslew = 0, acap = 0;
            measureCornerMetrics(sta, setup_scene, hold_scene, awns, atns,
                                 ahmin, ahtyp, aslew, acap);
            const bool hold_ok =
                (ahmin >= std::min(cur_hmin, hold_margin_s) - hold_floor_tol) &&
                (ahtyp >= std::min(cur_htyp, hold_margin_s) - hold_floor_tol);
            const bool drv_ok = (aslew + acap) <= (cur_slew + cur_cap);
            const bool timing_ok =
                awns >= cur_wns - std::max(2.0 * wns_eps, 5.0e-12) &&
                atns >= cur_tns - tns_tol;
            if (hold_ok && drv_ok && timing_ok) {
                tx.commit();
                res.swapped += static_cast<unsigned>(dcands.size());
                cur_wns = awns;
                cur_tns = atns;
                cur_hmin = ahmin;
                cur_htyp = ahtyp;
                cur_slew = aslew;
                cur_cap = acap;
            } else {
                tx.rollback();
                invalidateInstNets(touched);
                sta->updateTiming(false);
                sta->findRequireds();
                break;
            }
        }
    }

    session.setLocalEvalPaused(false);
    res.setup_wns_after_s = cur_wns;
    res.setup_tns_after_s = cur_tns;
    res.hold_wns_after_s = cur_hmin;
    res.slew_after = cur_slew;
    res.cap_after = cur_cap;
    res.elapsed_s = std::chrono::duration<double>(Clock::now() - t0).count();

    spdlog::info(
        "hold-pre zero-disp polish: swapped={} (drv_fixed={}) | typ setup "
        "WNS {:.3f}->{:.3f}ns ({:+.1f}ps) TNS {:.1f}->{:.1f}ns | min hold "
        "{:.3f}->{:.3f}ns | drv {}/{}->{}/{} ({:.2f}s)",
        res.swapped, res.drv_fixed, res.setup_wns_before_s * 1e9,
        res.setup_wns_after_s * 1e9,
        (res.setup_wns_after_s - res.setup_wns_before_s) * 1e12,
        res.setup_tns_before_s * 1e9, res.setup_tns_after_s * 1e9,
        res.hold_wns_before_s * 1e9, res.hold_wns_after_s * 1e9,
        res.slew_before, res.cap_before, res.slew_after, res.cap_after,
        res.elapsed_s);
    return res;
}

} // namespace ecc
