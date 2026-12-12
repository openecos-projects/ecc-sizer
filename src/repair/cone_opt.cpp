// SPDX-FileCopyrightText: 2026 ICT, CAS
// SPDX-License-Identifier: Apache-2.0
#include "repair/cone_opt.h"
#include "repair/hold_price.h"

#include "actions/incremental_abacus.h"
#include "actions/netlist.h"
#include "actions/placement.h"
#include "algorithms/cell_candidates.h"
#include "algorithms/delay_penalty.h"
#include "algorithms/path.h"
#include "repair/area_recovery.h"
#include "repair/local_cone_evaluator.h"
#include "repair/repeater_tree_opt.h"
#include "repair/sensitivity.h"
#include "repair/setup_ops.h"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <limits>
#include <optional>
#include <queue>
#include <set>
#include <stdexcept>
#include <string>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#include "db_sta/dbNetwork.hh"
#include "db_sta/dbSta.hh"
#include "est/EstimateParasitics.h"
#include "grt/GlobalRouter.h"
#include "odb/db.h"
#include "rsz/Resizer.hh"
#include "spdlog/spdlog.h"
#include "sta/ClkNetwork.hh"
#include "sta/Delay.hh"
#include "sta/Graph.hh"
#include "sta/GraphClass.hh"
#include "sta/Liberty.hh"
#include "sta/MinMax.hh"
#include "sta/PathEnd.hh"
#include "sta/PathExpanded.hh"
#include "sta/Mode.hh"
#include "sta/NetworkClass.hh"
#include "sta/Path.hh"
#include "sta/Scene.hh"
#include "sta/Sdc.hh"
#include "sta/TimingArc.hh"
#include "sta/TimingRole.hh"

namespace ecc {

namespace {

using detail::CellCandidates;
using detail::CellModel;
using detail::DesignAnalysis;
using detail::DriverSizingMove;
using detail::LoadDownsizePlanner;
using detail::NetState;
using detail::SizingOpKind;

struct ScopedTimer {
    double& acc_ms;
    std::chrono::steady_clock::time_point start =
        std::chrono::steady_clock::now();
    ~ScopedTimer() {
        acc_ms += std::chrono::duration<double, std::milli>(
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

struct QuickTiming {
    float setup_wns = 0.0f;
    float setup_tns = 0.0f;
    float hold_wns = 0.0f;
    float hold_tns = 0.0f;
};

QuickTiming queryQuickTiming(sta::dbSta* sta, bool need_hold = true) {
    QuickTiming qt;
    qt.setup_wns = float(sta->worstSlack(sta::MinMax::max()));
    qt.setup_tns = float(sta->totalNegativeSlack(sta::MinMax::max()));
    if (need_hold) {
        qt.hold_wns = float(sta->worstSlack(sta::MinMax::min()));
        qt.hold_tns = float(sta->totalNegativeSlack(sta::MinMax::min()));
    }
    return qt;
}

using detail::costDenominator;

enum class ConeOpClass : uint8_t {
    ZeroAreaVt = 0,
    PinSwap = 1,
    EndpointFF = 2,
    SideLoadDownsize = 3,
    Unbuffer = 4,
    TreeRebuffer = 5,
    LogicRestructure = 6,
    DriverResize = 7,
    CompoundPair = 8,
    ChainResize = 9,
    GrBuffer = 10,
    JointDapBuffer = 11,
    InverterPair = 12,
    CloneGate = 13,
    GateMove = 14,
    kCount = 15
};

uint32_t opBit(ConeOpClass cls) {
    return 1u << static_cast<unsigned>(cls);
}

// Wave stratification separating fast local sizing from topological edits:
//   - ZeroDispVt: pure zero-displacement VT sweep
//   - FastSize: fast local sizing wave (VT -> PinSwap -> tiered-ROI
//               Resize/SideLoad -> EndpointFF); kept separate from heavy topo ops
//   - TopoBreakthrough: strict-ROI structural/multi-stage wave
//               (Unbuffer / TreeRebuffer / LogicRestructure / GrBuffer /
//                SplitLoad / InverterPair / CloneGate / CompoundPair /
//                ChainResize / GateMove)
//   - StarFlatten: zero-area compact daisy-chain flattening pass
enum class ConeWaveKind : uint8_t {
    ZeroDispVt = 0,
    FastSize = 1,
    TopoBreakthrough = 2,
    StarFlatten = 3
};

struct OnlineGainCalibrator {
    struct Entry {
        double sum_pred = 0.0;
        double sum_meas = 0.0;
        unsigned count = 0;
    };
    double min_pred = 0.0;
    std::array<Entry, static_cast<size_t>(ConeOpClass::kCount)> stats{};

    explicit OnlineGainCalibrator(double noise_floor = 0.0)
        : min_pred(std::max(0.0, noise_floor)) {}

    double scale(ConeOpClass cls) const {
        const auto& e = stats[static_cast<size_t>(cls)];
        if (e.count < 2 || e.sum_pred <= 0.1 * min_pred) {
            return 1.0;
        }
        return std::clamp(e.sum_meas / e.sum_pred, 0.40, 1.30);
    }

    void observe(ConeOpClass cls, double predicted_wns_gain,
                 double measured_wns_gain) {
        if (predicted_wns_gain <= min_pred || !std::isfinite(measured_wns_gain)) {
            return;
        }
        auto& e = stats[static_cast<size_t>(cls)];
        e.sum_pred += predicted_wns_gain;
        e.sum_meas += std::max(0.0, measured_wns_gain);
        ++e.count;
    }
};

// =============================================================================
// Spent-Budget Critical Cone + Incremental VirtualSlackGraph
//
// Reverse slack-loss bounded cone traversal
// (score' = score + q <= upper && spent' = spent + q <= maxDelta) paired with
// VirtualSlackGraph (lazy level-bucketed AT/RT slack reduction with non-cone
// side-branch clamping A_side / R_side and exact move withdrawal).
// =============================================================================

struct SlackGraphEdge {
    uint32_t to = 0;
    float d_eff = 0.0f;
};

struct SlackGraphRevEdge {
    uint32_t from = 0;
    float d_eff = 0.0f;
    float q_loss = 0.0f;
};

class VirtualSlackGraph {
  public:
    void init(size_t n, int max_topo_lv,
              const std::vector<int>& topo_lv,
              const std::vector<float>& a0,
              const std::vector<float>& r0,
              const std::vector<float>& t0,
              const std::vector<float>& orig_active,
              const std::vector<float>& a_side,
              const std::vector<float>& r_side,
              const std::vector<std::vector<SlackGraphEdge>>* fwd,
              const std::vector<std::vector<SlackGraphRevEdge>>* rev,
              float prop_eps) {
        n_ = n;
        max_lv_ = std::max(0, max_topo_lv);
        prop_eps_ = std::max(0.0f, prop_eps);
        topo_lv_ = &topo_lv;
        fwd_ = fwd;
        rev_ = rev;
        t0_ = &t0;
        orig_active_ = &orig_active;
        a_side_ = a_side;
        r_side_ = r_side;
        a_ = a0;
        r_ = r0;
        d_.assign(n_, 0.0f);
        at_in_q_.assign(n_, 0);
        rt_in_q_.assign(n_, 0);
        at_buckets_.assign(size_t(max_lv_) + 1, {});
        rt_buckets_.assign(size_t(max_lv_) + 1, {});
        min_at_dirty_ = max_lv_ + 1;
        max_rt_dirty_ = -1;
    }

    // Inject stage delay improvement delta_slack (>0 faster, <0 withdrawal)
    // at cone vertex idx. Lazily marks AT forward and RT backward queues.
    void notifyDeltaSlack(uint32_t idx, float delta_slack) {
        if (idx >= n_ || !std::isfinite(delta_slack) ||
            std::abs(delta_slack) <= 1e-3f * prop_eps_) {
            return;
        }
        d_[idx] += delta_slack;
        enqueueAt(idx);
        if (rev_) {
            for (const auto& re : (*rev_)[idx]) {
                enqueueRt(re.from);
            }
        }
    }

    // Inject capture-endpoint setup improvement (e.g. EndpointFF swap).
    void notifyEndpointGain(uint32_t ep_idx, float delta_slack) {
        if (ep_idx >= n_ || !std::isfinite(delta_slack) ||
            std::abs(delta_slack) <= 1e-3f * prop_eps_) {
            return;
        }
        r_side_[ep_idx] += delta_slack;
        enqueueRt(ep_idx);
    }

    // Query exact estimated raw slack (R - A) at cone vertex idx, lazily
    // flushing AT up to topo_lv[idx] and RT down to topo_lv[idx].
    float estimatedRawSlack(uint32_t idx) {
        if (idx >= n_) {
            return 0.0f;
        }
        const int lv = (*topo_lv_)[idx];
        flushAtUpTo(lv);
        flushRtDownTo(lv);
        return r_[idx] - a_[idx];
    }

    // Active unskipped estimated slack preserving skip_endpoints baseline.
    float activeEstimatedSlack(uint32_t idx) {
        if (idx >= n_) {
            return 0.0f;
        }
        const float est_raw = estimatedRawSlack(idx);
        const float shift = est_raw - (*t0_)[idx];
        return (*orig_active_)[idx] + shift;
    }

  private:
    void enqueueAt(uint32_t u) {
        if (u >= n_ || at_in_q_[u]) {
            return;
        }
        const int lv = (*topo_lv_)[u];
        at_in_q_[u] = 1;
        at_buckets_[lv].push_back(u);
        if (lv < min_at_dirty_) {
            min_at_dirty_ = lv;
        }
    }

    void enqueueRt(uint32_t u) {
        if (u >= n_ || rt_in_q_[u]) {
            return;
        }
        const int lv = (*topo_lv_)[u];
        rt_in_q_[u] = 1;
        rt_buckets_[lv].push_back(u);
        if (lv > max_rt_dirty_) {
            max_rt_dirty_ = lv;
        }
    }

    void flushAtUpTo(int target_lv) {
        const int lim = std::min(target_lv, max_lv_);
        while (min_at_dirty_ <= lim) {
            auto& bucket = at_buckets_[min_at_dirty_];
            while (!bucket.empty()) {
                const uint32_t v = bucket.back();
                bucket.pop_back();
                at_in_q_[v] = 0;

                float best_in = a_side_[v];
                if (rev_) {
                    for (const auto& re : (*rev_)[v]) {
                        best_in = std::max(best_in, a_[re.from] + re.d_eff);
                    }
                }
                const float new_a = best_in - d_[v];
                if (std::isfinite(new_a) && std::abs(new_a - a_[v]) > prop_eps_) {
                    a_[v] = new_a;
                    if (fwd_) {
                        for (const auto& fe : (*fwd_)[v]) {
                            enqueueAt(fe.to);
                        }
                    }
                }
            }
            ++min_at_dirty_;
        }
    }

    void flushRtDownTo(int target_lv) {
        const int lim = std::max(target_lv, 0);
        while (max_rt_dirty_ >= lim) {
            auto& bucket = rt_buckets_[max_rt_dirty_];
            while (!bucket.empty()) {
                const uint32_t u = bucket.back();
                bucket.pop_back();
                rt_in_q_[u] = 0;

                float best_out = r_side_[u];
                if (fwd_) {
                    for (const auto& fe : (*fwd_)[u]) {
                        best_out =
                            std::min(best_out, r_[fe.to] + d_[fe.to] - fe.d_eff);
                    }
                }
                if (std::isfinite(best_out) &&
                    std::abs(best_out - r_[u]) > prop_eps_) {
                    r_[u] = best_out;
                    if (rev_) {
                        for (const auto& re : (*rev_)[u]) {
                            enqueueRt(re.from);
                        }
                    }
                }
            }
            --max_rt_dirty_;
        }
    }

    size_t n_ = 0;
    int max_lv_ = 0;
    float prop_eps_ = 0.0f;
    const std::vector<int>* topo_lv_ = nullptr;
    const std::vector<std::vector<SlackGraphEdge>>* fwd_ = nullptr;
    const std::vector<std::vector<SlackGraphRevEdge>>* rev_ = nullptr;
    const std::vector<float>* t0_ = nullptr;
    const std::vector<float>* orig_active_ = nullptr;
    std::vector<float> a_side_;
    std::vector<float> r_side_;
    std::vector<float> a_;
    std::vector<float> r_;
    std::vector<float> d_;
    std::vector<uint8_t> at_in_q_;
    std::vector<uint8_t> rt_in_q_;
    std::vector<std::vector<uint32_t>> at_buckets_;
    std::vector<std::vector<uint32_t>> rt_buckets_;
    int min_at_dirty_ = 1;
    int max_rt_dirty_ = -1;
};

class CriticalConeGraph {
  public:
    static constexpr uint32_t kInvalidIdx = std::numeric_limits<uint32_t>::max();

    struct DriverNode {
        odb::dbNet* net = nullptr;
        sta::Vertex* drvr_v = nullptr;
        uint32_t cone_idx = kInvalidIdx;
        int topo_level = 0;
        float orig_slack = 0.0f;  // Active unskipped slack (seconds)
        float real_slack = 0.0f;  // Raw STA slack (seconds)
        double fanin_flow = 1.0;  // Kirchoff-conserved startpoint flow
        double fanout_flow = 1.0; // Kirchoff-conserved endpoint flow
        double queueWeight() const { return fanin_flow + 1.0 + fanout_flow; }
        double hourglassBoost() const {
            return std::sqrt(std::max(1.0, fanin_flow + 1.0 + fanout_flow));
        }
    };

    float active_wns = detail::kInf;
    float active_tns = 0.0f;
    unsigned active_violating_eps = 0;
    std::vector<std::pair<sta::Vertex*, float>> active_endpoints;
    std::vector<DriverNode> active_drivers;

    bool matches(uint64_t design_epoch, float effective_target,
                 float band_width, float max_delta,
                 uint64_t skip_epoch) const {
        return built_design_epoch_ != 0u &&
               built_design_epoch_ == design_epoch &&
               built_skip_epoch_ == skip_epoch &&
               built_target_ == effective_target &&
               built_band_width_ == band_width &&
               built_max_delta_ == max_delta;
    }

    void build(sta::dbSta* sta, float effective_target, float band_width,
               float max_delta,
               const std::unordered_set<sta::Vertex*>& skip_endpoints,
               float noise_floor, uint64_t design_epoch = 0u,
               uint64_t skip_epoch = 0u) {
        built_design_epoch_ = design_epoch;
        built_skip_epoch_ = skip_epoch;
        built_target_ = effective_target;
        built_band_width_ = band_width;
        built_max_delta_ = max_delta;
        noise_floor_ = std::max(0.0f, noise_floor);

        active_wns = detail::kInf;
        active_tns = 0.0f;
        active_violating_eps = 0;
        active_endpoints.clear();
        active_drivers.clear();
        vertices_.clear();
        topo_lv_.clear();
        a0_.clear();
        r0_.clear();
        t0_.clear();
        orig_active_.clear();
        a_side_.clear();
        r_side_.clear();
        fwd_.clear();
        rev_.clear();
        max_topo_lv_ = 0;

        auto* graph = sta->graph();
        auto* network = sta->getDbNetwork();
        graph_ = graph;
        if (!graph || !network) {
            return;
        }
        sta->findRequireds();
        const size_t vcount = static_cast<size_t>(graph->vertexCount());
        if (vcount == 0u) {
            return;
        }
        if (++build_gen_ == 0u) {
            std::fill(slack_gen_.begin(), slack_gen_.end(), 0u);
            std::fill(flood_gen_.begin(), flood_gen_.end(), 0u);
            std::fill(v_to_idx_gen_.begin(), v_to_idx_gen_.end(), 0u);
            std::fill(is_clk_gen_.begin(), is_clk_gen_.end(), 0u);
            std::fill(is_seq_gen_.begin(), is_seq_gen_.end(), 0u);
            std::fill(seen_net_gen_.begin(), seen_net_gen_.end(), 0u);
            build_gen_ = 1u;
        }
        const uint32_t gen = build_gen_;
        if (slack_gen_.size() < vcount) {
            slack_gen_.resize(vcount, 0u);
            slack_val_.resize(vcount, 0.0f);
            arr_val_.resize(vcount, 0.0f);
            flood_gen_.resize(vcount, 0u);
            flood_score_.resize(vcount, detail::kInf);
            flood_spent_.resize(vcount, detail::kInf);
            flood_is_seed_.resize(vcount, 0u);
            v_to_idx_gen_.resize(vcount, 0u);
            v_to_idx_val_.resize(vcount, kInvalidIdx);
            is_clk_gen_.resize(vcount, 0u);
            is_clk_val_.resize(vcount, 0u);
            is_seq_gen_.resize(vcount, 0u);
            is_seq_val_.resize(vcount, 0u);
        }

        const auto ensureVid = [&](size_t vid) {
            if (vid >= slack_gen_.size()) {
                const size_t nsz = vid + 1u;
                slack_gen_.resize(nsz, 0u);
                slack_val_.resize(nsz, 0.0f);
                arr_val_.resize(nsz, 0.0f);
                flood_gen_.resize(nsz, 0u);
                flood_score_.resize(nsz, detail::kInf);
                flood_spent_.resize(nsz, detail::kInf);
                flood_is_seed_.resize(nsz, 0u);
                v_to_idx_gen_.resize(nsz, 0u);
                v_to_idx_val_.resize(nsz, kInvalidIdx);
                is_clk_gen_.resize(nsz, 0u);
                is_clk_val_.resize(nsz, 0u);
                is_seq_gen_.resize(nsz, 0u);
                is_seq_val_.resize(nsz, 0u);
            }
        };

        const auto ensureSlackArrival = [&](sta::Vertex* v, size_t vid) {
            ensureVid(vid);
            if (slack_gen_[vid] != gen) {
                slack_gen_[vid] = gen;
                sta::Slack best_slack = sta::MinMax::min()->initValue();
                sta::Arrival best_arr = sta::MinMax::max()->initValue();
                bool saw_clk_path = false;
                sta::VertexPathIterator path_iter(v, sta);
                while (path_iter.hasNext()) {
                    sta::Path* path = path_iter.next();
                    if (path->minMax(sta) != sta::MinMax::max()) {
                        continue;
                    }
                    const sta::Slack ps = path->slack(sta);
                    if (sta::delayLess(ps, best_slack, sta)) {
                        best_slack = ps;
                    }
                    if (path->isClock(sta)) {
                        saw_clk_path = true;
                    } else {
                        const sta::Arrival& pa = path->arrival();
                        if (sta::delayGreater(pa, best_arr, sta::MinMax::max(),
                                              sta)) {
                            best_arr = pa;
                        }
                    }
                }
                slack_val_[vid] = float(best_slack);
                float a = float(best_arr);
                if (saw_clk_path) {
                    a = float(sta->arrival(v, sta::RiseFallBoth::riseFall(),
                                           sta->scenes(), sta::MinMax::max()));
                }
                arr_val_[vid] = (std::isfinite(a) &&
                                 std::abs(a) < 0.5f * detail::kInf)
                                    ? a
                                    : 0.0f;
            }
        };

        const auto rawSlack = [&](sta::Vertex* v) -> float {
            if (!v) {
                return detail::kInf;
            }
            const size_t vid = static_cast<size_t>(graph->id(v));
            ensureSlackArrival(v, vid);
            return slack_val_[vid];
        };

        auto rawArrival = [&](sta::Vertex* v) -> float {
            if (!v) {
                return 0.0f;
            }
            const size_t vid = static_cast<size_t>(graph->id(v));
            ensureSlackArrival(v, vid);
            return arr_val_[vid];
        };

        const sta::Mode* cmd_mode = sta->cmdMode();
        const sta::ClkNetwork* clk_net = nullptr;
        auto isClockVertex = [&](sta::Vertex* v) -> bool {
            if (!v || !v->pin()) {
                return false;
            }
            const size_t vid = static_cast<size_t>(graph->id(v));
            ensureVid(vid);
            if (is_clk_gen_[vid] != gen) {
                is_clk_gen_[vid] = gen;
                if (!clk_net) {
                    const bool c = sta->isClock(v->pin(), cmd_mode);
                    clk_net = cmd_mode->clkNetwork();
                    is_clk_val_[vid] = c ? 1u : 0u;
                } else {
                    is_clk_val_[vid] = clk_net->isClock(v->pin()) ? 1u : 0u;
                }
            }
            return is_clk_val_[vid] != 0u;
        };

        auto isSeqVertex = [&](sta::Vertex* v) -> bool {
            if (!v || !v->pin()) {
                return false;
            }
            const size_t vid = static_cast<size_t>(graph->id(v));
            ensureVid(vid);
            if (is_seq_gen_[vid] != gen) {
                is_seq_gen_[vid] = gen;
                uint8_t seq = 0u;
                if (const auto* inst = network->instance(v->pin())) {
                    if (const auto* cell = network->libertyCell(inst)) {
                        seq = cell->hasSequentials() ? 1u : 0u;
                    }
                }
                is_seq_val_[vid] = seq;
            }
            return is_seq_val_[vid] != 0u;
        };

        // 1. Scan endpoints to compute active WNS/TNS and collect cone seeds.
        for (sta::Vertex* ep : sta->endpoints()) {
            if (!ep ||
                (!skip_endpoints.empty() && skip_endpoints.contains(ep))) {
                continue;
            }
            if (isClockVertex(ep)) {
                continue;
            }
            const float s = rawSlack(ep);
            if (!std::isfinite(s) || std::abs(s) >= 0.5f * detail::kInf) {
                continue;
            }
            if (s < active_wns) {
                active_wns = s;
            }
            if (s < 0.0f) {
                active_tns += s;
                ++active_violating_eps;
            }
            if (s < effective_target) {
                active_endpoints.emplace_back(ep, s);
            }
        }
        if (active_endpoints.empty() || !std::isfinite(active_wns) ||
            active_wns >= effective_target) {
            return;
        }

        const float upper = std::min(
            effective_target, active_wns + std::max(noise_floor_, band_width));
        const float budget_delta = std::max(noise_floor_, max_delta);
        const float tie_eps = std::max(1e-18f, 1e-3f * noise_floor_);

        // 2. Exact spent-budget reverse cone flood (O(|V_crit| + |E_crit|)):
        //    Dense graph->id(v) arrays replace 3x 50k unordered_maps!
        using HeapItem = std::pair<float, sta::Vertex*>;
        std::priority_queue<HeapItem, std::vector<HeapItem>,
                            std::greater<HeapItem>>
            pq;

        for (const auto& [ep, s] : active_endpoints) {
            if (s <= upper) {
                const size_t vid = static_cast<size_t>(graph->id(ep));
                ensureVid(vid);
                if (flood_gen_[vid] != gen) {
                    flood_gen_[vid] = gen;
                    flood_score_[vid] = s;
                    flood_spent_[vid] = 0.0f;
                    flood_is_seed_[vid] = 1u;
                    vertices_.push_back(ep);
                    pq.emplace(s, ep);
                } else if (s < flood_score_[vid]) {
                    flood_score_[vid] = s;
                    flood_spent_[vid] = 0.0f;
                    flood_is_seed_[vid] = 1u;
                    pq.emplace(s, ep);
                }
            }
        }
        if (pq.empty()) {
            return;
        }

        while (!pq.empty()) {
            const auto [sc_v, v] = pq.top();
            pq.pop();
            const size_t vid = static_cast<size_t>(graph->id(v));
            if (flood_gen_[vid] != gen || sc_v > flood_score_[vid] + tie_eps) {
                continue;
            }
            const float spent_v = flood_spent_[vid];
            const float s_v = rawSlack(v);
            const bool v_is_seq_driver =
                v->isDriver(network) && isSeqVertex(v);

            sta::VertexInEdgeIterator in_it(v, graph);
            while (in_it.hasNext()) {
                sta::Edge* e = in_it.next();
                if (!e || e->role()->isTimingCheck()) {
                    continue;
                }
                sta::Vertex* u = e->from(graph);
                const sta::Pin* u_pin = u ? u->pin() : nullptr;
                if (!u_pin) {
                    continue;
                }
                if (!e->isWire()) {
                    // Stop backward combinational traversal at sequential launch
                    // boundary (keep launch FF/Q in the cone as a driver!).
                    if (v_is_seq_driver || isClockVertex(u)) {
                        continue;
                    }
                }
                const float s_u = rawSlack(u);
                if (!std::isfinite(s_u) || std::abs(s_u) >= 0.5f * detail::kInf) {
                    continue;
                }
                const float q = e->isWire() ? 0.0f : std::max(0.0f, s_u - s_v);
                const float next_score = sc_v + q;
                const float next_spent = spent_v + q;
                if (next_score > upper + tie_eps ||
                    next_spent > budget_delta + tie_eps) {
                    continue;
                }
                const size_t uid = static_cast<size_t>(graph->id(u));
                ensureVid(uid);
                const bool u_new = (flood_gen_[uid] != gen);
                const bool improved =
                    u_new ||
                    (next_score < flood_score_[uid] - tie_eps) ||
                    (std::abs(next_score - flood_score_[uid]) <= tie_eps &&
                     next_spent < flood_spent_[uid] - tie_eps);
                if (improved) {
                    if (u_new) {
                        flood_gen_[uid] = gen;
                        flood_is_seed_[uid] = 0u;
                        vertices_.push_back(u);
                    }
                    flood_score_[uid] = next_score;
                    flood_spent_[uid] = next_spent;
                    pq.emplace(next_score, u);
                }
            }
        }

        // 3. Index strictly the critical subgraph in topological order.
        const size_t n = vertices_.size();
        std::sort(vertices_.begin(), vertices_.end(),
                  [graph](sta::Vertex* a, sta::Vertex* b) {
                      if (a->level() != b->level()) {
                          return a->level() < b->level();
                      }
                      return graph->id(a) < graph->id(b);
                  });

        a0_.resize(n);
        r0_.resize(n);
        t0_.resize(n);
        orig_active_.resize(n);
        a_side_.assign(n, -detail::kInf);
        r_side_.assign(n, detail::kInf);
        fwd_.resize(n);
        rev_.resize(n);
        topo_lv_.assign(n, 0);

        for (uint32_t i = 0; i < static_cast<uint32_t>(n); ++i) {
            sta::Vertex* v = vertices_[i];
            const size_t vid = static_cast<size_t>(graph->id(v));
            v_to_idx_gen_[vid] = gen;
            v_to_idx_val_[vid] = i;
            const float a = rawArrival(v);
            const float s = rawSlack(v);
            a0_[i] = a;
            t0_[i] = s;
            r0_[i] = a + s;
            orig_active_[i] = std::max(s, flood_score_[vid]);
        }

        // Build exact cone adjacency + non-cone side clamping (A_side / R_side).
        for (uint32_t v_idx = 0; v_idx < static_cast<uint32_t>(n); ++v_idx) {
            sta::Vertex* v = vertices_[v_idx];
            const size_t vid = static_cast<size_t>(graph->id(v));
            const bool v_is_seq_driver =
                v->isDriver(network) && isSeqVertex(v);
            bool has_cone_in = false;
            sta::VertexInEdgeIterator in_it(v, graph);
            while (in_it.hasNext()) {
                sta::Edge* e = in_it.next();
                if (!e || e->role()->isTimingCheck()) {
                    continue;
                }
                sta::Vertex* u = e->from(graph);
                if (!u || !u->pin()) {
                    continue;
                }
                if (!e->isWire() && (v_is_seq_driver || isClockVertex(u))) {
                    continue;
                }
                const uint32_t u_idx = indexOf(u);
                if (u_idx != kInvalidIdx && u_idx < v_idx) {
                    const float q =
                        e->isWire() ? 0.0f
                                    : std::max(0.0f, t0_[u_idx] - t0_[v_idx]);
                    const float d_eff = a0_[v_idx] - a0_[u_idx] - q;
                    fwd_[u_idx].push_back({v_idx, d_eff});
                    rev_[v_idx].push_back({u_idx, d_eff, q});
                    has_cone_in = true;
                } else if (!e->isWire()) {
                    // Non-cone combinational side input clamps how far A[v] can
                    // drop when cone inputs speed up!
                    const float s_u = rawSlack(u);
                    if (std::isfinite(s_u) && std::abs(s_u) < 0.5f * detail::kInf) {
                        const float q_out = std::max(0.0f, s_u - t0_[v_idx]);
                        a_side_[v_idx] =
                            std::max(a_side_[v_idx], a0_[v_idx] - q_out);
                    }
                }
            }
            if (!has_cone_in) {
                a_side_[v_idx] = a0_[v_idx];
            }

            // Clamp R_side[v] by non-cone outgoing wire loads and endpoint RT.
            if (flood_is_seed_[vid] != 0u) {
                r_side_[v_idx] = std::min(r_side_[v_idx], r0_[v_idx]);
            }
            bool has_cone_out = false;
            sta::VertexOutEdgeIterator out_it(v, graph);
            while (out_it.hasNext()) {
                sta::Edge* e = out_it.next();
                if (!e || e->role()->isTimingCheck()) {
                    continue;
                }
                sta::Vertex* w = e->to(graph);
                if (!w) {
                    continue;
                }
                const uint32_t w_idx = indexOf(w);
                if (w_idx != kInvalidIdx && w_idx > v_idx) {
                    has_cone_out = true;
                } else if (e->isWire()) {
                    const float s_w = rawSlack(w);
                    if (std::isfinite(s_w) && std::abs(s_w) < 0.5f * detail::kInf) {
                        r_side_[v_idx] =
                            std::min(r_side_[v_idx], a0_[v_idx] + s_w);
                    }
                }
            }
            if (!has_cone_out) {
                r_side_[v_idx] = std::min(r_side_[v_idx], r0_[v_idx]);
            }
        }

        // Dense strictly-monotonic topological levels on 0..n-1:
        max_topo_lv_ = 0;
        for (uint32_t u = 0; u < static_cast<uint32_t>(n); ++u) {
            for (const auto& fe : fwd_[u]) {
                if (topo_lv_[fe.to] <= topo_lv_[u]) {
                    topo_lv_[fe.to] = topo_lv_[u] + 1;
                    max_topo_lv_ = std::max(max_topo_lv_, topo_lv_[fe.to]);
                }
            }
        }

        // 4. Kirchoff-conserved bottleneck flow (fanout & fanin) strictly on
        //    the extracted critical subgraph (O(|V_crit| + |E_crit|)):
        const double tau =
            std::max(3.0 * double(noise_floor_), 0.35 * double(budget_delta));
        std::vector<double> ep_flow(n, 0.0);
        for (uint32_t i = 0; i < static_cast<uint32_t>(n); ++i) {
            if (flood_is_seed_[static_cast<size_t>(graph->id(vertices_[i]))] !=
                0u) {
                ep_flow[i] = 1.0;
            }
        }
        for (size_t i = n; i-- > 0;) {
            const uint32_t v = static_cast<uint32_t>(i);
            const bool is_drvr = vertices_[v]->isDriver(network);
            if (is_drvr) {
                double sum_out = 0.0;
                for (const auto& fe : fwd_[v]) {
                    sum_out += ep_flow[fe.to];
                }
                if (sum_out > 0.0) {
                    ep_flow[v] = sum_out;
                }
                if (ep_flow[v] > 0.0 && !rev_[v].empty()) {
                    double w_sum = 0.0;
                    for (const auto& re : rev_[v]) {
                        w_sum += std::exp(-double(re.q_loss) / tau);
                    }
                    if (w_sum > 0.0) {
                        for (const auto& re : rev_[v]) {
                            const double w = std::exp(-double(re.q_loss) / tau);
                            ep_flow[re.from] += ep_flow[v] * (w / w_sum);
                        }
                    }
                }
            } else if (ep_flow[v] <= 0.0 && !fwd_[v].empty()) {
                double sum_out = 0.0;
                for (const auto& fe : fwd_[v]) {
                    sum_out += ep_flow[fe.to];
                }
                ep_flow[v] = sum_out;
            }
        }

        const double max_sp_cap =
            std::max(16.0, double(active_endpoints.size()) * 2.0);
        std::vector<double> sp_flow(n, 0.0);
        for (uint32_t i = 0; i < static_cast<uint32_t>(n); ++i) {
            if (ep_flow[i] <= 0.0) {
                continue;
            }
            const bool is_drvr = vertices_[i]->isDriver(network);
            if (is_drvr) {
                double acc = 0.0;
                if (rev_[i].empty()) {
                    acc = 1.0;
                } else {
                    for (const auto& re : rev_[i]) {
                        acc = std::min(max_sp_cap, acc + sp_flow[re.from]);
                    }
                }
                acc = std::max(1.0, acc);
                sp_flow[i] = acc;
                double out_w = 0.0;
                for (const auto& fe : fwd_[i]) {
                    out_w += std::max(1e-6, ep_flow[fe.to]);
                }
                if (out_w > 0.0) {
                    for (const auto& fe : fwd_[i]) {
                        const double share =
                            acc * (std::max(1e-6, ep_flow[fe.to]) / out_w);
                        sp_flow[fe.to] =
                            std::min(max_sp_cap, sp_flow[fe.to] + share);
                    }
                }
            }
        }

        // 5. Emit active driver nodes mapped to dbNet*.
        active_drivers.reserve(n / 2 + 1);
        for (uint32_t i = 0; i < static_cast<uint32_t>(n); ++i) {
            if (ep_flow[i] <= 0.0) {
                continue;
            }
            sta::Vertex* v = vertices_[i];
            if (!v->isDriver(network)) {
                continue;
            }
            auto* obj = network->staToDb(v->pin());
            if (!obj || obj->getObjectType() != odb::dbITermObj) {
                continue;
            }
            auto* iterm = static_cast<odb::dbITerm*>(obj);
            auto* net = iterm->getNet();
            if (!net || net->isSpecial() || net->isDoNotTouch() ||
                isClockVertex(v)) {
                continue;
            }
            const size_t nid = static_cast<size_t>(net->getId());
            if (nid >= seen_net_gen_.size()) {
                seen_net_gen_.resize(nid + 1u, 0u);
            }
            if (seen_net_gen_[nid] == gen) {
                continue;
            }
            seen_net_gen_[nid] = gen;
            DriverNode dn;
            dn.net = net;
            dn.drvr_v = v;
            dn.cone_idx = i;
            dn.topo_level = topo_lv_[i];
            dn.real_slack = t0_[i];
            dn.orig_slack = orig_active_[i];
            dn.fanin_flow = std::max(1.0, sp_flow[i]);
            dn.fanout_flow = ep_flow[i];
            active_drivers.push_back(dn);
        }
    }

    VirtualSlackGraph makeSlackGraph() const {
        VirtualSlackGraph g;
        g.init(vertices_.size(), max_topo_lv_, topo_lv_, a0_, r0_, t0_,
               orig_active_, a_side_, r_side_, &fwd_, &rev_,
               0.5f * noise_floor_);
        return g;
    }

    uint32_t indexOf(sta::Vertex* v) const {
        if (!v || !graph_) {
            return kInvalidIdx;
        }
        const size_t vid = static_cast<size_t>(graph_->id(v));
        if (vid >= v_to_idx_gen_.size() || v_to_idx_gen_[vid] != build_gen_) {
            return kInvalidIdx;
        }
        return v_to_idx_val_[vid];
    }

    float loadActiveSlack(sta::dbSta* sta, VirtualSlackGraph& op_graph,
                          odb::dbObject* term, float real_slack) const {
        auto* graph = sta->graph();
        auto* network = sta->getDbNetwork();
        if (!graph || !network || !term) {
            return real_slack;
        }
        auto* pin = network->dbToSta(term);
        if (!pin) {
            return real_slack;
        }
        sta::Vertex* lv = graph->pinLoadVertex(pin);
        const uint32_t idx = indexOf(lv);
        if (idx == kInvalidIdx) {
            return real_slack;
        }
        return op_graph.activeEstimatedSlack(idx);
    }

  private:
    sta::Graph* graph_ = nullptr;
    uint64_t built_design_epoch_ = 0u;
    uint64_t built_skip_epoch_ = 0u;
    float built_target_ = 0.0f;
    float built_band_width_ = 0.0f;
    float built_max_delta_ = 0.0f;
    float noise_floor_ = 0.0f;
    uint32_t build_gen_ = 0u;
    std::vector<uint32_t> slack_gen_;
    std::vector<float> slack_val_;
    std::vector<float> arr_val_;
    std::vector<uint32_t> flood_gen_;
    std::vector<float> flood_score_;
    std::vector<float> flood_spent_;
    std::vector<uint8_t> flood_is_seed_;
    std::vector<uint32_t> v_to_idx_gen_;
    std::vector<uint32_t> v_to_idx_val_;
    std::vector<uint32_t> is_clk_gen_;
    std::vector<uint8_t> is_clk_val_;
    std::vector<uint32_t> is_seq_gen_;
    std::vector<uint8_t> is_seq_val_;
    std::vector<uint32_t> seen_net_gen_;
    std::vector<sta::Vertex*> vertices_;
    std::vector<int> topo_lv_;
    int max_topo_lv_ = 0;
    std::vector<float> a0_;
    std::vector<float> r0_;
    std::vector<float> t0_;
    std::vector<float> orig_active_;
    std::vector<float> a_side_;
    std::vector<float> r_side_;
    std::vector<std::vector<SlackGraphEdge>> fwd_;
    std::vector<std::vector<SlackGraphRevEdge>> rev_;
};

// =============================================================================
// Move Proposal & Wave Configuration
// =============================================================================

struct UnifiedMoveProposal {
    ConeOpClass op_class = ConeOpClass::DriverResize;
    odb::dbNet* driver_net = nullptr;
    sta::Vertex* drvr_v = nullptr;
    uint32_t cone_idx = CriticalConeGraph::kInvalidIdx;
    int topo_level = 0;
    float orig_slack = 0.0f;
    int slack_bucket = 0;
    double clamped_gain = 0.0;
    double raw_gain = 0.0;
    double weighted_roi = 0.0;
    double added_area = 0.0;
    double added_leakage = 0.0;
    bool zero_displacement = false;
    bool rewires_pins_or_topo = false;
    std::string action_key;
    bool vg_candidate = false;
    bool class_second = false;
    double cone_weight = 1.0;

    odb::dbInst* swap_inst = nullptr;
    odb::dbMaster* swap_master = nullptr;
    bool is_vt = false;

    std::optional<setup_ops::PinSwapPlan> pin_swap_plan;
    std::optional<setup_ops::CompoundPairPlan> compound_pair_plan;
    std::optional<setup_ops::ChainResizePlan> chain_resize_plan;
    std::optional<BufferTreePlan> buffer_plan;
    std::optional<setup_ops::UnbufferPlan> unbuffer_plan;
    std::optional<setup_ops::TreeRebufferPlan> tree_rebuffer_plan;
    unsigned buffer_count = 0;
    int net_buffer_delta = 0;

    std::optional<setup_ops::CloneGatePlan> clone_plan;
    std::optional<setup_ops::LogicRestructurePlan> restructure_plan;
    std::optional<setup_ops::GateMovePlan> gate_move_plan;

    std::vector<odb::dbInst*> extra_locked_insts;
    std::vector<odb::dbNet*> extra_locked_nets;
    std::vector<std::pair<odb::dbNet*, float>> upstream_cap_deltas;
    std::vector<std::pair<odb::dbInst*, odb::dbMaster*>> polish_resizes;
};

enum class ConePhaseKind : uint8_t {
    ZeroDispPrepass = 0,
    WideBandPass = 1,
    TnsBandPass = 2,
    WnsFocusPass = 3,
    PostLegalizePolish = 4
};

struct WaveConfig {
    ConePhaseKind phase = ConePhaseKind::WideBandPass;
    ConeWaveKind row = ConeWaveKind::FastSize;
    float effective_target = 0.0f;
    float band_width = 0.0f;
    float max_delta = 0.0f;     // Cumulative slack-loss budget during reverse traversal
    float max_wave_gain = 0.0f; // VirtualSlackGraph per-wave over-fix ceiling
    float bucket_width = 0.0f;
    double roi_cutoff = 0.0;
    float min_gain = 0.0f;
    float wns_guard_floor = -detail::kInf;
    bool zero_displacement_only = false;
    bool allow_pin_rewire = false;
    bool allow_endpoint_ff = false;
    bool allow_gate_move = false;
    bool allow_side_tns_tradeoff = false;
    bool slack_ordering = false; // Order proposals by slack before ROI in narrow WNS bands
    float hill_climb_wns_dip = 0.0f;
    float hill_climb_tns_dip = 0.0f;
    unsigned batch_limit = 56;
    unsigned max_driver_probes = 512;
    unsigned max_buffer_probes = 48;
};

std::string makeSwapActionKey(odb::dbNet* net, ConeOpClass cls, odb::dbInst* inst,
                              odb::dbMaster* master) {
    return "swap:" + std::to_string(net ? net->getId() : 0) + ":" +
           std::to_string(int(cls)) + ":" + std::to_string(inst->getId()) +
           "->" + master->getName();
}

bool isEditableDrivenSignalNet(odb::dbNet* net) {
    return net && !net->isDoNotTouch() && !net->isSpecial() &&
           net->getSigType() == odb::dbSigType::SIGNAL &&
           net->getFirstDriverTerm() != nullptr;
}

} // namespace

void ConeOptSettings::validate() const {
    if (max_area_growth &&
        (!std::isfinite(*max_area_growth) || *max_area_growth < 0.0)) {
        throw std::invalid_argument("cone_opt.max_area_growth must be >= 0");
    }
    if (swap_batch_size == 0 || buffer_batch_size == 0) {
        throw std::invalid_argument("cone_opt batch sizes must be >= 1");
    }
    if (!std::isfinite(cap_ledger_ratio) || cap_ledger_ratio <= 0.0 ||
        cap_ledger_ratio > 1.0) {
        throw std::invalid_argument("cone_opt.cap_ledger_ratio must be in (0, 1]");
    }
    if (!std::isfinite(wns_over_target_d_std) || wns_over_target_d_std < 0.0) {
        throw std::invalid_argument("cone_opt.wns_over_target_d_std must be >= 0");
    }
    if (!std::isfinite(dap_area_weight) || dap_area_weight < 0.0) {
        throw std::invalid_argument("cone_opt.dap_area_weight must be >= 0");
    }
    if (!std::isfinite(side_load_slack_margin)) {
        throw std::invalid_argument("cone_opt.side_load_slack_margin must be finite");
    }
    if (!std::isfinite(min_improvement) || min_improvement < 0.0f) {
        throw std::invalid_argument("cone_opt.min_improvement must be >= 0");
    }
    if (!std::isfinite(wns_noise_tolerance)) {
        throw std::invalid_argument("cone_opt.wns_noise_tolerance must be finite");
    }
}

void ConeOptOptions::validate() const {
    common.validate();
    ConeOptSettings::validate();
}

ConeOptResult ConeOptRepairer::run(odb::dbBlock* block, sta::dbSta* sta,
                           const std::function<void()>& refresh,
                           rsz::Resizer* resizer, const ConeOptOptions& options,
                           const ConeOptRuntime& runtime) {
    ConeOptResult result;
    const auto wall_start = std::chrono::steady_clock::now();
    try {
        options.validate();
    } catch (const std::exception& error) {
        result.message = error.what();
        return result;
    }
    if (!block || !sta || !refresh || sta->getDbNetwork()->block() != block ||
        sta->scenes().size() != 1) {
        result.message =
            "invalid ConeOpt analysis (one live OpenDB/STA scene required)";
        return result;
    }

    DesignAnalysis analysis(block, sta, options.common, runtime.constraints);
    CellCandidates cells(analysis, sta, options.common);
    setup_ops::PinSymmetryCache sym_cache;
    setup_ops::LogicTruthCache truth_cache;

    PathSearchOptions path_opts;
    path_opts.common = options.common;
    path_opts.use_dap = true;
    path_opts.dap_area_weight = options.dap_area_weight;
    path_opts.tree_candidates = true;
    PathSearchStatistics path_stats;

    bool stale_timing = false;
    bool need_full_analysis = true;
    std::unordered_set<uint32_t> dirty_net_ids;
    std::unordered_set<uint32_t> dirty_inst_ids;

    const auto markNetDirty = [&](odb::dbNet* n) {
        if (!n || n->isSpecial()) {
            return;
        }
        dirty_net_ids.insert(n->getId());
        for (auto* it : n->getITerms()) {
            if (auto* inst = it->getInst()) {
                dirty_inst_ids.insert(inst->getId());
            }
        }
    };
    const auto markInstDirty = [&](odb::dbInst* inst) {
        if (!inst) {
            return;
        }
        dirty_inst_ids.insert(inst->getId());
        for (auto* pin : inst->getITerms()) {
            if (auto* n = pin->getNet(); n && !n->isSpecial()) {
                dirty_net_ids.insert(n->getId());
            }
        }
    };

    bool arrivals_dirty = false;
    bool requireds_dirty = false;

    const auto ensureRequireds = [&]() {
        if (!arrivals_dirty && !requireds_dirty) {
            return;
        }
        ScopedTimer timer{result.refresh_ms};
        sta->findRequireds();
        arrivals_dirty = false;
        requireds_dirty = false;
    };

    const auto ensureSupplies = [&]() {
        if (!runtime.reconnect_supplies) {
            return;
        }
        ScopedTimer timer{result.refresh_ms};
        runtime.reconnect_supplies();
    };

    const auto runRefresh = [&](bool restoring) {
        ScopedTimer timer{result.refresh_ms};
        ++result.refreshes;
        if (restoring) {
            ++result.rollback_refreshes;
        }
        if (runtime.incremental_refresh) {
            runtime.incremental_refresh(/*update_arrivals=*/true,
                                        /*update_requireds=*/true,
                                        /*check_supplies=*/!restoring);
        } else {
            refresh();
        }
        arrivals_dirty = false;
        requireds_dirty = false;
        stale_timing = false;
    };

    // Arrivals-only speculative trial refresh: updates parasitics/GR and
    // forward STA arrivals without full-chip backward findRequireds() or
    // 56k-inst supply scans (endpoint setup WNS/TNS never need backward reqs!).
    const auto runRefreshTrial = [&]() {
        ScopedTimer timer{result.refresh_ms};
        ++result.refreshes;
        if (runtime.incremental_refresh) {
            runtime.incremental_refresh(/*update_arrivals=*/true,
                                        /*update_requireds=*/false,
                                        /*check_supplies=*/false);
            arrivals_dirty = false;
            requireds_dirty = true;
        } else {
            refresh();
            arrivals_dirty = false;
            requireds_dirty = false;
        }
        stale_timing = false;
    };

    // Parasitics/GR-sync-only rollback refresh: immediately flushes OpenDB
    // undoEco guides into incremental GR without wasting findAllArrivals(),
    // findRequireds(), or supply scans when the worklist retries next!
    const auto runRefreshRollback = [&]() {
        ScopedTimer timer{result.refresh_ms};
        ++result.refreshes;
        ++result.rollback_refreshes;
        if (runtime.incremental_refresh) {
            runtime.incremental_refresh(/*update_arrivals=*/false,
                                        /*update_requireds=*/false,
                                        /*check_supplies=*/false);
            arrivals_dirty = true;
            requireds_dirty = true;
        } else {
            refresh();
            arrivals_dirty = false;
            requireds_dirty = false;
        }
        stale_timing = false;
    };

    uint64_t design_epoch = 1u;
    CriticalConeGraph active_cone;

    const auto runAuthoritativeRefresh = [&](int min_congestion_iters = 0) {
        ScopedTimer timer{result.refresh_ms};
        ++result.refreshes;
        if (min_congestion_iters > 0 && runtime.congestion_refresh) {
            runtime.congestion_refresh(min_congestion_iters);
        } else if (runtime.authoritative_refresh) {
            runtime.authoritative_refresh();
        } else {
            refresh();
        }
        ++design_epoch;
        arrivals_dirty = false;
        requireds_dirty = false;
        stale_timing = false;
        need_full_analysis = true;
        dirty_net_ids.clear();
        dirty_inst_ids.clear();
        if (runtime.drain_dirty_analysis_ids) {
            std::unordered_set<uint32_t> discard_nets, discard_insts;
            runtime.drain_dirty_analysis_ids(discard_nets, discard_insts);
        }
    };

    const auto inspect = [&](DesignMetrics& metrics,
                             float* out_raw_wns = nullptr) {
        ensureRequireds();
        if (runtime.drain_dirty_analysis_ids) {
            runtime.drain_dirty_analysis_ids(dirty_net_ids, dirty_inst_ids);
        }
        ScopedTimer timer{result.measure_ms};
        if (need_full_analysis) {
            analysis.invalidateIncrementalCache();
            analysis.analyzeIncrementalInPlace(metrics, {});
            need_full_analysis = false;
            dirty_net_ids.clear();
            dirty_inst_ids.clear();
        } else {
            AnalysisChanges changes;
            std::unordered_set<odb::dbNet*> seed_nets;
            for (uint32_t nid : dirty_net_ids) {
                if (auto* n = odb::dbNet::getValidNet(block, nid)) {
                    if (!n->isSpecial()) {
                        changes.nets.insert(n);
                        seed_nets.insert(n);
                    }
                } else {
                    changes.removed_nets.insert(nid);
                }
            }
            for (uint32_t iid : dirty_inst_ids) {
                if (auto* inst = odb::dbInst::getValidInst(block, iid)) {
                    changes.instances.insert(inst);
                    for (auto* pin : inst->getITerms()) {
                        if (auto* n = pin->getNet(); n && !n->isSpecial()) {
                            changes.nets.insert(n);
                            seed_nets.insert(n);
                        }
                    }
                } else {
                    changes.removed_instances.insert(iid);
                }
            }
            if (!seed_nets.empty()) {
                analysis.expandSlewConeChanges(seed_nets, changes);
            }
            dirty_net_ids.clear();
            dirty_inst_ids.clear();
            analysis.analyzeIncrementalInPlace(metrics, std::move(changes));
        }
        if (out_raw_wns) {
            *out_raw_wns = float(sta->worstSlack(sta::MinMax::max()));
        }
    };

    float raw_before_wns = 0.0f;
    float raw_wns = 0.0f;

    const auto ensureCacheSynced = [&]() {
        if (runtime.drain_dirty_analysis_ids) {
            runtime.drain_dirty_analysis_ids(dirty_net_ids, dirty_inst_ids);
        }
        if (need_full_analysis || !dirty_net_ids.empty() ||
            !dirty_inst_ids.empty()) {
            DesignMetrics synced;
            inspect(synced, nullptr);
        } else {
            ensureRequireds();
        }
    };
    double sandbox_probe_ms = 0.0;
    unsigned rej_area = 0, rej_quick = 0, rej_drv = 0, rej_meas = 0;
    unsigned rej_q_hold = 0, rej_q_floor = 0, rej_q_wns = 0, rej_q_tns = 0,
             rej_q_nogain = 0;
    const bool class_top2 = std::getenv("ECC_CLASS_TOP2") &&
                            std::string_view(std::getenv("ECC_CLASS_TOP2")) == "1";
    unsigned second_retained = 0, second_local = 0, second_survived = 0;
    unsigned second_shortlisted = 0;
    unsigned second_retried = 0, second_applied = 0, second_committed = 0;
    const bool trace_cone_opt =
        (std::getenv("ECC_CONE_OPT_TRACE") && std::getenv("ECC_CONE_OPT_TRACE")[0] == '1');

    try {
        need_full_analysis = false;
        analysis.analyzeIncrementalInPlace(result.before, {});
        raw_before_wns = float(sta->worstSlack(sta::MinMax::max()));
        result.after = result.before;
        raw_wns = raw_before_wns;

        // Incremental cluster-based Abacus legalizer (adapted from Xueyan Zhao's
        // DREAMPlace incremental Abacus): keeps every ECO batch 100% legal in
        // real time (<0.2 ms/batch) BEFORE incremental GR runs, eliminating the
        // end-of-pass full-chip Abacus displacement cliff!
        IncrementalAbacus inc_abacus;
        inc_abacus.setPreferZeroDispInsert(options.common.whitespace_insert);
        struct ScopedAbacusTx {
            IncrementalAbacus* ab = nullptr;
            bool open = false;
            explicit ScopedAbacusTx(IncrementalAbacus* a) : ab(a) {
                if (ab && ab->active()) {
                    ab->beginTx();
                    open = true;
                }
            }
            ~ScopedAbacusTx() { rollback(); }
            ScopedAbacusTx(const ScopedAbacusTx&) = delete;
            ScopedAbacusTx& operator=(const ScopedAbacusTx&) = delete;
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
        if (options.final_legalize && runtime.prepare) {
            ScopedTimer ltimer{result.legalize_ms};
            if (inc_abacus.init(block, runtime.constraints.excluded_instances,
                                runtime.dp_padding)) {
                std::vector<odb::dbInst*> init_moved;
                if (inc_abacus.applyPendingToDb(&init_moved) > 0u) {
                    for (auto* mi : init_moved) {
                        markInstDirty(mi);
                    }
                    runRefresh(/*restoring=*/false);
                    inspect(result.after, &raw_wns);
                    ++design_epoch;
                }
            }
        }
        const auto placeNewInAbacus = [&](odb::dbInst* inst) {
            if (!inst) {
                return;
            }
            ScopedTimer ltimer{result.legalize_ms};
            if (inc_abacus.active()) {
                int tx_x = 0, tx_y = 0;
                inst->getLocation(tx_x, tx_y);
                if (inc_abacus.insertCell(inst, tx_x, tx_y)) {
                    return;
                }
            }
            if (runtime.place_new_instance) {
                runtime.place_new_instance(inst);
            }
        };
        const auto resizeInAbacus = [&](odb::dbInst* inst, odb::dbMaster* old_m,
                                        odb::dbMaster* new_m) -> bool {
            if (!inc_abacus.active() || !inst || !old_m || !new_m ||
                old_m->getWidth() == new_m->getWidth()) {
                return true;
            }
            ScopedTimer ltimer{result.legalize_ms};
            return inc_abacus.resizeCell(inst,
                                         static_cast<int>(new_m->getWidth()));
        };
        const auto removeInAbacus = [&](odb::dbInst* inst) {
            if (!inc_abacus.active() || !inst) {
                return;
            }
            ScopedTimer ltimer{result.legalize_ms};
            inc_abacus.removeCell(inst);
        };
        const auto flushAbacusMoves = [&]() {
            if (!inc_abacus.active()) {
                return;
            }
            ScopedTimer ltimer{result.legalize_ms};
            // Always record Abacus placement writes inside a child
            // EcoTransaction merged into the active outer transaction so
            // earlier child commit/rollback calls cannot leave journal_ null.
            EcoTransaction leg_tx(block);
            std::vector<odb::dbInst*> moved;
            inc_abacus.applyPendingToDb(&moved);
            leg_tx.commit();
            for (auto* mi : moved) {
                markInstDirty(mi);
            }
        };

        const PhysicalUtilization init_phys_util =
            computePhysicalRowUtilization(block);
        const double placeable_area =
            init_phys_util.placeable_area_dbu2 > 0.0
                ? init_phys_util.placeable_area_dbu2
                : std::numeric_limits<double>::infinity();
        const double fixed_inst_area = init_phys_util.fixed_area_dbu2;
        const bool high_init_util =
            std::isfinite(init_phys_util.util) && init_phys_util.util >= 0.88;
        const double kMaxPass1PhysicalUtil = high_init_util ? 0.962 : 0.965;
        constexpr double kMaxWnsFocusPhysicalUtil = 0.972;
        const double phys_area_ceiling_p1 =
            std::isfinite(placeable_area)
                ? std::max(result.before.area,
                           fixed_inst_area +
                               kMaxPass1PhysicalUtil * placeable_area)
                : std::numeric_limits<double>::infinity();
        const double phys_area_ceiling_wns =
            std::isfinite(placeable_area)
                ? std::max(result.before.area,
                           fixed_inst_area +
                               kMaxWnsFocusPhysicalUtil * placeable_area)
                : std::numeric_limits<double>::infinity();
        const double user_area_limit =
            options.max_area_growth
                ? result.before.area * (1.0 + *options.max_area_growth)
                : std::numeric_limits<double>::infinity();
        // Reserve dedicated physical area headroom for Pass-2 WnsFocusPass so
        // Pass-1 WideBand/TnsBand waves never starve the final critical paths
        // on dense (>=88%) designs.
        double area_limit = std::min(user_area_limit, phys_area_ceiling_p1);
        const double wns_area_limit =
            std::min(user_area_limit, phys_area_ceiling_wns);
        const double core_area = placeable_area;

        const TechDesignScale& tech_scale = analysis.techScale();
        const float d_std = tech_scale.d_fo4;
        const float noise = tech_scale.noiseFloor();
        const float eff_wns_noise_tol =
            options.wns_noise_tolerance >= 0.0f
                ? options.wns_noise_tolerance
                : std::max(0.042f * d_std, 2.0f * noise);
        est::EstimateParasitics* local_est =
            runtime.parasitics_estimator
                ? runtime.parasitics_estimator
                : (resizer ? resizer->getEstimateParasitics() : nullptr);
        double wire_r_per_m = 0.0;
        double wire_c_per_m = 0.0;
        if (local_est) {
            const double er = local_est->wireSignalResistance(sta->cmdScene());
            const double ec = local_est->wireSignalCapacitance(sta->cmdScene());
            if (std::isfinite(er) && er > 0.0 && std::isfinite(ec) &&
                ec > 0.0) {
                wire_r_per_m = er;
                wire_c_per_m = ec;
            }
        }
        const double l_opt_um =
            tech_scale.bakogluOptSpacingDbu(wire_r_per_m, wire_c_per_m) /
            double(std::max(1, tech_scale.dbu_per_micron));
        const double row_h_um =
            double(tech_scale.row_h_dbu) /
            double(std::max(1, tech_scale.dbu_per_micron));
        const double area_max_resize_hpwl_um =
            l_opt_um > 0.0
                ? std::clamp(0.255 * l_opt_um, 25.0 * row_h_um, 80.0 * row_h_um)
                : 45.0 * row_h_um;
        const double area_max_unbuffer_hpwl_um =
            l_opt_um > 0.0
                ? std::clamp(0.19 * l_opt_um, 18.0 * row_h_um, 60.0 * row_h_um)
                : 35.0 * row_h_um;
        spdlog::info(
            "ConeOpt tech-scale: d_fo4={:.2f}ps slew={:.2f}ps noise={:.2f}ps "
            "c_typ={:.2f}fF c_buf={:.2f}fF r_typ={:.1f}Ohm row_h={:.3f}um "
            "l_opt={:.1f}um clk={:.3f}ns rep_fo_cap={}",
            double(d_std) * 1e12, double(tech_scale.slew_typ) * 1e12,
            double(noise) * 1e12, double(tech_scale.c_typ) * 1e15,
            double(tech_scale.c_buf_typ) * 1e15, double(tech_scale.r_typ),
            row_h_um, l_opt_um, double(tech_scale.clk_period) * 1e9,
            tech_scale.repeaterFanoutCap(options.common.max_fanout));

        unsigned movable_insts = 0;
        for (auto* inst : block->getInsts()) {
            if (!inst->isFixed() && !inst->isDoNotTouch() &&
                !analysis.resizeExcluded(inst)) {
                ++movable_insts;
            }
        }
        const bool large_design = movable_insts > 25000u;
        // Congestion-aware GR iteration counts for Pass 1 & Pass 2 closure:
        // Use full 50 rip-up iterations on <=18k-gate blocks (~4-8s) and 22
        // iterations on 50k-gate blocks so congestion detours are exposed.
        const int signoff_gr_iters = movable_insts <= 18000u ? 50 : 22;
        // Global buffer volume is physically governed by local placement
        // density (IncrementalAbacus::queryBufferSite <= 0.92), normalized
        // physical area/leakage ROI annealing, and interleaved AreaRecovery
        // rather than arbitrary global buffer-count quotas.
        const std::optional<unsigned> eff_max_inserted_buffers =
            options.max_inserted_buffers;
        const std::optional<unsigned> pass1_max_inserted_buffers =
            options.max_inserted_buffers;
        const auto usedBufferBudget = [&]() -> unsigned {
            return options.max_inserted_buffers.has_value()
                       ? result.inserted_buffers
                       : static_cast<unsigned>(
                             std::max(0, result.net_buffer_delta));
        };

        PathSearchState path_state{result.before, result.after,
                                   result.inserted_buffers, path_stats};
        path_detail::PathPolicy path_policy(path_opts, path_state);
        OnlineGainCalibrator calibrator{double(noise)};

        // Persistent (net_id, op_class) failed-move bitmask + exact action keys
        // with 2-hop neighborhood invalidation on commit.
        std::unordered_map<uint32_t, uint32_t> failed_op_mask;
        std::unordered_map<uint32_t, std::unordered_set<std::string>>
            failed_by_net;
        const auto clearAllFailedHistory = [&]() {
            failed_op_mask.clear();
            failed_by_net.clear();
        };

        unsigned vg_pairs_generated = 0, vg_backups_tried = 0, vg_backups_passed = 0;
        unsigned buf_naming_seq = 0;
        unsigned phase_trial_used = 0;
        unsigned phase_trial_limit = 1000000u;
        unsigned phase_trial_hard_limit = 1000000u;
        unsigned last_wave_edits = 0;
        bool ignore_global_trial_cap = false;
        bool any_displacement_edits = false;
        unsigned used_area_growing_resizes = 0;
        const unsigned max_area_growing_resizes = std::clamp(
            static_cast<unsigned>(double(movable_insts) * 0.35), 1500u, 30000u);

        const auto trialsAvailable = [&]() {
            if (phase_trial_used >= phase_trial_limit) {
                return false;
            }
            if (!ignore_global_trial_cap && options.max_trials &&
                result.attempted_batches >= *options.max_trials) {
                return false;
            }
            return true;
        };

        // Shared transactional 2-hop local cone sandbox (IncrementalAbacus +
        // local FLUTE Steiner RC + live incremental OpenSTA) used both to
        // pre-verify structural TopoBreakthrough proposals in <1.5ms and to
        // drive multi-stage RepeaterTreeOpt.
        LocalConeEvaluator local_eval(
            block, sta, &analysis, &cells,
            inc_abacus.active() ? &inc_abacus : nullptr, local_est,
            &options.common, [&]() { runRefresh(/*restoring=*/false); },
            runtime.set_local_eval_paused, runtime.mark_nets_dirty_for_gr);
        uint64_t sandbox_naming_seq = 0;

        // =====================================================================
        // Core Cone-Guided Single-Wave Optimization Engine
        //   1. Spent-budget CriticalConeGraph + VirtualSlackGraph (AT/RT)
        //   2. Driver queue: slack-bucketed bottleneck weight descending +
        //      pre-probe VirtualSlackGraph active-slack gate
        //   3. Operator probing stratified by ConeWaveKind:
        //        - FastSize: tiered-ROI sizing + local upstream DRV guard
        //        - TopoBreakthrough: strict-ROI structural & multi-stage ops
        //   4. Proposal ordering: (slackBucket asc, WeightedROI desc) or
        //      (origSlack asc) in narrow WNS bands
        //   5. Pre-overlap VirtualSlackGraph over-fix gate (max_wave_gain) +
        //      inst/net/cap-ledger locks + topological level sort commit
        // =====================================================================
        const auto runConeOptWave =
            [&](const WaveConfig& cfg, CriticalConeGraph& cone,
                const std::unordered_set<sta::Vertex*>& skip_endpoints,
                bool& out_built_cone, uint64_t skip_epoch = 0u) -> bool {
            last_wave_edits = 0;
            out_built_cone = false;
            if (!trialsAvailable()) {
                return false;
            }
            if (stale_timing) {
                runRefresh(/*restoring=*/true);
                inspect(result.after, &raw_wns);
            } else {
                ensureCacheSynced();
            }

            if (!cone.matches(design_epoch, cfg.effective_target,
                              cfg.band_width, cfg.max_delta, skip_epoch)) {
                ScopedTimer timer{result.cone_ms};
                cone.build(sta, cfg.effective_target, cfg.band_width,
                           cfg.max_delta, skip_endpoints, noise, design_epoch,
                           skip_epoch);
            }
            out_built_cone = true;
            if (cone.active_drivers.empty() && cone.active_endpoints.empty()) {
                return false;
            }

            const auto& net_to_state = analysis.cachedNetToState();
            const auto& driven_by_inst = analysis.cachedDrivenByInst();

            // Local upstream-net DRV protection: never allow a sizing/cloning
            // edit to push a clean upstream driver over 100% max_cap (or
            // materially worsen an existing cap violation).
            const auto wouldCreateUpstreamDrv =
                [&](const std::vector<std::pair<odb::dbNet*, float>>& ups)
                -> bool {
                for (const auto& [un, dc] : ups) {
                    if (dc <= 0.0f) {
                        continue;
                    }
                    const auto it = net_to_state.find(un);
                    if (it == net_to_state.end() || !it->second) {
                        continue;
                    }
                    const NetState* ust = it->second;
                    if (ust->capacitance <= 0.0f || ust->cap_ratio <= 0.0f) {
                        continue;
                    }
                    const float new_ratio =
                        ust->cap_ratio * (1.0f + dc / ust->capacitance);
                    if (ust->cap_ratio <= 1.0f && new_ratio > 1.00f) {
                        return true;
                    }
                    if (ust->cap_ratio > 1.0f &&
                        new_ratio > ust->cap_ratio + 0.05f) {
                        return true;
                    }
                }
                return false;
            };

            const float ref_min_slack = cone.active_wns;
            const float b_width = std::max(noise, cfg.bucket_width);
            const auto slackBucketOf = [&](float s) -> int {
                return std::max(0, static_cast<int>(std::floor(
                                       (s - ref_min_slack) / b_width)));
            };

            // Sort 1: Bucket by slack bucket first so WNS-critical tail drivers
            // are NEVER starved by max_driver_probes, and within every slack
            // bucket sort by bottleneck queueWeight = (fanin + 1 + fanout) desc!
            auto driver_queue = cone.active_drivers;
            std::sort(driver_queue.begin(), driver_queue.end(),
                      [&](const CriticalConeGraph::DriverNode& a,
                          const CriticalConeGraph::DriverNode& b) {
                          const int ga = slackBucketOf(a.orig_slack);
                          const int gb = slackBucketOf(b.orig_slack);
                          if (ga != gb) {
                              return ga < gb;
                          }
                          const double wa = a.queueWeight();
                          const double wb = b.queueWeight();
                          if (std::abs(wa - wb) > 1e-6) {
                              return wa > wb;
                          }
                          if (a.orig_slack != b.orig_slack) {
                              return a.orig_slack < b.orig_slack;
                          }
                          return a.net->getId() < b.net->getId();
                      });

            VirtualSlackGraph probe_graph = cone.makeSlackGraph();
            std::vector<UnifiedMoveProposal> proposals;
            std::unordered_map<odb::dbNet*, UnifiedMoveProposal> vg_backups;
            // Key by both net and class, so a backup cannot replace another
            // operator's nominee on the same net.
            const auto classKey = [](const UnifiedMoveProposal& p) -> uint64_t {
                return (uint64_t(p.driver_net->getId()) << 8) | uint64_t(p.op_class);
            };
            std::unordered_map<uint64_t, UnifiedMoveProposal> class_backups;
            proposals.reserve(std::min<size_t>(driver_queue.size() + 32,
                                               cfg.max_driver_probes + 32));

            constexpr double kAreaWeight = 0.25;
            constexpr double kLeakWeight = 0.06;
            // Zero artificial per-instance buffer count tax: ROI cost is purely
            // normalized physical ΔArea and ΔLeakage.
            constexpr double kBufInstPenalty = 0.0;
            const double cur_util =
                inc_abacus.active()
                    ? inc_abacus.averageSubrowUtilization()
                    : std::max(0.0, result.after.area - fixed_inst_area) /
                          core_area;
            const double p95_subrow_util =
                inc_abacus.active()
                    ? inc_abacus.quantileSubrowUtilization(0.95)
                    : cur_util;
            const bool allow_area_expansion =
                (cur_util < 0.92) && (p95_subrow_util < 0.985);

            {
                ScopedTimer timer{result.probe_ms};
                PredictionEpochGuard epoch(analysis);
                std::optional<LoadDownsizePlanner> load_planner;
                if (cfg.row == ConeWaveKind::FastSize &&
                    options.common.actions.load_downsize) {
                    load_planner.emplace(analysis, sta, driven_by_inst, &cells,
                                         options.common);
                }

                const auto active_load_fn = [&](odb::dbObject* term,
                                                float r_slack) -> float {
                    return cone.loadActiveSlack(sta, probe_graph, term,
                                                r_slack);
                };

                // Endpoint Capture Flip-Flop setup swaps (FastSize row only):
                if (cfg.row == ConeWaveKind::FastSize && cfg.allow_endpoint_ff &&
                    !cone.active_endpoints.empty() &&
                    options.common.actions.resize &&
                    options.common.allow_sequential_resize) {
                    const size_t ep_cap = large_design ? 24u : 64u;
                    auto top_eps = cone.active_endpoints;
                    if (top_eps.size() > ep_cap) {
                        std::partial_sort(
                            top_eps.begin(),
                            top_eps.begin() + static_cast<ptrdiff_t>(ep_cap),
                            top_eps.end(),
                            [](const auto& a, const auto& b) {
                                return a.second < b.second;
                            });
                        top_eps.resize(ep_cap);
                    }
                    auto ff_moves = setup_ops::probeEndpointFFMoves(
                        analysis, cells, sta, top_eps, net_to_state,
                        options.common, cfg.effective_target,
                        cfg.wns_guard_floor, cfg.zero_displacement_only,
                        /*vt_only=*/false);
                    std::unordered_map<odb::dbInst*, UnifiedMoveProposal>
                        best_ff;
                    for (auto& fm : ff_moves) {
                        if (result.after.area + fm.added_area > area_limit) {
                            continue;
                        }
                        if (fm.added_area > 0.0 && !allow_area_expansion) {
                            continue;
                        }
                        if (wouldCreateUpstreamDrv(fm.upstream_cap_deltas)) {
                            continue;
                        }
                        const uint32_t nid =
                            fm.data_net ? fm.data_net->getId() : 0u;
                        if (const auto fit = failed_by_net.find(nid);
                            fit != failed_by_net.end() &&
                            fit->second.contains(fm.action_key)) {
                            continue;
                        }
                        const uint32_t ep_idx = cone.indexOf(fm.ep_vertex);
                        const float ep_s0 =
                            ep_idx != CriticalConeGraph::kInvalidIdx
                                ? probe_graph.activeEstimatedSlack(ep_idx)
                                : fm.orig_slack;
                        const double cal_g =
                            fm.active_slack_gain *
                            calibrator.scale(ConeOpClass::EndpointFF);
                        const double clamped =
                            std::min(double(ep_s0) + cal_g,
                                     double(cfg.effective_target)) -
                            double(ep_s0);
                        if (clamped < double(cfg.min_gain)) {
                            continue;
                        }
                        const double norm_c =
                            kAreaWeight * (fm.added_area / tech_scale.a_typ_dbu2) +
                            kLeakWeight * (fm.added_leakage / tech_scale.l_typ_w);
                        const double w_roi = clamped / costDenominator(norm_c);
                        if (!std::isfinite(w_roi) || w_roi < cfg.roi_cutoff) {
                            continue;
                        }
                        UnifiedMoveProposal prop;
                        prop.op_class = ConeOpClass::EndpointFF;
                        prop.driver_net = fm.data_net;
                        prop.drvr_v = fm.ep_vertex;
                        prop.cone_idx = ep_idx;
                        prop.topo_level =
                            ep_idx != CriticalConeGraph::kInvalidIdx ? 100000
                                                                     : 100000;
                        prop.orig_slack = fm.orig_slack;
                        prop.slack_bucket = slackBucketOf(fm.orig_slack);
                        prop.clamped_gain = clamped;
                        prop.raw_gain = fm.active_slack_gain;
                        prop.weighted_roi = w_roi;
                        prop.added_area = fm.added_area;
                        prop.added_leakage = fm.added_leakage;
                        prop.zero_displacement = fm.zero_displacement;
                        prop.action_key = std::move(fm.action_key);
                        prop.swap_inst = fm.inst;
                        prop.swap_master = fm.master;
                        prop.is_vt = fm.is_vt;
                        prop.extra_locked_insts.push_back(fm.inst);
                        prop.upstream_cap_deltas =
                            std::move(fm.upstream_cap_deltas);
                        auto [it, ins] =
                            best_ff.try_emplace(fm.inst, std::move(prop));
                        if (!ins &&
                            prop.weighted_roi > it->second.weighted_roi) {
                            it->second = std::move(prop);
                        }
                    }
                    for (auto& [ff_inst, prop] : best_ff) {
                        (void)ff_inst;
                        if (prop.cone_idx != CriticalConeGraph::kInvalidIdx) {
                            probe_graph.notifyEndpointGain(
                                prop.cone_idx, float(prop.clamped_gain));
                        }
                        proposals.push_back(std::move(prop));
                    }
                }

                unsigned drivers_probed = 0;
                unsigned buffer_nets_probed = 0;
                const auto& active_buf_cap =
                    (cfg.phase == ConePhaseKind::WnsFocusPass ||
                     cfg.phase == ConePhaseKind::PostLegalizePolish)
                        ? eff_max_inserted_buffers
                        : pass1_max_inserted_buffers;
                const unsigned rem_bufs =
                    remainingBufferBudget(active_buf_cap, usedBufferBudget());
                const IncrementalAbacus* abacus_ptr =
                    inc_abacus.active() ? &inc_abacus : nullptr;
                const bool can_buffer_globally =
                    !cfg.zero_displacement_only &&
                    options.common.actions.buffer && rem_bufs > 0;

                for (const auto& dnode : driver_queue) {
                    if (drivers_probed >= cfg.max_driver_probes) {
                        break;
                    }
                    const auto st_it = net_to_state.find(dnode.net);
                    if (st_it == net_to_state.end() || !st_it->second ||
                        !st_it->second->driver) {
                        continue;
                    }
                    // Pre-probe VirtualSlackGraph active-slack gate:
                    // For WNS-critical bucket-0 drivers in WnsFocusPass, never
                    // let an unverified optimistic proposal earlier in the
                    // queue suppress probing another critical driver (exact
                    // over-fix gating is still enforced by commit_graph in
                    // selectCompatibleSubset).
                    const bool is_wns_tail_probe =
                        (cfg.phase == ConePhaseKind::WnsFocusPass &&
                         slackBucketOf(dnode.orig_slack) == 0);
                    const float s0 =
                        is_wns_tail_probe
                            ? dnode.orig_slack
                            : probe_graph.activeEstimatedSlack(dnode.cone_idx);
                    if (s0 >= cfg.effective_target - cfg.min_gain) {
                        continue;
                    }
                    ++drivers_probed;

                    const NetState& state = *st_it->second;
                    const uint32_t net_id = dnode.net->getId();
                    const auto failed_it = failed_by_net.find(net_id);
                    const uint32_t fmask =
                        failed_op_mask.contains(net_id) ? failed_op_mask[net_id]
                                                        : 0u;
                    const auto isFailed = [&](ConeOpClass cls,
                                              const std::string& key) -> bool {
                        if ((fmask & opBit(cls)) != 0u) {
                            return true;
                        }
                        return failed_it != failed_by_net.end() &&
                               failed_it->second.contains(key);
                    };

                    const double h_boost = dnode.hourglassBoost();
                    auto makeScore = [&](ConeOpClass cls, double raw_phys_gain,
                                         double add_area, double add_leak,
                                         int n_buf_delta, double& out_clamped,
                                         double& out_roi) -> bool {
                        const double cal_gain =
                            raw_phys_gain * calibrator.scale(cls);
                        const double s_new = double(s0) + cal_gain;
                        const double clamped =
                            std::min(s_new, double(cfg.effective_target)) -
                            double(s0);
                        if (clamped < double(cfg.min_gain)) {
                            return false;
                        }
                        const double norm_c =
                            kAreaWeight * (add_area / tech_scale.a_typ_dbu2) +
                            kLeakWeight * (add_leak / tech_scale.l_typ_w) +
                            kBufInstPenalty * double(n_buf_delta);
                        out_clamped = clamped;
                        out_roi =
                            (clamped / costDenominator(norm_c)) * h_boost;
                        return std::isfinite(out_roi) && out_roi > 0.0;
                    };

                    std::optional<UnifiedMoveProposal> best_move;
                    std::optional<UnifiedMoveProposal> best_drive_resize;
                    const bool keep_backup_resize =
                        (cfg.row == ConeWaveKind::FastSize &&
                         slackBucketOf(dnode.orig_slack) <= 1);
                    const bool multi_cand_topo =
                        (cfg.row == ConeWaveKind::TopoBreakthrough &&
                         local_eval.canUseLocalSteinerRc());
                    // In TopoBreakthrough, retain up to Top-2 distinct op-class
                    // proposals per net so the frozen-cone sandbox picks the
                    // real STA winner instead of relying on analytical proxies.
                    std::vector<UnifiedMoveProposal> topo_cands;
                    const bool collect_seconds = class_top2 &&
                        slackBucketOf(dnode.orig_slack) <= 1 &&
                        (multi_cand_topo || cfg.row == ConeWaveKind::FastSize);
                    std::vector<UnifiedMoveProposal> class_pool;
                    // Keep the best two distinct action keys per class until the
                    // normal primary is known (FastSize uses a tiered comparator).
                    auto remember = [&](const UnifiedMoveProposal& p) {
                        if (!collect_seconds || p.weighted_roi < cfg.roi_cutoff)
                            return;
                        auto worse = [](const auto& a, const auto& b) {
                            return std::tie(a.weighted_roi, a.clamped_gain) <
                                   std::tie(b.weighted_roi, b.clamped_gain);
                        };
                        auto low = class_pool.end();
                        unsigned count = 0;
                        for (auto it = class_pool.begin(); it != class_pool.end(); ++it) {
                            if (it->op_class != p.op_class) continue;
                            if (it->action_key == p.action_key) {
                                if (worse(*it, p)) *it = p;
                                return;
                            }
                            ++count;
                            if (low == class_pool.end() || worse(*it, *low)) low = it;
                        }
                        if (count < 2u) class_pool.push_back(p);
                        else if (worse(*low, p)) *low = p;
                    };
                    auto recordSecond = [&](const UnifiedMoveProposal& first) {
                        const UnifiedMoveProposal* best = nullptr;
                        for (const auto& p : class_pool) {
                            if (p.op_class == first.op_class && p.action_key != first.action_key &&
                                (!best || std::tie(p.weighted_roi, p.clamped_gain) >
                                          std::tie(best->weighted_roi, best->clamped_gain))) best = &p;
                        }
                        if (best) {
                            auto [it, inserted] = class_backups.emplace(classKey(first), *best);
                            it->second.class_second = true;
                            second_retained += inserted;
                        }
                    };
                    // Strict ROI comparator (TopoBreakthrough / StarFlatten):
                    auto considerStrictRoi = [&](UnifiedMoveProposal&& cand) {
                        remember(cand);
                        if (multi_cand_topo) {
                            for (auto& ex : topo_cands) {
                                if (ex.op_class == cand.op_class) {
                                    if (cand.weighted_roi > ex.weighted_roi ||
                                        (cand.weighted_roi == ex.weighted_roi &&
                                         cand.clamped_gain > ex.clamped_gain)) {
                                        ex = std::move(cand);
                                    }
                                    return;
                                }
                            }
                            topo_cands.push_back(std::move(cand));
                            return;
                        }
                        if (!best_move ||
                            cand.weighted_roi > best_move->weighted_roi ||
                            (cand.weighted_roi == best_move->weighted_roi &&
                             cand.clamped_gain > best_move->clamped_gain)) {
                            best_move = std::move(cand);
                        }
                    };
                    // Tiered gain-then-ROI comparator (FastSize):
                    // Below comfort threshold G, prefer larger clamped_gain;
                    // once both cross G, pure ROI wins! Scale G with local
                    // violation depth so deeply violating HVT/weak cells jump
                    // cleanly to LVT/stronger drives instead of stalling at RVT.
                    const double drv_comfort_g = std::clamp(
                        0.15 * std::abs(double(s0)), 0.25 * double(d_std),
                        1.50 * double(d_std));
                    auto considerTieredRoi = [&](UnifiedMoveProposal&& cand) {
                        remember(cand);
                        if (!best_move) {
                            best_move = std::move(cand);
                            return;
                        }
                        const double min_g = std::min(cand.clamped_gain,
                                                      best_move->clamped_gain);
                        if (min_g < drv_comfort_g &&
                            std::abs(cand.clamped_gain -
                                     best_move->clamped_gain) >
                                0.5 * double(noise)) {
                            if (cand.clamped_gain > best_move->clamped_gain) {
                                best_move = std::move(cand);
                            }
                            return;
                        }
                        if (cand.weighted_roi > best_move->weighted_roi ||
                            (cand.weighted_roi == best_move->weighted_roi &&
                             cand.clamped_gain > best_move->clamped_gain)) {
                            best_move = std::move(cand);
                        }
                    };

                    // ---------------------------------------------------------
                    // Row 0: Daisy-Chain Star-Flatten (with optional root LVT co-upsize)
                    // ---------------------------------------------------------
                    if (cfg.row == ConeWaveKind::StarFlatten) {
                        if (options.common.actions.buffer &&
                            (fmask & opBit(ConeOpClass::TreeRebuffer)) == 0u) {
                            const bool is_post_gr_op2 =
                                (cfg.phase == ConePhaseKind::WnsFocusPass ||
                                 cfg.phase ==
                                     ConePhaseKind::PostLegalizePolish);
                            const float eff_sf_floor =
                                is_post_gr_op2
                                    ? std::max(cfg.wns_guard_floor,
                                               raw_wns - options.common
                                                             .tolerances
                                                             .wns_absolute)
                                    : cfg.wns_guard_floor;
                            auto tr_moves = setup_ops::probeTreeRebufferMoves(
                                analysis, cells, sta, state, net_to_state,
                                driven_by_inst, active_load_fn, options.common,
                                eff_sf_floor,
                                /*star_flatten_only=*/true,
                                cfg.zero_displacement_only, is_post_gr_op2);
                            for (auto& tm : tr_moves) {
                                if (result.after.area + tm.added_area >
                                        area_limit ||
                                    (tm.added_area > 0.0 &&
                                     !allow_area_expansion) ||
                                    isFailed(ConeOpClass::TreeRebuffer,
                                             tm.action_key) ||
                                    wouldCreateUpstreamDrv(
                                        tm.upstream_cap_deltas)) {
                                    continue;
                                }
                                double clamped = 0.0, w_roi = 0.0;
                                if (!makeScore(ConeOpClass::TreeRebuffer,
                                               tm.active_slack_gain,
                                               tm.added_area, tm.added_leakage,
                                               0, clamped, w_roi)) {
                                    continue;
                                }
                                const bool zdisp =
                                    !tm.plan.new_tree.driver_replacement
                                         .has_value() ||
                                    (tm.plan.new_tree.driver_replacement
                                             ->master->getWidth() ==
                                         tm.plan.new_tree.driver_replacement
                                             ->instance->getMaster()
                                             ->getWidth() &&
                                     tm.added_area <= 0.0);
                                UnifiedMoveProposal prop;
                                prop.op_class = ConeOpClass::TreeRebuffer;
                                prop.driver_net = dnode.net;
                                prop.drvr_v = dnode.drvr_v;
                                prop.cone_idx = dnode.cone_idx;
                                prop.topo_level = dnode.topo_level;
                                prop.orig_slack = dnode.orig_slack;
                                prop.slack_bucket =
                                    slackBucketOf(dnode.orig_slack);
                                prop.clamped_gain = clamped;
                                prop.raw_gain = tm.active_slack_gain;
                                prop.weighted_roi = w_roi;
                                prop.added_area = tm.added_area;
                                prop.added_leakage = tm.added_leakage;
                                prop.zero_displacement = zdisp;
                                prop.rewires_pins_or_topo = true;
                                prop.action_key = std::move(tm.action_key);
                                prop.tree_rebuffer_plan = std::move(tm.plan);
                                prop.extra_locked_insts =
                                    std::move(tm.locked_insts);
                                prop.extra_locked_nets =
                                    std::move(tm.locked_nets);
                                prop.upstream_cap_deltas =
                                    std::move(tm.upstream_cap_deltas);
                                considerStrictRoi(std::move(prop));
                                if (is_post_gr_op2) {
                                    break;
                                }
                            }
                        }
                    }

                    // ---------------------------------------------------------
                    // Wave 1: ZeroDispVt / FastSize
                    //   Order: ZeroAreaVt -> PinSwap -> tiered-ROI
                    //          (DriverResize / SideLoadDownsize)
                    // ---------------------------------------------------------
                    else if (cfg.row == ConeWaveKind::ZeroDispVt ||
                             cfg.row == ConeWaveKind::FastSize) {
                        const bool vt_only =
                            (cfg.row == ConeWaveKind::ZeroDispVt);
                        const bool require_drv_load_check =
                            options.common.tolerances.check_drv ||
                            !state.violating();

                        // (1) Single-gate sizing & VT & SideLoadDownsize:
                        //     Strict TNS-safe positive margin (>= 0.50*d_fo4) in
                        //     prepass/wide-band/TNS/polish; only allow
                        //     negative-slack headroom trading in worst
                        //     slack bucket of WnsFocusPass.
                        const float eff_side_margin =
                            (cfg.phase == ConePhaseKind::WnsFocusPass &&
                             slackBucketOf(dnode.orig_slack) == 0u)
                                ? -noise
                                : std::max(options.side_load_slack_margin,
                                           0.50f * d_std);
                        auto sizing_moves = detail::probeDriverSizingMoves(
                            analysis, cells,
                            load_planner ? &*load_planner : nullptr, sta, state,
                            net_to_state, driven_by_inst, options.common,
                            eff_side_margin, options.max_drive_step,
                            cfg.zero_displacement_only, require_drv_load_check);

                        // (1a) ZeroAreaVt candidates fed into tiered-ROI comparator:
                        for (auto& sm : sizing_moves) {
                            if (sm.kind != SizingOpKind::ZeroAreaVt) {
                                continue;
                            }
                            if (result.after.area + sm.added_area > area_limit) {
                                continue;
                            }
                            std::string akey = makeSwapActionKey(
                                dnode.net, ConeOpClass::ZeroAreaVt, sm.inst,
                                sm.master);
                            if (isFailed(ConeOpClass::ZeroAreaVt, akey)) {
                                continue;
                            }
                            double clamped = 0.0, w_roi = 0.0;
                            if (!makeScore(ConeOpClass::ZeroAreaVt,
                                           sm.active_slack_gain, sm.added_area,
                                           sm.added_leakage, 0, clamped,
                                           w_roi)) {
                                continue;
                            }
                            if (w_roi < cfg.roi_cutoff) {
                                continue;
                            }
                            UnifiedMoveProposal prop;
                            prop.op_class = ConeOpClass::ZeroAreaVt;
                            prop.driver_net = dnode.net;
                            prop.drvr_v = dnode.drvr_v;
                            prop.cone_idx = dnode.cone_idx;
                            prop.topo_level = dnode.topo_level;
                            prop.orig_slack = dnode.orig_slack;
                            prop.slack_bucket = slackBucketOf(dnode.orig_slack);
                            prop.clamped_gain = clamped;
                            prop.raw_gain = sm.active_slack_gain;
                            prop.weighted_roi = w_roi;
                            prop.added_area = sm.added_area;
                            prop.added_leakage = sm.added_leakage;
                            prop.zero_displacement = true;
                            prop.action_key = std::move(akey);
                            prop.swap_inst = sm.inst;
                            prop.swap_master = sm.master;
                            prop.is_vt = true;
                            prop.upstream_cap_deltas =
                                std::move(sm.upstream_cap_deltas);
                            considerTieredRoi(std::move(prop));
                        }

                        // (2) PinSwap (zero-area, zero-displacement):
                        if (!vt_only && cfg.allow_pin_rewire &&
                            (fmask & opBit(ConeOpClass::PinSwap)) == 0u) {
                            auto pin_moves = setup_ops::probePinSwapMoves(
                                analysis, sym_cache, sta, state, net_to_state,
                                driven_by_inst);
                            for (auto& pm : pin_moves) {
                                if (isFailed(ConeOpClass::PinSwap,
                                             pm.action_key) ||
                                    wouldCreateUpstreamDrv(
                                        pm.upstream_cap_deltas)) {
                                    continue;
                                }
                                double clamped = 0.0, w_roi = 0.0;
                                if (!makeScore(ConeOpClass::PinSwap,
                                               pm.active_slack_gain, 0.0, 0.0,
                                               0, clamped, w_roi)) {
                                    continue;
                                }
                                if (w_roi < cfg.roi_cutoff) {
                                    continue;
                                }
                                UnifiedMoveProposal prop;
                                prop.op_class = ConeOpClass::PinSwap;
                                prop.driver_net = dnode.net;
                                prop.drvr_v = dnode.drvr_v;
                                prop.cone_idx = dnode.cone_idx;
                                prop.topo_level = dnode.topo_level;
                                prop.orig_slack = dnode.orig_slack;
                                prop.slack_bucket =
                                    slackBucketOf(dnode.orig_slack);
                                prop.clamped_gain = clamped;
                                prop.raw_gain = pm.active_slack_gain;
                                prop.weighted_roi = w_roi;
                                prop.zero_displacement = true;
                                prop.rewires_pins_or_topo = true;
                                prop.action_key = std::move(pm.action_key);
                                prop.pin_swap_plan = pm.plan;
                                prop.extra_locked_insts.push_back(pm.plan.inst);
                                prop.extra_locked_nets.push_back(dnode.net);
                                for (uint8_t k = 0; k < pm.plan.count; ++k) {
                                    if (auto* n1 =
                                            pm.plan.pin_pairs[k].first->getNet()) {
                                        prop.extra_locked_nets.push_back(n1);
                                    }
                                    if (auto* n2 = pm.plan.pin_pairs[k]
                                                       .second->getNet()) {
                                        prop.extra_locked_nets.push_back(n2);
                                    }
                                }
                                prop.upstream_cap_deltas =
                                    std::move(pm.upstream_cap_deltas);
                                considerTieredRoi(std::move(prop));
                            }
                        }

                        // (3) Drive Resize & SideLoadDownsize via tiered-ROI comparator
                        //     (compared head-to-head against ZeroAreaVt using
                        //      gain threshold G):
                        if (!vt_only) {
                            for (auto& sm : sizing_moves) {
                                if (sm.kind == SizingOpKind::ZeroAreaVt) {
                                    continue;
                                }
                                if (result.after.area + sm.added_area >
                                    area_limit) {
                                    continue;
                                }
                                if (sm.added_area > 0.0 &&
                                    (!allow_area_expansion ||
                                     used_area_growing_resizes >=
                                         max_area_growing_resizes)) {
                                    continue;
                                }
                                if (wouldCreateUpstreamDrv(
                                        sm.upstream_cap_deltas)) {
                                    continue;
                                }
                                const ConeOpClass cls =
                                    sm.kind == SizingOpKind::SideLoadDownsize
                                        ? ConeOpClass::SideLoadDownsize
                                        : ConeOpClass::DriverResize;
                                std::string akey = makeSwapActionKey(
                                    dnode.net, cls, sm.inst, sm.master);
                                for (const auto& [ci, cm] : sm.companion_swaps) {
                                    if (ci && cm) {
                                        akey += "+" +
                                                std::to_string(ci->getId()) +
                                                "->" + cm->getName();
                                    }
                                }
                                if (isFailed(cls, akey)) {
                                    continue;
                                }
                                double clamped = 0.0, w_roi = 0.0;
                                if (!makeScore(cls, sm.active_slack_gain,
                                               sm.added_area, sm.added_leakage,
                                               0, clamped, w_roi)) {
                                    continue;
                                }
                                // Enforce roi_cutoff BEFORE considerTieredRoi so
                                // a below-cutoff resize can NEVER overwrite a
                                // valid ZeroAreaVt/PinSwap and double-kill the
                                // entire net!
                                if (w_roi < cfg.roi_cutoff) {
                                    continue;
                                }
                                UnifiedMoveProposal prop;
                                prop.op_class = cls;
                                prop.driver_net = dnode.net;
                                prop.drvr_v = dnode.drvr_v;
                                prop.cone_idx = dnode.cone_idx;
                                prop.topo_level = dnode.topo_level;
                                prop.orig_slack = dnode.orig_slack;
                                prop.slack_bucket =
                                    slackBucketOf(dnode.orig_slack);
                                prop.clamped_gain = clamped;
                                prop.raw_gain = sm.active_slack_gain;
                                prop.weighted_roi = w_roi;
                                prop.added_area = sm.added_area;
                                prop.added_leakage = sm.added_leakage;
                                prop.zero_displacement = sm.zero_displacement;
                                prop.action_key = std::move(akey);
                                prop.swap_inst = sm.inst;
                                prop.swap_master = sm.master;
                                prop.is_vt = sm.is_vt;
                                prop.upstream_cap_deltas =
                                    std::move(sm.upstream_cap_deltas);
                                for (const auto& [ci, cm] : sm.companion_swaps) {
                                    if (ci && cm) {
                                        prop.extra_locked_insts.push_back(ci);
                                        prop.polish_resizes.emplace_back(ci, cm);
                                    }
                                }
                                if (keep_backup_resize &&
                                    cls == ConeOpClass::DriverResize) {
                                    if (!best_drive_resize ||
                                        prop.clamped_gain >
                                            best_drive_resize->clamped_gain +
                                                0.5 * double(noise) ||
                                        (std::abs(
                                             prop.clamped_gain -
                                             best_drive_resize->clamped_gain) <=
                                             0.5 * double(noise) &&
                                         prop.weighted_roi >
                                             best_drive_resize->weighted_roi)) {
                                        best_drive_resize = prop;
                                    }
                                }
                                considerTieredRoi(std::move(prop));
                            }
                        }
                    }

                    // ---------------------------------------------------------
                    // Wave 2: TopoBreakthrough (strict-ROI selection across
                    //         topological & coupled multi-stage operators)
                    // ---------------------------------------------------------
                    else if (cfg.row == ConeWaveKind::TopoBreakthrough) {
                        // (1) Local Boolean LogicRestructure:
                        if (cfg.allow_pin_rewire &&
                            (fmask & opBit(ConeOpClass::LogicRestructure)) == 0u) {
                            auto rest_moves = setup_ops::probeLogicRestructureMoves(
                                analysis, cells, truth_cache, sta, state,
                                net_to_state, driven_by_inst, active_load_fn,
                                options.common, cfg.zero_displacement_only,
                                cfg.wns_guard_floor);
                            for (auto& rm : rest_moves) {
                                if (result.after.area + rm.added_area >
                                        area_limit ||
                                    isFailed(ConeOpClass::LogicRestructure,
                                             rm.action_key) ||
                                    wouldCreateUpstreamDrv(
                                        rm.upstream_cap_deltas)) {
                                    continue;
                                }
                                const int b_delta =
                                    rm.plan.kind == setup_ops::RestructureKind::
                                                        InvPairBypass
                                        ? -2
                                    : rm.plan.kind == setup_ops::RestructureKind::
                                                          GateInvFusion
                                        ? -1
                                        : 0;
                                double clamped = 0.0, w_roi = 0.0;
                                if (!makeScore(ConeOpClass::LogicRestructure,
                                               rm.active_slack_gain,
                                               rm.added_area, rm.added_leakage,
                                               b_delta, clamped, w_roi)) {
                                    continue;
                                }
                                UnifiedMoveProposal prop;
                                prop.op_class = ConeOpClass::LogicRestructure;
                                prop.driver_net = dnode.net;
                                prop.drvr_v = dnode.drvr_v;
                                prop.cone_idx = dnode.cone_idx;
                                prop.topo_level = dnode.topo_level;
                                prop.orig_slack = dnode.orig_slack;
                                prop.slack_bucket =
                                    slackBucketOf(dnode.orig_slack);
                                prop.clamped_gain = clamped;
                                prop.raw_gain = rm.active_slack_gain;
                                prop.weighted_roi = w_roi;
                                prop.added_area = rm.added_area;
                                prop.added_leakage = rm.added_leakage;
                                prop.zero_displacement = rm.zero_displacement;
                                prop.rewires_pins_or_topo = true;
                                prop.net_buffer_delta = b_delta;
                                prop.action_key = std::move(rm.action_key);
                                prop.restructure_plan = std::move(rm.plan);
                                prop.extra_locked_insts =
                                    std::move(rm.locked_insts);
                                prop.extra_locked_nets =
                                    std::move(rm.locked_nets);
                                prop.upstream_cap_deltas =
                                    std::move(rm.upstream_cap_deltas);
                                considerStrictRoi(std::move(prop));
                            }
                        }

                        // (2) Unbuffer & SuperNet TreeRebuffer (buffer removal):
                        if (!cfg.zero_displacement_only &&
                            options.common.actions.buffer) {
                            const bool is_post_gr_op2 =
                                (cfg.phase == ConePhaseKind::WnsFocusPass ||
                                 cfg.phase ==
                                     ConePhaseKind::PostLegalizePolish);
                            const float eff_ub_wns_floor =
                                is_post_gr_op2
                                    ? std::max(cfg.wns_guard_floor,
                                               raw_wns - options.common
                                                             .tolerances
                                                             .wns_absolute)
                                    : cfg.wns_guard_floor;
                            if ((fmask & opBit(ConeOpClass::Unbuffer)) == 0u) {
                                auto unbuf_moves = setup_ops::probeUnbufferMoves(
                                    analysis, cells, sta, state, net_to_state,
                                    active_load_fn, options.common,
                                    eff_ub_wns_floor, is_post_gr_op2);
                                for (auto& um : unbuf_moves) {
                                    if (result.after.area + um.added_area >
                                            area_limit ||
                                        (is_post_gr_op2 && um.added_area > 0.0 &&
                                         !allow_area_expansion) ||
                                        isFailed(ConeOpClass::Unbuffer,
                                                 um.action_key) ||
                                        wouldCreateUpstreamDrv(
                                            um.upstream_cap_deltas)) {
                                        continue;
                                    }
                                    double clamped = 0.0, w_roi = 0.0;
                                    if (!makeScore(ConeOpClass::Unbuffer,
                                                   um.active_slack_gain,
                                                   um.added_area,
                                                   um.added_leakage, -1,
                                                   clamped, w_roi)) {
                                        continue;
                                    }
                                    UnifiedMoveProposal prop;
                                    prop.op_class = ConeOpClass::Unbuffer;
                                    prop.driver_net = dnode.net;
                                    prop.drvr_v = dnode.drvr_v;
                                    prop.cone_idx = dnode.cone_idx;
                                    prop.topo_level = dnode.topo_level;
                                    prop.orig_slack = dnode.orig_slack;
                                    prop.slack_bucket =
                                        slackBucketOf(dnode.orig_slack);
                                    prop.clamped_gain = clamped;
                                    prop.raw_gain = um.active_slack_gain;
                                    prop.weighted_roi = w_roi;
                                    prop.added_area = um.added_area;
                                    prop.added_leakage = um.added_leakage;
                                    prop.zero_displacement =
                                        !um.plan.upstream_driver_replacement
                                             .has_value();
                                    prop.rewires_pins_or_topo = true;
                                    prop.net_buffer_delta = -1;
                                    prop.action_key = std::move(um.action_key);
                                    prop.unbuffer_plan = std::move(um.plan);
                                    prop.extra_locked_insts =
                                        std::move(um.touched_insts);
                                    prop.extra_locked_nets =
                                        std::move(um.touched_nets);
                                    prop.upstream_cap_deltas =
                                        std::move(um.upstream_cap_deltas);
                                    considerStrictRoi(std::move(prop));
                                    if (is_post_gr_op2) {
                                        break;
                                    }
                                }
                            }

                            if ((fmask & opBit(ConeOpClass::TreeRebuffer)) ==
                                0u) {
                                auto tr_moves = setup_ops::probeTreeRebufferMoves(
                                    analysis, cells, sta, state, net_to_state,
                                    driven_by_inst, active_load_fn,
                                    options.common, cfg.wns_guard_floor,
                                    /*star_flatten_only=*/
                                    (cfg.max_buffer_probes == 0u),
                                    cfg.zero_displacement_only, is_post_gr_op2);
                                for (auto& tm : tr_moves) {
                                    if ((tm.net_buffer_delta > 0 &&
                                         static_cast<unsigned>(
                                             tm.net_buffer_delta) > rem_bufs) ||
                                        result.after.area + tm.added_area >
                                            area_limit ||
                                        (tm.added_area > 0.0 &&
                                         !allow_area_expansion) ||
                                        isFailed(ConeOpClass::TreeRebuffer,
                                                 tm.action_key) ||
                                        wouldCreateUpstreamDrv(
                                            tm.upstream_cap_deltas)) {
                                        continue;
                                    }
                                    double clamped = 0.0, w_roi = 0.0;
                                    if (!makeScore(ConeOpClass::TreeRebuffer,
                                                   tm.active_slack_gain,
                                                   tm.added_area,
                                                   tm.added_leakage,
                                                   tm.net_buffer_delta, clamped,
                                                   w_roi)) {
                                        continue;
                                    }
                                    const bool tr_zdisp =
                                        tm.new_buffer_count == 0 &&
                                        (!tm.plan.new_tree.driver_replacement
                                              .has_value() ||
                                         (tm.plan.new_tree.driver_replacement
                                                  ->master->getWidth() ==
                                              tm.plan.new_tree
                                                  .driver_replacement->instance
                                                  ->getMaster()
                                                  ->getWidth() &&
                                          tm.added_area <= 0.0));
                                    UnifiedMoveProposal prop;
                                    prop.op_class = ConeOpClass::TreeRebuffer;
                                    prop.driver_net = dnode.net;
                                    prop.drvr_v = dnode.drvr_v;
                                    prop.cone_idx = dnode.cone_idx;
                                    prop.topo_level = dnode.topo_level;
                                    prop.orig_slack = dnode.orig_slack;
                                    prop.slack_bucket =
                                        slackBucketOf(dnode.orig_slack);
                                    prop.clamped_gain = clamped;
                                    prop.raw_gain = tm.active_slack_gain;
                                    prop.weighted_roi = w_roi;
                                    prop.added_area = tm.added_area;
                                    prop.added_leakage = tm.added_leakage;
                                    prop.zero_displacement = tr_zdisp;
                                    prop.rewires_pins_or_topo = true;
                                    prop.buffer_count =
                                        tm.net_buffer_delta > 0
                                            ? static_cast<unsigned>(
                                                  tm.net_buffer_delta)
                                            : 0u;
                                    prop.net_buffer_delta = tm.net_buffer_delta;
                                    prop.action_key = std::move(tm.action_key);
                                    prop.tree_rebuffer_plan =
                                        std::move(tm.plan);
                                    prop.extra_locked_insts =
                                        std::move(tm.locked_insts);
                                    prop.extra_locked_nets =
                                        std::move(tm.locked_nets);
                                    prop.upstream_cap_deltas =
                                        std::move(tm.upstream_cap_deltas);
                                    considerStrictRoi(std::move(prop));
                                }
                            }
                        }

                        // (3) Coupled 2-stage CompoundPair & N-stage ChainResize:
                        if (options.common.actions.resize &&
                            (cfg.zero_displacement_only ||
                             allow_area_expansion)) {
                            const bool req_drv =
                                options.common.tolerances.check_drv ||
                                !state.violating();
                            if ((fmask & opBit(ConeOpClass::CompoundPair)) ==
                                0u) {
                                auto pair_moves =
                                    setup_ops::probeCompoundPairMoves(
                                        analysis, cells, sta, state,
                                        net_to_state, driven_by_inst,
                                        options.common,
                                        cfg.zero_displacement_only, req_drv);
                                for (auto& cpm : pair_moves) {
                                    if (result.after.area + cpm.added_area >
                                            area_limit ||
                                        isFailed(ConeOpClass::CompoundPair,
                                                 cpm.action_key) ||
                                        wouldCreateUpstreamDrv(
                                            cpm.upstream_cap_deltas)) {
                                        continue;
                                    }
                                    double clamped = 0.0, w_roi = 0.0;
                                    if (!makeScore(ConeOpClass::CompoundPair,
                                                   cpm.active_slack_gain,
                                                   cpm.added_area,
                                                   cpm.added_leakage, 0,
                                                   clamped, w_roi)) {
                                        continue;
                                    }
                                    UnifiedMoveProposal prop;
                                    prop.op_class = ConeOpClass::CompoundPair;
                                    prop.driver_net = dnode.net;
                                    prop.drvr_v = dnode.drvr_v;
                                    prop.cone_idx = dnode.cone_idx;
                                    prop.topo_level = dnode.topo_level;
                                    prop.orig_slack = dnode.orig_slack;
                                    prop.slack_bucket =
                                        slackBucketOf(dnode.orig_slack);
                                    prop.clamped_gain = clamped;
                                    prop.raw_gain = cpm.active_slack_gain;
                                    prop.weighted_roi = w_roi;
                                    prop.added_area = cpm.added_area;
                                    prop.added_leakage = cpm.added_leakage;
                                    prop.zero_displacement =
                                        cpm.zero_displacement;
                                    prop.action_key = std::move(cpm.action_key);
                                    prop.compound_pair_plan = cpm.plan;
                                    prop.extra_locked_insts = {
                                        cpm.plan.prev_inst, cpm.plan.cur_inst};
                                    prop.upstream_cap_deltas =
                                        std::move(cpm.upstream_cap_deltas);
                                    considerStrictRoi(std::move(prop));
                                }
                            }

                            if ((fmask & opBit(ConeOpClass::ChainResize)) == 0u) {
                                auto chain_moves =
                                    setup_ops::probeChainResizeMoves(
                                        analysis, cells, sta, state,
                                        net_to_state, driven_by_inst,
                                        active_load_fn, options.common,
                                        cfg.zero_displacement_only,
                                        cfg.wns_guard_floor);
                                for (auto& chm : chain_moves) {
                                    if (result.after.area + chm.added_area >
                                            area_limit ||
                                        isFailed(ConeOpClass::ChainResize,
                                                 chm.action_key) ||
                                        wouldCreateUpstreamDrv(
                                            chm.upstream_cap_deltas)) {
                                        continue;
                                    }
                                    double clamped = 0.0, w_roi = 0.0;
                                    if (!makeScore(ConeOpClass::ChainResize,
                                                   chm.active_slack_gain,
                                                   chm.added_area,
                                                   chm.added_leakage, 0,
                                                   clamped, w_roi)) {
                                        continue;
                                    }
                                    UnifiedMoveProposal prop;
                                    prop.op_class = ConeOpClass::ChainResize;
                                    prop.driver_net = dnode.net;
                                    prop.drvr_v = dnode.drvr_v;
                                    prop.cone_idx = dnode.cone_idx;
                                    prop.topo_level = dnode.topo_level;
                                    prop.orig_slack = dnode.orig_slack;
                                    prop.slack_bucket =
                                        slackBucketOf(dnode.orig_slack);
                                    prop.clamped_gain = clamped;
                                    prop.raw_gain = chm.active_slack_gain;
                                    prop.weighted_roi = w_roi;
                                    prop.added_area = chm.added_area;
                                    prop.added_leakage = chm.added_leakage;
                                    prop.zero_displacement =
                                        chm.zero_displacement;
                                    prop.action_key = std::move(chm.action_key);
                                    prop.chain_resize_plan =
                                        std::move(chm.plan);
                                    prop.extra_locked_insts =
                                        std::move(chm.locked_insts);
                                    prop.upstream_cap_deltas =
                                        std::move(chm.upstream_cap_deltas);
                                    considerStrictRoi(std::move(prop));
                                }
                            }
                        }

                        // (4) Exact-Arc Van Ginneken DP Rebuffer / JointDapBuffer /
                        //     SplitLoad / InverterPair / CloneGate:
                        if (can_buffer_globally &&
                            buffer_nets_probed < cfg.max_buffer_probes) {
                            ++buffer_nets_probed;
                            const float crit_ceil = std::min(
                                cfg.effective_target,
                                s0 + std::max(0.35f * d_std,
                                              0.5f * cfg.band_width));

                            bool found_vg_on_net = false;
                            if (resizer && rem_bufs >= 1 &&
                                allow_area_expansion &&
                                (fmask & (opBit(ConeOpClass::GrBuffer) |
                                          opBit(ConeOpClass::JointDapBuffer))) !=
                                    (opBit(ConeOpClass::GrBuffer) |
                                     opBit(ConeOpClass::JointDapBuffer))) {
                                const bool compare_vg = options.wns_vg_hold_roi &&
                                    cfg.phase == ConePhaseKind::WnsFocusPass &&
                                    local_eval.canUseLocalSteinerRc();
                                auto vg_moves = setup_ops::probeVgRebufferMoves(
                                    analysis, cells, sta, resizer, state, net_to_state,
                                    driven_by_inst, active_load_fn, options.common,
                                    cfg.wns_guard_floor, std::min(rem_bufs, 10u),
                                    abacus_ptr, compare_vg);
                                if (compare_vg && vg_moves.size() == 2)
                                    ++vg_pairs_generated;
                                for (auto& vm : vg_moves) {
                                    const ConeOpClass vg_cls =
                                        vm.has_driver_resize
                                            ? ConeOpClass::JointDapBuffer
                                            : ConeOpClass::GrBuffer;
                                    if (vm.buffer_count == 0 ||
                                        vm.buffer_count > rem_bufs ||
                                        result.after.area + vm.added_area >
                                            area_limit ||
                                        isFailed(vg_cls, vm.action_key) ||
                                        wouldCreateUpstreamDrv(
                                            vm.upstream_cap_deltas)) {
                                        continue;
                                    }
                                    double clamped = 0.0, w_roi = 0.0;
                                    if (!makeScore(vg_cls, vm.active_slack_gain,
                                                   vm.added_area,
                                                   vm.added_leakage, 0,
                                                   clamped, w_roi)) {
                                        continue;
                                    }
                                    UnifiedMoveProposal prop;
                                    prop.op_class = vg_cls;
                                    prop.driver_net = dnode.net;
                                    prop.drvr_v = dnode.drvr_v;
                                    prop.cone_idx = dnode.cone_idx;
                                    prop.topo_level = dnode.topo_level;
                                    prop.orig_slack = dnode.orig_slack;
                                    prop.slack_bucket =
                                        slackBucketOf(dnode.orig_slack);
                                    prop.clamped_gain = clamped;
                                    prop.raw_gain = vm.active_slack_gain;
                                    prop.weighted_roi = w_roi;
                                    prop.added_area = vm.added_area;
                                    prop.added_leakage = vm.added_leakage;
                                    prop.zero_displacement = false;
                                    prop.rewires_pins_or_topo = true;
                                    prop.action_key = std::move(vm.action_key);
                                    prop.buffer_plan = std::move(vm.plan);
                                    prop.buffer_count = vm.buffer_count;
                                    prop.net_buffer_delta =
                                        static_cast<int>(vm.buffer_count);
                                    prop.upstream_cap_deltas =
                                        std::move(vm.upstream_cap_deltas);
                                    prop.vg_candidate = compare_vg;
                                    prop.cone_weight = h_boost;
                                    if (&vm != &vg_moves.front()) {
                                        vg_backups.emplace(state.net, std::move(prop));
                                        continue;
                                    }
                                    considerStrictRoi(std::move(prop));
                                    found_vg_on_net = true;
                                }
                            }

                            // Fallback to legacy probeDriverBuffers / SplitLoad
                            // ONLY when OpenROAD resizer is unavailable (unit tests).
                            // When resizer is live, Exact-Arc Van Ginneken DP is
                            // the sole GrBuffer engine so legacy approximations
                            // never outscore or lock out vgrebuf!
                            if (!resizer &&
                                (fmask & (opBit(ConeOpClass::GrBuffer) |
                                          opBit(ConeOpClass::JointDapBuffer))) !=
                                    (opBit(ConeOpClass::GrBuffer) |
                                     opBit(ConeOpClass::JointDapBuffer))) {
                                auto buf_moves = path_policy.probeDriverBuffers(
                                    analysis, sta, state, driven_by_inst,
                                    net_to_state, resizer, active_load_fn,
                                    crit_ceil,
                                    /*allow_joint_dap=*/
                                    options.common.actions.resize);
                                for (auto& bm : buf_moves) {
                                    if (bm.buffer_count == 0 ||
                                        bm.buffer_count > rem_bufs ||
                                        result.after.area + bm.added_area >
                                            area_limit) {
                                        continue;
                                    }
                                    const double orig_elec = std::max(
                                        {0.0, double(state.slew_ratio) - 1.0,
                                         double(state.cap_ratio) - 1.0});
                                    const double max_elec_excess =
                                        options.common.tolerances.check_drv
                                            ? std::max(1e-4, orig_elec)
                                            : std::max(0.08, orig_elec + 0.02);
                                    if (bm.elec_excess > max_elec_excess) {
                                        continue;
                                    }
                                    if (std::isfinite(cfg.wns_guard_floor) &&
                                        bm.real_after_min_slack <
                                            double(cfg.wns_guard_floor)) {
                                        continue;
                                    }
                                    const ConeOpClass cls =
                                        bm.has_driver_resize
                                            ? ConeOpClass::JointDapBuffer
                                            : ConeOpClass::GrBuffer;
                                    if (isFailed(cls, bm.action_key) ||
                                        wouldCreateUpstreamDrv(
                                            bm.upstream_cap_deltas)) {
                                        continue;
                                    }
                                    double clamped = 0.0, w_roi = 0.0;
                                    if (!makeScore(
                                            cls, bm.active_slack_gain,
                                            bm.added_area, bm.added_leakage,
                                            static_cast<int>(bm.buffer_count),
                                            clamped, w_roi)) {
                                        continue;
                                    }
                                    UnifiedMoveProposal prop;
                                    prop.op_class = cls;
                                    prop.driver_net = dnode.net;
                                    prop.drvr_v = dnode.drvr_v;
                                    prop.cone_idx = dnode.cone_idx;
                                    prop.topo_level = dnode.topo_level;
                                    prop.orig_slack = dnode.orig_slack;
                                    prop.slack_bucket =
                                        slackBucketOf(dnode.orig_slack);
                                    prop.clamped_gain = clamped;
                                    prop.raw_gain = bm.active_slack_gain;
                                    prop.weighted_roi = w_roi;
                                    prop.added_area = bm.added_area;
                                    prop.added_leakage = bm.added_leakage;
                                    prop.zero_displacement = false;
                                    prop.rewires_pins_or_topo = true;
                                    prop.action_key = std::move(bm.action_key);
                                    prop.buffer_plan = std::move(bm.plan);
                                    prop.buffer_count = bm.buffer_count;
                                    prop.net_buffer_delta =
                                        static_cast<int>(bm.buffer_count);
                                    prop.upstream_cap_deltas =
                                        std::move(bm.upstream_cap_deltas);
                                    considerStrictRoi(std::move(prop));
                                }
                            }

                            // Zero-extra-stage SplitLoad: runs on BTerm nets
                            // and as a surgical fallback whenever VgRebuffer
                            // produced no feasible move on this net.
                            if ((!resizer || !state.net->getBTerms().empty() ||
                                 !found_vg_on_net) &&
                                rem_bufs >= 1 && allow_area_expansion &&
                                (fmask & opBit(ConeOpClass::GrBuffer)) == 0u) {
                                auto split_moves = setup_ops::probeSplitLoadMoves(
                                    analysis, sta, state, active_load_fn,
                                    options.common, cfg.wns_guard_floor,
                                    abacus_ptr);
                                for (auto& sl : split_moves) {
                                    if (result.after.area + sl.added_area >
                                            area_limit ||
                                        isFailed(ConeOpClass::GrBuffer,
                                                 sl.action_key)) {
                                        continue;
                                    }
                                    double clamped = 0.0, w_roi = 0.0;
                                    if (!makeScore(ConeOpClass::GrBuffer,
                                                   sl.active_slack_gain,
                                                   sl.added_area,
                                                   sl.added_leakage, 1, clamped,
                                                   w_roi)) {
                                        continue;
                                    }
                                    UnifiedMoveProposal prop;
                                    prop.op_class = ConeOpClass::GrBuffer;
                                    prop.driver_net = dnode.net;
                                    prop.drvr_v = dnode.drvr_v;
                                    prop.cone_idx = dnode.cone_idx;
                                    prop.topo_level = dnode.topo_level;
                                    prop.orig_slack = dnode.orig_slack;
                                    prop.slack_bucket =
                                        slackBucketOf(dnode.orig_slack);
                                    prop.clamped_gain = clamped;
                                    prop.raw_gain = sl.active_slack_gain;
                                    prop.weighted_roi = w_roi;
                                    prop.added_area = sl.added_area;
                                    prop.added_leakage = sl.added_leakage;
                                    prop.zero_displacement = false;
                                    prop.rewires_pins_or_topo = true;
                                    prop.action_key = std::move(sl.action_key);
                                    prop.buffer_plan = std::move(sl.plan);
                                    prop.buffer_count = 1u;
                                    prop.net_buffer_delta = 1;
                                    considerStrictRoi(std::move(prop));
                                }
                            }

                            if (rem_bufs >= 2 &&
                                (fmask & opBit(ConeOpClass::InverterPair)) ==
                                    0u) {
                                auto inv_moves =
                                    setup_ops::probeInverterPairMoves(
                                        analysis, sta, state, driven_by_inst,
                                        active_load_fn, options.common,
                                        cfg.wns_guard_floor);
                                for (auto& im : inv_moves) {
                                    if (result.after.area + im.added_area >
                                            area_limit ||
                                        isFailed(ConeOpClass::InverterPair,
                                                 im.action_key)) {
                                        continue;
                                    }
                                    double clamped = 0.0, w_roi = 0.0;
                                    if (!makeScore(ConeOpClass::InverterPair,
                                                   im.active_slack_gain,
                                                   im.added_area,
                                                   im.added_leakage, 2, clamped,
                                                   w_roi)) {
                                        continue;
                                    }
                                    UnifiedMoveProposal prop;
                                    prop.op_class = ConeOpClass::InverterPair;
                                    prop.driver_net = dnode.net;
                                    prop.drvr_v = dnode.drvr_v;
                                    prop.cone_idx = dnode.cone_idx;
                                    prop.topo_level = dnode.topo_level;
                                    prop.orig_slack = dnode.orig_slack;
                                    prop.slack_bucket =
                                        slackBucketOf(dnode.orig_slack);
                                    prop.clamped_gain = clamped;
                                    prop.raw_gain = im.active_slack_gain;
                                    prop.weighted_roi = w_roi;
                                    prop.added_area = im.added_area;
                                    prop.added_leakage = im.added_leakage;
                                    prop.zero_displacement = false;
                                    prop.rewires_pins_or_topo = true;
                                    prop.action_key = std::move(im.action_key);
                                    prop.buffer_plan = std::move(im.plan);
                                    prop.buffer_count = 2u;
                                    prop.net_buffer_delta = 2;
                                    considerStrictRoi(std::move(prop));
                                }
                            }

                            // In Pass-1 WideBand/TnsBand (before authoritative
                            // mid-flow GR and before Pass-1 sizing has settled),
                            // restrict CloneGate strictly to high-fanout (>=7)
                            // nets so multi-input clones never add pre-GR pin
                            // congestion; in Pass-2 (WnsFocusPass / Polish),
                            // unleash full fo=2..6 post-GR C-dominated cloning!
                            const bool is_post_gr_focus =
                                cfg.phase == ConePhaseKind::WnsFocusPass ||
                                cfg.phase ==
                                    ConePhaseKind::PostLegalizePolish;
                            const bool allow_clone_here =
                                state.loads.size() >= 7 || is_post_gr_focus;
                            if (allow_clone_here && rem_bufs >= 1 &&
                                allow_area_expansion &&
                                (fmask & opBit(ConeOpClass::CloneGate)) == 0u) {
                                auto clone_moves = setup_ops::probeCloneGateMoves(
                                    analysis, cells, sta, state, net_to_state,
                                    driven_by_inst, active_load_fn,
                                    options.common, cfg.wns_guard_floor,
                                    abacus_ptr, is_post_gr_focus);
                                for (auto& cmv : clone_moves) {
                                    if (result.after.area + cmv.added_area >
                                            area_limit ||
                                        isFailed(ConeOpClass::CloneGate,
                                                 cmv.action_key) ||
                                        wouldCreateUpstreamDrv(
                                            cmv.upstream_cap_deltas)) {
                                        continue;
                                    }
                                    double clamped = 0.0, w_roi = 0.0;
                                    if (!makeScore(ConeOpClass::CloneGate,
                                                   cmv.active_slack_gain,
                                                   cmv.added_area,
                                                   cmv.added_leakage, 1,
                                                   clamped, w_roi)) {
                                        continue;
                                    }
                                    UnifiedMoveProposal prop;
                                    prop.op_class = ConeOpClass::CloneGate;
                                    prop.driver_net = dnode.net;
                                    prop.drvr_v = dnode.drvr_v;
                                    prop.cone_idx = dnode.cone_idx;
                                    prop.topo_level = dnode.topo_level;
                                    prop.orig_slack = dnode.orig_slack;
                                    prop.slack_bucket =
                                        slackBucketOf(dnode.orig_slack);
                                    prop.clamped_gain = clamped;
                                    prop.raw_gain = cmv.active_slack_gain;
                                    prop.weighted_roi = w_roi;
                                    prop.added_area = cmv.added_area;
                                    prop.added_leakage = cmv.added_leakage;
                                    prop.zero_displacement = false;
                                    prop.rewires_pins_or_topo = true;
                                    prop.buffer_count = 1u;
                                    prop.net_buffer_delta = 1;
                                    prop.action_key = std::move(cmv.action_key);
                                    prop.clone_plan = std::move(cmv.plan);
                                    prop.extra_locked_insts.push_back(
                                        prop.clone_plan->orig_inst);
                                    for (auto* ld :
                                         prop.clone_plan->moved_loads) {
                                        if (ld) {
                                            prop.extra_locked_insts.push_back(
                                                ld->getInst());
                                        }
                                    }
                                    prop.extra_locked_nets.push_back(dnode.net);
                                    prop.upstream_cap_deltas =
                                        std::move(cmv.upstream_cap_deltas);
                                    considerStrictRoi(std::move(prop));
                                }
                            }
                        }

                        // (5) Timing-driven critical combinational GateMove:
                        if (cfg.allow_gate_move &&
                            !cfg.zero_displacement_only &&
                            runtime.place_new_instance &&
                            (fmask & opBit(ConeOpClass::GateMove)) == 0u) {
                            auto gm_moves = setup_ops::probeGateMoveMoves(
                                analysis, sta, state, net_to_state,
                                driven_by_inst, active_load_fn,
                                cfg.wns_guard_floor);
                            for (auto& gm : gm_moves) {
                                if (isFailed(ConeOpClass::GateMove,
                                             gm.action_key)) {
                                    continue;
                                }
                                double clamped = 0.0, w_roi = 0.0;
                                if (!makeScore(ConeOpClass::GateMove,
                                               gm.active_slack_gain, 0.0, 0.0,
                                               0, clamped, w_roi)) {
                                    continue;
                                }
                                UnifiedMoveProposal prop;
                                prop.op_class = ConeOpClass::GateMove;
                                prop.driver_net = dnode.net;
                                prop.drvr_v = dnode.drvr_v;
                                prop.cone_idx = dnode.cone_idx;
                                prop.topo_level = dnode.topo_level;
                                prop.orig_slack = dnode.orig_slack;
                                prop.slack_bucket =
                                    slackBucketOf(dnode.orig_slack);
                                prop.clamped_gain = clamped;
                                prop.raw_gain = gm.active_slack_gain;
                                prop.weighted_roi = w_roi;
                                prop.zero_displacement = false;
                                prop.rewires_pins_or_topo = true;
                                prop.action_key = std::move(gm.action_key);
                                prop.gate_move_plan = gm.plan;
                                prop.extra_locked_insts =
                                    std::move(gm.locked_insts);
                                prop.extra_locked_nets =
                                    std::move(gm.locked_nets);
                                considerStrictRoi(std::move(prop));
                            }
                        }
                    }

                    if (multi_cand_topo) {
                        // Sort distinct op-class candidates by ROI, notify
                        // probe_graph ONCE with the top candidate's gain so
                        // correlated upstream/downstream nets stay properly
                        // attenuated (avoiding floor collisions), and emit
                        // Top-2 distinct op-classes only for critical bucket 0/1!
                        std::stable_sort(
                            topo_cands.begin(), topo_cands.end(),
                            [](const UnifiedMoveProposal& a,
                               const UnifiedMoveProposal& b) {
                                if (a.weighted_roi != b.weighted_roi) {
                                    return a.weighted_roi > b.weighted_roi;
                                }
                                return a.clamped_gain > b.clamped_gain;
                            });
                        const size_t max_emit =
                            (slackBucketOf(dnode.orig_slack) <= 1) ? 2u : 1u;
                        size_t pushed = 0;
                        for (auto& tc : topo_cands) {
                            if (tc.weighted_roi < cfg.roi_cutoff) {
                                continue;
                            }
                            if (pushed == 0u) {
                                probe_graph.notifyDeltaSlack(
                                    dnode.cone_idx, float(tc.clamped_gain));
                            }
                            recordSecond(tc);
                            proposals.push_back(std::move(tc));
                            if (++pushed >= max_emit) {
                                break;
                            }
                        }
                    } else if (best_move &&
                               best_move->weighted_roi >= cfg.roi_cutoff) {
                        // Keep full probe_graph propagation in WideBand/TnsBand
                        // so correlated batches stay collision-free; only
                        // WnsFocusPass bucket-0 skips pre-probe suppression.
                        probe_graph.notifyDeltaSlack(
                            dnode.cone_idx, float(best_move->clamped_gain));
                        const bool best_was_resize =
                            (best_move->op_class == ConeOpClass::DriverResize);
                        recordSecond(*best_move);
                        proposals.push_back(std::move(*best_move));
                        if (keep_backup_resize && !best_was_resize &&
                            best_drive_resize &&
                            best_drive_resize->weighted_roi >= cfg.roi_cutoff) {
                            recordSecond(*best_drive_resize);
                            proposals.push_back(std::move(*best_drive_resize));
                        }
                    }
                }
            }

            if (proposals.empty()) {
                if (trace_cone_opt) {
                    spdlog::info(
                        "  [TRACE WAVE] ph={} row={} cone_drv={} EMPTY proposals (WNS={:.4f}ns TNS={:.2f}ns)",
                        int(cfg.phase), int(cfg.row), cone.active_drivers.size(),
                        double(raw_wns) * 1e9,
                        double(result.after.setup_tns) * 1e9);
                }
                return false;
            }
            if (trace_cone_opt) {
                std::array<unsigned, static_cast<size_t>(ConeOpClass::kCount)> cnt{};
                for (const auto& p : proposals) {
                    ++cnt[static_cast<size_t>(p.op_class)];
                }
                spdlog::info(
                    "  [TRACE WAVE] ph={} row={} cone_drv={} props={} "
                    "[vt={} ps={} ff={} ld={} ub={} tr={} rs={} rsz={} cp={} ch={} bf={} dap={} iv2={} cl={} gm={}]",
                    int(cfg.phase), int(cfg.row), cone.active_drivers.size(),
                    proposals.size(), cnt[0], cnt[1], cnt[2], cnt[3], cnt[4],
                    cnt[5], cnt[6], cnt[7], cnt[8], cnt[9], cnt[10], cnt[11],
                    cnt[12], cnt[13], cnt[14]);
            }

            // Proposal ordering:
            //   slack_ordering=false: (slackBucket asc, WeightedROI desc)
            //   slack_ordering=true : (origSlack asc, slackBucket asc, WeightedROI desc)
            const auto ranksBefore = [&](const UnifiedMoveProposal& a,
                    const UnifiedMoveProposal& b) {
                    if (cfg.slack_ordering &&
                        std::abs(a.orig_slack - b.orig_slack) > noise) {
                        return a.orig_slack < b.orig_slack;
                    }
                    if (a.slack_bucket != b.slack_bucket) {
                        return a.slack_bucket < b.slack_bucket;
                    }
                    if (std::abs(a.weighted_roi - b.weighted_roi) > 1e-18) {
                        return a.weighted_roi > b.weighted_roi;
                    }
                    if (a.clamped_gain != b.clamped_gain) {
                        return a.clamped_gain > b.clamped_gain;
                    }
                    return a.action_key < b.action_key;
                };
            std::stable_sort(proposals.begin(), proposals.end(), ranksBefore);

            // Fast <1.5ms 2-hop live OpenSTA sandbox pre-verification for
            // additive TopoBreakthrough proposals (GrBuffer / JointDapBuffer /
            // InverterPair / CloneGate): eliminates false-positive estimates
            // BEFORE batching so 12..20 cone-disjoint moves commit cleanly per
            // wave without burning phase_trial budget on whole-batch rollbacks!
            if (cfg.row == ConeWaveKind::TopoBreakthrough &&
                local_eval.canUseLocalSteinerRc()) {
                ScopedTimer sb_timer{result.probe_ms};
                ScopedTimer sb_only_timer{sandbox_probe_ms};
                auto* network = sta->getDbNetwork();
                const size_t sb_limit = std::min<size_t>(
                    proposals.size(),
                    std::max<size_t>(16u, size_t(cfg.batch_limit) * 2u));

                // Append backups only for primaries already admitted to the original
                // prefix. Keep the primary's polish budget and identical boundary.
                std::vector<size_t> slots(proposals.size(), sb_limit);
                std::vector<bool> paired(sb_limit, false);
                for (size_t i = 0; i < sb_limit; ++i) {
                    slots[i] = i;
                    if (class_top2 && !(proposals[i].vg_candidate && vg_backups.contains(proposals[i].driver_net)) &&
                        (proposals[i].buffer_plan || proposals[i].clone_plan)) {
                        auto it = class_backups.find(classKey(proposals[i]));
                        if (it != class_backups.end()) {
                            proposals.push_back(std::move(it->second));
                            slots.push_back(i);
                            class_backups.erase(it);
                        }
                    }
                    if (proposals[i].vg_candidate) {
                        auto it = vg_backups.find(proposals[i].driver_net);
                        if (it != vg_backups.end()) {
                            class_backups.erase(classKey(proposals[i]));
                            paired[i] = true;
                            proposals.push_back(std::move(it->second));
                            slots.push_back(i);
                            vg_backups.erase(it);
                        }
                    }
                }

                struct SbSpec {
                    bool active = false;
                    odb::dbInst* root_drv_inst = nullptr;
                    std::vector<odb::dbNet*> orig_nets;
                    std::vector<odb::dbNet*> drv_watch_nets;
                    std::vector<odb::dbInst*> pre_focus_insts;
                    FrozenConeBoundary boundary;
                };
                std::vector<SbSpec> sb_specs(sb_limit);
                bool ensured_req_once = false;

                // Pre-snapshot invariant 2-hop cone boundary required times for
                // all candidate proposals BEFORE any TrialScope touches STA!
                for (size_t pi = 0; pi < sb_limit; ++pi) {
                    const auto& p = proposals[pi];
                    const bool is_additive_topo =
                        p.buffer_plan.has_value() || p.clone_plan.has_value();
                    if (!is_additive_topo || !p.driver_net) {
                        continue;
                    }
                    SbSpec spec;
                    std::vector<odb::dbNet*> fanin_nets;
                    std::vector<odb::dbITerm*> watched_iterms;
                    std::vector<odb::dbBTerm*> watched_bterms;
                    std::unordered_set<odb::dbNet*> seen_n;
                    std::unordered_set<odb::dbNet*> seen_watch_n;
                    std::unordered_set<odb::dbITerm*> seen_it;
                    auto addOrigNet = [&](odb::dbNet* n, bool is_fanin = false) {
                        if (n && !n->isSpecial() &&
                            !n->getSigType().isSupply() &&
                            seen_n.insert(n).second) {
                            spec.orig_nets.push_back(n);
                            if (is_fanin) {
                                fanin_nets.push_back(n);
                            }
                        }
                    };
                    auto addDrvWatchNet = [&](odb::dbNet* n) {
                        if (n && !n->isSpecial() &&
                            !n->getSigType().isSupply() &&
                            !seen_n.contains(n) &&
                            seen_watch_n.insert(n).second) {
                            spec.drv_watch_nets.push_back(n);
                        }
                    };
                    auto addWatchedITerm = [&](odb::dbITerm* it) {
                        if (it && !it->getSigType().isSupply() &&
                            seen_it.insert(it).second) {
                            watched_iterms.push_back(it);
                        }
                    };

                    addOrigNet(p.driver_net);
                    for (auto* bt : p.driver_net->getBTerms()) {
                        if (bt->getIoType() == odb::dbIoType::OUTPUT ||
                            bt->getIoType() == odb::dbIoType::INOUT) {
                            watched_bterms.push_back(bt);
                        }
                    }
                    odb::dbInst* root_drv_inst = nullptr;
                    unsigned sink_fanout_added = 0;
                    for (auto* it : p.driver_net->getITerms()) {
                        if (!it || it->getSigType().isSupply()) {
                            continue;
                        }
                        if (it->getIoType() == odb::dbIoType::OUTPUT) {
                            if (auto* d_inst = it->getInst()) {
                                root_drv_inst = d_inst;
                                for (auto* dit : d_inst->getITerms()) {
                                    if (dit->getIoType() ==
                                        odb::dbIoType::INPUT) {
                                        addOrigNet(dit->getNet(),
                                                   /*is_fanin=*/true);
                                    }
                                }
                            }
                            continue;
                        }
                        addWatchedITerm(it);
                        if (sink_fanout_added < 36u) {
                            if (auto* s_inst = it->getInst()) {
                                ++sink_fanout_added;
                                for (auto* sit : s_inst->getITerms()) {
                                    if (sit->getIoType() ==
                                        odb::dbIoType::OUTPUT) {
                                        addDrvWatchNet(sit->getNet());
                                    }
                                }
                            }
                        }
                    }
                    if (watched_iterms.empty() && watched_bterms.empty()) {
                        continue;
                    }
                    spec.root_drv_inst = root_drv_inst;
                    spec.boundary = local_eval.snapshotConeBoundary(
                        watched_iterms, watched_bterms, fanin_nets,
                        /*ensure_requireds=*/!ensured_req_once, root_drv_inst);
                    ensured_req_once = true;
                    if (!spec.boundary.pins.empty()) {
                        spec.active = true;
                        sb_specs[pi] = std::move(spec);
                    }
                }

                std::vector<UnifiedMoveProposal> verified_props;
                verified_props.reserve(proposals.size());
                bool any_sb_ran = false;

                for (size_t pi = 0; pi < proposals.size(); ++pi) {
                    auto& p = proposals[pi];
                    const size_t slot = slots[pi];
                    const bool backup = pi >= sb_limit && slot < sb_limit;
                    if (slot >= sb_limit || !sb_specs[slot].active) {
                        if (backup)
                            continue;
                        verified_props.push_back(std::move(p));
                        continue;
                    }
                    if (p.class_second) ++second_local;
                    else if (backup) ++vg_backups_tried;
                    const auto& spec = sb_specs[slot];
                    const bool price_hold = paired[slot] && p.vg_candidate;

                    const uint64_t sb_tag = ++sandbox_naming_seq;
                    LocalConeEvaluator::TrialScope sb(
                        local_eval, spec.orig_nets,
                        /*pause_gr_observers=*/true);
                    LocalConeMetrics base_m;
                    if (local_eval.hasGrRoutes()) {
                        local_eval.refreshLocalNets(
                            spec.orig_nets, /*topology_changed=*/false,
                            /*update_requireds=*/false,
                            /*run_find_all_arrivals=*/false);
                    }
                    base_m = sb.measureFrozen(spec.boundary,
                                              spec.drv_watch_nets, price_hold);
                    bool applied_sb = false;
                    std::vector<odb::dbInst*> sb_created_bufs;
                    odb::dbInst* sb_clone_inst = nullptr;
                    odb::dbMaster* pre_root_master =
                        spec.root_drv_inst ? spec.root_drv_inst->getMaster()
                                           : nullptr;
                    if (p.buffer_plan) {
                        odb::dbInst* dr_inst =
                            p.buffer_plan->driver_replacement
                                ? p.buffer_plan->driver_replacement->instance
                                : nullptr;
                        odb::dbMaster* dr_new_m =
                            p.buffer_plan->driver_replacement
                                ? p.buffer_plan->driver_replacement->master
                                : nullptr;
                        BufferInsertionOptions sb_naming;
                        sb_naming.buffer_name_prefix =
                            "sb_b_" + std::to_string(sb_tag);
                        sb_naming.net_name_prefix =
                            "sb_n_" + std::to_string(sb_tag);
                        if (dr_inst) {
                            sb.trackIncidentOriginalNets(dr_inst);
                        }
                        BufferTreeEdits edit_res;
                        try {
                            edit_res =
                                applyBufferTree(*p.buffer_plan, sb_naming);
                        } catch (...) {
                            edit_res.insertions.clear();
                        }
                        if (!edit_res.insertions.empty()) {
                            if (edit_res.driver_replaced && dr_inst &&
                                dr_new_m && inc_abacus.active()) {
                                inc_abacus.resizeCell(
                                    dr_inst,
                                    static_cast<int>(dr_new_m->getWidth()));
                            }
                            sb_created_bufs.reserve(edit_res.insertions.size());
                            for (const auto& ins : edit_res.insertions) {
                                // Only output_net is newly created; input_net
                                // is p.driver_net (an existing original net).
                                sb.trackCreatedNet(ins.output_net);
                                sb.trackCreatedInst(ins.buffer);
                                sb_created_bufs.push_back(ins.buffer);
                                if (ins.buffer && inc_abacus.active()) {
                                    int lx = 0, ly = 0;
                                    ins.buffer->getLocation(lx, ly);
                                    inc_abacus.insertCell(ins.buffer, lx, ly);
                                }
                            }
                            applied_sb = true;
                        }
                    } else if (p.clone_plan) {
                        if (p.clone_plan->orig_inst) {
                            sb.trackIncidentOriginalNets(
                                p.clone_plan->orig_inst);
                        }
                        auto* orig_old_m =
                            p.clone_plan->orig_inst
                                ? p.clone_plan->orig_inst->getMaster()
                                : nullptr;
                        const std::string cname =
                            "sb_cl_" + std::to_string(sb_tag);
                        const std::string nname =
                            "sb_cn_" + std::to_string(sb_tag);
                        if (odb::dbInst* c_inst = setup_ops::applyCloneGate(
                                sta, *p.clone_plan, cname, nname)) {
                            sb.trackCreatedInst(c_inst);
                            sb_clone_inst = c_inst;
                            for (auto* cp : c_inst->getITerms()) {
                                if (cp->getIoType() == odb::dbIoType::OUTPUT &&
                                    cp->getNet()) {
                                    sb.trackCreatedNet(cp->getNet());
                                }
                            }
                            if (inc_abacus.active()) {
                                if (p.clone_plan->orig_inst &&
                                    p.clone_plan->orig_master &&
                                    p.clone_plan->orig_master != orig_old_m) {
                                    inc_abacus.resizeCell(
                                        p.clone_plan->orig_inst,
                                        p.clone_plan->orig_master->getWidth());
                                }
                                int lx = 0, ly = 0;
                                c_inst->getLocation(lx, ly);
                                inc_abacus.insertCell(c_inst, lx, ly);
                            }
                            applied_sb = true;
                        }
                    }

                    if (!applied_sb) {
                        sb.rollback(/*update_requireds=*/false,
                                    /*run_find_all_arrivals=*/false,
                                    /*topology_changed=*/false);
                        any_sb_ran = true;
                        failed_by_net[p.driver_net->getId()].insert(
                            p.action_key);
                        continue;
                    }

                    sb.refreshLocal({}, /*update_requireds=*/false,
                                    /*run_find_all_arrivals=*/false);
                    const LocalConeMetrics pre_polish_m =
                        sb.measureFrozen(spec.boundary, spec.drv_watch_nets,
                                         price_hold);
                    const float pre_d_cone =
                        pre_polish_m.cone_worst_slack - base_m.cone_worst_slack;

                    // Sandbox-embedded zero-findRequireds() 1-hop co-polish:
                    // only spend polish budget on plausible topologies
                    // (pre_d_cone >= -0.75 * d_std), jointly refining newly
                    // inserted buffers/clones, the root driver, critical 1-hop
                    // fanin drivers, and weak 1-hop downstream gates!
                    std::unordered_map<odb::dbInst*, odb::dbMaster*>
                        post_apply_masters;
                    std::vector<odb::dbInst*> focus_insts;
                    focus_insts.reserve(8);
                    auto addFocus = [&](odb::dbInst* fi) {
                        if (fi && !post_apply_masters.contains(fi)) {
                            post_apply_masters.emplace(fi, fi->getMaster());
                            focus_insts.push_back(fi);
                        }
                    };
                    for (auto* cb : sb_created_bufs) {
                        addFocus(cb);
                    }
                    if (sb_clone_inst) {
                        addFocus(sb_clone_inst);
                    }
                    if (spec.root_drv_inst) {
                        addFocus(spec.root_drv_inst);
                    }
                    for (auto* pfi : spec.pre_focus_insts) {
                        addFocus(pfi);
                    }

                    std::vector<std::pair<odb::dbInst*, odb::dbMaster*>>
                        polished_swaps;
                    // Sandbox-embedded 1-hop co-polish: strictly gated to
                    // WnsFocusPass on non-regressing topologies (or DRV fixes),
                    // polishing ONLY boundary-complete newly created buffers,
                    // clones, and root_drv_inst so WideBandPass/TnsBandPass
                    // parallel waves stay completely undisturbed!
                    const bool want_sb_polish =
                        cfg.phase == ConePhaseKind::WnsFocusPass &&
                        options.common.actions.resize && !focus_insts.empty() &&
                        slot < 8u &&
                        (pre_d_cone >= -noise ||
                         pre_polish_m.totalLocalDrv() < base_m.totalLocalDrv());
                    if (want_sb_polish) {
                        LocalTuneOptions pt_opts;
                        pt_opts.max_rounds = 1;
                        pt_opts.max_insts = 4;
                        pt_opts.max_candidates_per_inst = 3;
                        pt_opts.allow_downsize = true;
                        pt_opts.allow_sequential =
                            options.common.allow_sequential_resize;
                        pt_opts.check_hold = options.common.tolerances.check_hold;
                        pt_opts.zero_displacement_only =
                            cfg.zero_displacement_only || !allow_area_expansion;
                        sb.polishFrozenCone(focus_insts, spec.boundary, pt_opts,
                                            &polished_swaps);
                    }

                    const LocalConeMetrics post_m =
                        polished_swaps.empty()
                            ? pre_polish_m
                            : sb.measureFrozen(spec.boundary,
                                               spec.drv_watch_nets, price_hold);

                    // Pack polished masters into the proposal BEFORE rollback
                    // destroys temporary sandbox instances!
                    double polish_area_delta = 0.0;
                    double polish_leak_delta = 0.0;
                    std::unordered_set<odb::dbInst*> created_set(
                        sb_created_bufs.begin(), sb_created_bufs.end());
                    if (sb_clone_inst) {
                        created_set.insert(sb_clone_inst);
                    }
                    std::vector<odb::dbMaster*> new_buf_node_masters;
                    if (p.buffer_plan &&
                        sb_created_bufs.size() == p.buffer_plan->nodes.size()) {
                        new_buf_node_masters.resize(sb_created_bufs.size(),
                                                    nullptr);
                        for (size_t bi = 0; bi < sb_created_bufs.size(); ++bi) {
                            auto* cb = sb_created_bufs[bi];
                            if (cb && cb->getMaster() &&
                                cb->getMaster() != post_apply_masters[cb]) {
                                new_buf_node_masters[bi] = cb->getMaster();
                                polish_area_delta +=
                                    detail::area(cb->getMaster()) -
                                    detail::area(post_apply_masters[cb]);
                                polish_leak_delta +=
                                    DesignAnalysis::cellLeakage(
                                        network->libertyCell(
                                            network->dbToSta(cb->getMaster()))) -
                                    DesignAnalysis::cellLeakage(
                                        network->libertyCell(network->dbToSta(
                                            post_apply_masters[cb])));
                            }
                        }
                    }
                    odb::dbMaster* polished_clone_m = nullptr;
                    odb::dbMaster* polished_orig_clone_m = nullptr;
                    if (p.clone_plan && sb_clone_inst) {
                        if (sb_clone_inst->getMaster() !=
                            post_apply_masters[sb_clone_inst]) {
                            polished_clone_m = sb_clone_inst->getMaster();
                            polish_area_delta +=
                                detail::area(polished_clone_m) -
                                detail::area(post_apply_masters[sb_clone_inst]);
                            polish_leak_delta +=
                                DesignAnalysis::cellLeakage(
                                    network->libertyCell(
                                        network->dbToSta(polished_clone_m))) -
                                DesignAnalysis::cellLeakage(
                                    network->libertyCell(network->dbToSta(
                                        post_apply_masters[sb_clone_inst])));
                        }
                        if (p.clone_plan->orig_inst &&
                            p.clone_plan->orig_inst->getMaster() !=
                                post_apply_masters[p.clone_plan->orig_inst]) {
                            polished_orig_clone_m =
                                p.clone_plan->orig_inst->getMaster();
                            polish_area_delta +=
                                detail::area(polished_orig_clone_m) -
                                detail::area(
                                    post_apply_masters[p.clone_plan->orig_inst]);
                            polish_leak_delta +=
                                DesignAnalysis::cellLeakage(
                                    network->libertyCell(network->dbToSta(
                                        polished_orig_clone_m))) -
                                DesignAnalysis::cellLeakage(
                                    network->libertyCell(network->dbToSta(
                                        post_apply_masters
                                            [p.clone_plan->orig_inst])));
                        }
                    }
                    odb::dbMaster* polished_root_drv_m = nullptr;
                    if (p.buffer_plan && spec.root_drv_inst &&
                        spec.root_drv_inst->getMaster() !=
                            post_apply_masters[spec.root_drv_inst]) {
                        polished_root_drv_m = spec.root_drv_inst->getMaster();
                        polish_area_delta +=
                            detail::area(polished_root_drv_m) -
                            detail::area(
                                post_apply_masters[spec.root_drv_inst]);
                        polish_leak_delta +=
                            DesignAnalysis::cellLeakage(network->libertyCell(
                                network->dbToSta(polished_root_drv_m))) -
                            DesignAnalysis::cellLeakage(network->libertyCell(
                                network->dbToSta(
                                    post_apply_masters[spec.root_drv_inst])));
                    }
                    std::vector<std::pair<odb::dbInst*, odb::dbMaster*>>
                        extra_polish;
                    for (const auto& [pi_inst, pi_m] : polished_swaps) {
                        if (!pi_inst || !pi_m || created_set.contains(pi_inst)) {
                            continue;
                        }
                        if (p.buffer_plan && pi_inst == spec.root_drv_inst) {
                            continue;
                        }
                        if (p.clone_plan &&
                            pi_inst == p.clone_plan->orig_inst) {
                            continue;
                        }
                        auto* pm0 = post_apply_masters[pi_inst];
                        if (!pm0 || pm0 == pi_m) {
                            continue;
                        }
                        extra_polish.emplace_back(pi_inst, pi_m);
                        polish_area_delta +=
                            detail::area(pi_m) - detail::area(pm0);
                        polish_leak_delta +=
                            DesignAnalysis::cellLeakage(network->libertyCell(
                                network->dbToSta(pi_m))) -
                            DesignAnalysis::cellLeakage(network->libertyCell(
                                network->dbToSta(pm0)));
                    }

                    sb.rollback(/*update_requireds=*/false,
                                /*run_find_all_arrivals=*/false);
                    any_sb_ran = true;

                    const bool drv_ok =
                        !options.common.tolerances.check_drv ||
                        (post_m.totalLocalDrv() <= base_m.totalLocalDrv() &&
                         post_m.worst_slew_ratio <=
                             std::max(base_m.worst_slew_ratio + 0.03f, 0.96f) &&
                         post_m.worst_cap_ratio <=
                             std::max(base_m.worst_cap_ratio + 0.03f, 0.96f));
                    const bool hold_ok =
                        !options.common.tolerances.check_hold ||
                        (post_m.global_hold_wns >=
                         std::min(base_m.global_hold_wns, 0.0f) - 1.5f * noise);
                    const float d_cone =
                        post_m.cone_worst_slack - base_m.cone_worst_slack;
                    const float d_wns = post_m.global_wns - base_m.global_wns;
                    const bool gain_ok =
                        (d_wns >= -2.0f * noise) &&
                        (d_cone >= std::max(0.50f * cfg.min_gain, 1.5f * noise));
                    const bool area_ok =
                        (result.after.area + p.added_area + polish_area_delta <=
                         area_limit);
                    if (!drv_ok || !hold_ok || !gain_ok || !area_ok) {
                        failed_by_net[p.driver_net->getId()].insert(
                            p.action_key);
                        continue;
                    }

                    // Commit polished masters into the surviving proposal!
                    if (p.buffer_plan) {
                        for (size_t bi = 0; bi < new_buf_node_masters.size();
                             ++bi) {
                            if (new_buf_node_masters[bi]) {
                                p.buffer_plan->nodes[bi].master =
                                    new_buf_node_masters[bi];
                            }
                        }
                        if (polished_root_drv_m && spec.root_drv_inst) {
                            if (polished_root_drv_m == pre_root_master) {
                                p.buffer_plan->driver_replacement.reset();
                            } else {
                                p.buffer_plan->driver_replacement =
                                    CellReplacement{spec.root_drv_inst,
                                                    polished_root_drv_m};
                            }
                        }
                    } else if (p.clone_plan) {
                        if (polished_clone_m) {
                            p.clone_plan->clone_master = polished_clone_m;
                        }
                        if (polished_orig_clone_m) {
                            p.clone_plan->orig_master = polished_orig_clone_m;
                        }
                    }
                    for (const auto& [pi_inst, pi_m] : extra_polish) {
                        p.polish_resizes.emplace_back(pi_inst, pi_m);
                        p.extra_locked_insts.push_back(pi_inst);
                    }
                    p.added_area += polish_area_delta;
                    p.added_leakage += polish_leak_delta;

                    // Rebuild p.upstream_cap_deltas per odb::dbNet* from the
                    // final polished masters so CapLedger & upstream DRV guards
                    // reflect the exact post-polish connectivity!
                    {
                        std::unordered_map<odb::dbNet*, float> net_dc;
                        auto addInstCapDelta = [&](odb::dbInst* inst,
                                                   odb::dbMaster* new_m) {
                            if (!inst || !new_m ||
                                inst->getMaster() == new_m) {
                                return;
                            }
                            const auto* new_lc = network->libertyCell(
                                network->dbToSta(new_m));
                            if (!new_lc) {
                                return;
                            }
                            const bool is_seq = new_lc->hasSequentials();
                            for (auto* pin : inst->getITerms()) {
                                if (pin->getIoType() != odb::dbIoType::INPUT ||
                                    pin->getSigType().isSupply() ||
                                    !pin->getNet()) {
                                    continue;
                                }
                                const auto* op = network->libertyPort(
                                    network->dbToSta(pin));
                                const auto* np = new_lc->findLibertyPort(
                                    pin->getMTerm()->getConstName());
                                if (!op || !np || (is_seq && op->isClock())) {
                                    continue;
                                }
                                net_dc[pin->getNet()] +=
                                    np->capacitance(sta::MinMax::max()) -
                                    op->capacitance(sta::MinMax::max());
                            }
                        };
                        if (p.buffer_plan &&
                            p.buffer_plan->driver_replacement) {
                            addInstCapDelta(
                                p.buffer_plan->driver_replacement->instance,
                                p.buffer_plan->driver_replacement->master);
                        } else if (p.clone_plan && p.clone_plan->orig_inst) {
                            addInstCapDelta(p.clone_plan->orig_inst,
                                            p.clone_plan->orig_master);
                            if (const auto* cl_lc = network->libertyCell(
                                    network->dbToSta(
                                        p.clone_plan->clone_master))) {
                                const bool cl_seq = cl_lc->hasSequentials();
                                for (auto* pin :
                                     p.clone_plan->orig_inst->getITerms()) {
                                    if (pin->getIoType() !=
                                            odb::dbIoType::INPUT ||
                                        pin->getSigType().isSupply() ||
                                        !pin->getNet()) {
                                        continue;
                                    }
                                    const auto* np = cl_lc->findLibertyPort(
                                        pin->getMTerm()->getConstName());
                                    if (!np || (cl_seq && np->isClock())) {
                                        continue;
                                    }
                                    net_dc[pin->getNet()] +=
                                        np->capacitance(sta::MinMax::max());
                                }
                            }
                        }
                        for (const auto& [pi_inst, pi_m] : p.polish_resizes) {
                            addInstCapDelta(pi_inst, pi_m);
                        }
                        p.upstream_cap_deltas.clear();
                        for (const auto& [un, dc] : net_dc) {
                            if (dc > 0.0f) {
                                p.upstream_cap_deltas.emplace_back(un, dc);
                            }
                        }
                    }
                    if (wouldCreateUpstreamDrv(p.upstream_cap_deltas)) {
                        failed_by_net[p.driver_net->getId()].insert(
                            p.action_key);
                        continue;
                    }

                    const double meas_gain =
                        price_hold ? double(d_cone)
                                   : std::max(0.50 * p.raw_gain, double(d_cone));
                    const double s_new = double(p.orig_slack) + meas_gain;
                    const double clamped = std::max(
                        double(cfg.min_gain),
                        std::min(s_new, double(cfg.effective_target)) -
                            double(p.orig_slack));
                    const double norm_c =
                        0.25 * (p.added_area / tech_scale.a_typ_dbu2) +
                        0.06 * (p.added_leakage / tech_scale.l_typ_w);
                    p.raw_gain = meas_gain;
                    p.clamped_gain = clamped;
                    const double hold_cost =
                        price_hold ? detail::vgHoldPrice(base_m.hold_at_boundary,
                                                         post_m.hold_at_boundary, d_std)
                                   : 0.0;
                    p.weighted_roi = detail::vgNetRoi(clamped, hold_cost, norm_c,
                                                      price_hold ? p.cone_weight : 1.0);
                    if (price_hold) {
                        spdlog::debug("VG pair net={} backup={} local={:.2f}ps "
                                      "hold_cost={:.2f}ps roi={:.2f}ps",
                                      p.driver_net->getName(), backup, d_cone * 1e12,
                                      hold_cost * 1e12, p.weighted_roi * 1e12);
                        if (p.weighted_roi <= 0)
                            continue;
                        if (backup && !p.class_second)
                            ++vg_backups_passed;
                    }
                    if (p.class_second) ++second_survived;
                    verified_props.push_back(std::move(p));
                }

                if (any_sb_ran) {
                    sta->updateTiming(false);
                    sta->findRequireds();
                }
                // Deduplicate multi-candidate proposals per driver_net AFTER
                // sandbox verification so the real STA-verified winner per net
                // survives into batching!
                std::stable_sort(verified_props.begin(), verified_props.end(), ranksBefore);
                std::unordered_map<uint32_t, ConeOpClass> best_class;
                std::unordered_set<uint32_t> second_slot;
                proposals.clear();
                for (auto& vp : verified_props) {
                    if (vp.driver_net) {
                        auto [best, first] = best_class.emplace(vp.driver_net->getId(),
                                                                vp.op_class);
                        if (!first && !(class_top2 && !options.wns_vg_hold_roi && best->second == vp.op_class &&
                                        vp.slack_bucket <= 1 &&
                                        second_slot.insert(best->first).second)) {
                            continue;
                        }
                    }
                    proposals.push_back(std::move(vp));
                }
                if (proposals.empty()) {
                    return false;
                }
            }

            // Non-sandboxed alternatives keep their analytical rank and are
            // eligible for the same live transaction and global STA as the primary.
            if (class_top2) {
                const auto nominees = proposals.size();
                for (size_t i = 0; i < nominees; ++i) {
                    if (!proposals[i].driver_net) continue;
                    auto it = class_backups.find(classKey(proposals[i]));
                    if (it != class_backups.end()) {
                        proposals.push_back(std::move(it->second));
                        class_backups.erase(it);
                    }
                }
                std::stable_sort(proposals.begin(), proposals.end(), ranksBefore);
                second_shortlisted += std::count_if(proposals.begin(), proposals.end(),
                    [](const auto& p) { return p.class_second; });
            }
            // Wave-local exclusion set populated by WNS-path culprit pruning
            // so 1 bad move in a 40-move batch is dropped surgically without
            // throwing away the other 39 winning moves!
            std::unordered_set<size_t> wave_excluded_props;

            // Select non-overlapping subset using fresh commit-side VirtualSlackGraph
            // with both pre-overlap over-fix gates:
            //   (1) estimatedSlack < effective_target
            //   (2) estimatedSlack - orig_slack < max_wave_gain
            // plus inst/net locks & CapLedger.
            const auto selectCompatibleSubset =
                [&](size_t lo, size_t hi) -> std::vector<size_t> {
                std::vector<size_t> sel;
                if (lo >= proposals.size()) {
                    return sel;
                }
                size_t first_i = lo;
                while (first_i < hi && first_i < proposals.size() &&
                       wave_excluded_props.contains(first_i)) {
                    ++first_i;
                }
                if (first_i >= hi || first_i >= proposals.size()) {
                    return sel;
                }
                VirtualSlackGraph commit_graph = cone.makeSlackGraph();
                std::unordered_set<odb::dbInst*> locked_insts;
                std::unordered_set<odb::dbNet*> locked_nets;
                std::unordered_map<odb::dbNet*, float> cap_ledger;
                double planned_area = 0.0;
                unsigned planned_bufs = 0;
                unsigned planned_inst_edits = 0;
                const auto& active_buf_cap =
                    (cfg.phase == ConePhaseKind::WnsFocusPass ||
                     cfg.phase == ConePhaseKind::PostLegalizePolish)
                        ? eff_max_inserted_buffers
                        : pass1_max_inserted_buffers;
                const unsigned rem_bufs =
                    remainingBufferBudget(active_buf_cap, usedBufferBudget());
                const bool is_topo_row =
                    (cfg.row == ConeWaveKind::TopoBreakthrough ||
                     cfg.row == ConeWaveKind::StarFlatten);
                const auto isPureStructuralTopo = [](ConeOpClass cls) {
                    return cls == ConeOpClass::GrBuffer ||
                           cls == ConeOpClass::JointDapBuffer ||
                           cls == ConeOpClass::TreeRebuffer ||
                           cls == ConeOpClass::CloneGate ||
                           cls == ConeOpClass::Unbuffer ||
                           cls == ConeOpClass::InverterPair ||
                           cls == ConeOpClass::LogicRestructure ||
                           cls == ConeOpClass::GateMove;
                };
                std::unordered_set<odb::dbNet*> selected_driver_nets;
                bool batch_structural =
                    is_topo_row &&
                    isPureStructuralTopo(proposals[first_i].op_class);
                // In TopoBreakthrough, never let multi-gate sizing (CompoundPair
                // / ChainResize) starve structural moves (vgrebuf / TreeRebuffer
                // / Unbuffer / Clone / Restructure) sitting in the same or
                // adjacent critical slack group!
                if (cfg.row == ConeWaveKind::TopoBreakthrough &&
                    !batch_structural) {
                    const int lead_sg = proposals[first_i].slack_bucket;
                    for (size_t i = first_i; i < hi && i < proposals.size();
                         ++i) {
                        if (wave_excluded_props.contains(i)) {
                            continue;
                        }
                        if (proposals[i].slack_bucket > lead_sg + 1) {
                            break;
                        }
                        if (isPureStructuralTopo(proposals[i].op_class)) {
                            batch_structural = true;
                            break;
                        }
                    }
                }

                for (size_t i = first_i; i < hi && i < proposals.size(); ++i) {
                    if (wave_excluded_props.contains(i)) {
                        continue;
                    }
                    const auto& p = proposals[i];
                    if (is_topo_row &&
                        isPureStructuralTopo(p.op_class) != batch_structural) {
                        continue;
                    }
                    if (class_top2 && p.driver_net && selected_driver_nets.contains(p.driver_net))
                        continue;
                    const unsigned pos_buf_delta =
                        p.net_buffer_delta > 0
                            ? static_cast<unsigned>(p.net_buffer_delta)
                            : 0u;
                    if (pos_buf_delta > 0 &&
                        planned_bufs + pos_buf_delta > rem_bufs) {
                        continue;
                    }
                    const unsigned inst_w =
                        p.chain_resize_plan
                            ? static_cast<unsigned>(std::max<size_t>(
                                  1, p.chain_resize_plan->replacements.size()))
                            : (p.compound_pair_plan ? 2u : 1u);
                    if (sel.size() >= cfg.batch_limit) {
                        break;
                    }
                    if (!sel.empty() && !is_topo_row &&
                        planned_inst_edits + inst_w > cfg.batch_limit) {
                        continue;
                    }
                    if (result.after.area + planned_area + p.added_area >
                        area_limit) {
                        continue;
                    }

                    // Pre-overlap VirtualSlackGraph two-gate over-fix check:
                    if (p.cone_idx != CriticalConeGraph::kInvalidIdx) {
                        const float cur_est =
                            commit_graph.activeEstimatedSlack(p.cone_idx);
                        if (cur_est >= cfg.effective_target - 0.5f * noise) {
                            continue;
                        }
                        if ((cur_est - p.orig_slack) >= cfg.max_wave_gain) {
                            continue;
                        }
                    }

                    bool conflict = false;
                    std::vector<odb::dbInst*> prop_insts = p.extra_locked_insts;
                    std::vector<odb::dbNet*> prop_nets = p.extra_locked_nets;
                    if (p.buffer_plan) {
                        prop_nets.push_back(p.driver_net);
                        if (const auto st_it = net_to_state.find(p.driver_net);
                            st_it != net_to_state.end() && st_it->second &&
                            st_it->second->driver) {
                            prop_insts.push_back(
                                st_it->second->driver->getInst());
                        }
                        if (p.buffer_plan->driver_replacement) {
                            prop_insts.push_back(
                                p.buffer_plan->driver_replacement->instance);
                        }
                        for (const auto& node : p.buffer_plan->nodes) {
                            for (auto* term : node.loads) {
                                if (term &&
                                    term->getObjectType() == odb::dbITermObj) {
                                    prop_insts.push_back(
                                        static_cast<odb::dbITerm*>(term)
                                            ->getInst());
                                }
                            }
                        }
                    }
                    if (p.swap_inst) {
                        prop_insts.push_back(p.swap_inst);
                    }
                    for (const auto& [pi_inst, pi_m] : p.polish_resizes) {
                        (void)pi_m;
                        if (pi_inst) {
                            prop_insts.push_back(pi_inst);
                        }
                    }

                    for (auto* inst : prop_insts) {
                        if (!inst) {
                            continue;
                        }
                        if (locked_insts.contains(inst)) {
                            conflict = true;
                            break;
                        }
                        for (auto* pin : inst->getITerms()) {
                            if (auto* n = pin->getNet();
                                n && !n->isSpecial() && locked_nets.contains(n)) {
                                conflict = true;
                                break;
                            }
                        }
                        if (conflict) {
                            break;
                        }
                    }
                    for (auto* n : prop_nets) {
                        if (n && locked_nets.contains(n)) {
                            conflict = true;
                            break;
                        }
                    }
                    if (conflict) {
                        continue;
                    }

                    // Dual-threshold upstream CapLedger:
                    for (const auto& [up_net, dc] : p.upstream_cap_deltas) {
                        if (locked_nets.contains(up_net)) {
                            conflict = true;
                            break;
                        }
                        const auto up_it = net_to_state.find(up_net);
                        if (up_it != net_to_state.end() && up_it->second &&
                            up_it->second->capacitance > 0.0f) {
                            const float cur_sum = cap_ledger[up_net];
                            if (cur_sum > 0.0f &&
                                cur_sum + dc > float(options.cap_ledger_ratio) *
                                                   up_it->second->capacitance) {
                                conflict = true;
                                break;
                            }
                        }
                    }
                    if (conflict) {
                        continue;
                    }

                    sel.push_back(i);
                    if (class_top2 && p.driver_net) selected_driver_nets.insert(p.driver_net);
                    planned_inst_edits += inst_w;
                    planned_area += p.added_area;
                    planned_bufs += pos_buf_delta;
                    for (auto* inst : prop_insts) {
                        if (inst) {
                            locked_insts.insert(inst);
                        }
                    }
                    for (auto* n : prop_nets) {
                        if (n) {
                            locked_nets.insert(n);
                        }
                    }
                    for (const auto& [up_net, dc] : p.upstream_cap_deltas) {
                        cap_ledger[up_net] += dc;
                    }
                    if (p.cone_idx != CriticalConeGraph::kInvalidIdx) {
                        if (p.op_class == ConeOpClass::EndpointFF) {
                            commit_graph.notifyEndpointGain(
                                p.cone_idx, float(p.clamped_gain));
                        } else {
                            commit_graph.notifyDeltaSlack(
                                p.cone_idx, float(p.clamped_gain));
                        }
                    }
                }
                return sel;
            };

            // Bounded backoff without redundant mid-backoff refresh/inspect on
            // rollback (saved pre-wave states remain exact across rollbacks!).
            std::set<std::vector<size_t>> tried_sets;
            std::vector<std::pair<size_t, size_t>> worklist;
            const bool is_topo_wave =
                (cfg.row == ConeWaveKind::TopoBreakthrough ||
                 cfg.row == ConeWaveKind::StarFlatten);
            const size_t chunk_span = std::max<size_t>(
                is_topo_wave ? 8u : 16u, size_t(cfg.batch_limit) * 3u);
            const size_t init_span = std::min<size_t>(proposals.size(), chunk_span);
            worklist.emplace_back(0, init_span);
            const size_t ranked_count = proposals.size();
            size_t next_chunk = init_span;
            unsigned chunks_pushed = 1;
            unsigned halvings = 0;
            unsigned culprit_prunes = 0;
            unsigned single_rejects = 0;
            const unsigned max_chunks = is_topo_wave ? 3u : 4u;
            constexpr unsigned kMaxHalvings = 4u;
            constexpr unsigned kMaxCulpritPrunes = 1u;
            const unsigned max_single_rejects = is_topo_wave ? 4u : 8u;

            while (trialsAvailable() && single_rejects < max_single_rejects) {
                if (worklist.empty()) {
                    if (next_chunk < ranked_count &&
                        chunks_pushed < max_chunks) {
                        const size_t end = std::min(
                            ranked_count, next_chunk + chunk_span);
                        worklist.emplace_back(next_chunk, end);
                        next_chunk = end;
                        ++chunks_pushed;
                    } else {
                        break;
                    }
                }
                const auto [lo, hi] = worklist.back();
                worklist.pop_back();
                if (lo >= hi || lo >= proposals.size()) {
                    continue;
                }
                if (stale_timing && need_full_analysis) {
                    runRefresh(/*restoring=*/true);
                    inspect(result.after, &raw_wns);
                }

                auto selected = selectCompatibleSubset(lo, hi);
                if (selected.empty()) {
                    continue;
                }
                if (!tried_sets.insert(selected).second) {
                    continue;
                }

                // Final topological level sort before applying edits:
                std::stable_sort(
                    selected.begin(), selected.end(),
                    [&](size_t ia, size_t ib) {
                        return proposals[ia].topo_level <
                               proposals[ib].topo_level;
                    });

                const auto pre_trial_dirty_nets = dirty_net_ids;
                const auto pre_trial_dirty_insts = dirty_inst_ids;
                EcoTransaction tx(block);
                ScopedAbacusTx atx(&inc_abacus);
                unsigned applied_vt = 0, applied_ps = 0, applied_ff = 0;
                unsigned applied_ld = 0, applied_rsz = 0, applied_cpair = 0;
                unsigned applied_chain = 0, applied_unbuf = 0;
                unsigned applied_tree_rebuf = 0, applied_inv_pair = 0;
                unsigned applied_clone = 0, applied_restruct = 0;
                unsigned applied_gmove = 0, applied_bufs = 0, applied_dap = 0;
                unsigned applied_area_growing = 0;
                int applied_net_buf_delta = 0;
                double batch_added_area = 0.0;
                bool batch_zero_disp = true;
                bool batch_topo_mutated = false;
                bool batch_deleted_objects = false;
                bool batch_untracked_deletes = false;

                // Collect 1-hop & 2-hop neighborhood nets for failed-history
                // invalidation upon commit.
                std::unordered_set<uint32_t> neighborhood_nets;
                const auto recordNeighborhood = [&](const UnifiedMoveProposal& p) {
                    auto addInst2Hop = [&](odb::dbInst* inst) {
                        if (!inst) {
                            return;
                        }
                        for (auto* pin : inst->getITerms()) {
                            auto* n = pin->getNet();
                            if (!n || n->isSpecial()) {
                                continue;
                            }
                            neighborhood_nets.insert(n->getId());
                            auto n_iterms = n->getITerms();
                            size_t n_iterm_count = 0;
                            for (auto it = n_iterms.begin();
                                 it != n_iterms.end() && n_iterm_count <= 16;
                                 ++it, ++n_iterm_count) {
                            }
                            if (n_iterm_count <= 16) {
                                for (auto* peer : n_iterms) {
                                    if (auto* pi = peer->getInst()) {
                                        for (auto* pp : pi->getITerms()) {
                                            if (auto* pn = pp->getNet();
                                                pn && !pn->isSpecial()) {
                                                neighborhood_nets.insert(
                                                    pn->getId());
                                            }
                                        }
                                    }
                                }
                            }
                        }
                    };
                    if (p.driver_net) {
                        neighborhood_nets.insert(p.driver_net->getId());
                    }
                    if (p.swap_inst) {
                        addInst2Hop(p.swap_inst);
                    }
                    for (auto* inst : p.extra_locked_insts) {
                        addInst2Hop(inst);
                    }
                    for (const auto& [pi_inst, pi_m] : p.polish_resizes) {
                        (void)pi_m;
                        addInst2Hop(pi_inst);
                    }
                    for (auto* n : p.extra_locked_nets) {
                        if (n && !n->isSpecial()) {
                            neighborhood_nets.insert(n->getId());
                        }
                    }
                };

                try {
                    BufferInsertionOptions naming;
                    naming.buffer_name_prefix =
                        "co_buf_" + std::to_string(buf_naming_seq);
                    naming.net_name_prefix =
                        "co_net_" + std::to_string(buf_naming_seq);
                    const unsigned cur_seq = buf_naming_seq++;

                    unsigned applied_seconds = 0;
                    unsigned edits_done = 0;
                    unsigned sub_idx = 0;
                    for (size_t idx_p : selected) {
                        const auto& p = proposals[idx_p];
                        if (p.added_area > 0.0 &&
                            result.after.area + batch_added_area +
                                    p.added_area >
                                area_limit) {
                            continue;
                        }
                        // Paired Abacus/DB child transaction per proposal:
                        // guarantees atomic primary+companion ECO application,
                        // rolls back OpenDB BEFORE Abacus on failure, and
                        // always leaves an active journal merged into tx.
                        ScopedAbacusTx prop_atx(&inc_abacus);
                        EcoTransaction prop_tx(block);
                        const unsigned prev_edits = edits_done;

                        if (p.pin_swap_plan) {
                            if (!setup_ops::applyPinSwap(sta, *p.pin_swap_plan)) {
                                continue;
                            }
                            markInstDirty(p.pin_swap_plan->inst);
                            for (uint8_t k = 0; k < p.pin_swap_plan->count; ++k) {
                                auto [pa, pb] = p.pin_swap_plan->pin_pairs[k];
                                if (pa && pa->getNet()) {
                                    markNetDirty(pa->getNet());
                                }
                                if (pb && pb->getNet()) {
                                    markNetDirty(pb->getNet());
                                }
                            }
                            ++applied_ps;
                            ++edits_done;
                        } else if (p.compound_pair_plan) {
                            auto* prev_old_m =
                                p.compound_pair_plan->prev_inst
                                    ? p.compound_pair_plan->prev_inst
                                          ->getMaster()
                                    : nullptr;
                            auto* cur_old_m =
                                p.compound_pair_plan->cur_inst
                                    ? p.compound_pair_plan->cur_inst
                                          ->getMaster()
                                    : nullptr;
                            if (!setup_ops::applyCompoundPair(
                                    *p.compound_pair_plan)) {
                                continue;
                            }
                            resizeInAbacus(p.compound_pair_plan->prev_inst,
                                           prev_old_m,
                                           p.compound_pair_plan->prev_master);
                            resizeInAbacus(p.compound_pair_plan->cur_inst,
                                           cur_old_m,
                                           p.compound_pair_plan->cur_master);
                            markInstDirty(p.compound_pair_plan->prev_inst);
                            markInstDirty(p.compound_pair_plan->cur_inst);
                            ++applied_cpair;
                            if (p.added_area > 0.0) {
                                ++applied_area_growing;
                            }
                            batch_added_area += p.added_area;
                            batch_zero_disp &= p.zero_displacement;
                            ++edits_done;
                        } else if (p.chain_resize_plan) {
                            std::vector<odb::dbMaster*> old_ms;
                            old_ms.reserve(
                                p.chain_resize_plan->replacements.size());
                            for (const auto& rep :
                                 p.chain_resize_plan->replacements) {
                                old_ms.push_back(rep.instance
                                                     ? rep.instance->getMaster()
                                                     : nullptr);
                            }
                            if (!setup_ops::applyChainResize(
                                    *p.chain_resize_plan)) {
                                continue;
                            }
                            for (size_t ri = 0;
                                 ri < p.chain_resize_plan->replacements.size();
                                 ++ri) {
                                const auto& rep =
                                    p.chain_resize_plan->replacements[ri];
                                resizeInAbacus(rep.instance, old_ms[ri],
                                               rep.master);
                                markInstDirty(rep.instance);
                            }
                            ++applied_chain;
                            if (p.added_area > 0.0) {
                                ++applied_area_growing;
                            }
                            batch_added_area += p.added_area;
                            batch_zero_disp &= p.zero_displacement;
                            ++edits_done;
                        } else if (p.unbuffer_plan) {
                            auto* del_buf = p.unbuffer_plan->buffer_inst;
                            odb::dbInst* up_inst = nullptr;
                            odb::dbMaster* up_old_m = nullptr;
                            odb::dbMaster* up_new_m = nullptr;
                            if (p.unbuffer_plan->upstream_driver_replacement) {
                                up_inst = p.unbuffer_plan
                                              ->upstream_driver_replacement
                                              ->instance;
                                up_old_m = up_inst ? up_inst->getMaster()
                                                   : nullptr;
                                up_new_m = p.unbuffer_plan
                                               ->upstream_driver_replacement
                                               ->master;
                            }
                            if (del_buf) {
                                markInstDirty(del_buf);
                            }
                            if (up_inst) {
                                markInstDirty(up_inst);
                            }
                            if (!setup_ops::applyUnbuffer(sta, *p.unbuffer_plan)) {
                                continue;
                            }
                            removeInAbacus(del_buf);
                            resizeInAbacus(up_inst, up_old_m, up_new_m);
                            markNetDirty(p.unbuffer_plan->survivor_net);
                            ++applied_unbuf;
                            applied_net_buf_delta -= 1;
                            batch_added_area += p.added_area;
                            batch_zero_disp &= p.zero_displacement;
                            batch_topo_mutated = true;
                            batch_deleted_objects = true;
                            ++edits_done;
                        } else if (p.tree_rebuffer_plan) {
                            const int insts_before =
                                static_cast<int>(block->getInsts().size());
                            const auto removed_bufs =
                                p.tree_rebuffer_plan->removed_buffers;
                            odb::dbInst* tr_drv_inst = nullptr;
                            odb::dbMaster* tr_drv_old_m = nullptr;
                            odb::dbMaster* tr_drv_new_m = nullptr;
                            if (p.tree_rebuffer_plan->new_tree
                                    .driver_replacement) {
                                tr_drv_inst = p.tree_rebuffer_plan->new_tree
                                                  .driver_replacement->instance;
                                tr_drv_old_m = tr_drv_inst
                                                   ? tr_drv_inst->getMaster()
                                                   : nullptr;
                                tr_drv_new_m = p.tree_rebuffer_plan->new_tree
                                                   .driver_replacement->master;
                            }
                            for (auto* rb : removed_bufs) {
                                markInstDirty(rb);
                            }
                            std::vector<uint32_t> vacated_parent_nets;
                            for (auto* lf :
                                 p.tree_rebuffer_plan->reconnected_leaf_iterms) {
                                if (lf && lf->getNet() &&
                                    !lf->getNet()->isSpecial()) {
                                    markNetDirty(lf->getNet());
                                    vacated_parent_nets.push_back(
                                        lf->getNet()->getId());
                                }
                            }
                            std::vector<odb::dbInst*> extra_removed;
                            BufferTreeEdits edit_res;
                            try {
                                edit_res = setup_ops::applyTreeRebuffer(
                                    sta, *p.tree_rebuffer_plan, naming,
                                    &extra_removed);
                            } catch (const std::exception& exc) {
                                spdlog::debug(
                                    "ConeOpt skipped tree-rebuffer on net {}: {}",
                                    p.tree_rebuffer_plan->root_net
                                        ? p.tree_rebuffer_plan->root_net->getName()
                                        : "<null>",
                                    exc.what());
                                continue;
                            }
                            if (p.tree_rebuffer_plan->new_tree.nodes.size() > 0 &&
                                edit_res.insertions.empty()) {
                                continue;
                            }
                            for (auto* rb : removed_bufs) {
                                removeInAbacus(rb);
                            }
                            for (auto* eb : extra_removed) {
                                removeInAbacus(eb);
                            }
                            resizeInAbacus(tr_drv_inst, tr_drv_old_m,
                                           tr_drv_new_m);
                            if (tr_drv_inst) {
                                markInstDirty(tr_drv_inst);
                            }
                            for (uint32_t vnid : vacated_parent_nets) {
                                if (auto* vn =
                                        odb::dbNet::getValidNet(block, vnid)) {
                                    markNetDirty(vn);
                                }
                            }
                            if (tr_drv_inst) {
                                markInstDirty(tr_drv_inst);
                            }
                            for (const auto& ins : edit_res.insertions) {
                                if (ins.buffer) {
                                    placeNewInAbacus(ins.buffer);
                                    markInstDirty(ins.buffer);
                                }
                                if (ins.input_net) {
                                    markNetDirty(ins.input_net);
                                }
                                if (ins.output_net) {
                                    markNetDirty(ins.output_net);
                                }
                                for (auto* an : ins.affected_nets) {
                                    markNetDirty(an);
                                }
                            }
                            markNetDirty(p.tree_rebuffer_plan->root_net);
                            ++applied_tree_rebuf;
                            applied_bufs += p.buffer_count;
                            applied_net_buf_delta +=
                                static_cast<int>(block->getInsts().size()) -
                                insts_before;
                            batch_added_area += p.added_area;
                            batch_zero_disp &= p.zero_displacement;
                            batch_topo_mutated = true;
                            if (!removed_bufs.empty() || !extra_removed.empty()) {
                                batch_deleted_objects = true;
                            }
                            if (!extra_removed.empty()) {
                                batch_untracked_deletes = true;
                            }
                            ++edits_done;
                        } else if (p.clone_plan) {
                            const std::string cname = makeUniqueInstName(
                                block,
                                "co_clone_" + std::to_string(cur_seq) + "_" +
                                    std::to_string(sub_idx));
                            const std::string nname = makeUniqueNetName(
                                block,
                                "co_cnet_" + std::to_string(cur_seq) + "_" +
                                    std::to_string(sub_idx++));
                            auto* clone_orig_old_m =
                                p.clone_plan->orig_inst
                                    ? p.clone_plan->orig_inst->getMaster()
                                    : nullptr;
                            // Atomically apply clone + polish_resizes inside
                            // the per-proposal DB/Abacus transaction!
                            odb::dbInst* c_inst = setup_ops::applyCloneGate(
                                sta, *p.clone_plan, cname, nname);
                            bool compound_ok = (c_inst != nullptr);
                            if (compound_ok &&
                                !resizeInAbacus(p.clone_plan->orig_inst,
                                                clone_orig_old_m,
                                                p.clone_plan->orig_master)) {
                                compound_ok = false;
                            }
                            if (compound_ok) {
                                placeNewInAbacus(c_inst);
                                for (const auto& [pr_inst, pr_master] :
                                     p.polish_resizes) {
                                    if (!pr_inst || !pr_master ||
                                        pr_inst->getMaster() == pr_master) {
                                        continue;
                                    }
                                    auto* pr_old = pr_inst->getMaster();
                                    if (!replaceCell({pr_inst, pr_master}) ||
                                        !resizeInAbacus(pr_inst, pr_old,
                                                        pr_master)) {
                                        compound_ok = false;
                                        break;
                                    }
                                }
                            }
                            if (!compound_ok) {
                                continue;
                            }
                            markInstDirty(c_inst);
                            markInstDirty(p.clone_plan->orig_inst);
                            for (auto* cp : c_inst->getITerms()) {
                                if (cp->getNet() && !cp->getNet()->isSpecial()) {
                                    markNetDirty(cp->getNet());
                                }
                            }
                            for (const auto& [pr_inst, pr_master] :
                                 p.polish_resizes) {
                                (void)pr_master;
                                markInstDirty(pr_inst);
                            }
                            ++applied_clone;
                            applied_bufs += 1;
                            applied_net_buf_delta += 1;
                            batch_added_area += p.added_area;
                            batch_zero_disp = false;
                            batch_topo_mutated = true;
                            ++edits_done;
                        } else if (p.restructure_plan) {
                            const std::string fname = makeUniqueInstName(
                                block,
                                "co_fuse_" + std::to_string(cur_seq) + "_" +
                                    std::to_string(sub_idx++));
                            odb::dbInst* del_a = nullptr;
                            odb::dbInst* del_b = nullptr;
                            odb::dbInst* up_inst = nullptr;
                            odb::dbMaster* up_old_m = nullptr;
                            odb::dbMaster* up_new_m = nullptr;
                            if (p.restructure_plan->kind ==
                                setup_ops::RestructureKind::InvPairBypass) {
                                del_a = p.restructure_plan->inv1;
                                del_b = p.restructure_plan->inv2;
                                if (p.restructure_plan
                                        ->upstream_driver_replacement) {
                                    up_inst =
                                        p.restructure_plan
                                            ->upstream_driver_replacement
                                            ->instance;
                                    up_old_m = up_inst ? up_inst->getMaster()
                                                       : nullptr;
                                    up_new_m =
                                        p.restructure_plan
                                            ->upstream_driver_replacement
                                            ->master;
                                }
                            } else if (p.restructure_plan->kind ==
                                       setup_ops::RestructureKind::
                                           GateInvFusion) {
                                del_a = p.restructure_plan->inv_inst;
                                del_b = p.restructure_plan->g1_inst;
                            }
                            if (del_a) {
                                markInstDirty(del_a);
                            }
                            if (del_b) {
                                markInstDirty(del_b);
                            }
                            if (up_inst) {
                                markInstDirty(up_inst);
                            }
                            odb::dbInst* created_inst = nullptr;
                            if (!setup_ops::applyLogicRestructure(
                                    sta, *p.restructure_plan, fname,
                                    created_inst)) {
                                continue;
                            }
                            removeInAbacus(del_a);
                            removeInAbacus(del_b);
                            resizeInAbacus(up_inst, up_old_m, up_new_m);
                            if (p.restructure_plan->kind ==
                                setup_ops::RestructureKind::InvPairBypass) {
                                if (p.restructure_plan->survivor_net) {
                                    markNetDirty(
                                        p.restructure_plan->survivor_net);
                                }
                            } else if (p.restructure_plan->kind ==
                                       setup_ops::RestructureKind::GateInvFusion) {
                                odb::dbInst* fused_inst =
                                    created_inst
                                        ? created_inst
                                        : block->findInst(fname.c_str());
                                if (fused_inst) {
                                    placeNewInAbacus(fused_inst);
                                    markInstDirty(fused_inst);
                                }
                                if (p.restructure_plan->out_net) {
                                    markNetDirty(p.restructure_plan->out_net);
                                }
                            } else if (created_inst) {
                                placeNewInAbacus(created_inst);
                                markInstDirty(created_inst);
                            }
                            ++applied_restruct;
                            applied_net_buf_delta += p.net_buffer_delta;
                            batch_added_area += p.added_area;
                            batch_zero_disp &=
                                (p.zero_displacement && created_inst == nullptr);
                            if (p.restructure_plan->kind ==
                                setup_ops::RestructureKind::AssociativePinPush) {
                                if (p.restructure_plan->late_pin_on_g1) {
                                    markInstDirty(
                                        p.restructure_plan->late_pin_on_g1
                                            ->getInst());
                                    markNetDirty(
                                        p.restructure_plan->late_pin_on_g1
                                            ->getNet());
                                }
                                if (p.restructure_plan->early_pin_on_g2) {
                                    markInstDirty(
                                        p.restructure_plan->early_pin_on_g2
                                            ->getInst());
                                    markNetDirty(
                                        p.restructure_plan->early_pin_on_g2
                                            ->getNet());
                                }
                            } else {
                                batch_topo_mutated = true;
                                if (del_a || del_b) {
                                    batch_deleted_objects = true;
                                }
                            }
                            ++edits_done;
                        } else if (p.gate_move_plan) {
                            ScopedTimer ltimer{result.legalize_ms};
                            bool gm_ok = false;
                            if (inc_abacus.active()) {
                                gm_ok = inc_abacus.moveCell(
                                    p.gate_move_plan->inst,
                                    p.gate_move_plan->target_loc.x,
                                    p.gate_move_plan->target_loc.y);
                            } else {
                                gm_ok = setup_ops::applyGateMove(
                                    *p.gate_move_plan,
                                    runtime.place_new_instance);
                            }
                            if (!gm_ok) {
                                continue;
                            }
                            markInstDirty(p.gate_move_plan->inst);
                            ++applied_gmove;
                            batch_zero_disp = false;
                            ++edits_done;
                        } else if (p.buffer_plan) {
                            odb::dbInst* dr_inst = nullptr;
                            odb::dbMaster* dr_old_m = nullptr;
                            odb::dbMaster* dr_new_m = nullptr;
                            if (p.buffer_plan->driver_replacement) {
                                dr_inst =
                                    p.buffer_plan->driver_replacement->instance;
                                dr_old_m =
                                    dr_inst ? dr_inst->getMaster() : nullptr;
                                dr_new_m =
                                    p.buffer_plan->driver_replacement->master;
                            }
                            // Atomically apply buffer_plan + polish_resizes!
                            if (!isEditableDrivenSignalNet(p.buffer_plan->net)) {
                                continue;
                            }
                            BufferTreeEdits edit_res;
                            try {
                                edit_res =
                                    applyBufferTree(*p.buffer_plan, naming);
                            } catch (const std::exception& exc) {
                                spdlog::debug(
                                    "ConeOpt skipped buffer tree on net {}: {}",
                                    p.buffer_plan->net
                                        ? p.buffer_plan->net->getName()
                                        : "<null>",
                                    exc.what());
                                continue;
                            }
                            bool compound_ok = !edit_res.insertions.empty();
                            if (compound_ok && edit_res.driver_replaced &&
                                !resizeInAbacus(dr_inst, dr_old_m, dr_new_m)) {
                                compound_ok = false;
                            }
                            if (compound_ok) {
                                for (const auto& ins : edit_res.insertions) {
                                    if (ins.buffer) {
                                        placeNewInAbacus(ins.buffer);
                                    }
                                }
                                for (const auto& [pr_inst, pr_master] :
                                     p.polish_resizes) {
                                    if (!pr_inst || !pr_master ||
                                        pr_inst->getMaster() == pr_master) {
                                        continue;
                                    }
                                    auto* pr_old = pr_inst->getMaster();
                                    if (!replaceCell({pr_inst, pr_master}) ||
                                        !resizeInAbacus(pr_inst, pr_old,
                                                        pr_master)) {
                                        compound_ok = false;
                                        break;
                                    }
                                }
                            }
                            if (!compound_ok) {
                                continue;
                            }
                            if (dr_inst) {
                                markInstDirty(dr_inst);
                            }
                            for (const auto& ins : edit_res.insertions) {
                                if (ins.buffer) {
                                    markInstDirty(ins.buffer);
                                }
                                if (ins.input_net) {
                                    markNetDirty(ins.input_net);
                                }
                                if (ins.output_net) {
                                    markNetDirty(ins.output_net);
                                }
                                for (auto* an : ins.affected_nets) {
                                    markNetDirty(an);
                                }
                            }
                            for (const auto& [pr_inst, pr_master] :
                                 p.polish_resizes) {
                                (void)pr_master;
                                markInstDirty(pr_inst);
                            }
                            const auto n_ins = static_cast<unsigned>(
                                edit_res.insertions.size());
                            applied_bufs += n_ins;
                            applied_net_buf_delta += static_cast<int>(n_ins);
                            if (p.op_class == ConeOpClass::JointDapBuffer) {
                                ++applied_dap;
                            } else if (p.op_class == ConeOpClass::InverterPair) {
                                ++applied_inv_pair;
                            }
                            batch_zero_disp = false;
                            batch_added_area += p.added_area;
                            batch_topo_mutated = true;
                            ++edits_done;
                        } else if (p.swap_inst && p.swap_master) {
                            auto* old_m = p.swap_inst->getMaster();
                            bool compound_ok =
                                replaceCell({p.swap_inst, p.swap_master}) &&
                                resizeInAbacus(p.swap_inst, old_m,
                                               p.swap_master);
                            double da = 0.0;
                            bool swap_zdisp = p.zero_displacement;
                            if (compound_ok) {
                                da = detail::area(p.swap_master) -
                                     detail::area(old_m);
                                for (const auto& [pr_inst, pr_master] :
                                     p.polish_resizes) {
                                    if (!pr_inst || !pr_master ||
                                        pr_inst->getMaster() == pr_master) {
                                        continue;
                                    }
                                    auto* pr_old = pr_inst->getMaster();
                                    if (!replaceCell({pr_inst, pr_master}) ||
                                        !resizeInAbacus(pr_inst, pr_old,
                                                        pr_master)) {
                                        compound_ok = false;
                                        break;
                                    }
                                    da += detail::area(pr_master) -
                                          detail::area(pr_old);
                                    if (pr_master->getWidth() !=
                                        pr_old->getWidth()) {
                                        swap_zdisp = false;
                                    }
                                }
                            }
                            if (!compound_ok) {
                                continue;
                            }
                            markInstDirty(p.swap_inst);
                            for (const auto& [pr_inst, pr_master] :
                                 p.polish_resizes) {
                                (void)pr_master;
                                markInstDirty(pr_inst);
                            }
                            batch_added_area += da;
                            batch_zero_disp &= swap_zdisp;
                            if (p.op_class == ConeOpClass::EndpointFF) {
                                ++applied_ff;
                            } else if (p.op_class == ConeOpClass::ZeroAreaVt) {
                                ++applied_vt;
                            } else if (p.op_class ==
                                       ConeOpClass::SideLoadDownsize) {
                                ++applied_ld;
                            } else {
                                ++applied_rsz;
                                if (da > 0.0) {
                                    ++applied_area_growing;
                                }
                            }
                            ++edits_done;
                        }

                        if (edits_done > prev_edits) {
                            prop_tx.commit();
                            prop_atx.commit();
                            applied_seconds += p.class_second;
                            recordNeighborhood(p);
                        }
                    }

                    if (edits_done == 0) {
                        atx.rollback();
                        tx.rollback();
                        continue;
                    }

                    flushAbacusMoves();
                    second_applied += applied_seconds;
                    ++result.attempted_batches;
                    // Culprit-pruned surgical retries (up to 2 per wave) do not
                    // double-charge phase trial budget so high-conflict cones
                    // are not starved by isolated bad proposals.
                    const bool charge_phase_trial =
                        !(culprit_prunes > 0u && culprit_prunes <= 2u &&
                          !wave_excluded_props.empty());
                    if (charge_phase_trial) {
                        ++phase_trial_used;
                    }
                    // Suspend BEFORE incremental GR refresh so dbGuide create/destroy
                    // mutations never enter the ECO journal (or merge into pass1/pass2
                    // parent transactions and dangle after full GR / grt->clear()).
                    tx.suspend();
                    runRefreshTrial();

                    const auto& tol = options.common.tolerances;
                    const auto quick = queryQuickTiming(sta, tol.check_hold);
                    const double wns_before = double(raw_wns);
                    const double tns_before = double(result.after.setup_tns);
                    const double tns_tol = double(
                        detail::tnsTolerance(result.after.setup_tns, tol));
                    const double min_imp =
                        std::max({double(options.min_improvement),
                                  double(tol.wns_absolute),
                                  0.1 * double(noise)});

                    const auto checkTimingGate =
                        [&](double w_after, double t_after, float h_wns,
                            float h_tns, const char** out_reason = nullptr) -> bool {
                        const auto fail = [&](const char* r) {
                            if (out_reason) {
                                *out_reason = r;
                            }
                            return false;
                        };
                        if (tol.check_hold) {
                            if (h_wns + tol.wns_absolute <
                                    result.after.hold_wns ||
                                h_tns + detail::tnsTolerance(
                                            result.after.hold_tns, tol) <
                                    result.after.hold_tns) {
                                return fail("hold");
                            }
                        }
                        const double wg = w_after - wns_before;
                        const double tg = t_after - tns_before;
                        if (wns_before >= 0.0 && cfg.effective_target > 0.0f) {
                            if (wg > std::max(0.5 * double(noise), min_imp) &&
                                t_after >= 0.0) {
                                return true;
                            }
                            return fail(t_after < 0.0 ? "tns" : "nogain");
                        }
                        if (wns_before < 0.0 && w_after >= 0.0 &&
                            t_after >= 0.0) {
                            return true;
                        }
                        if (cfg.hill_climb_wns_dip > 0.0f) {
                            if ((w_after + double(cfg.hill_climb_wns_dip) >=
                                 wns_before) &&
                                (t_after + double(cfg.hill_climb_tns_dip) >=
                                 tns_before)) {
                                return true;
                            }
                            return fail(w_after + double(cfg.hill_climb_wns_dip) <
                                                wns_before
                                            ? "wns"
                                            : "tns");
                        }

                        // Dynamic WNS floor never sits above current wns_before:
                        const double dyn_floor =
                            std::isfinite(cfg.wns_guard_floor)
                                ? std::min(double(cfg.wns_guard_floor),
                                           wns_before - double(tol.wns_absolute))
                                : -double(detail::kInf);
                        if (std::isfinite(dyn_floor) &&
                            w_after + double(tol.wns_absolute) < dyn_floor) {
                            return fail("floor");
                        }

                        // Phase-specific acceptance gates:
                        //  - ZeroDispPrepass / WideBandPass / TnsBandPass:
                        //    TNS-first with explicit WNS floor (wns_guard_floor).
                        //  - WnsFocusPass: WNS-first allowing bounded side-path
                        //    TNS tradeoff (up to 1%) for real WNS improvement.
                        //  - PostLegalizePolish: strict monotonic zero-disp.
                        const bool tns_first_phase =
                            (cfg.phase == ConePhaseKind::ZeroDispPrepass ||
                             cfg.phase == ConePhaseKind::WideBandPass ||
                             cfg.phase == ConePhaseKind::TnsBandPass);
                        if (tns_first_phase) {
                            const double big_tns_win = std::max(
                                std::max(tns_tol, 1.33 * double(d_std)),
                                0.0008 * std::abs(tns_before));
                            if (tg >= big_tns_win &&
                                (!std::isfinite(dyn_floor) ||
                                 w_after + double(tol.wns_absolute) >=
                                     dyn_floor)) {
                                return true;
                            }
                            if (wg >= std::max(2.0 * double(noise),
                                               0.05 * double(d_std))) {
                                const double t_allow = std::max(
                                    std::max(tns_tol, 4.16 * double(d_std)),
                                    0.005 * std::abs(tns_before));
                                if (t_after + t_allow >= tns_before) {
                                    return true;
                                }
                            }
                        } else if (cfg.phase == ConePhaseKind::WnsFocusPass &&
                                   cfg.allow_side_tns_tradeoff) {
                            if (wg >= std::max(double(noise),
                                               0.03 * double(d_std))) {
                                const double t_allow = std::max(
                                    std::max(tns_tol, 5.00 * double(d_std)),
                                    0.010 * std::abs(tns_before));
                                if (t_after + t_allow >= tns_before) {
                                    return true;
                                }
                            }
                            const double strong_tns_win = std::max(
                                std::max(tns_tol, 4.16 * double(d_std)),
                                0.002 * std::abs(tns_before));
                            if (tg >= strong_tns_win &&
                                w_after + 0.12 * double(d_std) >= wns_before) {
                                return true;
                            }
                        }

                        const double eff_wns_tol =
                            (tg > std::max(tns_tol, 0.25 * double(d_std)))
                                ? std::max(double(tol.wns_absolute),
                                           double(eff_wns_noise_tol))
                                : double(tol.wns_absolute);
                        const double eff_tns_tol =
                            (wg > std::max(double(tol.wns_absolute),
                                           2.0 * double(noise)))
                                ? std::max(tns_tol,
                                           std::max(0.25 * double(d_std),
                                                    std::abs(tns_before) * 5e-4))
                                : tns_tol;
                        if (w_after + eff_wns_tol < wns_before) {
                            return fail("wns");
                        }
                        if (t_after + eff_tns_tol < tns_before) {
                            return fail("tns");
                        }
                        if (wg > min_imp || tg > std::max(min_imp, tns_tol)) {
                            return true;
                        }
                        return fail("nogain");
                    };

                    const bool area_pre_ok =
                        (result.after.area + batch_added_area <= area_limit);
                    const char* q_reason = "";
                    const bool quick_ok = checkTimingGate(
                        double(quick.setup_wns), double(quick.setup_tns),
                        quick.hold_wns, quick.hold_tns, &q_reason);
                    bool ok = area_pre_ok && quick_ok;
                    if (!area_pre_ok) {
                        ++rej_area;
                    } else if (!quick_ok) {
                        ++rej_quick;
                        if (std::string_view(q_reason) == "hold") {
                            ++rej_q_hold;
                        } else if (std::string_view(q_reason) == "floor") {
                            ++rej_q_floor;
                        } else if (std::string_view(q_reason) == "wns") {
                            ++rej_q_wns;
                        } else if (std::string_view(q_reason) == "tns") {
                            ++rej_q_tns;
                        } else {
                            ++rej_q_nogain;
                        }
                        if (trace_cone_opt) {
                            std::string detail_keys;
                            if (selected.size() <= 2) {
                                for (size_t sp_i : selected) {
                                    const auto& sp = proposals[sp_i];
                                    detail_keys += " [";
                                    detail_keys += sp.action_key;
                                    detail_keys += " pred=";
                                    char buf[32];
                                    std::snprintf(buf, sizeof(buf), "%.1fps",
                                                  sp.raw_gain * 1e12);
                                    detail_keys += buf;
                                    detail_keys += "]";
                                }
                            }
                            spdlog::info(
                                "  [TRACE REJ] ph={} row={} sel={} (vt={} ps={} rsz={} "
                                "cp={} ch={} ub={} tr={} cl={} bf={}) reason={} "
                                "dWNS={:+.2f}ps dTNS={:+.2f}ps (WNS {:.4f}->{:.4f} TNS {:.2f}->{:.2f}){}",
                                int(cfg.phase), int(cfg.row), selected.size(),
                                applied_vt, applied_ps, applied_rsz, applied_cpair,
                                applied_chain, applied_unbuf, applied_tree_rebuf,
                                applied_clone, applied_bufs, q_reason,
                                (double(quick.setup_wns) - wns_before) * 1e12,
                                (double(quick.setup_tns) - tns_before) * 1e12,
                                wns_before * 1e9, double(quick.setup_wns) * 1e9,
                                tns_before * 1e9, double(quick.setup_tns) * 1e9,
                                detail_keys);
                        }
                    }

                    const auto saved_dirty_nets = dirty_net_ids;
                    const auto saved_dirty_insts = dirty_inst_ids;
                    DesignMetrics measured_after;
                    float measured_raw_wns = quick.setup_wns;
                    bool inspected_this_trial = false;

                    if (ok) {
                        if (batch_untracked_deletes) {
                            need_full_analysis = true;
                        }
                        inspected_this_trial = true;
                        inspect(measured_after, &measured_raw_wns);

                        // Controlled DRV discipline: strict zero new DRV in
                        // Polish/StarFlatten; bounded transient margin in bulk
                        // waves so GR noise on pre-existing high-slew designs
                        // doesn't reject hundreds of WNS/TNS-improving batches,
                        // while still capping runaway DRV growth.
                        const bool strict_zero_new_drv =
                            (cfg.phase == ConePhaseKind::PostLegalizePolish ||
                             cfg.row == ConeWaveKind::StarFlatten);
                        const unsigned slew_batch_allow =
                            (result.after.total_slew_violations >= 30u)
                                ? std::clamp(
                                      result.after.total_slew_violations / 40u,
                                      4u, 16u)
                                : 4u;
                        const unsigned slew_extra_ceil =
                            (result.before.total_slew_violations >= 50u)
                                ? std::clamp(
                                      result.before.total_slew_violations / 20u,
                                      10u, 40u)
                                : 10u;
                        const unsigned cap_ceil =
                            result.before.total_cap_violations + 5u;
                        const unsigned slew_ceil =
                            result.before.total_slew_violations +
                            slew_extra_ceil;
                        const unsigned max_cap =
                            strict_zero_new_drv
                                ? result.after.total_cap_violations
                                : std::min(
                                      std::max(cap_ceil,
                                               result.after.total_cap_violations),
                                      result.after.total_cap_violations + 2u);
                        const unsigned max_slew =
                            strict_zero_new_drv
                                ? result.after.total_slew_violations
                                : std::min(
                                      std::max(slew_ceil,
                                               result.after.total_slew_violations),
                                      result.after.total_slew_violations +
                                          slew_batch_allow);
                        const bool drv_ok =
                            tol.check_drv ||
                            (measured_after.total_cap_violations <= max_cap &&
                             measured_after.total_slew_violations <= max_slew &&
                             measured_after.total_fanout_violations <=
                                 result.after.total_fanout_violations);

                        const bool meas_area_ok =
                            measured_after.area <= area_limit;
                        const bool meas_drv_ok =
                            drv_ok && detail::drvNonRegressing(
                                          result.after, measured_after, tol);
                        const bool meas_time_ok = checkTimingGate(
                            double(measured_raw_wns),
                            double(measured_after.setup_tns),
                            measured_after.hold_wns, measured_after.hold_tns);
                        ok = meas_area_ok && meas_drv_ok && meas_time_ok;
                        if (!ok) {
                            if (!meas_area_ok) {
                                ++rej_area;
                            } else if (!meas_drv_ok) {
                                ++rej_drv;
                            } else {
                                ++rej_meas;
                            }
                        }
                    }

                    if (ok) {
                        atx.commit();
                        tx.commit();
                        if (applied_bufs > 0 || applied_clone > 0 ||
                            applied_restruct > 0) {
                            ensureSupplies();
                        }
                        second_committed += applied_seconds;
                        if (selected.size() == 1) {
                            const auto& sp = proposals[selected[0]];
                            if (sp.slack_bucket == 0) {
                                calibrator.observe(
                                    sp.op_class, sp.raw_gain,
                                    double(measured_raw_wns) - wns_before);
                            }
                        }
                        // Invalidate failed-move history on 1..2-hop
                        // neighborhood so newly unlocked neighbors get re-probed!
                        for (uint32_t nid : neighborhood_nets) {
                            failed_op_mask.erase(nid);
                            failed_by_net.erase(nid);
                        }
                        result.after = measured_after;
                        raw_wns = measured_raw_wns;
                        ++design_epoch;
                        ++result.accepted_batches;
                        result.vt_swaps += applied_vt;
                        result.pin_swaps += applied_ps;
                        result.endpoint_ff_swaps += applied_ff;
                        result.side_load_downsizes += applied_ld;
                        result.driver_resizes += applied_rsz;
                        result.compound_resizes += applied_cpair;
                        result.chain_resizes += applied_chain;
                        result.unbuffered_nets += applied_unbuf;
                        result.tree_rebuffers += applied_tree_rebuf;
                        result.inverter_pairs += applied_inv_pair;
                        result.cloned_gates += applied_clone;
                        result.logic_restructures += applied_restruct;
                        result.gate_moves += applied_gmove;
                        result.inserted_buffers += applied_bufs;
                        result.net_buffer_delta += applied_net_buf_delta;
                        result.joint_dap_commits += applied_dap;
                        used_area_growing_resizes += applied_area_growing;
                        last_wave_edits = edits_done;
                        if (!batch_zero_disp) {
                            any_displacement_edits = true;
                        }
                        switch (cfg.phase) {
                            case ConePhaseKind::ZeroDispPrepass:
                                ++result.zero_disp_commits;
                                break;
                            case ConePhaseKind::WideBandPass:
                                ++result.wide_band_commits;
                                break;
                            case ConePhaseKind::TnsBandPass:
                                ++result.tns_band_commits;
                                break;
                            case ConePhaseKind::WnsFocusPass:
                                ++result.wns_focus_commits;
                                break;
                            case ConePhaseKind::PostLegalizePolish:
                                ++result.polish_commits;
                                break;
                        }
                        if (trace_cone_opt) {
                            spdlog::info(
                                "  [TRACE ACC] ph={} row={} sel={} (vt={} ps={} ff={} ld={} rsz={} "
                                "cp={} ch={} ub={} tr={} cl={} bf={} gm={}) "
                                "dWNS={:+.2f}ps dTNS={:+.2f}ps -> WNS={:.4f}ns TNS={:.2f}ns",
                                int(cfg.phase), int(cfg.row), selected.size(),
                                applied_vt, applied_ps, applied_ff, applied_ld,
                                applied_rsz, applied_cpair, applied_chain,
                                applied_unbuf, applied_tree_rebuf, applied_clone,
                                applied_bufs, applied_gmove,
                                (double(measured_raw_wns) - wns_before) * 1e12,
                                (double(measured_after.setup_tns) - tns_before) * 1e12,
                                double(measured_raw_wns) * 1e9,
                                double(measured_after.setup_tns) * 1e9);
                        }
                        return true;
                    }

                    // WNS-Path Culprit Pruning: BEFORE rolling back the batch,
                    // inspect OpenSTA's live post-batch worst failing path(s)
                    // to pinpoint the exact proposal(s) in `selected` that
                    // regressed WNS (either directly or via upstream fanin
                    // loading), so we drop only the 1..3 culprits instead of
                    // rejecting all 30..50 winning moves in the batch!
                    std::vector<size_t> culprit_indices;
                    const bool wns_regressed_reject =
                        (std::string_view(q_reason) == "wns" ||
                         std::string_view(q_reason) == "floor" ||
                         (inspected_this_trial &&
                          double(measured_raw_wns) < wns_before - double(noise)));
                    const double worst_post_wns =
                        std::min(double(quick.setup_wns),
                                 double(measured_raw_wns));
                    if (selected.size() >= 2u &&
                        culprit_prunes < kMaxCulpritPrunes &&
                        wns_regressed_reject &&
                        worst_post_wns < wns_before - 0.5 * double(noise)) {
                        auto* netw = sta->getDbNetwork();
                        sta::StringSeq groups;
                        const auto ends = sta->findPathEnds(
                            nullptr, nullptr, nullptr, false, sta->scenes(),
                            sta::MinMaxAll::max(), /*group_path_count=*/2,
                            /*endpoint_path_count=*/1, true, false,
                            -detail::kInf, 0.0f, true, groups, true, false,
                            false, false, false, false);
                        std::unordered_set<uint32_t> path_inst_ids;
                        std::unordered_set<uint32_t> path_net_ids;
                        for (auto* end : ends) {
                            if (!end) {
                                continue;
                            }
                            const double es = double(end->slack(sta));
                            if (!std::isfinite(es) ||
                                es >= wns_before - 0.5 * double(noise)) {
                                continue;
                            }
                            sta::PathExpanded expanded(end->path(), sta);
                            for (size_t k = expanded.startIndex();
                                 k < expanded.size(); ++k) {
                                const auto* pin = expanded.path(k)->pin(sta);
                                if (!pin) {
                                    continue;
                                }
                                auto* obj = netw->staToDb(pin);
                                if (!obj) {
                                    continue;
                                }
                                if (obj->getObjectType() == odb::dbITermObj) {
                                    auto* it = static_cast<odb::dbITerm*>(obj);
                                    if (auto* inst = it->getInst()) {
                                        path_inst_ids.insert(inst->getId());
                                    }
                                    if (auto* n = it->getNet();
                                        n && !n->isSpecial()) {
                                        path_net_ids.insert(n->getId());
                                    }
                                } else if (obj->getObjectType() ==
                                           odb::dbBTermObj) {
                                    if (auto* n =
                                            static_cast<odb::dbBTerm*>(obj)
                                                ->getNet();
                                        n && !n->isSpecial()) {
                                        path_net_ids.insert(n->getId());
                                    }
                                }
                            }
                        }
                        if (!path_inst_ids.empty() || !path_net_ids.empty()) {
                            auto touchesPath = [&](const UnifiedMoveProposal& fp)
                                -> bool {
                                if (fp.driver_net &&
                                    path_net_ids.contains(
                                        fp.driver_net->getId())) {
                                    return true;
                                }
                                if (fp.swap_inst &&
                                    path_inst_ids.contains(
                                        fp.swap_inst->getId())) {
                                    return true;
                                }
                                for (const auto& [un, dc] :
                                     fp.upstream_cap_deltas) {
                                    (void)dc;
                                    if (un &&
                                        path_net_ids.contains(un->getId())) {
                                        return true;
                                    }
                                }
                                for (auto* n : fp.extra_locked_nets) {
                                    if (n &&
                                        path_net_ids.contains(n->getId())) {
                                        return true;
                                    }
                                }
                                for (auto* inst : fp.extra_locked_insts) {
                                    if (inst &&
                                        path_inst_ids.contains(inst->getId())) {
                                        return true;
                                    }
                                }
                                for (const auto& [pi_inst, pi_m] :
                                     fp.polish_resizes) {
                                    (void)pi_m;
                                    if (pi_inst &&
                                        path_inst_ids.contains(
                                            pi_inst->getId())) {
                                        return true;
                                    }
                                }
                                if (fp.pin_swap_plan &&
                                    fp.pin_swap_plan->inst &&
                                    path_inst_ids.contains(
                                        fp.pin_swap_plan->inst->getId())) {
                                    return true;
                                }
                                if (fp.gate_move_plan &&
                                    fp.gate_move_plan->inst &&
                                    path_inst_ids.contains(
                                        fp.gate_move_plan->inst->getId())) {
                                    return true;
                                }
                                if (fp.compound_pair_plan) {
                                    if ((fp.compound_pair_plan->prev_inst &&
                                         path_inst_ids.contains(
                                             fp.compound_pair_plan->prev_inst
                                                 ->getId())) ||
                                        (fp.compound_pair_plan->cur_inst &&
                                         path_inst_ids.contains(
                                             fp.compound_pair_plan->cur_inst
                                                 ->getId()))) {
                                        return true;
                                    }
                                }
                                if (fp.chain_resize_plan) {
                                    for (const auto& rep :
                                         fp.chain_resize_plan->replacements) {
                                        if (rep.instance &&
                                            path_inst_ids.contains(
                                                rep.instance->getId())) {
                                            return true;
                                        }
                                    }
                                }
                                return false;
                            };
                            for (size_t si : selected) {
                                if (touchesPath(proposals[si])) {
                                    culprit_indices.push_back(si);
                                }
                            }
                        }
                    }

                    tx.rollback();
                    atx.rollback();
                    // Immediately flush incremental GR/parasitics after undoEco
                    // (matching OpenROAD Resizer::journalRestore) so OpenDB's
                    // restored dbGuides are consumed while pins still match,
                    // preventing GRT-0304 / EST-0026 guide-mismatch corruption!
                    // Skip findAllArrivals/findRequireds until inspect() or wave exit!
                    runRefreshRollback();
                    dirty_net_ids.insert(saved_dirty_nets.begin(),
                                         saved_dirty_nets.end());
                    dirty_inst_ids.insert(saved_dirty_insts.begin(),
                                          saved_dirty_insts.end());
                    if (inspected_this_trial || batch_deleted_objects) {
                        if (batch_untracked_deletes) {
                            need_full_analysis = true;
                        }
                        inspect(result.after, &raw_wns);
                    } else {
                        dirty_net_ids.insert(pre_trial_dirty_nets.begin(),
                                             pre_trial_dirty_nets.end());
                        dirty_inst_ids.insert(pre_trial_dirty_insts.begin(),
                                              pre_trial_dirty_insts.end());
                    }
                    if (batch_topo_mutated) {
                        ++design_epoch;
                    }
                    ++result.rejected_batches;

                    const bool flat_zero_nogain =
                        (std::string_view(q_reason) == "nogain" &&
                         std::abs(double(quick.setup_wns) - wns_before) <
                             0.2 * double(noise) &&
                         std::abs(double(quick.setup_tns) - tns_before) <
                             double(noise));
                    // A singleton loss identifies its action, not the whole
                    // class. Try its shortlisted sibling within the wave budget.
                    if (class_top2 && selected.size() == 1) {
                        const auto i = selected.front();
                        const auto& rejected = proposals[i];
                        if (rejected.driver_net && rejected.slack_bucket <= 1) {
                            for (size_t j = 0; j < proposals.size(); ++j) {
                                const auto& other = proposals[j];
                                if (other.driver_net == rejected.driver_net &&
                                    other.op_class == rejected.op_class &&
                                    other.action_key != rejected.action_key &&
                                    !wave_excluded_props.contains(j) &&
                                    !tried_sets.contains(std::vector<size_t>{j})) {
                                    failed_by_net[rejected.driver_net->getId()].insert(rejected.action_key);
                                    wave_excluded_props.insert(i);
                                    worklist.emplace_back(j, j + 1);
                                    ++second_retried;
                                    break;
                                }
                            }
                            if (wave_excluded_props.contains(i)) continue;
                        }
                    }
                    if (selected.size() == 1 || flat_zero_nogain) {
                        ++single_rejects;
                        for (size_t si : selected) {
                            wave_excluded_props.insert(si);
                            const auto& fp = proposals[si];
                            if (fp.driver_net) {
                                if (auto* vn = odb::dbNet::getValidNet(
                                        block, fp.driver_net->getId())) {
                                    failed_by_net[vn->getId()].insert(
                                        fp.action_key);
                                    if (fp.op_class !=
                                            ConeOpClass::DriverResize &&
                                        fp.op_class != ConeOpClass::ZeroAreaVt) {
                                        failed_op_mask[vn->getId()] |=
                                            opBit(fp.op_class);
                                    }
                                }
                            }
                        }
                    } else if (!culprit_indices.empty() &&
                               culprit_indices.size() < selected.size()) {
                        ++culprit_prunes;
                        const bool quarantine_globally =
                            (culprit_indices.size() <= 4u);
                        for (size_t ci : culprit_indices) {
                            wave_excluded_props.insert(ci);
                            if (quarantine_globally) {
                                const auto& fp = proposals[ci];
                                if (fp.driver_net) {
                                    if (auto* vn = odb::dbNet::getValidNet(
                                            block, fp.driver_net->getId())) {
                                        failed_by_net[vn->getId()].insert(
                                            fp.action_key);
                                    }
                                }
                            }
                        }
                        // Retry the exact same slice with the 1..K culprits
                        // surgically excluded, preserving all other winners!
                        worklist.emplace_back(lo, hi);
                    } else if (selected.size() > 1 && halvings < kMaxHalvings) {
                        ++halvings;
                        // Bisect at the midpoint of the ACTUALLY SELECTED subset
                        // (restored to proposal-rank order, since `selected` was
                        // re-sorted by topo_level before commit!).
                        auto sel_ord = selected;
                        std::sort(sel_ord.begin(), sel_ord.end());
                        const size_t split_idx = sel_ord[sel_ord.size() / 2];
                        const size_t last_hi =
                            std::min(hi, sel_ord.back() + 1);
                        if (split_idx > sel_ord.front() && split_idx < last_hi) {
                            worklist.emplace_back(split_idx, last_hi);
                            worklist.emplace_back(sel_ord.front(), split_idx);
                        } else if (hi - lo > 1) {
                            const size_t mid = lo + (hi - lo) / 2;
                            worklist.emplace_back(mid, hi);
                            worklist.emplace_back(lo, mid);
                        } else {
                            ++single_rejects;
                        }
                    } else {
                        ++single_rejects;
                        // If a small failing prefix exhausted halvings with a
                        // hard regression, quarantine its highest-ranked suspect
                        // so the next wave doesn't loop on the exact same move.
                        if (!selected.empty() &&
                            double(quick.setup_wns) <
                                wns_before - 3.0 * double(noise)) {
                            const size_t lead_i = *std::min_element(
                                selected.begin(), selected.end());
                            const auto& fp = proposals[lead_i];
                            if (fp.driver_net) {
                                if (auto* vn = odb::dbNet::getValidNet(
                                        block, fp.driver_net->getId())) {
                                    failed_by_net[vn->getId()].insert(
                                        fp.action_key);
                                }
                            }
                        }
                    }
                } catch (const std::exception& err) {
                    result.message = err.what();
                    if (tx.active()) {
                        tx.rollback();
                    }
                    atx.rollback();
                    need_full_analysis = true;
                    stale_timing = true;
                    runRefresh(/*restoring=*/true);
                    inspect(result.after, &raw_wns);
                    ++design_epoch;
                    return false;
                }
            }

            if (stale_timing) {
                runRefresh(/*restoring=*/true);
                inspect(result.after, &raw_wns);
            } else {
                ensureCacheSynced();
            }
            return false;
        };

        // =====================================================================
        // Clean Unified DRV Repair Helper (resize first; 1 LVT buffer ONLY if
        // max-drive-locked on a real DRV-violating net!)
        // =====================================================================
        const auto runCleanDrvRepair = [&](bool allow_width_growth,
                                           bool allow_max_drive_buffer,
                                           float ratio_threshold = 1.0f) {
            if (!options.common.actions.resize &&
                !options.common.actions.buffer) {
                return;
            }
            const unsigned max_passes = allow_width_growth ? 3u : 4u;
            for (unsigned pass = 0; pass < max_passes; ++pass) {
                ensureCacheSynced();
                const unsigned cur_drv = result.after.total_slew_violations +
                                         result.after.total_cap_violations;
                if (cur_drv == 0 &&
                    (ratio_threshold >= 1.0f || pass >= 2u)) {
                    break;
                }
                struct ViolEntry {
                    odb::dbNet* net = nullptr;
                    float ratio = 0.0f;
                    float slack = 0.0f;
                };
                std::vector<ViolEntry> viols;
                auto* network = sta->getDbNetwork();
                analysis.forEachCachedNetState([&](const NetState& st) {
                    if (!st.driver || !st.net) {
                        return;
                    }
                    const float r = std::max(st.slew_ratio, st.cap_ratio);
                    if (r <= ratio_threshold) {
                        return;
                    }
                    const float s = float(sta->slack(
                        network->dbToSta(st.driver),
                        sta::RiseFallBoth::riseFall(), sta->scenes(),
                        sta::MinMax::max()));
                    const float eff_s = std::isfinite(s) ? s : 0.0f;
                    // For proactive near-DRV cushion (cur_drv==0 && ratio<1),
                    // skip WNS-tight nets unless severely loaded (>= 0.90x limit).
                    if (cur_drv == 0u && r < 0.90f &&
                        eff_s < raw_wns + 0.83f * d_std) {
                        return;
                    }
                    viols.push_back({st.net, r, eff_s});
                });
                if (viols.empty()) {
                    break;
                }
                std::sort(viols.begin(), viols.end(),
                          [](const ViolEntry& a, const ViolEntry& b) {
                              if (a.ratio != b.ratio) {
                                  return a.ratio > b.ratio;
                              }
                              return a.slack < b.slack;
                          });

                // (A) Resize pass for all upsizable DRV violators:
                std::unordered_set<odb::dbNet*> max_drive_locked_nets;
                if (options.common.actions.resize) {
                    const auto& n2s = analysis.cachedNetToState();
                    std::vector<std::pair<odb::dbInst*, odb::dbMaster*>> pairs;
                    std::vector<std::pair<odb::dbInst*, odb::dbMaster*>> pos_pairs;
                    std::unordered_set<odb::dbInst*> used;
                    double added_a = 0.0;
                    const size_t max_drv_pairs =
                        allow_width_growth ? (large_design ? 128u : 96u) : 256u;
                    for (const auto& v : viols) {
                        if (pairs.size() >= max_drv_pairs) {
                            break;
                        }
                        const auto it = n2s.find(v.net);
                        if (it == n2s.end() || !it->second ||
                            !it->second->driver) {
                            continue;
                        }
                        const NetState& st = *it->second;
                        auto* inst = st.driver->getInst();
                        if (!inst || used.contains(inst) || inst->isFixed() ||
                            inst->isDoNotTouch() ||
                            analysis.resizeExcluded(inst)) {
                            continue;
                        }
                        auto* orig_m = inst->getMaster();
                        const auto orig_mod = analysis.driverModel(st);
                        if (!orig_mod.cell || !orig_mod.output ||
                            (orig_mod.cell->hasSequentials() &&
                             !options.common.allow_sequential_resize)) {
                            continue;
                        }
                        const CellModel* best_c = nullptr;
                        float best_sc = v.ratio - 0.005f;
                        for (const auto* cm :
                             cells.jointResize(st, false, false)) {
                            if (!cm || !cm->master || !cm->cell ||
                                cm->master == orig_m ||
                                (!allow_width_growth &&
                                 cm->master->getWidth() > orig_m->getWidth()) ||
                                cm->master->getHeight() != orig_m->getHeight() ||
                                cm->master->getSite() != orig_m->getSite() ||
                                result.after.area + added_a +
                                        (cm->area - orig_mod.area) >
                                    area_limit) {
                                continue;
                            }
                            CellModel em = *cm;
                            em.output = cm->cell->findLibertyPort(
                                st.driver->getMTerm()->getConstName());
                            if (!em.output) {
                                continue;
                            }
                            float mc = detail::kInf;
                            bool lok = false;
                            em.output->capacitanceLimit(sta::MinMax::max(), mc,
                                                        lok);
                            const auto [nd, ns] = analysis.predictedTiming(
                                em, st.capacitance, st.input_slew);
                            if (!std::isfinite(nd) || !std::isfinite(ns)) {
                                continue;
                            }
                            const float nr_s =
                                (std::isfinite(st.slew_limit) &&
                                 st.slew_limit > 0.0f)
                                    ? (ns / st.slew_limit)
                                    : 0.0f;
                            const float nr_c =
                                (lok && mc > 0.0f && std::isfinite(mc))
                                    ? (st.capacitance / mc)
                                    : 0.0f;
                            const float nr = std::max(nr_s, nr_c);
                            const float sc =
                                (nr <= 0.85f)
                                    ? (0.85f +
                                       0.01f *
                                           float(cm->area /
                                                 tech_scale.a_typ_dbu2))
                                    : nr;
                            if (nr < v.ratio - 0.005f && sc < best_sc) {
                                best_sc = sc;
                                best_c = cm;
                            }
                        }
                        if (best_c) {
                            used.insert(inst);
                            added_a += (best_c->area - orig_mod.area);
                            pairs.emplace_back(inst, best_c->master);
                            if (v.slack >= 0.0f) {
                                pos_pairs.emplace_back(inst, best_c->master);
                            }
                        } else if (allow_width_growth && v.ratio >= 0.88f) {
                            max_drive_locked_nets.insert(st.net);
                        }
                    }

                    const auto tryDrvBatch =
                        [&](const std::vector<
                            std::pair<odb::dbInst*, odb::dbMaster*>>& batch)
                        -> bool {
                        if (batch.empty()) {
                            return false;
                        }
                        EcoTransaction drv_tx(block);
                        ScopedAbacusTx drv_atx(&inc_abacus);
                        bool grew = false;
                        unsigned applied = 0;
                        for (auto [inst, m] : batch) {
                            auto* old_m = inst->getMaster();
                            grew |= (m->getWidth() > old_m->getWidth());
                            if (replaceCell({inst, m})) {
                                resizeInAbacus(inst, old_m, m);
                                markInstDirty(inst);
                                ++applied;
                            }
                        }
                        if (applied == 0u) {
                            drv_atx.rollback();
                            return false;
                        }
                        flushAbacusMoves();
                        const auto s_dn = dirty_net_ids;
                        const auto s_di = dirty_inst_ids;
                        drv_tx.suspend();
                        runRefresh(/*restoring=*/false);
                        DesignMetrics m_after;
                        float w_after = raw_wns;
                        inspect(m_after, &w_after);
                        const unsigned a_drv = m_after.total_slew_violations +
                                               m_after.total_cap_violations;
                        const float w_tol = allow_width_growth
                                                ? (0.20f * d_std)
                                                : (0.067f * d_std);
                        const float t_tol = tech_scale.tnsFloor(
                            2.50f, 0.005f, result.after.setup_tns);
                        const float pro_t_tol = tech_scale.tnsFloor(
                            0.83f, 0.0005f, result.after.setup_tns);
                        const bool drv_ok =
                            (cur_drv > 0u)
                                ? (a_drv < cur_drv)
                                : (a_drv == 0u &&
                                   w_after + 2.0f * noise >= raw_wns &&
                                   m_after.setup_tns + pro_t_tol >=
                                       result.after.setup_tns);
                        if (drv_ok && w_after + w_tol >= raw_wns &&
                            m_after.setup_tns + t_tol >=
                                result.after.setup_tns &&
                            (!options.common.tolerances.check_hold ||
                             m_after.hold_wns +
                                     options.common.tolerances.wns_absolute >=
                                 result.after.hold_wns)) {
                            drv_atx.commit();
                            drv_tx.commit();
                            result.driver_resizes += applied;
                            any_displacement_edits |= grew;
                            result.after = m_after;
                            raw_wns = w_after;
                            ++design_epoch;
                            return true;
                        }
                        drv_tx.rollback();
                        drv_atx.rollback();
                        dirty_net_ids.insert(s_dn.begin(), s_dn.end());
                        dirty_inst_ids.insert(s_di.begin(), s_di.end());
                        runRefresh(/*restoring=*/true);
                        inspect(result.after, &raw_wns);
                        return false;
                    };

                    if (!pairs.empty()) {
                        if (tryDrvBatch(pairs)) {
                            continue;
                        }
                        if (cur_drv == 0u && !pos_pairs.empty() &&
                            pos_pairs.size() < pairs.size() &&
                            tryDrvBatch(pos_pairs)) {
                            continue;
                        }
                        const auto& chunk_src =
                            (cur_drv == 0u && !pos_pairs.empty()) ? pos_pairs
                                                                  : pairs;
                        if (chunk_src.size() >= 8u) {
                            const size_t n_chunks =
                                chunk_src.size() >= 24u ? 4u : 2u;
                            bool any_chunk = false;
                            for (size_t ci = 0; ci < n_chunks; ++ci) {
                                const size_t b0 =
                                    (ci * chunk_src.size()) / n_chunks;
                                const size_t b1 =
                                    ((ci + 1u) * chunk_src.size()) / n_chunks;
                                if (b1 > b0) {
                                    std::vector<
                                        std::pair<odb::dbInst*, odb::dbMaster*>>
                                        sub(chunk_src.begin() +
                                                static_cast<ptrdiff_t>(b0),
                                            chunk_src.begin() +
                                                static_cast<ptrdiff_t>(b1));
                                    any_chunk |= tryDrvBatch(sub);
                                }
                            }
                            if (any_chunk) {
                                continue;
                            }
                        }
                        const float w_tol = allow_width_growth
                                                ? (0.20f * d_std)
                                                : (0.067f * d_std);
                        const float t_tol = tech_scale.tnsFloor(
                            2.50f, 0.005f, result.after.setup_tns);
                        // Single-edit fallback for top critical violators (or
                        // proactive positive-slack near-DRV cushion pins!):
                        const auto& single_src =
                            (cur_drv == 0u && !pos_pairs.empty()) ? pos_pairs
                                                                  : pairs;
                        if (allow_width_growth && !single_src.empty() &&
                            (single_src.size() > 1u || cur_drv == 0u)) {
                            const size_t lim = std::min<size_t>(
                                single_src.size(), large_design ? 24u : 12u);
                            for (size_t k = 0; k < lim; ++k) {
                                auto [s_inst, s_m] = single_src[k];
                                if (!s_inst || !s_m ||
                                    s_inst->getMaster() == s_m) {
                                    continue;
                                }
                                EcoTransaction stx(block);
                                ScopedAbacusTx satx(&inc_abacus);
                                auto* s_old_m = s_inst->getMaster();
                                const bool sgrew =
                                    s_m->getWidth() > s_old_m->getWidth();
                                if (!replaceCell({s_inst, s_m})) {
                                    stx.rollback();
                                    satx.rollback();
                                    continue;
                                }
                                resizeInAbacus(s_inst, s_old_m, s_m);
                                flushAbacusMoves();
                                markInstDirty(s_inst);
                                const auto sd = dirty_net_ids;
                                const auto si = dirty_inst_ids;
                                stx.suspend();
                                runRefresh(/*restoring=*/false);
                                DesignMetrics sm;
                                float sw = raw_wns;
                                inspect(sm, &sw);
                                const unsigned sd_after =
                                    sm.total_slew_violations +
                                    sm.total_cap_violations;
                                const unsigned sd_cur =
                                    result.after.total_slew_violations +
                                    result.after.total_cap_violations;
                                const bool single_drv_ok =
                                    (sd_cur > 0u)
                                        ? (sd_after < sd_cur)
                                        : (sd_after == 0u &&
                                           sw + 2.0f * noise >= raw_wns &&
                                           sm.setup_tns + 0.33f * d_std >=
                                               result.after.setup_tns);
                                if (single_drv_ok && sw + w_tol >= raw_wns &&
                                    sm.setup_tns + t_tol >=
                                        result.after.setup_tns &&
                                    (!options.common.tolerances.check_hold ||
                                     sm.hold_wns +
                                             options.common.tolerances
                                                 .wns_absolute >=
                                         result.after.hold_wns)) {
                                    satx.commit();
                                    stx.commit();
                                    ++result.driver_resizes;
                                    any_displacement_edits |= sgrew;
                                    result.after = sm;
                                    raw_wns = sw;
                                    ++design_epoch;
                                } else {
                                    stx.rollback();
                                    satx.rollback();
                                    dirty_net_ids.insert(sd.begin(), sd.end());
                                    dirty_inst_ids.insert(si.begin(), si.end());
                                    runRefresh(/*restoring=*/true);
                                    inspect(result.after, &raw_wns);
                                }
                            }
                        }
                        }
                    }

                // (B) Max-drive DRV repeater buffer (up to 4 violating nets):
                if (allow_max_drive_buffer && allow_width_growth &&
                    options.common.actions.buffer) {
                    const std::optional<unsigned> drv_buf_cap =
                        eff_max_inserted_buffers
                            ? std::optional<unsigned>(std::min(
                                  *eff_max_inserted_buffers + 6u,
                                  options.max_inserted_buffers.value_or(
                                      *eff_max_inserted_buffers + 6u)))
                            : options.max_inserted_buffers;
                    std::vector<const CellModel*> lvt_bufs;
                    int max_vt = -1;
                    for (const auto& b : analysis.bufferChoices()) {
                        if (!b.master || !b.cell || !b.input || !b.output ||
                            isDelayCellName(b.master->getName())) {
                            continue;
                        }
                        max_vt = std::max(max_vt, analysis.vtRank(b.cell));
                    }
                    for (const auto& b : analysis.bufferChoices()) {
                        if (!b.master || !b.cell || !b.input || !b.output ||
                            isDelayCellName(b.master->getName())) {
                            continue;
                        }
                        if (!analysis.hasVtGroups() ||
                            analysis.vtRank(b.cell) == max_vt) {
                            lvt_bufs.push_back(&b);
                        }
                    }
                    std::sort(lvt_bufs.begin(), lvt_bufs.end(),
                              [](const CellModel* a, const CellModel* b) {
                                  return a->max_cap < b->max_cap;
                              });

                    auto* sdc = sta->cmdMode()->sdc();
                    const unsigned max_buf_per_pass = 6u;
                    unsigned buffered = 0;
                    for (const auto& v : viols) {
                        if (buffered >= max_buf_per_pass || lvt_bufs.empty() ||
                            remainingBufferBudget(drv_buf_cap,
                                                  result.inserted_buffers) ==
                                0) {
                            break;
                        }
                        const auto& drv_n2s = analysis.cachedNetToState();
                        const auto drv_it = drv_n2s.find(v.net);
                        const NetState* cur_st =
                            (drv_it != drv_n2s.end()) ? drv_it->second : nullptr;
                        if (!cur_st || !cur_st->driver ||
                            cur_st->loads.empty() ||
                            !isEditableDrivenSignalNet(cur_st->net) ||
                            sdc->isConstrained(network->dbToSta(cur_st->net))) {
                            continue;
                        }
                        const float old_r =
                            std::max(cur_st->slew_ratio, cur_st->cap_ratio);
                        const bool proactive_locked =
                            (signoff_gr_iters < 50 && old_r <= 1.0f &&
                             old_r >= 0.90f &&
                             max_drive_locked_nets.contains(cur_st->net));
                        if (old_r <= 1.0f && !proactive_locked) {
                            continue;
                        }
                        bool mod_net = false;
                        for (const auto& ld : cur_st->loads) {
                            if (ld.term->getObjectType() == odb::dbITermObj &&
                                static_cast<odb::dbITerm*>(ld.term)
                                        ->getModNet() != nullptr) {
                                mod_net = true;
                                break;
                            }
                        }
                        if (mod_net) {
                            continue;
                        }
                        const float orig_mc =
                            (cur_st->cap_ratio > 1e-4f &&
                             cur_st->capacitance > 0.0f)
                                ? (cur_st->capacitance / cur_st->cap_ratio)
                                : 0.0f;
                        const CellModel* chosen = nullptr;
                        for (const auto* bm : lvt_bufs) {
                            if (bm->max_cap >=
                                std::max(2.0f * cur_st->capacitance,
                                         1.8f * orig_mc)) {
                                chosen = bm;
                                break;
                            }
                        }
                        if (!chosen) {
                            chosen = lvt_bufs.back();
                        }
                        if (!chosen || chosen->max_cap <= orig_mc * 1.4f ||
                            result.after.area + chosen->area > area_limit) {
                            continue;
                        }

                        int dx = 0, dy = 0;
                        cur_st->driver->getInst()->getLocation(dx, dy);
                        double sx = 0.0, sy = 0.0;
                        BufferTreePlan bplan;
                        bplan.net = cur_st->net;
                        BufferTreeNode node;
                        node.master = chosen->master;
                        for (const auto& ld : cur_st->loads) {
                            sx += double(ld.x);
                            sy += double(ld.y);
                            node.loads.push_back(ld.term);
                        }
                        node.location.x = static_cast<int>(std::llround(
                            0.70 * double(dx) +
                            0.30 * (sx / double(cur_st->loads.size()))));
                        node.location.y = static_cast<int>(std::llround(
                            0.70 * double(dy) +
                            0.30 * (sy / double(cur_st->loads.size()))));
                        bplan.nodes.push_back(std::move(node));

                        EcoTransaction btx(block);
                        ScopedAbacusTx batx(&inc_abacus);
                        BufferInsertionOptions naming;
                        naming.buffer_name_prefix =
                            "co_drv_" + std::to_string(buf_naming_seq);
                        naming.net_name_prefix =
                            "co_drv_net_" + std::to_string(buf_naming_seq++);
                        BufferTreeEdits edit_res;
                        try {
                            edit_res = applyBufferTree(bplan, naming);
                        } catch (const std::exception& exc) {
                            spdlog::debug(
                                "ConeOpt DRV cleanup skipped buffer tree on net {}: {}",
                                bplan.net ? bplan.net->getName() : "<null>",
                                exc.what());
                            batx.rollback();
                            btx.rollback();
                            continue;
                        }
                        if (edit_res.insertions.empty()) {
                            batx.rollback();
                            btx.rollback();
                            continue;
                        }
                        const auto sd = dirty_net_ids;
                        const auto si = dirty_inst_ids;
                        for (const auto& ins : edit_res.insertions) {
                            if (ins.buffer) {
                                placeNewInAbacus(ins.buffer);
                                markInstDirty(ins.buffer);
                            }
                            if (ins.input_net) {
                                markNetDirty(ins.input_net);
                            }
                            if (ins.output_net) {
                                markNetDirty(ins.output_net);
                            }
                            for (auto* an : ins.affected_nets) {
                                markNetDirty(an);
                            }
                        }
                        flushAbacusMoves();
                        btx.suspend();
                        runRefresh(/*restoring=*/false);
                        DesignMetrics sm;
                        float sw = raw_wns;
                        inspect(sm, &sw);
                        const unsigned sd_cur =
                            result.after.total_slew_violations +
                            result.after.total_cap_violations;
                        const unsigned sd_after =
                            sm.total_slew_violations + sm.total_cap_violations;
                        const float t_tol = tech_scale.tnsFloor(
                            3.33f, 0.005f, result.after.setup_tns);
                        const bool buf_drv_accept =
                            proactive_locked
                                ? (sd_after <= sd_cur &&
                                   sw >= raw_wns + 0.5f * noise &&
                                   sm.setup_tns + 0.15f * d_std >=
                                       result.after.setup_tns)
                                : (sd_after < sd_cur &&
                                   sw + 0.167f * d_std >= raw_wns &&
                                   sm.setup_tns + t_tol >=
                                       result.after.setup_tns);
                        if (buf_drv_accept &&
                            sm.total_fanout_violations <=
                                result.after.total_fanout_violations &&
                            (!options.common.tolerances.check_hold ||
                             sm.hold_wns +
                                     options.common.tolerances.wns_absolute >=
                                 result.after.hold_wns)) {
                            batx.commit();
                            btx.commit();
                            result.inserted_buffers += static_cast<unsigned>(
                                edit_res.insertions.size());
                            result.net_buffer_delta += static_cast<int>(
                                edit_res.insertions.size());
                            any_displacement_edits = true;
                            result.after = sm;
                            raw_wns = sw;
                            ++design_epoch;
                            ++buffered;
                        } else {
                            btx.rollback();
                            batx.rollback();
                            dirty_net_ids.insert(sd.begin(), sd.end());
                            dirty_inst_ids.insert(si.begin(), si.end());
                            runRefresh(/*restoring=*/true);
                            inspect(result.after, &raw_wns);
                            ++design_epoch;
                        }
                    }
                }
                break;
            }
        };

        const std::unordered_set<sta::Vertex*> empty_skip;
        const auto startPhaseBudget = [&](unsigned limit,
                                          bool ignore_global = false,
                                          unsigned hard_limit = 0u) {
            phase_trial_used = 0;
            phase_trial_limit = limit;
            phase_trial_hard_limit =
                (hard_limit >= limit) ? hard_limit : limit;
            ignore_global_trial_cap = ignore_global;
        };
        const auto extendPhaseBudget = [&](unsigned bonus) {
            if (bonus > 0u && phase_trial_limit < phase_trial_hard_limit) {
                phase_trial_limit =
                    std::min(phase_trial_hard_limit, phase_trial_limit + bonus);
            }
        };

        // Scale-consistent base trial budgets (no arbitrary 33% slash on
        // >25k-gate blocks; actual runtime is governed by progress-earned
        // extensions and convergence stopping criteria).
        const unsigned eff_banked_trials = options.zero_disp_max_trials;
        const unsigned eff_global_trials = options.wide_band_max_trials;
        const unsigned eff_tns_trials = options.tns_band_max_trials;
        const unsigned eff_wns_trials = options.wns_focus_max_trials;
        const unsigned eff_polish_trials = options.polish_max_trials;

        // =====================================================================
        // Phase 0: Zero-Displacement Pre-Pass (Live GR Parasitics)
        //   0A: Row::ZeroDispVt (pure VT sweep — zero FastRoute rip-up!)
        //   0B: Row::FastSize (same-footprint resize)
        //   0C: Row::FastSize (zero-disp PinSwap)
        //   0D: Row::StarFlatten (compact zero-area daisy-chain collapse)
        // =====================================================================
        startPhaseBudget(eff_banked_trials);
        if (options.run_zero_disp_prepass && raw_wns < 0.0f &&
            trialsAvailable()) {
            WaveConfig zcfg;
            zcfg.phase = ConePhaseKind::ZeroDispPrepass;
            zcfg.row = ConeWaveKind::ZeroDispVt;
            zcfg.effective_target = 0.0f;
            zcfg.bucket_width = 0.60f * d_std;
            zcfg.roi_cutoff = 0.012 * double(d_std);
            zcfg.min_gain = std::max(options.min_improvement, 0.012f * d_std);
            zcfg.zero_displacement_only = true;
            zcfg.batch_limit =
                large_design
                    ? std::clamp<unsigned>(movable_insts / 120u, 192u, 1024u)
                    : 96u;
            zcfg.max_driver_probes =
                large_design
                    ? std::clamp<unsigned>(movable_insts / 8u, 4096u, 16384u)
                    : 2048u;

            for (unsigned p = 0;
                 p < 10u && raw_wns < 0.0f && trialsAvailable(); ++p) {
                zcfg.band_width = std::max(2.5f * d_std, std::abs(raw_wns));
                zcfg.max_delta = std::min(0.75f * d_std, 0.35f * zcfg.band_width);
                zcfg.max_wave_gain =
                    std::max(1.0f * d_std, 0.90f * zcfg.band_width);
                zcfg.wns_guard_floor = raw_wns - 0.10f * d_std;
                bool built = false;
                if (!runConeOptWave(zcfg, active_cone, empty_skip, built)) {
                    break;
                }
            }

            zcfg.row = ConeWaveKind::FastSize;
            zcfg.allow_pin_rewire = false;
            zcfg.roi_cutoff = 0.016 * double(d_std);
            zcfg.batch_limit = large_design ? 160u : 80u;
            zcfg.max_driver_probes = large_design ? 1536u : 768u;
            float banked_best_wns = raw_wns;
            for (unsigned p = 0;
                 p < 5u && raw_wns < 0.0f && trialsAvailable(); ++p) {
                banked_best_wns = std::max(banked_best_wns, raw_wns);
                zcfg.band_width = std::max(2.0f * d_std, std::abs(raw_wns));
                zcfg.max_delta = std::min(0.75f * d_std, 0.35f * zcfg.band_width);
                zcfg.max_wave_gain =
                    std::max(0.8f * d_std, 0.85f * zcfg.band_width);
                zcfg.wns_guard_floor =
                    std::max(banked_best_wns - 0.65f * d_std,
                             raw_wns - 0.40f * d_std);
                bool built = false;
                if (!runConeOptWave(zcfg, active_cone, empty_skip, built)) {
                    break;
                }
            }

            zcfg.allow_pin_rewire = true;
            zcfg.batch_limit = 16u;
            zcfg.max_driver_probes = 512u;
            for (unsigned p = 0;
                 p < 3u && raw_wns < 0.0f && trialsAvailable(); ++p) {
                zcfg.band_width = std::max(2.0f * d_std, std::abs(raw_wns));
                zcfg.max_delta = std::min(0.65f * d_std, 0.35f * zcfg.band_width);
                zcfg.max_wave_gain =
                    std::max(0.8f * d_std, 0.85f * zcfg.band_width);
                zcfg.wns_guard_floor = raw_wns - 0.15f * d_std;
                bool built = false;
                if (!runConeOptWave(zcfg, active_cone, empty_skip, built)) {
                    break;
                }
            }
        }

        // Compact zero-area Daisy-Chain Star-Flatten:
        startPhaseBudget(6u, /*ignore_global=*/!options.max_trials.has_value());
        if (!large_design && options.run_wide_band &&
            options.common.actions.buffer && raw_wns < 0.0f &&
            trialsAvailable()) {
            WaveConfig fcfg;
            fcfg.phase = ConePhaseKind::ZeroDispPrepass;
            fcfg.row = ConeWaveKind::StarFlatten;
            fcfg.effective_target = 0.0f;
            fcfg.bucket_width = 0.60f * d_std;
            fcfg.roi_cutoff = 0.015 * double(d_std);
            fcfg.min_gain = std::max(options.min_improvement, 0.25f * d_std);
            fcfg.zero_displacement_only = true;
            fcfg.batch_limit = 4u;
            fcfg.max_driver_probes = 1024u;
            for (unsigned p = 0;
                 p < 3u && raw_wns < 0.0f && trialsAvailable(); ++p) {
                fcfg.band_width = std::max(3.0f * d_std, std::abs(raw_wns));
                fcfg.max_delta = std::min(1.0f * d_std, 0.35f * fcfg.band_width);
                fcfg.max_wave_gain = std::max(1.5f * d_std, fcfg.band_width);
                fcfg.wns_guard_floor =
                    raw_wns - options.common.tolerances.wns_absolute;
                bool built = false;
                if (!runConeOptWave(fcfg, active_cone, empty_skip, built)) {
                    break;
                }
            }
        }

        // =====================================================================
        // Physical Pass 1: WideBandPass + TnsBandPass -> Legalize + Congestion GR
        // =====================================================================
        const DesignMetrics banked_metrics = result.after;
        const float banked_raw_wns = raw_wns;
        const bool use_phase_rollback =
            options.final_legalize && options.rollback_on_legalize_blowup &&
            static_cast<bool>(runtime.prepare);
        std::optional<EcoTransaction> pass1_parent;
        std::optional<ScopedAbacusTx> pass1_atx;
        if (use_phase_rollback) {
            pass1_parent.emplace(block);
            pass1_parent->suspend();
            pass1_atx.emplace(&inc_abacus);
        }
        any_displacement_edits = false;

        // Pre-Wide-Band Weak-Driver / High-Slew Tightening (pre-setup
        // transition repair): eliminate fragile weak launch FFs (high output
        // slew) & high-slew violating weak drivers before WideBandPass so they
        // never amplify under congestion-aware global routing. Up to 2
        // zero-buffer passes, incrementally legalized via IncrementalAbacus.
        if (options.run_wide_band && options.common.actions.resize &&
            raw_wns < 0.0f) {
            auto* network = sta->getDbNetwork();
            const bool severe_setup = raw_wns < -4.16f * d_std;
            const unsigned max_wpasses = severe_setup ? 2u : 1u;
            const float min_sr = severe_setup ? 0.24f : 0.55f;
            const float min_cr = severe_setup ? 0.65f : 0.78f;
            for (unsigned wpass = 0; wpass < max_wpasses && raw_wns < 0.0f;
                 ++wpass) {
                ensureCacheSynced();
                struct WeakCand {
                    const NetState* st = nullptr;
                    float slew_r = 0.0f;
                    float slack = 0.0f;
                    bool is_seq = false;
                };
                std::vector<WeakCand> weak_list;
                analysis.forEachCachedNetState([&](const NetState& st) {
                    if (!st.driver || !st.net) {
                        return;
                    }
                    const float sr = st.slew_ratio;
                    const float cr = st.cap_ratio;
                    if (sr <= min_sr && cr <= min_cr) {
                        return;
                    }
                    auto* inst = st.driver->getInst();
                    if (!inst || inst->isFixed() || inst->isDoNotTouch() ||
                        analysis.resizeExcluded(inst)) {
                        return;
                    }
                    const auto omod = analysis.driverModel(st);
                    if (!omod.cell || !omod.output) {
                        return;
                    }
                    const bool is_seq = omod.cell->hasSequentials();
                    if (is_seq && !options.common.allow_sequential_resize) {
                        return;
                    }
                    if (omod.cell->isClockGate() ||
                        omod.cell->isIsolationCell() ||
                        omod.cell->isLevelShifter()) {
                        return;
                    }
                    const float slk = float(sta->slack(
                        network->dbToSta(st.driver),
                        sta::RiseFallBoth::riseFall(), sta->scenes(),
                        sta::MinMax::max()));
                    if (!std::isfinite(slk) || slk >= -0.167f * d_std) {
                        return;
                    }
                    // For moderate slew (0.24..0.35), require significant
                    // setup violation (<-0.83*d_fo4) so we don't bloat near-met nets.
                    if (sr <= 0.35f && cr <= 0.65f && slk >= -0.83f * d_std) {
                        return;
                    }
                    weak_list.push_back({&st, std::max(sr, cr), slk, is_seq});
                });
                if (weak_list.empty()) {
                    break;
                }
                std::sort(weak_list.begin(), weak_list.end(),
                          [](const WeakCand& a, const WeakCand& b) {
                              if (a.is_seq != b.is_seq) {
                                  return a.is_seq > b.is_seq;
                              }
                              if (a.slew_r != b.slew_r) {
                                  return a.slew_r > b.slew_r;
                              }
                              return a.slack < b.slack;
                          });
                std::vector<std::pair<odb::dbInst*, odb::dbMaster*>> all_pairs;
                std::vector<std::pair<odb::dbInst*, odb::dbMaster*>> seq_pairs;
                std::unordered_set<odb::dbInst*> used_w;
                double added_a = 0.0;
                const size_t max_weak = large_design ? 128u : 240u;
                for (const auto& w : weak_list) {
                    if (all_pairs.size() >= max_weak) {
                        break;
                    }
                    const NetState& st = *w.st;
                    auto* inst = st.driver->getInst();
                    if (!used_w.insert(inst).second) {
                        continue;
                    }
                    auto* orig_m = inst->getMaster();
                    const auto omod = analysis.driverModel(st);
                    const int orig_vt = analysis.vtRank(omod.cell);
                    // Protect negative-slack D/input nets from heavy loading:
                    bool has_tight_in = false;
                    for (auto* pin : inst->getITerms()) {
                        if (pin->getIoType() != odb::dbIoType::INPUT ||
                            pin->getSigType().isSupply() || !pin->getNet()) {
                            continue;
                        }
                        const auto* lp =
                            network->libertyPort(network->dbToSta(pin));
                        if (!lp || (w.is_seq && lp->isClock())) {
                            continue;
                        }
                        const float islk = float(sta->slack(
                            network->dbToSta(pin),
                            sta::RiseFallBoth::riseFall(), sta->scenes(),
                            sta::MinMax::max()));
                        if (std::isfinite(islk) &&
                            islk < w.slack - 0.33f * d_std) {
                            has_tight_in = true;
                            break;
                        }
                    }
                    if (has_tight_in) {
                        continue;
                    }
                    float in_slew = st.input_slew;
                    if (w.is_seq && sta->graph()) {
                        float best_clk = 0.0f;
                        bool found_clk = false;
                        for (auto* pin : inst->getITerms()) {
                            if (pin->getIoType() != odb::dbIoType::INPUT) {
                                continue;
                            }
                            auto* sp = network->dbToSta(pin);
                            const auto* port = network->libertyPort(sp);
                            if (!port || !port->isClock()) {
                                continue;
                            }
                            if (auto* v = sta->graph()->pinLoadVertex(sp)) {
                                const float cs = float(sta->slew(
                                    v, sta::RiseFallBoth::riseFall(),
                                    sta->scenes(), sta::MinMax::max()));
                                if (std::isfinite(cs) && cs > 0.0f) {
                                    best_clk = std::max(best_clk, cs);
                                    found_clk = true;
                                }
                            }
                        }
                        if (found_clk) {
                            in_slew = best_clk;
                        }
                    }
                    const CellModel* best_c = nullptr;
                    float best_sc = w.slew_r - 0.04f;
                    for (const auto* cm : cells.jointResize(st, false, false)) {
                        if (!cm || !cm->master || !cm->cell ||
                            cm->master == orig_m ||
                            (analysis.hasVtGroups() &&
                             analysis.vtRank(cm->cell) < orig_vt) ||
                            cm->master->getHeight() != orig_m->getHeight() ||
                            cm->master->getSite() != orig_m->getSite() ||
                            result.after.area + added_a +
                                    (cm->area - omod.area) >
                                area_limit) {
                            continue;
                        }
                        CellModel em = *cm;
                        em.output = cm->cell->findLibertyPort(
                            st.driver->getMTerm()->getConstName());
                        if (!em.output) {
                            continue;
                        }
                        float mc = detail::kInf;
                        bool lok = false;
                        em.output->capacitanceLimit(sta::MinMax::max(), mc,
                                                    lok);
                        const auto [nd, ns] =
                            analysis.predictedTiming(em, st.capacitance, in_slew);
                        if (!std::isfinite(nd) || !std::isfinite(ns)) {
                            continue;
                        }
                        const float nr_s =
                            (std::isfinite(st.slew_limit) &&
                             st.slew_limit > 0.0f)
                                ? (ns / st.slew_limit)
                                : 0.0f;
                        const float nr_c =
                            (lok && mc > 0.0f && std::isfinite(mc))
                                ? (st.capacitance / mc)
                                : 0.0f;
                        const float nr = std::max(nr_s, nr_c);
                        const float sc =
                            (nr <= 0.18f)
                                ? (0.18f +
                                   0.005f * float(cm->area /
                                                  tech_scale.a_typ_dbu2))
                                : nr;
                        if (nr < w.slew_r - 0.04f && sc < best_sc) {
                            best_sc = sc;
                            best_c = cm;
                        }
                    }
                    if (best_c) {
                        added_a += (best_c->area - omod.area);
                        all_pairs.emplace_back(inst, best_c->master);
                        if (w.is_seq) {
                            seq_pairs.emplace_back(inst, best_c->master);
                        }
                    }
                }
                const auto tryWeakBatch =
                    [&](const std::vector<
                        std::pair<odb::dbInst*, odb::dbMaster*>>& batch)
                    -> bool {
                    if (batch.empty()) {
                        return false;
                    }
                    EcoTransaction wtx(block);
                    ScopedAbacusTx watx(&inc_abacus);
                    bool grew = false;
                    unsigned applied = 0;
                    for (auto [inst, m] : batch) {
                        auto* old_m = inst->getMaster();
                        grew |= (m->getWidth() > old_m->getWidth());
                        if (replaceCell({inst, m})) {
                            resizeInAbacus(inst, old_m, m);
                            markInstDirty(inst);
                            ++applied;
                        }
                    }
                    if (applied == 0u) {
                        watx.rollback();
                        return false;
                    }
                    flushAbacusMoves();
                    const auto s_dn = dirty_net_ids;
                    const auto s_di = dirty_inst_ids;
                    wtx.suspend();
                    runRefresh(/*restoring=*/false);
                    DesignMetrics wm;
                    float ww = raw_wns;
                    inspect(wm, &ww);
                    const float wt_tol = tech_scale.tnsFloor(
                        2.50f, 0.003f, result.after.setup_tns);
                    if (ww + 0.133f * d_std >= raw_wns &&
                        wm.setup_tns + wt_tol >= result.after.setup_tns &&
                        (!options.common.tolerances.check_hold ||
                         wm.hold_wns +
                                 options.common.tolerances.wns_absolute >=
                             result.after.hold_wns)) {
                        watx.commit();
                        wtx.commit();
                        result.driver_resizes += applied;
                        any_displacement_edits |= grew;
                        if (trace_cone_opt) {
                            spdlog::info(
                                "  [TRACE WEAK-DRV p{}] applied={} "
                                "WNS {:.4f}->{:.4f}ns TNS {:.2f}->{:.2f}ns",
                                wpass, applied, double(raw_wns) * 1e9,
                                double(ww) * 1e9,
                                double(result.after.setup_tns) * 1e9,
                                double(wm.setup_tns) * 1e9);
                        }
                        result.after = wm;
                        raw_wns = ww;
                        ++design_epoch;
                        return true;
                    }
                    wtx.rollback();
                    watx.rollback();
                    dirty_net_ids.insert(s_dn.begin(), s_dn.end());
                    dirty_inst_ids.insert(s_di.begin(), s_di.end());
                    runRefresh(/*restoring=*/true);
                    inspect(result.after, &raw_wns);
                    return false;
                };
                bool wok = tryWeakBatch(all_pairs);
                if (!wok && !seq_pairs.empty() &&
                    seq_pairs.size() < all_pairs.size()) {
                    wok = tryWeakBatch(seq_pairs);
                }
                if (!wok || all_pairs.size() < max_weak / 2u) {
                    break;
                }
            }
        }

        // =====================================================================
        // Interleaved AreaRecovery Helper (hotspot whitespace & buffer cleanup):
        //   Shrinks oversized/positive-slack gates & removes redundant buffers,
        //   releasing subrow whitespace in IncrementalAbacus right before the
        //   next optimization or global-routing pass!
        // =====================================================================
        const auto runAreaRecoveryCheckpoint = [&](const char* tag,
                                                   unsigned max_rsz_passes,
                                                   unsigned max_ub_passes,
                                                   bool allow_vt,
                                                   unsigned max_rejs) {
            if (!options.run_area_recovery) {
                return;
            }
            if (stale_timing) {
                runRefresh(/*restoring=*/true);
                inspect(result.after, &raw_wns);
            }
            const double ar_cur_util =
                computePhysicalRowUtilization(block).util;
            const bool dense_starved =
                (ar_cur_util >= 0.90) && (raw_wns < 0.0f);
            AreaRecoveryOptions ropts;
            ropts.common = options.common;
            ropts.run_overdrive_trim = true;
            ropts.run_positive_resize = (max_rsz_passes > 0u);
            ropts.run_delete_buffer = (max_ub_passes > 0u);
            ropts.recover_vt_leakage = allow_vt;
            ropts.slack_floor = dense_starved ? (2.50f * d_std) : (3.50f * d_std);
            ropts.drv_cushion = dense_starved ? 0.72f : 0.50f;
            ropts.max_resize_hpwl_um = area_max_resize_hpwl_um;
            ropts.max_unbuffer_hpwl_um = area_max_unbuffer_hpwl_um;
            ropts.wns_tolerance = 0.5f * noise;
            ropts.tns_tolerance = 5.0f * noise;
            ropts.std_delay_sec = 0.0f;
            ropts.max_overdrive_passes = 1u;
            ropts.max_resize_passes = max_rsz_passes;
            ropts.max_unbuffer_passes = max_ub_passes;
            ropts.resize_batch_size = large_design ? 384u : 256u;
            ropts.unbuffer_batch_size = 28u;
            ropts.max_rejections_per_pass = max_rejs;

            AreaRecoveryRuntime rrt;
            rrt.base = runtime;
            rrt.abacus = inc_abacus.active() ? &inc_abacus : nullptr;
            rrt.refresh = [&](bool restoring) { runRefresh(restoring); };
            rrt.on_inst_modified = [&](odb::dbInst* inst) {
                markInstDirty(inst);
            };
            rrt.on_net_modified = [&](odb::dbNet* net) {
                markNetDirty(net);
            };

            const auto rr =
                AreaRecoveryRepairer::run(block, sta, ropts, rrt);
            result.area_recovery_ms += rr.elapsed_ms;
            if (!rr.ok) {
                spdlog::debug("ConeOpt AreaRecovery [{}] skipped/failed: {}",
                              tag, rr.message);
                return;
            }
            const unsigned total_edits =
                rr.overdrive_resized + rr.area_resized + rr.vt_recovered +
                rr.deleted_buffers;
            if (total_edits > 0u) {
                result.area_recovery_overdrive += rr.overdrive_resized;
                result.area_recovery_resized += rr.area_resized;
                result.area_recovery_deleted_bufs += rr.deleted_buffers;
                result.net_buffer_delta -= static_cast<int>(rr.deleted_buffers);
                if (rr.deleted_buffers > 0u) {
                    need_full_analysis = true;
                }
                inspect(result.after, &raw_wns);
                ++design_epoch;
                const double dbu =
                    std::max(1.0, double(block->getDbUnitsPerMicron()));
                const double dbu2 = dbu * dbu;
                spdlog::info(
                    "ConeOpt AreaRecovery [{}]: od={} rsz={} vt={} del_buf={} "
                    "area {:.1f}->{:.1f}um2 util {:.1f}%->{:.1f}% "
                    "WNS={:.4f}ns TNS={:.2f}ns ({:.2f}s)",
                    tag, rr.overdrive_resized, rr.area_resized, rr.vt_recovered,
                    rr.deleted_buffers, rr.area_before / dbu2,
                    rr.area_after / dbu2, rr.util_before * 100.0,
                    rr.util_after * 100.0, double(raw_wns) * 1e9,
                    double(result.after.setup_tns) * 1e9,
                    rr.elapsed_ms / 1000.0);
            }
        };

        // Phase 1: WideBandPass (FastSize + Sandbox-Verified TopoBreakthrough
        // with Progress-Earned Iteration Budget & Continuous TNS-Ratio ROI
        // Annealing)
        startPhaseBudget(eff_global_trials, /*ignore_global=*/false,
                         eff_global_trials + 60u);
        if (options.run_wide_band && raw_wns < 0.0f && trialsAvailable()) {
            const auto [synth_roi_start, synth_roi_floor] =
                tech_scale.syntheticRoiBounds(0.25, 0.06);
            double roi_cut = synth_roi_start;
            const double roi_floor = synth_roi_floor;
            float global_best_wns = raw_wns;
            unsigned wide_anneal_stage = 0u;
            unsigned wide_iter_budget = 24u;
            constexpr unsigned kWideIterHardCap = 48u;

            for (unsigned iter = 0;
                 iter < wide_iter_budget && raw_wns < 0.0f && trialsAvailable();
                 ++iter) {
                global_best_wns = std::max(global_best_wns, raw_wns);
                const float prev_wns = raw_wns;
                const double prev_tns = std::abs(double(result.after.setup_tns));
                const double cur_chip_util = result.after.area / core_area;
                const float util_min_g =
                    tech_scale.utilizationScaledGain(cur_chip_util, 0.018f,
                                                     0.030f);
                const float bw = std::max(2.5f * d_std, std::abs(raw_wns));
                const float guard =
                    std::max(global_best_wns - 0.90f * d_std,
                             raw_wns - 0.45f * d_std);

                // Row A: Wide FastSize wave (never truncated by heavy topo!)
                const unsigned base_wide_batch =
                    large_design ? std::max(options.swap_batch_size, 96u)
                                 : std::max(options.swap_batch_size, 72u);
                const unsigned eff_wide_batch =
                    (wide_anneal_stage == 0u)
                        ? base_wide_batch
                        : std::max(12u, base_wide_batch / 3u);
                WaveConfig scfg;
                scfg.phase = ConePhaseKind::WideBandPass;
                scfg.row = ConeWaveKind::FastSize;
                scfg.effective_target = 0.0f;
                scfg.band_width = bw;
                scfg.max_delta = std::min(0.85f * d_std, 0.35f * bw);
                scfg.max_wave_gain = std::max(0.8f * d_std, 0.85f * bw);
                scfg.bucket_width = 0.50f * d_std;
                scfg.roi_cutoff = roi_cut;
                scfg.min_gain =
                    std::max(options.min_improvement, util_min_g);
                scfg.wns_guard_floor = guard;
                scfg.batch_limit = eff_wide_batch;
                scfg.max_driver_probes = large_design ? 1536u : 1024u;

                bool built = false;
                bool committed =
                    runConeOptWave(scfg, active_cone, empty_skip, built);

                // Row B: High-throughput Sandbox-Verified TopoBreakthrough wave!
                if (raw_wns < 0.0f && trialsAvailable() &&
                    (!committed || iter % 2u == 1u)) {
                    WaveConfig tcfg = scfg;
                    tcfg.row = ConeWaveKind::TopoBreakthrough;
                    tcfg.allow_pin_rewire = true;
                    tcfg.max_delta = std::min(0.80f * d_std, 0.35f * bw);
                    tcfg.max_wave_gain = std::max(0.7f * d_std, 0.70f * bw);
                    tcfg.batch_limit =
                        (wide_anneal_stage == 0u)
                            ? std::max(options.buffer_batch_size,
                                       large_design ? 18u : 12u)
                            : std::max(4u, options.buffer_batch_size / 2u);
                    tcfg.max_driver_probes = large_design ? 512u : 320u;
                    tcfg.max_buffer_probes = large_design ? 224u : 160u;
                    bool tbuilt = false;
                    committed |=
                        runConeOptWave(tcfg, active_cone, empty_skip, tbuilt);
                }

                if (!committed) {
                    if (roi_cut > roi_floor + 1e-4 * double(noise)) {
                        // Geometric fast-anneal step (x0.25) toward synthetic
                        // floor + grant budget extension for the newly unlocked
                        // ROI tier.
                        roi_cut = std::max(roi_floor, roi_cut * 0.25);
                        wide_iter_budget =
                            std::min(kWideIterHardCap, wide_iter_budget + 2u);
                        continue;
                    }
                    if (wide_anneal_stage == 0u) {
                        // Batch-width annealing fallback before exiting
                        // WideBandPass: avoids 1-strike premature exits on
                        // coupled cones while keeping full convergence!
                        wide_anneal_stage = 1u;
                        wide_iter_budget =
                            std::min(kWideIterHardCap, wide_iter_budget + 3u);
                        clearAllFailedHistory();
                        continue;
                    }
                    break;
                }
                const double cur_tns = std::abs(double(result.after.setup_tns));
                const double tns_ratio =
                    prev_tns > double(noise) ? (cur_tns / prev_tns) : 0.0;
                const float wns_gain = raw_wns - prev_wns;
                // Progress-earned budget extension: keep pushing while TNS
                // drops >= 1% per iteration or WNS advances meaningfully.
                if (tns_ratio < 0.99 || wns_gain >= 0.08f * d_std) {
                    wide_iter_budget =
                        std::min(kWideIterHardCap, wide_iter_budget + 2u);
                    extendPhaseBudget(4u);
                }
                // Continuous piecewise-linear TNS-ratio ROI annealing:
                //   r <= 0.50 (huge TNS win): hold ROI cutoff
                //   0.50 < r < 0.99: linearly interpolate decay in (1.0 -> 0.25)
                //   r >= 0.99 (diminishing TNS): full x0.25 relaxation
                constexpr double kGoodTnsR = 0.50;
                constexpr double kLeastTnsR = 0.99;
                constexpr double kFullDecay = 0.25;
                double decay = 1.0;
                if (tns_ratio >= kLeastTnsR) {
                    decay = kFullDecay;
                } else if (tns_ratio > kGoodTnsR) {
                    decay = 1.0 + (tns_ratio - kGoodTnsR) *
                                      (kFullDecay - 1.0) /
                                      (kLeastTnsR - kGoodTnsR);
                }
                roi_cut = std::max(roi_floor, roi_cut * decay);
            }
        }

        // Mid-Pass-1 Hotspot AreaRecovery: when WideBandPass creates localized
        // high-density subrows (P95 >= 0.87) or substantial net buffer growth,
        // reclaim slack-rich cells & redundant buffers before TnsBandPass!
        if (options.run_area_recovery && result.wide_band_commits > 0u &&
            inc_abacus.active() &&
            (inc_abacus.quantileSubrowUtilization(0.95) >= 0.87 ||
             result.net_buffer_delta >= 40)) {
            runAreaRecoveryCheckpoint("P1-mid", /*max_rsz_passes=*/1u,
                                      /*max_ub_passes=*/1u, /*allow_vt=*/false,
                                      /*max_rejs=*/2u);
        }

        // Phase 2: TnsBandPass (Medium Bands + Stalled-Window Endpoint Skipping)
        startPhaseBudget(eff_tns_trials);
        if (options.run_tns_band && raw_wns < 0.0f && trialsAvailable()) {
            const float wns_wall = raw_wns - 0.35f * d_std;
            const std::array<float, 2> tns_bands{1.80f * d_std, 0.85f * d_std};
            uint64_t next_skip_epoch = 1u;

            for (float band : tns_bands) {
                if (raw_wns >= 0.0f || !trialsAvailable()) {
                    break;
                }
                std::unordered_set<sta::Vertex*> skip_endpoints;
                uint64_t cur_skip_epoch = next_skip_epoch++;
                float prev_window_wns = -detail::kInf;
                unsigned window_stall_count = 0;
                unsigned skip_jumps = 0;
                constexpr unsigned kMaxSkipJumps = 10;

                for (unsigned step = 0;
                     step < 22u && raw_wns < 0.0f && trialsAvailable();
                     ++step) {
                    WaveConfig scfg;
                    scfg.phase = ConePhaseKind::TnsBandPass;
                    scfg.row = ConeWaveKind::FastSize;
                    scfg.effective_target = 0.0f;
                    scfg.band_width = band;
                    scfg.max_delta = std::min(0.65f * d_std, 0.45f * band);
                    scfg.max_wave_gain = std::max(0.60f * d_std, 0.85f * band);
                    scfg.bucket_width = 0.30f * d_std;
                    scfg.roi_cutoff = 0.018 * double(d_std);
                    scfg.min_gain =
                        std::max(options.min_improvement, 0.012f * d_std);
                    scfg.wns_guard_floor = wns_wall;
                    scfg.allow_pin_rewire = true;
                    scfg.allow_endpoint_ff = true;
                    scfg.batch_limit =
                        large_design
                            ? 44u
                            : std::max(18u, options.swap_batch_size / 2u);
                    scfg.max_driver_probes = large_design ? 512u : 384u;

                    bool built = false;
                    bool committed = runConeOptWave(
                        scfg, active_cone, skip_endpoints, built, cur_skip_epoch);
                    float step_wns =
                        built ? active_cone.active_wns : -detail::kInf;

                    if (raw_wns < 0.0f && trialsAvailable() &&
                        (!committed || step % 2u == 1u)) {
                        WaveConfig tcfg = scfg;
                        tcfg.row = ConeWaveKind::TopoBreakthrough;
                        tcfg.allow_endpoint_ff = false;
                        tcfg.batch_limit =
                            std::max(options.buffer_batch_size,
                                     large_design ? 12u : 8u);
                        tcfg.max_driver_probes = 384u;
                        tcfg.max_buffer_probes = large_design ? 160u : 128u;
                        bool tbuilt = false;
                        if (runConeOptWave(tcfg, active_cone, skip_endpoints,
                                         tbuilt, cur_skip_epoch)) {
                            committed = true;
                        }
                        if (!built && tbuilt) {
                            step_wns = active_cone.active_wns;
                            built = true;
                        }
                    }

                    if (!built || active_cone.active_endpoints.empty()) {
                        break;
                    }
                    const bool window_progressed =
                        committed &&
                        (step_wns > prev_window_wns + 0.02f * d_std);
                    if (window_progressed) {
                        prev_window_wns = step_wns;
                        window_stall_count = 0;
                        continue;
                    }
                    if (committed) {
                        ++window_stall_count;
                        if (window_stall_count < 2) {
                            continue;
                        }
                    }
                    if (skip_jumps >= kMaxSkipJumps) {
                        break;
                    }
                    const float skip_ceil = std::min(
                        0.0f, active_cone.active_wns + 0.40f * d_std);
                    unsigned newly_skipped = 0;
                    for (const auto& [ep_v, ep_s] :
                         active_cone.active_endpoints) {
                        if (ep_s <= skip_ceil &&
                            skip_endpoints.insert(ep_v).second) {
                            ++newly_skipped;
                        }
                    }
                    result.skipped_endpoints_peak = std::max<unsigned>(
                        result.skipped_endpoints_peak,
                        static_cast<unsigned>(skip_endpoints.size()));
                    if (newly_skipped == 0 ||
                        active_cone.active_endpoints.size() <= newly_skipped) {
                        break;
                    }
                    cur_skip_epoch = next_skip_epoch++;
                    ++skip_jumps;
                    prev_window_wns = -detail::kInf;
                    window_stall_count = 0;
                }
            }
        }

        // Pre-Full-GR RepeaterTreeOpt (End of Pass 1):
        // Optimizes BOTH multi-stage depth>=2 BUF/INV trees AND overloaded
        // 0/1-stage critical nets via dual-polarity INV/BUF VG-DP + analytic
        // co-sizing right BEFORE Pass 1's full-chip global_route so every new
        // repeater tree receives a clean globally congestion-negotiated 3D GR!
        if (stale_timing) {
            runRefresh(/*restoring=*/true);
            inspect(result.after, &raw_wns);
        }
        if (raw_wns < 0.0f && options.common.actions.buffer &&
            options.run_wns_focus) {
            RepeaterTreeOptOptions rt_opts;
            rt_opts.slack_cutoff = 0.0f;
            rt_opts.min_depth = 2u;
            rt_opts.min_internal_repeaters = 2u;
            rt_opts.min_tree_delay = 0.58f * d_std;
            rt_opts.min_local_gain_gr_mode = 0.20f * d_std;
            rt_opts.max_gr_rollbacks = 5u;
            rt_opts.max_trees = large_design ? 64u : 44u;
            rt_opts.max_commits = large_design ? 36u : 24u;
            rt_opts.max_net_buffer_growth_per_tree = 12;
            rt_opts.max_net_buffer_growth_depth1 = 8;
            rt_opts.max_net_buffer_growth_depth2 = 8;
            rt_opts.max_total_net_buffer_growth = -1;
            rt_opts.max_consecutive_misses = 9u;
            rt_opts.time_budget_sec = 0.0;
            rt_opts.enable_critical_branch_bypass = true;
            rt_opts.check_hold = options.common.tolerances.check_hold;
            rt_opts.check_drv = options.common.tolerances.check_drv;
            rt_opts.include_unbuffered_medium_nets = true;
            // When Pass 1 will immediately run full-chip global_route, pass
            // empty authoritative_gr_refresh so trials commit cleanly into
            // OpenDB+Abacus with zero incremental-GR rip-up hysteresis!
            const bool will_full_gr =
                options.final_legalize && static_cast<bool>(runtime.prepare);
            const auto rt_res = RepeaterTreeOpt::run(
                local_eval, runtime.constraints,
                will_full_gr
                    ? std::function<void()>{}
                    : std::function<void()>{
                          [&]() { runRefresh(/*restoring=*/false); }},
                [&](const std::vector<odb::dbNet*>&) {
                    any_displacement_edits = true;
                },
                rt_opts);
            if (rt_res.trees_committed > 0u || rt_res.gr_rollbacks > 0u) {
                need_full_analysis = true;
                ++design_epoch;
                if (rt_res.trees_committed > 0u) {
                    result.tree_rebuffers +=
                        rt_res.trees_committed - rt_res.dissolved_wins;
                    result.unbuffered_nets += rt_res.dissolved_wins;
                    result.inserted_buffers += rt_res.inserted_repeaters;
                    result.net_buffer_delta += rt_res.net_repeater_delta;
                    result.wns_focus_commits += rt_res.trees_committed;
                    result.accepted_batches += rt_res.trees_committed;
                    result.attempted_batches += rt_res.trees_committed;
                }
                if (!will_full_gr || !any_displacement_edits) {
                    inspect(result.after, &raw_wns);
                }
            }
        }

        // Checkpoint 1 (pre-Pass-2 Hotspot AreaRecovery): run BEFORE Pass-1's
        // authoritative congestion GR so all overdrive/downsize/unbuffer edits
        // are routed by full-chip GR and pre_p2_wns stays 100% authoritative!
        if (options.run_area_recovery &&
            (result.wide_band_commits + result.tns_band_commits +
                 result.tree_rebuffers >
             0u) &&
            inc_abacus.active()) {
            if (stale_timing || need_full_analysis) {
                runRefresh(/*restoring=*/true);
                inspect(result.after, &raw_wns);
            }
            if (inc_abacus.quantileSubrowUtilization(0.95) >= 0.85 ||
                result.after.area > result.before.area * 1.012 ||
                result.net_buffer_delta >= 20) {
                const double p2_pre_util =
                    computePhysicalRowUtilization(block).util;
                const unsigned p2_pre_rsz_passes =
                    (p2_pre_util >= 0.90 && raw_wns < 0.0f) ? 3u : 2u;
                const unsigned pre_ar_del = result.area_recovery_deleted_bufs;
                runAreaRecoveryCheckpoint("P2-pre", p2_pre_rsz_passes,
                                          /*max_ub_passes=*/1u,
                                          /*allow_vt=*/false, /*max_rejs=*/3u);
                if (result.area_recovery_deleted_bufs > pre_ar_del) {
                    any_displacement_edits = true;
                }
            }
        }

        // Physical Pass 1 Legalization + Real Congestion GR Refresh!
        if (options.final_legalize && runtime.prepare) {
            const bool abacus_legal_p1 =
                inc_abacus.active() && inc_abacus.verifyLegal();
            if (any_displacement_edits) {
                std::optional<EcoTransaction> p1_leg_tx;
                if (pass1_parent) {
                    // Only journal optional full-chip legalization inside
                    // p1_leg_tx, then suspend BEFORE runAuthoritativeRefresh()
                    // so global_route's dbGuide wipe/rebuild is never recorded
                    // in any ECO journal (preventing stale dbGuide double-free
                    // if incremental GR later modifies guides before rollback).
                    p1_leg_tx.emplace(block);
                }
                if (!abacus_legal_p1) {
                    ScopedTimer ltimer{result.legalize_ms};
                    if (runtime.suspend_incremental_gr) {
                        runtime.suspend_incremental_gr();
                    }
                    runtime.prepare();
                }
                if (p1_leg_tx) {
                    p1_leg_tx->suspend();
                }
                runAuthoritativeRefresh(signoff_gr_iters);
                inspect(result.after, &raw_wns);
                result.final_legalized = true;

                if (trace_cone_opt) {
                    const double dbu =
                        std::max(1.0, double(block->getDbUnitsPerMicron()));
                    spdlog::info(
                        "  [TRACE P1-END] abacus_legal={} moved={} "
                        "max_disp={:.2f}um WNS={:.4f}ns TNS={:.2f}ns",
                        abacus_legal_p1, inc_abacus.totalMovedCells(),
                        inc_abacus.maxDisplacementDbu() / dbu,
                        double(raw_wns) * 1e9,
                        double(result.after.setup_tns) * 1e9);
                }

                if (pass1_parent) {
                    const float t_tol = tech_scale.tnsFloor(
                        8.33f, 0.03f, banked_metrics.setup_tns);
                    // Only roll back Pass 1 on catastrophic blowup (remember
                    // banked_raw_wns was GR-10 while Pass 1 is GR-25/15!).
                    const bool catastrophic =
                        (raw_wns < banked_raw_wns - 4.66f * d_std &&
                         result.after.setup_tns + t_tol <
                             banked_metrics.setup_tns * 1.15f);
                    if (catastrophic) {
                        spdlog::warn(
                            "ConeOpt Pass-1 legalization degraded GR timing "
                            "(WNS {:.4f}->{:.4f}ns, TNS {:.2f}->{:.2f}ns); "
                            "rolling back to banked legal state",
                            double(banked_raw_wns) * 1e9, double(raw_wns) * 1e9,
                            double(banked_metrics.setup_tns) * 1e9,
                            double(result.after.setup_tns) * 1e9);
                        if (runtime.suspend_incremental_gr) {
                            runtime.suspend_incremental_gr();
                        }
                        if (runtime.parasitics_estimator) {
                            runtime.parasitics_estimator->clearParasitics();
                            if (auto* grt = runtime.parasitics_estimator
                                                ->getGlobalRouter()) {
                                grt->clear();
                            }
                        } else {
                            sta->deleteParasitics();
                        }
                        if (p1_leg_tx) {
                            p1_leg_tx->rollback();
                        }
                        pass1_parent->rollback();
                        if (pass1_atx) {
                            pass1_atx->rollback();
                        }
                        need_full_analysis = true;
                        result.legalize_rolled_back = true;
                        result.inserted_buffers = 0;
                        result.joint_dap_commits = 0;
                        runAuthoritativeRefresh(signoff_gr_iters);
                        inspect(result.after, &raw_wns);
                    } else {
                        if (p1_leg_tx) {
                            p1_leg_tx->commit();
                        }
                        pass1_parent->commit();
                        if (pass1_atx) {
                            pass1_atx->commit();
                        }
                        if (!abacus_legal_p1) {
                            // Re-sync IncrementalAbacus after fallback prepare().
                            ScopedTimer ltimer{result.legalize_ms};
                            inc_abacus.init(
                                block, runtime.constraints.excluded_instances,
                                runtime.dp_padding);
                        }
                    }
                }
            } else {
                if (pass1_parent) {
                    pass1_parent->commit();
                }
                if (pass1_atx) {
                    pass1_atx->commit();
                }
                if (abacus_legal_p1) {
                    result.final_legalized = true;
                    result.final_legalized_pad_sites =
                        inc_abacus.rightPadSites();
                }
                // Live GR guides are already legal when Pass 1 made zero
                // displacement edits; skip redundant full GR re-route!
            }
        } else {
            if (pass1_parent) {
                pass1_parent->commit();
            }
            if (pass1_atx) {
                pass1_atx->commit();
            }
        }

        // =====================================================================
        // Physical Pass 2: WnsFocusPass + DRV Closure on Authoritative GR
        //   Every ECO edit (resize/buffer/clone/tree-rebuffer/move) is
        //   incrementally legalized in real time by IncrementalAbacus BEFORE
        //   incremental GR evaluates it, eliminating the end-of-pass full-chip
        //   legalization shock and repeated full-GR net-order churn!
        // =====================================================================
        area_limit = wns_area_limit;
        const float wns_target = float(options.wns_over_target_d_std) * d_std;
        startPhaseBudget(eff_wns_trials, /*ignore_global=*/false,
                         eff_wns_trials + (large_design ? 100u : 50u));
        if (options.run_wns_focus && raw_wns < wns_target && trialsAvailable()) {
            const DesignMetrics pre_p2_m = result.after;
            const float pre_p2_wns = raw_wns;
            const float pre_p2_tns = result.after.setup_tns;
            const unsigned pre_p2_bufs = result.inserted_buffers;
            const int pre_p2_net_dbuf = result.net_buffer_delta;
            const unsigned pre_p2_dap = result.joint_dap_commits;
            const unsigned pre_p2_drv = pre_p2_m.total_slew_violations +
                                        pre_p2_m.total_cap_violations;

            std::optional<EcoTransaction> pass2_parent;
            std::optional<ScopedAbacusTx> pass2_atx;
            if (options.final_legalize && runtime.prepare) {
                pass2_parent.emplace(block);
                pass2_parent->suspend();
                pass2_atx.emplace(&inc_abacus);
            }
            any_displacement_edits = false;
            clearAllFailedHistory();

            // Step 2A: Fix real congestion-GR DRV & near-DRV (>0.85)
            // violations ONLY when design still violates setup timing.
            if (raw_wns < 0.0f) {
                runCleanDrvRepair(/*allow_width_growth=*/true,
                                  /*allow_max_drive_buffer=*/pre_p2_drv > 0u,
                                  pre_p2_drv > 0u ? 1.0f : 0.85f);
            }

            // Step 2A.2: If Pass-1 rolled back on a congested design, run a
            // focused wide-band recovery sweep directly on authoritative GR
            // before narrowing into WNS sub-bands!
            if (result.legalize_rolled_back && raw_wns < 0.0f &&
                trialsAvailable()) {
                for (unsigned ri = 0;
                     ri < 6u && raw_wns < 0.0f && trialsAvailable(); ++ri) {
                    WaveConfig rcfg;
                    rcfg.phase = ConePhaseKind::WnsFocusPass;
                    rcfg.row = ConeWaveKind::FastSize;
                    rcfg.effective_target = 0.0f;
                    rcfg.band_width = std::max(2.0f * d_std, std::abs(raw_wns));
                    rcfg.max_delta =
                        std::min(0.75f * d_std, 0.35f * rcfg.band_width);
                    rcfg.max_wave_gain =
                        std::max(0.70f * d_std, 0.85f * rcfg.band_width);
                    rcfg.bucket_width = 0.35f * d_std;
                    rcfg.roi_cutoff = 0.015 * double(d_std);
                    rcfg.min_gain =
                        std::max(options.min_improvement, 0.015f * d_std);
                    rcfg.wns_guard_floor = raw_wns - 0.15f * d_std;
                    rcfg.allow_pin_rewire = true;
                    rcfg.allow_endpoint_ff = true;
                    rcfg.batch_limit = 24u;
                    rcfg.max_driver_probes = 384u;
                    bool rbuilt = false;
                    if (!runConeOptWave(rcfg, active_cone, empty_skip, rbuilt)) {
                        break;
                    }
                }
            }

            // Step 2A.5: Remaining shallow StarFlatten (with optional root
            // co-upsize) on real congestion GR. (Heavy multi-stage
            // RepeaterTreeOpt already ran right before Pass-1 full GR.)
            if (raw_wns < 0.0f && options.common.actions.buffer &&
                trialsAvailable()) {
                WaveConfig fcfg;
                fcfg.phase = ConePhaseKind::WnsFocusPass;
                fcfg.row = ConeWaveKind::StarFlatten;
                fcfg.effective_target = wns_target;
                fcfg.bucket_width = 0.25f * d_std;
                fcfg.roi_cutoff = 0.005 * double(d_std);
                fcfg.min_gain = std::max(options.min_improvement, 0.167f * d_std);
                fcfg.zero_displacement_only = false;
                fcfg.allow_side_tns_tradeoff = false;
                fcfg.batch_limit = 2u;
                fcfg.max_driver_probes = 1024u;
                for (unsigned p = 0; p < 4u && raw_wns < wns_target &&
                                     trialsAvailable();
                     ++p) {
                    fcfg.band_width =
                        std::max(1.5f * d_std, std::abs(raw_wns));
                    fcfg.max_delta =
                        std::min(0.80f * d_std, 0.35f * fcfg.band_width);
                    fcfg.max_wave_gain =
                        std::max(1.0f * d_std, fcfg.band_width);
                    fcfg.wns_guard_floor =
                        raw_wns - options.common.tolerances.wns_absolute;
                    bool fbuilt = false;
                    if (!runConeOptWave(fcfg, active_cone, empty_skip, fbuilt)) {
                        break;
                    }
                }
            }

            struct WnsSubBand {
                float band_mult;
                double roi_mult;
                unsigned size_batch;
                unsigned topo_batch;
                unsigned max_iters;
                bool enable_gmove;
                bool slack_order;
            };
            const std::array<WnsSubBand, 3> sub_bands{{
                {0.85f, 0.015, 16u, 8u, 14u, false, false},
                {0.40f, 0.004, 6u, 5u, 16u, true, true},
                {0.12f, 0.001, 2u, 2u, 16u, true, true},
            }};

            unsigned hill_episodes = 0;
            constexpr unsigned kMaxHillEpisodes = 3u;
            for (size_t sb_idx = 0; sb_idx < sub_bands.size(); ++sb_idx) {
                if (raw_wns >= wns_target || !trialsAvailable()) {
                    break;
                }
                const auto& sb = sub_bands[sb_idx];
                unsigned band_iter_budget = sb.max_iters;
                const unsigned band_iter_hard_cap =
                    sb.max_iters + (large_design ? 16u : 8u);

                for (unsigned iter = 0;
                     iter < band_iter_budget && raw_wns < wns_target &&
                     trialsAvailable();
                     ++iter) {
                    const float iter_wns0 = raw_wns;
                    const double iter_tns0 =
                        std::abs(double(result.after.setup_tns));
                    const bool already_met = raw_wns >= 0.0f;
                    const float bw = sb.band_mult * d_std;
                    const float guard =
                        already_met
                            ? (raw_wns - options.common.tolerances.wns_absolute)
                            : (raw_wns - 0.12f * d_std);

                    WaveConfig scfg;
                    scfg.phase = ConePhaseKind::WnsFocusPass;
                    scfg.row = ConeWaveKind::FastSize;
                    scfg.effective_target = wns_target;
                    scfg.band_width = bw;
                    scfg.max_delta = std::min(0.55f * d_std, 0.65f * bw);
                    scfg.max_wave_gain = std::max(0.40f * d_std, 0.85f * bw);
                    scfg.bucket_width = std::max(2.0f * noise, 0.12f * d_std);
                    scfg.roi_cutoff = sb.roi_mult * double(d_std);
                    scfg.min_gain = std::max(options.min_improvement, noise);
                    scfg.wns_guard_floor = guard;
                    scfg.zero_displacement_only = already_met;
                    scfg.allow_pin_rewire = true;
                    scfg.allow_endpoint_ff = true;
                    scfg.allow_side_tns_tradeoff = !already_met;
                    scfg.slack_ordering = sb.slack_order;
                    scfg.batch_limit = sb.size_batch;
                    scfg.max_driver_probes = 256u;

                    bool built = false;
                    bool committed = false;

                    // Alternate or fall back to Row::TopoBreakthrough so
                    // buffering/cloning/unbuffer break sizing deadlocks on
                    // real congestion detours!
                    const bool try_topo_first =
                        !already_met && (iter % 3u == 2u);
                    auto runTopo = [&]() -> bool {
                        if (already_met || !trialsAvailable()) {
                            return false;
                        }
                        WaveConfig tcfg = scfg;
                        tcfg.row = ConeWaveKind::TopoBreakthrough;
                        tcfg.allow_endpoint_ff = false;
                        tcfg.allow_gate_move = sb.enable_gmove;
                        tcfg.batch_limit = sb.topo_batch;
                        tcfg.max_driver_probes = 320u;
                        tcfg.max_buffer_probes = large_design ? 144u : 112u;
                        bool tbuilt = false;
                        return runConeOptWave(tcfg, active_cone, empty_skip,
                                            tbuilt);
                    };

                    if (try_topo_first) {
                        committed = runTopo();
                        if (!committed && raw_wns < wns_target &&
                            trialsAvailable()) {
                            committed = runConeOptWave(scfg, active_cone,
                                                     empty_skip, built);
                        }
                    } else {
                        committed = runConeOptWave(scfg, active_cone, empty_skip,
                                                 built);
                        if (!committed && raw_wns < wns_target &&
                            trialsAvailable()) {
                            committed = runTopo();
                        }
                    }

                    if (committed) {
                        const double cur_chip_util =
                            result.after.area / core_area;
                        const float earn_wns_min =
                            tech_scale.utilizationScaledGain(cur_chip_util,
                                                             0.04f, 0.08f);
                        const double iter_tns1 =
                            std::abs(double(result.after.setup_tns));
                        const bool tns_earned =
                            (iter_tns0 > double(noise)) &&
                            (iter_tns1 < 0.99 * iter_tns0);
                        if ((raw_wns - iter_wns0 >= earn_wns_min) ||
                            tns_earned) {
                            band_iter_budget = std::min(band_iter_hard_cap,
                                                        band_iter_budget + 1u);
                            extendPhaseBudget(3u);
                        }
                    }

                    if (!committed) {
                        // Guarded 3-step hill-climbing journal for barrier
                        // crossing (Clone/Buffer/TreeRebuffer + 2 recovery waves):
                        bool hill_won = false;
                        if (!already_met && raw_wns < -0.25f * d_std &&
                            hill_episodes < kMaxHillEpisodes &&
                            trialsAvailable()) {
                            ++hill_episodes;
                            const ConeOptResult pre_h_res = result;
                            const float pre_h_wns = raw_wns;
                            const float pre_h_tns = result.after.setup_tns;
                            const bool pre_h_disp = any_displacement_edits;
                            const unsigned pre_h_area =
                                used_area_growing_resizes;

                            EcoTransaction hill_tx(block);
                            hill_tx.suspend();
                            ScopedAbacusTx hill_atx(&inc_abacus);
                            clearAllFailedHistory();

                            const float hc_tns_tol = tech_scale.tnsFloor(
                                0.33f, 0.002f, pre_h_tns);
                            for (unsigned hs = 0;
                                 hs < 3u && trialsAvailable(); ++hs) {
                                WaveConfig hcfg = scfg;
                                hcfg.row = (hs == 0u)
                                               ? ConeWaveKind::TopoBreakthrough
                                               : ConeWaveKind::FastSize;
                                hcfg.band_width =
                                    std::max(0.35f * d_std, scfg.band_width);
                                hcfg.max_delta =
                                    std::max(0.35f * d_std, hcfg.band_width);
                                hcfg.max_wave_gain =
                                    std::max(0.40f * d_std, hcfg.band_width);
                                hcfg.roi_cutoff = 0.001 * double(d_std);
                                hcfg.batch_limit = (hs == 0u) ? 2u : 6u;
                                hcfg.max_buffer_probes = 36u;
                                hcfg.allow_gate_move = false;
                                hcfg.hill_climb_wns_dip =
                                    (hs == 0u)
                                        ? (0.367f * d_std)
                                        : (hs == 1u ? (0.167f * d_std) : 0.0f);
                                hcfg.hill_climb_tns_dip =
                                    (hs == 0u)
                                        ? tech_scale.tnsFloor(0.75f, 0.003f,
                                                              pre_h_tns)
                                        : (hs == 1u
                                               ? tech_scale.tnsFloor(
                                                     0.417f, 0.0015f, pre_h_tns)
                                               : 0.0f);
                                hcfg.wns_guard_floor =
                                    pre_h_wns - 0.467f * d_std;
                                bool hbuilt = false;
                                if (!runConeOptWave(hcfg, active_cone, empty_skip,
                                                  hbuilt)) {
                                    break;
                                }
                                if ((raw_wns > pre_h_wns + 2.0f * noise &&
                                     result.after.setup_tns + hc_tns_tol >=
                                         pre_h_tns) ||
                                    (raw_wns + noise >= pre_h_wns &&
                                     result.after.setup_tns >
                                         pre_h_tns + 0.417f * d_std)) {
                                    hill_won = true;
                                    break;
                                }
                            }
                            if (hill_won) {
                                hill_atx.commit();
                                hill_tx.commit();
                                clearAllFailedHistory();
                            } else {
                                hill_tx.rollback();
                                hill_atx.rollback();
                                const double sc = result.cone_ms;
                                const double sp = result.probe_ms;
                                const double sr = result.refresh_ms;
                                const double sm = result.measure_ms;
                                const double sl = result.legalize_ms;
                                const unsigned sa = result.attempted_batches;
                                const unsigned srej = result.rejected_batches;
                                const unsigned sref = result.refreshes;
                                const unsigned srb = result.rollback_refreshes;
                                result = pre_h_res;
                                result.cone_ms = sc;
                                result.probe_ms = sp;
                                result.refresh_ms = sr;
                                result.measure_ms = sm;
                                result.legalize_ms = sl;
                                result.attempted_batches = sa;
                                result.rejected_batches = srej;
                                result.refreshes = sref;
                                result.rollback_refreshes = srb;
                                raw_wns = pre_h_wns;
                                any_displacement_edits = pre_h_disp;
                                used_area_growing_resizes = pre_h_area;
                                need_full_analysis = true;
                                stale_timing = true;
                                runRefresh(/*restoring=*/true);
                                inspect(result.after, &raw_wns);
                                ++design_epoch;
                            }
                        }
                        if (!hill_won) {
                            break;
                        }
                    }
                }
            }

            // Step 2B: Post-GR zero-demolition repeater polish on live GR:
            //   - InPlacePolaritySwap (zero new nets, BUF <-> INV tree DP)
            //   - CriticalBranchBypass (zero dbNet::destroy, detaches buried
            //     critical leaves onto a fast LVT lane)
            //   - DualPolarityVgDp on unbuffered overloaded critical nets
            if (raw_wns < 0.0f && options.common.actions.buffer) {
                RepeaterTreeOptOptions post_rt_opts;
                post_rt_opts.slack_cutoff =
                    std::min(0.0f, raw_wns + 1.5f * d_std);
                post_rt_opts.min_depth = 2u;
                post_rt_opts.min_internal_repeaters = 2u;
                post_rt_opts.min_local_gain_gr_mode = 0.167f * d_std;
                post_rt_opts.max_gr_rollbacks = 2u;
                post_rt_opts.max_trees = 6u;
                post_rt_opts.max_commits = 6u;
                post_rt_opts.max_net_buffer_growth_per_tree = 8;
                post_rt_opts.max_net_buffer_growth_depth1 = 6;
                post_rt_opts.max_net_buffer_growth_depth2 = 6;
                post_rt_opts.max_total_net_buffer_growth = -1;
                post_rt_opts.max_consecutive_misses = 4u;
                post_rt_opts.time_budget_sec = 0.0;
                post_rt_opts.dissolve_only = false;
                post_rt_opts.enable_dissolve = false;
                post_rt_opts.enable_inplace_polarity_swap = true;
                post_rt_opts.enable_critical_branch_bypass = true;
                post_rt_opts.enable_parallel_single = false;
                post_rt_opts.enable_balanced_inv_tree = false;
                post_rt_opts.enable_balanced_buf_tree = false;
                post_rt_opts.enable_dual_polarity_vg = true;
                post_rt_opts.enable_hierarchical_super_sink_dp = false;
                post_rt_opts.include_unbuffered_medium_nets = true;
                post_rt_opts.check_hold = options.common.tolerances.check_hold;
                post_rt_opts.check_drv = options.common.tolerances.check_drv;
                const auto post_rt = RepeaterTreeOpt::run(
                    local_eval, runtime.constraints,
                    [&]() { runRefresh(/*restoring=*/false); },
                    [&](const std::vector<odb::dbNet*>&) {
                        any_displacement_edits = true;
                    },
                    post_rt_opts);
                if (post_rt.trees_committed > 0u || post_rt.gr_rollbacks > 0u) {
                    need_full_analysis = true;
                    inspect(result.after, &raw_wns);
                    ++design_epoch;
                    if (post_rt.trees_committed > 0u) {
                        result.tree_rebuffers += post_rt.trees_committed;
                        result.inserted_buffers += post_rt.inserted_repeaters;
                        result.net_buffer_delta += post_rt.net_repeater_delta;
                        result.wns_focus_commits += post_rt.trees_committed;
                        result.accepted_batches += post_rt.trees_committed;
                        result.attempted_batches += post_rt.trees_committed;
                    }
                }
            }

            if (raw_wns < 0.0f && options.common.actions.buffer) {
                startPhaseBudget(6u,
                                 /*ignore_global=*/!options.max_trials
                                                       .has_value());
                clearAllFailedHistory();
                for (unsigned up = 0;
                     up < 3u && raw_wns < 0.0f && trialsAvailable(); ++up) {
                    WaveConfig ucfg;
                    ucfg.phase = ConePhaseKind::WnsFocusPass;
                    ucfg.row = ConeWaveKind::TopoBreakthrough;
                    ucfg.effective_target = wns_target;
                    ucfg.band_width = 0.85f * d_std;
                    ucfg.max_delta = std::min(0.65f * d_std, ucfg.band_width);
                    ucfg.max_wave_gain =
                        std::max(0.70f * d_std, ucfg.band_width);
                    ucfg.bucket_width = std::max(2.0f * noise, 0.12f * d_std);
                    ucfg.roi_cutoff = 0.001 * double(d_std);
                    ucfg.min_gain =
                        std::max(options.min_improvement, 0.067f * d_std);
                    ucfg.wns_guard_floor =
                        raw_wns - options.common.tolerances.wns_absolute;
                    ucfg.allow_side_tns_tradeoff = false;
                    ucfg.allow_endpoint_ff = false;
                    ucfg.allow_gate_move = false;
                    ucfg.slack_ordering = true;
                    ucfg.batch_limit = 4u;
                    ucfg.max_driver_probes = 256u;
                    ucfg.max_buffer_probes = 64u;
                    bool ubuilt = false;
                    if (!runConeOptWave(ucfg, active_cone, empty_skip,
                                        ubuilt)) {
                        break;
                    }
                }
            }

            if (stale_timing) {
                runRefresh(/*restoring=*/true);
                inspect(result.after, &raw_wns);
            }

            // Pass-2 Final Legalization & Congestion-GR Verification:
            // Whenever placement required full-chip legalization OR Pass 2
            // inserted material new repeaters (p2_added_bufs >= 12), re-verify
            // on full-chip congestion GR + repair any new detour DRVs before
            // deciding whether Pass 2 held!
            if (pass2_parent) {
                const bool abacus_legal_p2 =
                    inc_abacus.active() && inc_abacus.verifyLegal();
                const unsigned p2_added_bufs =
                    (result.inserted_buffers > pre_p2_bufs)
                        ? (result.inserted_buffers - pre_p2_bufs)
                        : 0u;
                const bool need_p2_auth_gr =
                    any_displacement_edits &&
                    (!abacus_legal_p2 || p2_added_bufs > 0u ||
                     inc_abacus.totalMovedCells() >= 64u);
                if (need_p2_auth_gr) {
                    EcoTransaction p2_leg_tx(block);
                    std::optional<ScopedAbacusTx> p2_drv_atx;
                    if (!abacus_legal_p2) {
                        ScopedTimer ltimer{result.legalize_ms};
                        if (runtime.suspend_incremental_gr) {
                            runtime.suspend_incremental_gr();
                        }
                        runtime.prepare();
                        if (pass2_atx) {
                            pass2_atx->commit();
                        }
                        // Re-sync IncrementalAbacus to the newly legalized
                        // layout before DRV repair / Post-GR50 Recovery run
                        // displacement edits on top of Pass 2.
                        inc_abacus.init(block,
                                        runtime.constraints.excluded_instances,
                                        runtime.dp_padding);
                    }
                    p2_drv_atx.emplace(&inc_abacus);
                    // Suspend BEFORE runAuthoritativeRefresh() so full
                    // global_route dbGuide creation is never journaled in
                    // p2_leg_tx (avoiding stale dbGuide double-free on rollback
                    // after runCleanDrvRepair triggers incremental GR!).
                    constexpr int kExitGrIters = 50;
                    const float pre_exit_gr_wns = raw_wns;
                    p2_leg_tx.suspend();
                    runAuthoritativeRefresh(kExitGrIters);
                    inspect(result.after, &raw_wns);
                    result.final_legalized = true;

                    const bool has_hard_p2_drv =
                        (result.after.total_slew_violations +
                             result.after.total_cap_violations >
                         0u);
                    if (has_hard_p2_drv || raw_wns < 0.0f) {
                        runCleanDrvRepair(
                            /*allow_width_growth=*/true,
                            /*allow_max_drive_buffer=*/true,
                            has_hard_p2_drv ? 0.92f : 0.84f);
                    }

                    // Post-GR WNS Recovery Pass: when full 50-iter GR exposes a
                    // congestion detour bump (or newly critical branch) on live
                    // GR-50 parasitics, run a focused narrow-band recovery pass
                    // before deciding commit vs rollback instead of discarding
                    // the entire Pass-2!
                    const bool gr50_bumped =
                        (raw_wns < 0.0f) &&
                        ((raw_wns < pre_exit_gr_wns - 0.10f * d_std) ||
                         (raw_wns < pre_p2_wns + noise));
                    if (gr50_bumped) {
                        const float rec_wns0 = raw_wns;
                        const float rec_tns0 = result.after.setup_tns;
                        clearAllFailedHistory();
                        startPhaseBudget(
                            48u,
                            /*ignore_global=*/!options.max_trials.has_value());
                        // Zero-displacement VT sweep first on live GR-50 paths
                        // (clears newly exposed RVT/HVT gates at zero area/GR cost):
                        if (raw_wns < 0.0f && trialsAvailable()) {
                            WaveConfig zvcfg;
                            zvcfg.phase = ConePhaseKind::WnsFocusPass;
                            zvcfg.row = ConeWaveKind::ZeroDispVt;
                            zvcfg.effective_target = wns_target;
                            zvcfg.band_width = 0.85f * d_std;
                            zvcfg.max_delta = 0.65f * d_std;
                            zvcfg.max_wave_gain = 0.85f * d_std;
                            zvcfg.bucket_width =
                                std::max(2.0f * noise, 0.12f * d_std);
                            zvcfg.roi_cutoff = 0.002 * double(d_std);
                            zvcfg.min_gain =
                                std::max(options.min_improvement, noise);
                            zvcfg.wns_guard_floor = raw_wns - 0.08f * d_std;
                            zvcfg.zero_displacement_only = true;
                            zvcfg.batch_limit = large_design ? 192u : 96u;
                            zvcfg.max_driver_probes =
                                large_design ? 2048u : 1024u;
                            for (unsigned zvi = 0;
                                 zvi < 3u && raw_wns < 0.0f &&
                                 trialsAvailable();
                                 ++zvi) {
                                bool zvbuilt = false;
                                if (!runConeOptWave(zvcfg, active_cone,
                                                    empty_skip, zvbuilt)) {
                                    break;
                                }
                            }
                        }
                        for (unsigned ri = 0;
                             ri < 16u && raw_wns < 0.0f && trialsAvailable();
                             ++ri) {
                            WaveConfig rcfg;
                            rcfg.phase = ConePhaseKind::WnsFocusPass;
                            rcfg.row = ConeWaveKind::FastSize;
                            rcfg.effective_target = wns_target;
                            rcfg.band_width = 0.45f * d_std;
                            rcfg.max_delta = 0.45f * d_std;
                            rcfg.max_wave_gain = 0.55f * d_std;
                            rcfg.bucket_width =
                                std::max(2.0f * noise, 0.12f * d_std);
                            rcfg.roi_cutoff = 0.002 * double(d_std);
                            rcfg.min_gain =
                                std::max(options.min_improvement, noise);
                            rcfg.wns_guard_floor = raw_wns - 0.08f * d_std;
                            rcfg.allow_pin_rewire = true;
                            rcfg.allow_endpoint_ff = true;
                            rcfg.allow_side_tns_tradeoff = true;
                            rcfg.slack_ordering = true;
                            rcfg.batch_limit = large_design ? 16u : 10u;
                            rcfg.max_driver_probes = large_design ? 512u : 256u;

                            bool rbuilt = false;
                            bool r_ok = runConeOptWave(rcfg, active_cone,
                                                       empty_skip, rbuilt);
                            if (!r_ok && raw_wns < 0.0f && trialsAvailable()) {
                                WaveConfig rtcfg = rcfg;
                                rtcfg.row = ConeWaveKind::TopoBreakthrough;
                                rtcfg.allow_endpoint_ff = false;
                                rtcfg.allow_gate_move = true;
                                rtcfg.batch_limit = 3u;
                                rtcfg.max_buffer_probes = 64u;
                                bool rtbuilt = false;
                                r_ok = runConeOptWave(rtcfg, active_cone,
                                                      empty_skip, rtbuilt);
                            }
                            if (!r_ok) {
                                break;
                            }
                        }
                        if (result.after.total_slew_violations +
                                result.after.total_cap_violations >
                            0u) {
                            runCleanDrvRepair(/*allow_width_growth=*/true,
                                              /*allow_max_drive_buffer=*/true,
                                              0.92f);
                        }
                        spdlog::info(
                            "ConeOpt Post-GR50 Recovery: WNS {:.4f}->{:.4f}ns "
                            "TNS {:.2f}->{:.2f}ns drv={}/{}",
                            double(rec_wns0) * 1e9, double(raw_wns) * 1e9,
                            double(rec_tns0) * 1e9,
                            double(result.after.setup_tns) * 1e9,
                            result.after.total_slew_violations,
                            result.after.total_cap_violations);
                    }

                    const unsigned post_p2_drv =
                        result.after.total_slew_violations +
                        result.after.total_cap_violations;
                    const float p2_tns_tol = tech_scale.tnsFloor(
                        4.16f, 0.02f, pre_p2_tns);
                    const bool hold_ok =
                        !options.common.tolerances.check_hold ||
                        (result.after.hold_wns +
                             options.common.tolerances.wns_absolute >=
                         pre_p2_m.hold_wns);
                    const bool fanout_ok =
                        result.after.total_fanout_violations <=
                        pre_p2_m.total_fanout_violations;
                    const bool drv_bounded =
                        post_p2_drv <= std::max(pre_p2_drv + 2u, 2u);
                    const bool p2_won =
                        hold_ok && fanout_ok && drv_bounded &&
                        ((raw_wns > pre_p2_wns + noise &&
                          result.after.setup_tns + p2_tns_tol >= pre_p2_tns) ||
                         (raw_wns + 2.0f * noise >= pre_p2_wns &&
                          result.after.setup_tns >
                              pre_p2_tns + 0.33f * d_std) ||
                         (post_p2_drv + 2u <= pre_p2_drv &&
                          raw_wns + 0.133f * d_std >= pre_p2_wns &&
                          result.after.setup_tns + p2_tns_tol >= pre_p2_tns));
                    if (p2_won) {
                        const double dbu = std::max(
                            1.0, double(block->getDbUnitsPerMicron()));
                        spdlog::info(
                            "ConeOpt Pass-2 committed (abacus_legal={}, moved={}, "
                            "max_disp={:.2f}um, WNS {:.4f}->{:.4f}ns, "
                            "TNS {:.2f}->{:.2f}ns)",
                            abacus_legal_p2, inc_abacus.totalMovedCells(),
                            inc_abacus.maxDisplacementDbu() / dbu,
                            double(pre_p2_wns) * 1e9, double(raw_wns) * 1e9,
                            double(pre_p2_tns) * 1e9,
                            double(result.after.setup_tns) * 1e9);
                        p2_drv_atx->commit();
                        p2_leg_tx.commit();
                        pass2_parent->commit();
                        if (pass2_atx) {
                            pass2_atx->commit();
                        }
                    } else {
                        spdlog::info(
                            "ConeOpt Pass-2 verification did not hold "
                            "(abacus_legal={}, WNS {:.4f}->{:.4f}ns, "
                            "TNS {:.2f}->{:.2f}ns, drv={}); reverting Pass-2",
                            abacus_legal_p2, double(pre_p2_wns) * 1e9,
                            double(raw_wns) * 1e9, double(pre_p2_tns) * 1e9,
                            double(result.after.setup_tns) * 1e9, post_p2_drv);
                        if (runtime.suspend_incremental_gr) {
                            runtime.suspend_incremental_gr();
                        }
                        if (runtime.parasitics_estimator) {
                            runtime.parasitics_estimator->clearParasitics();
                            if (auto* grt = runtime.parasitics_estimator
                                                ->getGlobalRouter()) {
                                grt->clear();
                            }
                        } else {
                            sta->deleteParasitics();
                        }
                        p2_leg_tx.rollback();
                        p2_drv_atx->rollback();
                        pass2_parent->rollback();
                        if (abacus_legal_p2) {
                            if (pass2_atx) {
                                pass2_atx->rollback();
                            }
                        } else {
                            // IncrementalAbacus was re-initialized after
                            // fallback prepare(); re-sync to the rolled-back DB.
                            ScopedTimer ltimer{result.legalize_ms};
                            inc_abacus.init(
                                block, runtime.constraints.excluded_instances,
                                runtime.dp_padding);
                        }
                        need_full_analysis = true;
                        result.inserted_buffers = pre_p2_bufs;
                        result.net_buffer_delta = pre_p2_net_dbuf;
                        result.joint_dap_commits = pre_p2_dap;
                        runAuthoritativeRefresh(kExitGrIters);
                        inspect(result.after, &raw_wns);
                    }
                } else {
                    if (any_displacement_edits && abacus_legal_p2) {
                        const double dbu = std::max(
                            1.0, double(block->getDbUnitsPerMicron()));
                        spdlog::info(
                            "ConeOpt Pass-2 committed (abacus_legal=true, "
                            "incremental_gr=true, moved={}, max_disp={:.2f}um, "
                            "WNS {:.4f}->{:.4f}ns, TNS {:.2f}->{:.2f}ns)",
                            inc_abacus.totalMovedCells(),
                            inc_abacus.maxDisplacementDbu() / dbu,
                            double(pre_p2_wns) * 1e9, double(raw_wns) * 1e9,
                            double(pre_p2_tns) * 1e9,
                            double(result.after.setup_tns) * 1e9);
                    }
                    pass2_parent->commit();
                    if (pass2_atx) {
                        pass2_atx->commit();
                    }
                    if (abacus_legal_p2) {
                        result.final_legalized = true;
                    }
                }
            }
        }

        // =====================================================================
        // Phase 4: Final Zero-Displacement Near-DRV Cushion & Polish
        //   Strictly footprint-preserving (allow_width_growth = false) so
        //   authoritative Pass-2 congestion GR routes are never invalidated!
        // =====================================================================
        runCleanDrvRepair(/*allow_width_growth=*/false,
                          /*allow_max_drive_buffer=*/false, 0.75f);

        const float polish_target = std::max(0.85f * d_std, wns_target);
        startPhaseBudget(eff_polish_trials,
                         /*ignore_global=*/!options.max_trials.has_value());
        if (options.run_post_legalize_polish && raw_wns < polish_target &&
            trialsAvailable()) {
            clearAllFailedHistory();
            const auto runPolish = [&](ConeWaveKind row_kind,
                                       unsigned max_passes,
                                       unsigned batch_lim) {
                WaveConfig pcfg;
                pcfg.phase = ConePhaseKind::PostLegalizePolish;
                pcfg.row = row_kind;
                pcfg.effective_target = polish_target;
                pcfg.bucket_width = 0.25f * d_std;
                pcfg.roi_cutoff = 0.002 * double(d_std);
                pcfg.min_gain = std::max(options.min_improvement, noise);
                pcfg.zero_displacement_only = true;
                pcfg.allow_pin_rewire = false;
                pcfg.allow_endpoint_ff = (row_kind == ConeWaveKind::FastSize);
                pcfg.batch_limit = batch_lim;
                pcfg.max_driver_probes = 768u;
                for (unsigned pass = 0;
                     pass < max_passes && raw_wns < polish_target &&
                     trialsAvailable();
                     ++pass) {
                    pcfg.band_width = std::max(
                        0.50f * d_std, std::abs(polish_target - raw_wns));
                    pcfg.max_delta =
                        std::min(0.45f * d_std, 0.35f * pcfg.band_width);
                    pcfg.max_wave_gain =
                        std::max(0.50f * d_std, 0.85f * pcfg.band_width);
                    pcfg.wns_guard_floor =
                        raw_wns - options.common.tolerances.wns_absolute;
                    bool built = false;
                    if (!runConeOptWave(pcfg, active_cone, empty_skip, built)) {
                        break;
                    }
                }
                if (stale_timing) {
                    runRefresh(/*restoring=*/true);
                    inspect(result.after, &raw_wns);
                }
            };
            runPolish(ConeWaveKind::ZeroDispVt, 4u, 128u);
            runPolish(ConeWaveKind::FastSize, 6u, 36u);
        }

        if (options.run_area_recovery) {
            const PhysicalUtilization post_phys =
                computePhysicalRowUtilization(block);
            if (post_phys.util > 0.92) {
                spdlog::info(
                    "ConeOpt post-setup physical utilization {:.1f}% > 92.0%; "
                    "running final area recovery checkpoint",
                    100.0 * post_phys.util);
                runAreaRecoveryCheckpoint("P3-util", /*max_rsz_passes=*/3u,
                                          /*max_ub_passes=*/1u,
                                          /*allow_vt=*/false, /*max_rejs=*/6u);
            }
        }

        if (options.final_legalize) {
            if (inc_abacus.active() && inc_abacus.verifyLegal()) {
                result.final_legalized = true;
                result.final_legalized_pad_sites = inc_abacus.rightPadSites();
                const double dbu =
                    std::max(1.0, double(block->getDbUnitsPerMicron()));
                spdlog::info(
                    "ConeOpt incremental Abacus summary: moved={} cells, "
                    "max_disp={:.2f}um, right_pad={} sites, legalize={:.1f}ms",
                    inc_abacus.totalMovedCells(),
                    inc_abacus.maxDisplacementDbu() / dbu,
                    inc_abacus.rightPadSites(), result.legalize_ms);
            } else if (runtime.prepare) {
                // Ensure ConeOpt always exits legally before reportStage()'s
                // check_placement even if late edits invalidated incremental
                // Abacus state.
                ScopedTimer ltimer{result.legalize_ms};
                if (runtime.suspend_incremental_gr) {
                    runtime.suspend_incremental_gr();
                }
                runtime.prepare();
                result.final_legalized = true;
                result.final_legalized_pad_sites = 0u;
                if (runtime.authoritative_refresh) {
                    runtime.authoritative_refresh();
                }
                inspect(result.after, &raw_wns);
            } else {
                result.final_legalized = false;
                result.final_legalized_pad_sites = 0u;
            }
        }

        if (result.area_recovery_overdrive + result.area_recovery_resized +
                result.area_recovery_deleted_bufs >
            0u) {
            spdlog::info(
                "ConeOpt AreaRecovery summary: od={} rsz={} del_buf={} "
                "time={:.2f}s",
                result.area_recovery_overdrive, result.area_recovery_resized,
                result.area_recovery_deleted_bufs,
                result.area_recovery_ms / 1000.0);
        }

        if (class_top2)
            spdlog::info("Class top2 retained={} sandboxed={} sandbox_pass={} "
                         "shortlisted={} isolated_retries={} applied_trials={} committed={}",
                         second_retained, second_local, second_survived,
                         second_shortlisted, second_retried, second_applied, second_committed);
        if (options.wns_vg_hold_roi) {
            spdlog::info("WNS VG pairs generated={} backups tested={} passed={}",
                         vg_pairs_generated, vg_backups_tried, vg_backups_passed);
        }
        result.ok = true;
        result.converged = raw_wns >= 0.0f;
        result.message = result.converged
                             ? "ConeOpt setup timing met"
                             : "ConeOpt multi-operator optimization finished";
    } catch (const std::exception& error) {
        result.message = error.what();
        result.ok = false;
    }

    result.elapsed_ms = std::chrono::duration<double, std::milli>(
                            std::chrono::steady_clock::now() - wall_start)
                            .count();
    spdlog::info(
        "ConeOpt summary: batches={}/{} (pre={} wide={} tns={} wns={} detour={} "
        "polish={} skip_ep={} rej=[q={}(h={} f={} w={} t={} ng={}) d={} m={} a={}]) ops=[vt={} ps={} ff={} ld_dn={} rsz={} cpair={} "
        "chain={} unbuf={} treerebuf={} inv2={} clone={} restruct={} gmove={} "
        "bufs=+{} net_dbuf={:+d} dap={}] WNS={:.4f}->{:.4f}ns TNS={:.4f}->{:.4f}ns "
        "(total={:.2f}s cone={:.2f}s probe={:.2f}s(sb={:.2f}s) ref={:.2f}s meas={:.2f}s "
        "leg={:.2f}s rollback={})",
        result.accepted_batches, result.attempted_batches, result.zero_disp_commits,
        result.wide_band_commits, result.tns_band_commits, result.wns_focus_commits,
        result.detour_commits, result.polish_commits,
        result.skipped_endpoints_peak, rej_quick, rej_q_hold, rej_q_floor,
        rej_q_wns, rej_q_tns, rej_q_nogain, rej_drv, rej_meas, rej_area,
        result.vt_swaps, result.pin_swaps,
        result.endpoint_ff_swaps, result.side_load_downsizes,
        result.driver_resizes, result.compound_resizes, result.chain_resizes,
        result.unbuffered_nets, result.tree_rebuffers, result.inverter_pairs,
        result.cloned_gates, result.logic_restructures, result.gate_moves,
        result.inserted_buffers, result.net_buffer_delta,
        result.joint_dap_commits, double(raw_before_wns) * 1e9,
        double(raw_wns) * 1e9, double(result.before.setup_tns) * 1e9,
        double(result.after.setup_tns) * 1e9, result.elapsed_ms / 1000.0,
        result.cone_ms / 1000.0, result.probe_ms / 1000.0,
        sandbox_probe_ms / 1000.0, result.refresh_ms / 1000.0,
        result.measure_ms / 1000.0, result.legalize_ms / 1000.0,
        result.legalize_rolled_back);
    if (runtime.refresh_profile_summary) {
        const auto& ast = analysis.analysisStatistics();
        spdlog::info(
            "ConeOpt refresh profile: {} | meas=[insp={} full={} nets={} insts={}]",
            runtime.refresh_profile_summary(), ast.inspections, ast.full_scans,
            ast.net_checks, ast.instance_checks);
    }
    return result;
}

} // namespace ecc
