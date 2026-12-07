// SPDX-FileCopyrightText: 2026 ICT, CAS
// SPDX-License-Identifier: Apache-2.0

#include "repair/repeater_tree_opt.h"

#include "algorithms/van_ginneken.h"
#include "db_sta/dbNetwork.hh"
#include "db_sta/dbSta.hh"
#include "est/EstimateParasitics.h"
#include "odb/db.h"
#include "spdlog/spdlog.h"
#include "sta/Graph.hh"
#include "sta/GraphDelayCalc.hh"
#include "sta/Liberty.hh"
#include "sta/MinMax.hh"
#include "sta/Mode.hh"
#include "sta/PortDirection.hh"
#include "sta/Scene.hh"
#include "sta/Sdc.hh"
#include "sta/Search.hh"
#include "sta/TimingArc.hh"
#include "sta/TimingModel.hh"
#include "sta/TimingRole.hh"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cctype>
#include <limits>
#include <numeric>
#include <queue>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>

namespace ecc {

namespace {

constexpr float kInf = std::numeric_limits<float>::infinity();

enum class TopologyKind : uint8_t {
    DissolveDirect = 0,
    InPlacePolaritySwap = 1,
    ParallelSingleStage = 2,
    BalancedInvTree = 3,
    BalancedBufTree = 4,
    DualPolarityVgDp = 5,
    HierarchicalSuperSinkDp = 6,
    CriticalBranchBypass = 7,
};

const char* topologyName(TopologyKind k) {
    switch (k) {
    case TopologyKind::DissolveDirect:
        return "dissolve";
    case TopologyKind::InPlacePolaritySwap:
        return "inplace_pol_dp";
    case TopologyKind::ParallelSingleStage:
        return "parallel_1stg";
    case TopologyKind::BalancedInvTree:
        return "balanced_inv2";
    case TopologyKind::BalancedBufTree:
        return "balanced_buf2";
    case TopologyKind::DualPolarityVgDp:
        return "dual_pol_vg";
    case TopologyKind::HierarchicalSuperSinkDp:
        return "super_sink_dp";
    case TopologyKind::CriticalBranchBypass:
        return "crit_bypass";
    }
    return "unknown";
}

bool isClockLikeCellName(const std::string& name) {
    std::string up;
    up.reserve(name.size());
    for (unsigned char c : name) {
        up.push_back(static_cast<char>(std::toupper(c)));
    }
    return up.find("CLK") != std::string::npos ||
           up.rfind("CK", 0) == 0 ||
           up.find("_CK") != std::string::npos;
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

bool isSdcProtectedRepeater(sta::dbSta* sta, sta::dbNetwork* network,
                            odb::dbInst* inst, odb::dbITerm* in_iterm,
                            odb::dbITerm* out_iterm, odb::dbNet* out_net) {
    if (!sta || !network || !inst || !in_iterm || !out_iterm || !out_net) {
        return true;
    }
    const sta::Instance* s_inst = network->dbToSta(inst);
    const sta::Pin* s_in = network->dbToSta(in_iterm);
    const sta::Pin* s_out = network->dbToSta(out_iterm);
    const sta::Net* s_net = network->dbToSta(out_net);
    for (const sta::Mode* mode : sta->modes()) {
        const sta::Sdc* sdc = mode->sdc();
        if (!sdc) {
            continue;
        }
        if (sdc->isConstrained(s_inst) || sdc->isConstrained(s_in) ||
            sdc->isConstrained(s_out) || sdc->isConstrained(s_net)) {
            return true;
        }
    }
    return false;
}

bool getSingleRepeaterPins(odb::dbInst* inst, odb::dbITerm*& in_pin,
                           odb::dbITerm*& out_pin) {
    in_pin = nullptr;
    out_pin = nullptr;
    if (!inst) {
        return false;
    }
    unsigned n_in = 0;
    unsigned n_out = 0;
    for (auto* it : inst->getITerms()) {
        if (it->getSigType().isSupply()) {
            continue;
        }
        if (it->getIoType() == odb::dbIoType::INPUT) {
            in_pin = it;
            ++n_in;
        } else if (it->getIoType() == odb::dbIoType::OUTPUT) {
            out_pin = it;
            ++n_out;
        } else {
            return false;
        }
    }
    return n_in == 1u && n_out == 1u && in_pin && out_pin;
}

bool isRemovableRepeater(
    odb::dbInst* inst, sta::dbSta* sta, sta::dbNetwork* network,
    const detail::DesignAnalysis& analysis,
    const std::unordered_set<odb::dbInst*>& excluded_insts, bool& out_is_inv,
    odb::dbITerm*& in_pin, odb::dbITerm*& out_pin, odb::dbNet*& out_net) {
    out_is_inv = false;
    in_pin = nullptr;
    out_pin = nullptr;
    out_net = nullptr;
    if (!inst || inst->isFixed() || inst->isDoNotTouch()) {
        return false;
    }
    const auto status = inst->getPlacementStatus();
    if (status == odb::dbPlacementStatus::FIRM ||
        status == odb::dbPlacementStatus::LOCKED) {
        return false;
    }
    if (excluded_insts.contains(inst) || analysis.resizeExcluded(inst)) {
        return false;
    }
    if (hasHierarchicalPins(inst)) {
        return false;
    }
    auto* master = inst->getMaster();
    if (!master || !master->isCore()) {
        return false;
    }
    auto* lcell = network->libertyCell(network->dbToSta(master));
    if (!lcell || lcell->dontUse() || lcell->hasSequentials() ||
        lcell->isClockGate() || (!lcell->isBuffer() && !lcell->isInverter())) {
        return false;
    }
    if (!getSingleRepeaterPins(inst, in_pin, out_pin)) {
        return false;
    }
    out_net = out_pin->getNet();
    if (!out_net || out_net->isSpecial() || out_net->getSigType().isSupply() ||
        out_net->isDoNotTouch() || isClockNet(sta, network, out_net)) {
        return false;
    }
    // Never destroy an internal net connected to a top-level port (BTerm), or
    // containing hierarchical ModNet loads, or driven by multiple drivers.
    if (!out_net->getBTerms().empty()) {
        return false;
    }
    unsigned drivers = 0;
    for (auto* it : out_net->getITerms()) {
        if (it->getModNet() != nullptr) {
            return false;
        }
        if (it->getIoType() == odb::dbIoType::OUTPUT) {
            ++drivers;
        }
    }
    if (drivers != 1u) {
        return false;
    }
    if (isSdcProtectedRepeater(sta, network, inst, in_pin, out_pin, out_net)) {
        return false;
    }
    out_is_inv = lcell->isInverter();
    return true;
}

std::pair<int, int> itermLocation(odb::dbITerm* iterm) {
    int x = 0, y = 0;
    if (!iterm) {
        return {0, 0};
    }
    if (iterm->getAvgXY(&x, &y)) {
        return {x, y};
    }
    if (auto* inst = iterm->getInst()) {
        inst->getLocation(x, y);
        return {x, y};
    }
    return {0, 0};
}

std::pair<int, int> btermLocation(odb::dbBTerm* bterm) {
    int x = 0, y = 0;
    if (bterm && bterm->getFirstPinLocation(x, y)) {
        return {x, y};
    }
    return {0, 0};
}

float pinSetupSlack(sta::dbSta* sta, const sta::Pin* pin) {
    if (!sta || !pin) {
        return kInf;
    }
    const float s = float(sta->slack(pin, sta::RiseFallBoth::riseFall(),
                                     sta->scenes(), sta::MinMax::max()));
    return std::isfinite(s) ? s : kInf;
}

float pinMaxArrival(sta::dbSta* sta, const sta::Pin* pin) {
    if (!sta || !pin) {
        return 0.0f;
    }
    const float a = float(sta->arrival(pin, sta::RiseFallBoth::riseFall(),
                                       sta::MinMax::max()));
    return std::isfinite(a) ? a : 0.0f;
}

float itermPinCap(sta::dbNetwork* network, odb::dbITerm* iterm) {
    if (!network || !iterm) {
        return 0.0f;
    }
    const auto* lport = network->libertyPort(network->dbToSta(iterm));
    return lport ? lport->capacitance() : 0.0f;
}

struct RepeaterLibrary {
    std::vector<DualPolarityRepeater> bufs;
    std::vector<DualPolarityRepeater> invs;
    std::vector<DualPolarityRepeater> all;

    const DualPolarityRepeater* pickForCap(bool want_inv, float est_cap,
                                           float target_cap_util = 0.55f) const {
        const auto& ladder = want_inv ? invs : bufs;
        if (ladder.empty()) {
            return nullptr;
        }
        const float req_max_cap =
            est_cap / std::clamp(target_cap_util, 0.25f, 0.90f);
        for (const auto& rep : ladder) {
            if (rep.max_cap >= req_max_cap) {
                return &rep;
            }
        }
        return &ladder.back();
    }

    const DualPolarityRepeater* pickStrong(bool want_inv) const {
        const auto& ladder = want_inv ? invs : bufs;
        if (ladder.empty()) {
            return nullptr;
        }
        // Prefer the strongest or second-strongest LVT drive (avoids ultra-huge
        // clock-like outliers if any exist, while picking X16/X20 on ICS55).
        const size_t idx =
            ladder.size() >= 3 ? (ladder.size() - 2) : (ladder.size() - 1);
        return &ladder[idx];
    }
};

RepeaterLibrary buildRepeaterLibrary(const detail::DesignAnalysis& analysis,
                                     sta::dbSta* sta) {
    RepeaterLibrary lib;
    auto* scene = sta ? sta->cmdScene() : nullptr;

    struct RawEntry {
        DualPolarityRepeater rep;
        int vt_rank = 0;
        bool clock_like = false;
    };
    std::vector<RawEntry> raw_bufs;
    std::vector<RawEntry> raw_invs;

    for (const auto& cm : analysis.cellChoices()) {
        if (!cm.master || !cm.cell || !cm.output) {
            continue;
        }
        const bool is_buf = cm.cell->isBuffer();
        const bool is_inv = cm.cell->isInverter();
        if (!is_buf && !is_inv) {
            continue;
        }
        sta::LibertyPort* in_p = nullptr;
        sta::LibertyPort* out_p = nullptr;
        cm.cell->bufferPorts(in_p, out_p);
        if (!in_p || !out_p) {
            continue;
        }
        const float in_cap = in_p->capacitance();
        const float intrinsic = float(out_p->intrinsicDelay(sta));
        const float drive_res = out_p->driveResistance();
        const float intr_r = float(out_p->intrinsicDelay(
            sta::RiseFall::rise(), sta::MinMax::max(), sta));
        const float intr_f = float(out_p->intrinsicDelay(
            sta::RiseFall::fall(), sta::MinMax::max(), sta));
        const float res_r =
            out_p->driveResistance(sta::RiseFall::rise(), sta::MinMax::max());
        const float res_f =
            out_p->driveResistance(sta::RiseFall::fall(), sta::MinMax::max());
        if (!std::isfinite(in_cap) || !std::isfinite(intrinsic) ||
            !std::isfinite(drive_res) || drive_res <= 0.0f) {
            continue;
        }
        (void)scene;
        DualPolarityRepeater r;
        r.master = cm.master;
        r.input_cap = in_cap;
        r.intrinsic_delay = intrinsic;
        r.drive_res = drive_res;
        r.intrinsic_rise = std::isfinite(intr_r) ? intr_r : intrinsic;
        r.intrinsic_fall = std::isfinite(intr_f) ? intr_f : intrinsic;
        r.drive_res_rise =
            (std::isfinite(res_r) && res_r > 0.0f) ? res_r : drive_res;
        r.drive_res_fall =
            (std::isfinite(res_f) && res_f > 0.0f) ? res_f : drive_res;
        r.max_cap = cm.max_cap;
        r.area = cm.area;
        r.is_inverter = is_inv;

        RawEntry e{r, analysis.vtRank(cm.master),
                   isClockLikeCellName(cm.master->getName())};
        if (is_inv) {
            raw_invs.push_back(e);
        } else {
            raw_bufs.push_back(e);
        }
    }

    auto distill = [&](std::vector<RawEntry>& raw) {
        std::vector<DualPolarityRepeater> out;
        if (raw.empty()) {
            return out;
        }
        // Prefer non-clock-named data cells whenever any exist.
        const bool has_non_clk = std::any_of(
            raw.begin(), raw.end(), [](const RawEntry& e) { return !e.clock_like; });
        std::vector<RawEntry> filtered;
        for (const auto& e : raw) {
            if (has_non_clk && e.clock_like) {
                continue;
            }
            filtered.push_back(e);
        }
        if (filtered.empty()) {
            return out;
        }
        // Keep the fastest VT available (max vt_rank) across the library.
        int max_vt = filtered.front().vt_rank;
        for (const auto& e : filtered) {
            max_vt = std::max(max_vt, e.vt_rank);
        }
        std::vector<RawEntry> fast_vt;
        for (const auto& e : filtered) {
            if (e.vt_rank == max_vt) {
                fast_vt.push_back(e);
            }
        }
        std::sort(fast_vt.begin(), fast_vt.end(),
                  [](const RawEntry& a, const RawEntry& b) {
                      if (std::abs(a.rep.drive_res - b.rep.drive_res) > 1e-6f) {
                          return a.rep.drive_res > b.rep.drive_res; // weakest -> strongest
                      }
                      return a.rep.area < b.rep.area;
                  });
        // Keep a clean Pareto drive ladder (strictly lower drive_res / higher max_cap).
        for (const auto& e : fast_vt) {
            if (!out.empty() &&
                std::abs(out.back().drive_res - e.rep.drive_res) <
                    0.05f * out.back().drive_res &&
                std::abs(out.back().area - e.rep.area) < 1e-6) {
                continue;
            }
            out.push_back(e.rep);
        }
        return out;
    };

    lib.bufs = distill(raw_bufs);
    lib.invs = distill(raw_invs);

    // Compact DP ladder (up to 8 buffers + 8 inverters geometrically sampled).
    auto sampleInto = [&](const std::vector<DualPolarityRepeater>& src,
                          size_t cap_n) {
        if (src.size() <= cap_n) {
            for (const auto& r : src) {
                lib.all.push_back(r);
            }
            return;
        }
        for (size_t k = 0; k < cap_n; ++k) {
            const size_t idx = static_cast<size_t>(
                std::llround(double(k) * double(src.size() - 1) /
                             double(cap_n - 1)));
            lib.all.push_back(src[idx]);
        }
    };
    sampleInto(lib.bufs, 8u);
    sampleInto(lib.invs, 8u);
    return lib;
}

// 2D recursive KD-tree median partitioning into spatially compact clusters,
// each strictly <= max_cluster_size.
template <typename Item, typename GetX, typename GetY>
void kdPartition(std::vector<Item>& items, size_t begin, size_t end,
                 unsigned max_cluster_size, GetX&& get_x, GetY&& get_y,
                 std::vector<std::vector<Item>>& out_clusters) {
    const size_t n = end - begin;
    if (n == 0) {
        return;
    }
    if (n <= max_cluster_size) {
        out_clusters.emplace_back(items.begin() + begin, items.begin() + end);
        return;
    }
    int min_x = std::numeric_limits<int>::max();
    int max_x = std::numeric_limits<int>::min();
    int min_y = std::numeric_limits<int>::max();
    int max_y = std::numeric_limits<int>::min();
    for (size_t i = begin; i < end; ++i) {
        const int x = get_x(items[i]);
        const int y = get_y(items[i]);
        min_x = std::min(min_x, x);
        max_x = std::max(max_x, x);
        min_y = std::min(min_y, y);
        max_y = std::max(max_y, y);
    }
    const bool split_x = (max_x - min_x) >= (max_y - min_y);
    std::sort(items.begin() + begin, items.begin() + end,
              [&](const Item& a, const Item& b) {
                  if (split_x) {
                      return get_x(a) != get_x(b) ? get_x(a) < get_x(b)
                                                  : get_y(a) < get_y(b);
                  }
                  return get_y(a) != get_y(b) ? get_y(a) < get_y(b)
                                              : get_x(a) < get_x(b);
              });

    const size_t total_clusters =
        (n + max_cluster_size - 1) / max_cluster_size;
    const size_t left_clusters = total_clusters / 2;
    const size_t split =
        begin + std::clamp<size_t>(
                    (n * left_clusters) / total_clusters, 1u, n - 1u);
    kdPartition(items, begin, split, max_cluster_size, get_x, get_y,
                out_clusters);
    kdPartition(items, split, end, max_cluster_size, get_x, get_y,
                out_clusters);
}

std::pair<int, int> clusterCentroid(
    const std::vector<ExtractedRepeaterTree::Leaf>& cluster) {
    if (cluster.empty()) {
        return {0, 0};
    }
    long long sx = 0, sy = 0;
    for (const auto& l : cluster) {
        sx += l.x;
        sy += l.y;
    }
    return {static_cast<int>(sx / static_cast<long long>(cluster.size())),
            static_cast<int>(sy / static_cast<long long>(cluster.size()))};
}

float estimateClusterCap(const std::vector<ExtractedRepeaterTree::Leaf>& cluster,
                         int parent_x, int parent_y, double c_per_m,
                         int dbu_per_um) {
    float pin_cap = 0.0f;
    int min_x = parent_x, max_x = parent_x;
    int min_y = parent_y, max_y = parent_y;
    for (const auto& l : cluster) {
        pin_cap += l.capacitance;
        min_x = std::min(min_x, l.x);
        max_x = std::max(max_x, l.x);
        min_y = std::min(min_y, l.y);
        max_y = std::max(max_y, l.y);
    }
    const double hpwl_m = double((max_x - min_x) + (max_y - min_y)) /
                          (std::max(1, dbu_per_um) * 1.0e6);
    // Mild Steiner factor for multi-pin clusters.
    const double wire_cap =
        hpwl_m * c_per_m * (1.0 + 0.12 * std::sqrt(double(cluster.size())));
    return pin_cap + static_cast<float>(wire_cap);
}

BufferLocation snapTarget(const IncrementalAbacus* abacus, int tx, int ty,
                          odb::dbMaster* master, int snap_radius_dbu) {
    if (!abacus || !abacus->active() || !master) {
        return {tx, ty};
    }
    int out_x = tx;
    int out_y = ty;
    const int radius = std::max(1, snap_radius_dbu);
    if (abacus->findLowDensityTarget(tx, ty,
                                     static_cast<int>(master->getWidth()),
                                     radius, /*max_util=*/0.84, out_x, out_y)) {
        return {out_x, out_y};
    }
    return {tx, ty};
}

struct CandidateTopology {
    TopologyKind kind = TopologyKind::DissolveDirect;
    BufferTreePlan plan;
    // Populated only for TopologyKind::InPlacePolaritySwap (zero new cells/nets).
    std::vector<std::pair<odb::dbInst*, odb::dbMaster*>> inplace_swaps;
    std::vector<std::pair<odb::dbITerm*, odb::dbNet*>> inplace_retaps;
    // Populated only for TopologyKind::CriticalBranchBypass (zero demolition of
    // existing repeaters/non-critical leaves; detaches only buried hot leaves).
    odb::dbNet* bypass_tap_net = nullptr;
    std::vector<odb::dbITerm*> bypass_leaves;
};

// Build Topology E: Exact O(N) In-Place Polarity-Consistent BUF <-> INV Tree
// Replacement DP on an existing depth >= 2 repeater tree.
//
// State dp[u][delta_p] (delta_p in {0, 1}) tracks the minimum delay+loading
// cost for the subtree rooted at repeater u when u's input polarity is flipped
// by delta_p relative to the original tree:
//   - Direct leaf sinks on u's output net require output delta_p == 0, EXCEPT
//     when u is an intermediate non-inverting BUF with 1..4 direct leaves,
//     dp_in == 0, dp_out == 1, and u's input net has fanout headroom — in that
//     case u's direct leaves can be re-tapped up to u.in_net (preserving exact
//     polarity!) so serial multi-tap BUF chains unlock in-place BUF->INV pairs.
//   - Root-adjacent repeaters require input delta_p == 0.
// Guarantees exact per-leaf polarity invariance with ZERO new cells/nets and
// strict area + input-cap reduction whenever BUF stages convert to INV stages.
std::optional<CandidateTopology> buildInPlacePolaritySwap(
    const ExtractedRepeaterTree& tree, const RepeaterLibrary& rlib,
    sta::dbSta* sta, unsigned rep_fo_cap, const TechDesignScale& scale) {
    if (tree.internal_repeaters.size() < 2u || tree.max_depth < 2u ||
        rlib.invs.empty() || !sta) {
        return std::nullopt;
    }
    auto* network = sta->getDbNetwork();
    auto* scene = sta->cmdScene();
    const size_t n = tree.internal_repeaters.size();
    const float r_fallback = (scale.r_typ > 0.0f) ? scale.r_typ : 1.0f;
    const float d_fo4 = (scale.d_fo4 > 0.0f) ? scale.d_fo4 : 1.0e-11f;
    const double c_floor = std::max(1e-18, 0.25 * double(scale.c_typ));

    struct NodeInfo {
        odb::dbInst* inst = nullptr;
        odb::dbNet* in_net = nullptr;
        odb::dbNet* out_net = nullptr;
        bool orig_is_inv = false;
        bool has_direct_bterm = false;
        bool direct_leaves_all_noncrit = true;
        std::vector<odb::dbITerm*> direct_leaves;
        float direct_leaves_cap = 0.0f;
        unsigned in_net_fanout = 0;
        int parent = -1;
        std::vector<int> children;
        float out_cap = 0.0f;
        float parent_res = 0.0f;
        const DualPolarityRepeater* buf_cand = nullptr;
        const DualPolarityRepeater* inv_cand = nullptr;
    };

    std::vector<NodeInfo> nodes(n);
    for (auto& nd : nodes) {
        nd.parent_res = r_fallback;
    }
    std::unordered_map<odb::dbNet*, int> out_net_to_idx;
    std::unordered_set<odb::dbInst*> rep_set(tree.internal_repeaters.begin(),
                                             tree.internal_repeaters.end());
    out_net_to_idx.reserve(n * 2);

    auto countNetFanout = [](odb::dbNet* net) -> unsigned {
        unsigned fo = 0;
        if (!net) {
            return fo;
        }
        for (auto* it : net->getITerms()) {
            if (it->getIoType() == odb::dbIoType::INPUT ||
                it->getIoType() == odb::dbIoType::INOUT) {
                ++fo;
            }
        }
        for (auto* bt : net->getBTerms()) {
            if (bt->getIoType() == odb::dbIoType::OUTPUT ||
                bt->getIoType() == odb::dbIoType::INOUT) {
                ++fo;
            }
        }
        return fo;
    };

    for (size_t i = 0; i < n; ++i) {
        auto* rep = tree.internal_repeaters[i];
        odb::dbITerm* in_p = nullptr;
        odb::dbITerm* out_p = nullptr;
        if (!getSingleRepeaterPins(rep, in_p, out_p) || !in_p->getNet() ||
            !out_p->getNet()) {
            return std::nullopt;
        }
        auto* lc = network->libertyCell(network->dbToSta(rep->getMaster()));
        if (!lc) {
            return std::nullopt;
        }
        nodes[i].inst = rep;
        nodes[i].in_net = in_p->getNet();
        nodes[i].out_net = out_p->getNet();
        nodes[i].orig_is_inv = lc->isInverter();
        nodes[i].in_net_fanout = countNetFanout(nodes[i].in_net);
        const float load_cap = sta->graphDelayCalc()->loadCap(
            network->dbToSta(out_p), scene, sta::MinMax::max());
        nodes[i].out_cap = std::isfinite(load_cap) ? std::max(0.0f, load_cap) : 0.0f;
        out_net_to_idx.emplace(nodes[i].out_net, static_cast<int>(i));
    }

    float root_res = r_fallback;
    if (tree.root_driver_iterm) {
        if (const auto* lp = network->libertyPort(
                network->dbToSta(tree.root_driver_iterm))) {
            const float r = lp->driveResistance();
            if (std::isfinite(r) && r > 0.0f) {
                root_res = r;
            }
        }
    }

    std::vector<int> top_roots;
    for (size_t i = 0; i < n; ++i) {
        if (nodes[i].in_net == tree.root_net) {
            nodes[i].parent = -1;
            nodes[i].parent_res = root_res;
            top_roots.push_back(static_cast<int>(i));
        } else {
            const auto it = out_net_to_idx.find(nodes[i].in_net);
            if (it == out_net_to_idx.end()) {
                return std::nullopt;
            }
            nodes[i].parent = it->second;
            nodes[it->second].children.push_back(static_cast<int>(i));
            odb::dbITerm* pin_in = nullptr;
            odb::dbITerm* pin_out = nullptr;
            if (getSingleRepeaterPins(nodes[it->second].inst, pin_in, pin_out)) {
                if (const auto* lp =
                        network->libertyPort(network->dbToSta(pin_out))) {
                    const float r = lp->driveResistance();
                    if (std::isfinite(r) && r > 0.0f) {
                        nodes[i].parent_res = r;
                    }
                }
            }
        }
        // Collect all direct non-repeater leaf pins on out_net.
        for (auto* it : nodes[i].out_net->getITerms()) {
            if (it->getIoType() != odb::dbIoType::INPUT &&
                it->getIoType() != odb::dbIoType::INOUT) {
                continue;
            }
            if (!rep_set.contains(it->getInst())) {
                nodes[i].direct_leaves.push_back(it);
                nodes[i].direct_leaves_cap += itermPinCap(network, it);
                const float lslk = pinSetupSlack(sta, network->dbToSta(it));
                if (std::isfinite(lslk) &&
                    lslk <= tree.worst_leaf_slack + 0.58f * d_fo4) {
                    nodes[i].direct_leaves_all_noncrit = false;
                }
            }
        }
        if (!nodes[i].out_net->getBTerms().empty()) {
            nodes[i].has_direct_bterm = true;
        }
        nodes[i].buf_cand = rlib.pickForCap(/*want_inv=*/false, nodes[i].out_cap,
                                            0.55f);
        nodes[i].inv_cand = rlib.pickForCap(/*want_inv=*/true, nodes[i].out_cap,
                                            0.55f);
    }
    if (top_roots.empty()) {
        return std::nullopt;
    }

    // Bottom-up postorder DP: dp[u][dp_in] = min cost; choice[u][dp_in] in {0=BUF, 1=INV}.
    constexpr double kHuge = 1e30;
    std::vector<std::array<double, 2>> dp(n, {kHuge, kHuge});
    std::vector<std::array<int8_t, 2>> choice(n, {-1, -1});
    std::vector<std::array<bool, 2>> retap_used(n, {false, false});

    auto nodeCost = [&](const NodeInfo& u, bool pick_inv,
                        bool with_retap) -> double {
        const auto* rep = pick_inv ? u.inv_cand : u.buf_cand;
        if (!rep || !rep->master) {
            return kHuge;
        }
        const double eff_out_cap =
            with_retap ? std::max(c_floor, double(u.out_cap) -
                                               double(u.direct_leaves_cap))
                       : double(u.out_cap);
        const double stage_d =
            double(rep->intrinsic_delay) + double(rep->drive_res) * eff_out_cap;
        const double load_pen =
            0.30 * double(u.parent_res) * double(rep->input_cap);
        // Re-tapping direct leaves up to in_net adds their pin+wire load to
        // in_net's driver; price it conservatively so DP only re-taps when the
        // downstream BUF->INV conversion beats keeping BUF.
        const double retap_pen =
            with_retap
                ? (double(u.parent_res) * double(u.direct_leaves_cap) +
                   0.05 * double(d_fo4) * double(u.direct_leaves.size()))
                : 0.0;
        // Tiny tie-breaker favoring INV (smaller area/power at equal delay).
        return stage_d + load_pen + retap_pen +
               (pick_inv ? 0.0 : 0.0067 * double(d_fo4));
    };

    auto solveSubtree = [&](auto& self, int u) -> void {
        for (int c : nodes[u].children) {
            self(self, c);
        }
        const bool has_direct =
            !nodes[u].direct_leaves.empty() || nodes[u].has_direct_bterm;
        for (int dp_in = 0; dp_in < 2; ++dp_in) {
            double best = kHuge;
            int8_t best_ch = -1;
            bool best_retap = false;
            for (int ch = 0; ch < 2; ++ch) {
                const bool pick_inv = (ch == 1);
                const bool toggled = (pick_inv != nodes[u].orig_is_inv);
                const int dp_out = dp_in ^ (toggled ? 1 : 0);
                bool need_retap = false;
                if (has_direct && dp_out != 0) {
                    // Can re-tap direct leaves to in_net iff u was originally
                    // non-inverting, in_net stays at dp_in == 0, u has child
                    // repeaters to benefit from the flip, <= 4 direct leaves,
                    // no BTerm, and in_net has fanout headroom.
                    const bool can_retap =
                        !nodes[u].orig_is_inv && dp_in == 0 &&
                        !nodes[u].has_direct_bterm &&
                        nodes[u].direct_leaves_all_noncrit &&
                        !nodes[u].children.empty() &&
                        !nodes[u].direct_leaves.empty() &&
                        nodes[u].direct_leaves.size() <= 4u &&
                        nodes[u].in_net_fanout + nodes[u].direct_leaves.size() <=
                            rep_fo_cap;
                    if (!can_retap) {
                        continue;
                    }
                    need_retap = true;
                }
                double cost = nodeCost(nodes[u], pick_inv, need_retap);
                if (cost >= kHuge * 0.5) {
                    continue;
                }
                bool ok = true;
                for (int c : nodes[u].children) {
                    if (dp[c][dp_out] >= kHuge * 0.5) {
                        ok = false;
                        break;
                    }
                    cost += dp[c][dp_out];
                }
                if (ok && cost < best) {
                    best = cost;
                    best_ch = static_cast<int8_t>(ch);
                    best_retap = need_retap;
                }
            }
            dp[u][dp_in] = best;
            choice[u][dp_in] = best_ch;
            retap_used[u][dp_in] = best_retap;
        }
    };

    CandidateTopology cand;
    cand.kind = TopologyKind::InPlacePolaritySwap;
    cand.plan.net = tree.root_net;

    unsigned flipped_buf_to_inv = 0;
    std::unordered_map<odb::dbNet*, unsigned> added_retap_fo;
    auto traceBack = [&](auto& self, int u, int dp_in) -> bool {
        const int8_t ch = choice[u][dp_in];
        if (ch < 0) {
            return false;
        }
        const bool pick_inv = (ch == 1);
        const auto* rep = pick_inv ? nodes[u].inv_cand : nodes[u].buf_cand;
        if (!rep || !rep->master) {
            return false;
        }
        if (pick_inv && !nodes[u].orig_is_inv) {
            ++flipped_buf_to_inv;
        }
        if (rep->master != nodes[u].inst->getMaster()) {
            cand.inplace_swaps.emplace_back(nodes[u].inst, rep->master);
        }
        if (retap_used[u][dp_in]) {
            unsigned& extra = added_retap_fo[nodes[u].in_net];
            extra += static_cast<unsigned>(nodes[u].direct_leaves.size());
            if (nodes[u].in_net_fanout + extra > rep_fo_cap) {
                return false;
            }
            for (auto* lf : nodes[u].direct_leaves) {
                cand.inplace_retaps.emplace_back(lf, nodes[u].in_net);
            }
        }
        const bool toggled = (pick_inv != nodes[u].orig_is_inv);
        const int dp_out = dp_in ^ (toggled ? 1 : 0);
        for (int c : nodes[u].children) {
            if (!self(self, c, dp_out)) {
                return false;
            }
        }
        return true;
    };

    for (int r : top_roots) {
        solveSubtree(solveSubtree, r);
        if (dp[r][0] >= kHuge * 0.5 || !traceBack(traceBack, r, 0)) {
            return std::nullopt;
        }
    }

    if (flipped_buf_to_inv == 0u || cand.inplace_swaps.empty()) {
        return std::nullopt;
    }
    return cand;
}

// Build Topology A: DissolveDirect (0 repeaters if all positive, or 1 INV if
// inverted leaves exist and everything fits within fanout_cap).
std::optional<CandidateTopology> buildDissolveDirect(
    const ExtractedRepeaterTree& tree, const RepeaterLibrary& rlib,
    unsigned root_fo_cap, unsigned rep_fo_cap, double c_per_m,
    const TechDesignScale& scale, const IncrementalAbacus* abacus) {
    if (tree.internal_repeaters.empty()) {
        return std::nullopt;
    }
    std::vector<ExtractedRepeaterTree::Leaf> pos_leaves;
    std::vector<ExtractedRepeaterTree::Leaf> inv_leaves;
    for (const auto& l : tree.leaves) {
        if (l.inverted) {
            inv_leaves.push_back(l);
        } else {
            pos_leaves.push_back(l);
        }
    }

    CandidateTopology cand;
    cand.kind = TopologyKind::DissolveDirect;
    cand.plan.net = tree.root_net;

    if (inv_leaves.empty()) {
        if (pos_leaves.size() > root_fo_cap) {
            return std::nullopt;
        }
        return cand;
    }
    if (rlib.invs.empty()) {
        return std::nullopt;
    }
    if (inv_leaves.size() > rep_fo_cap ||
        pos_leaves.size() + 1u > root_fo_cap) {
        return std::nullopt;
    }
    const auto [cx, cy] = clusterCentroid(inv_leaves);
    const int tx = static_cast<int>(std::llround(0.35 * tree.root_x + 0.65 * cx));
    const int ty = static_cast<int>(std::llround(0.35 * tree.root_y + 0.65 * cy));
    const float est_cap =
        estimateClusterCap(inv_leaves, tx, ty, c_per_m, scale.dbu_per_micron);
    const auto* inv = rlib.pickForCap(/*want_inv=*/true, est_cap, 0.50f);
    if (!inv) {
        return std::nullopt;
    }
    BufferTreeNode node;
    node.master = inv->master;
    node.location =
        snapTarget(abacus, tx, ty, inv->master, scale.snapRadiusDbu(8.0));
    for (const auto& l : inv_leaves) {
        node.loads.push_back(l.iterm);
    }
    cand.plan.nodes.push_back(std::move(node));
    return cand;
}

// Build Topology B: ParallelSingleStage (1 level of spatially-clustered BUFs
// for positive leaves and INVs for inverted leaves directly off root_net).
std::optional<CandidateTopology> buildParallelSingleStage(
    const ExtractedRepeaterTree& tree, const RepeaterLibrary& rlib,
    unsigned root_fo_cap, unsigned rep_fo_cap, float crit_band, double c_per_m,
    const TechDesignScale& scale, const IncrementalAbacus* abacus) {
    if (tree.leaves.size() < 4u) {
        return std::nullopt;
    }
    const unsigned max_root_branches = std::min(root_fo_cap, 12u);
    if (max_root_branches < 2u) {
        return std::nullopt;
    }

    std::vector<ExtractedRepeaterTree::Leaf> crit_pos, nc_pos, crit_inv, nc_inv;
    for (const auto& l : tree.leaves) {
        const bool is_crit = l.slack <= tree.worst_leaf_slack + crit_band;
        if (l.inverted) {
            (is_crit ? crit_inv : nc_inv).push_back(l);
        } else {
            (is_crit ? crit_pos : nc_pos).push_back(l);
        }
    }
    if ((!crit_pos.empty() || !nc_pos.empty()) && rlib.bufs.empty()) {
        return std::nullopt;
    }
    if ((!crit_inv.empty() || !nc_inv.empty()) && rlib.invs.empty()) {
        return std::nullopt;
    }

    auto minClusters = [&](size_t n, unsigned fo) -> unsigned {
        return n == 0 ? 0u : static_cast<unsigned>((n + fo - 1u) / fo);
    };
    const unsigned min_needed =
        minClusters(crit_pos.size() + nc_pos.size(), rep_fo_cap) +
        minClusters(crit_inv.size() + nc_inv.size(), rep_fo_cap);
    if (min_needed == 0u || min_needed > max_root_branches) {
        return std::nullopt;
    }

    // Give critical leaves lighter fanout when root branch budget allows.
    const unsigned nc_clusters =
        minClusters(nc_pos.size(), rep_fo_cap) +
        minClusters(nc_inv.size(), rep_fo_cap);
    unsigned crit_fo = std::clamp(rep_fo_cap / 2u, 6u, 10u);
    if (minClusters(crit_pos.size(), crit_fo) +
            minClusters(crit_inv.size(), crit_fo) + nc_clusters >
        max_root_branches) {
        crit_fo = rep_fo_cap;
    }

    std::vector<std::vector<ExtractedRepeaterTree::Leaf>> pos_clusters;
    std::vector<std::vector<ExtractedRepeaterTree::Leaf>> inv_clusters;
    auto gx = [](const ExtractedRepeaterTree::Leaf& l) { return l.x; };
    auto gy = [](const ExtractedRepeaterTree::Leaf& l) { return l.y; };

    if (!crit_pos.empty()) {
        kdPartition(crit_pos, 0, crit_pos.size(), crit_fo, gx, gy, pos_clusters);
    }
    if (!nc_pos.empty()) {
        kdPartition(nc_pos, 0, nc_pos.size(), rep_fo_cap, gx, gy, pos_clusters);
    }
    if (!crit_inv.empty()) {
        kdPartition(crit_inv, 0, crit_inv.size(), crit_fo, gx, gy, inv_clusters);
    }
    if (!nc_inv.empty()) {
        kdPartition(nc_inv, 0, nc_inv.size(), rep_fo_cap, gx, gy, inv_clusters);
    }
    if (pos_clusters.size() + inv_clusters.size() > max_root_branches) {
        pos_clusters.clear();
        inv_clusters.clear();
        std::vector<ExtractedRepeaterTree::Leaf> all_pos, all_inv;
        for (const auto& l : tree.leaves) {
            (l.inverted ? all_inv : all_pos).push_back(l);
        }
        if (!all_pos.empty()) {
            kdPartition(all_pos, 0, all_pos.size(), rep_fo_cap, gx, gy,
                        pos_clusters);
        }
        if (!all_inv.empty()) {
            kdPartition(all_inv, 0, all_inv.size(), rep_fo_cap, gx, gy,
                        inv_clusters);
        }
    }
    if (pos_clusters.empty() && inv_clusters.empty()) {
        return std::nullopt;
    }
    if (pos_clusters.size() + inv_clusters.size() > max_root_branches) {
        return std::nullopt;
    }

    CandidateTopology cand;
    cand.kind = TopologyKind::ParallelSingleStage;
    cand.plan.net = tree.root_net;

    auto emitClusters =
        [&](const std::vector<std::vector<ExtractedRepeaterTree::Leaf>>& clusters,
            bool is_inv) {
            for (const auto& cl : clusters) {
                const auto [cx, cy] = clusterCentroid(cl);
                const int tx = static_cast<int>(
                    std::llround(0.35 * tree.root_x + 0.65 * cx));
                const int ty = static_cast<int>(
                    std::llround(0.35 * tree.root_y + 0.65 * cy));
                const float est_cap =
                    estimateClusterCap(cl, tx, ty, c_per_m, scale.dbu_per_micron);
                const auto* rep = rlib.pickForCap(is_inv, est_cap, 0.55f);
                if (!rep) {
                    return false;
                }
                BufferTreeNode node;
                node.master = rep->master;
                node.location = snapTarget(abacus, tx, ty, rep->master,
                                           scale.snapRadiusDbu(8.0));
                for (const auto& l : cl) {
                    node.loads.push_back(l.iterm);
                }
                cand.plan.nodes.push_back(std::move(node));
            }
            return true;
        };

    if (!emitClusters(pos_clusters, /*is_inv=*/false) ||
        !emitClusters(inv_clusters, /*is_inv=*/true)) {
        return std::nullopt;
    }
    return cand;
}

// Build Topology C: Slack-Stratified Spatially-Clustered Balanced Dual-Polarity
// Tree (either INV-trunk -> INV/BUF leaves OR BUF-trunk -> BUF/INV leaves),
// automatically elevating >F^2 non-critical overflow to depth 3 while keeping
// ALL critical leaves at depth 2 (or depth 1 for critical inverted leaves off
// an INV trunk!).
std::optional<CandidateTopology> buildBalancedTree(
    const ExtractedRepeaterTree& tree, const RepeaterLibrary& rlib,
    bool inv_trunk, unsigned root_fo_cap, unsigned rep_fo_cap, float crit_band,
    double c_per_m, const TechDesignScale& scale,
    const IncrementalAbacus* abacus) {
    if (tree.leaves.size() < 4u || root_fo_cap < 1u || rep_fo_cap < 2u) {
        return std::nullopt;
    }
    if (inv_trunk && rlib.invs.empty()) {
        return std::nullopt;
    }
    if (!inv_trunk && rlib.bufs.empty()) {
        return std::nullopt;
    }

    std::vector<ExtractedRepeaterTree::Leaf> crit_pos, nc_pos, crit_inv, nc_inv;
    for (const auto& l : tree.leaves) {
        const bool is_crit = l.slack <= tree.worst_leaf_slack + crit_band;
        if (l.inverted) {
            (is_crit ? crit_inv : nc_inv).push_back(l);
        } else {
            (is_crit ? crit_pos : nc_pos).push_back(l);
        }
    }
    // If >70% of leaves fall in crit_band on a huge tree, tighten to the
    // hottest 25% so critical leaves still get light depth-2 priority.
    const size_t total_crit = crit_pos.size() + crit_inv.size();
    if (tree.leaves.size() > rep_fo_cap * rep_fo_cap &&
        total_crit > (tree.leaves.size() * 7u) / 10u) {
        std::vector<float> slacks;
        slacks.reserve(tree.leaves.size());
        for (const auto& l : tree.leaves) {
            slacks.push_back(l.slack);
        }
        std::sort(slacks.begin(), slacks.end());
        const float tight_cut = slacks[std::min(slacks.size() - 1,
                                                slacks.size() / 4)];
        crit_pos.clear();
        nc_pos.clear();
        crit_inv.clear();
        nc_inv.clear();
        for (const auto& l : tree.leaves) {
            const bool is_crit = l.slack <= tight_cut;
            if (l.inverted) {
                (is_crit ? crit_inv : nc_inv).push_back(l);
            } else {
                (is_crit ? crit_pos : nc_pos).push_back(l);
            }
        }
    }

    // Place L1 trunk near root pulled 20% toward critical leaf centroid.
    long long csx = 0, csy = 0, ccnt = 0;
    for (const auto& l : crit_pos) {
        csx += l.x;
        csy += l.y;
        ++ccnt;
    }
    for (const auto& l : crit_inv) {
        csx += l.x;
        csy += l.y;
        ++ccnt;
    }
    if (ccnt == 0) {
        for (const auto& l : tree.leaves) {
            csx += l.x;
            csy += l.y;
            ++ccnt;
        }
    }
    const int crit_cx = static_cast<int>(csx / std::max<long long>(1, ccnt));
    const int crit_cy = static_cast<int>(csy / std::max<long long>(1, ccnt));
    const int trunk_tx =
        static_cast<int>(std::llround(0.80 * tree.root_x + 0.20 * crit_cx));
    const int trunk_ty =
        static_cast<int>(std::llround(0.80 * tree.root_y + 0.20 * crit_cy));

    // Size trunk proportionally to expected L2 fanout cap (avoiding choking
    // weak DFF roots with an oversized X20 trunk; tuneNeighborhood refines).
    const unsigned est_trunk_fo = std::min<unsigned>(
        rep_fo_cap,
        std::max<unsigned>(
            2u, static_cast<unsigned>(
                    (tree.leaves.size() + rep_fo_cap - 1u) / rep_fo_cap)));
    const float fallback_cap =
        (scale.c_buf_typ > 0.0f) ? scale.c_buf_typ : scale.c_typ;
    const float avg_child_cap =
        (!rlib.invs.empty() && inv_trunk)
            ? rlib.invs[rlib.invs.size() / 2].input_cap
            : (!rlib.bufs.empty() ? rlib.bufs[rlib.bufs.size() / 2].input_cap
                                  : fallback_cap);
    const float est_trunk_cap =
        float(est_trunk_fo) * avg_child_cap +
        static_cast<float>(
            double(std::abs(crit_cx - trunk_tx) + std::abs(crit_cy - trunk_ty)) /
            (std::max(1, scale.dbu_per_micron) * 1.0e6) * c_per_m * 2.0);
    const auto* trunk_rep = rlib.pickForCap(inv_trunk, est_trunk_cap, 0.50f);
    if (!trunk_rep) {
        trunk_rep = rlib.pickStrong(inv_trunk);
    }
    if (!trunk_rep) {
        return std::nullopt;
    }
    const BufferLocation trunk_loc = snapTarget(
        abacus, trunk_tx, trunk_ty, trunk_rep->master, scale.snapRadiusDbu(8.0));

    auto gx = [](const ExtractedRepeaterTree::Leaf& l) { return l.x; };
    auto gy = [](const ExtractedRepeaterTree::Leaf& l) { return l.y; };
    auto ceilDiv = [](size_t a, unsigned b) -> unsigned {
        return a == 0 ? 0u : static_cast<unsigned>((a + b - 1u) / b);
    };

    // Pack non-critical leaves first to see if everything fits in depth 2 or
    // needs Tier-3 super-clusters.
    std::vector<std::vector<ExtractedRepeaterTree::Leaf>> nc_pos_cl;
    std::vector<std::vector<ExtractedRepeaterTree::Leaf>> nc_inv_cl;
    if (!nc_pos.empty()) {
        kdPartition(nc_pos, 0, nc_pos.size(), rep_fo_cap, gx, gy, nc_pos_cl);
    }
    if (!nc_inv.empty()) {
        kdPartition(nc_inv, 0, nc_inv.size(), rep_fo_cap, gx, gy, nc_inv_cl);
    }

    // Reserve trunk slots needed for non-critical tier (either direct L2 or
    // Tier-3 super-clusters if too many).
    const unsigned nc_l2_need =
        static_cast<unsigned>(nc_pos_cl.size() + nc_inv_cl.size());
    const unsigned nc_l3_need =
        ceilDiv(nc_pos_cl.size(), rep_fo_cap) +
        ceilDiv(nc_inv_cl.size(), rep_fo_cap);

    // Choose critical leaf fanout target: light (6..10) when trunk slots allow.
    unsigned crit_fo = std::clamp(rep_fo_cap / 2u, 6u, 10u);
    const unsigned crit_light_need =
        ceilDiv(crit_pos.size(), crit_fo) + ceilDiv(crit_inv.size(), crit_fo);
    if (crit_light_need + nc_l2_need > rep_fo_cap) {
        // Check if raising crit_fo lets the WHOLE tree stay at depth 2!
        const unsigned avail_for_crit_d2 =
            (nc_l2_need < rep_fo_cap) ? (rep_fo_cap - nc_l2_need) : 0u;
        const unsigned crit_dense_need =
            ceilDiv(crit_pos.size(), rep_fo_cap) +
            ceilDiv(crit_inv.size(), rep_fo_cap);
        if (avail_for_crit_d2 >= crit_dense_need && avail_for_crit_d2 > 0u) {
            const size_t crit_tot = crit_pos.size() + crit_inv.size();
            crit_fo = std::clamp(
                ceilDiv(crit_tot, avail_for_crit_d2), crit_fo, rep_fo_cap);
        } else if (crit_light_need + nc_l3_need > rep_fo_cap) {
            crit_fo = rep_fo_cap;
        }
    }

    // Special fast-path on INV-trunk: if there are <= 2 critical inverted
    // leaves and room on the trunk, drive them DIRECTLY at Depth 1 off trunk!
    std::vector<ExtractedRepeaterTree::Leaf> trunk_direct_loads;
    if (inv_trunk && !crit_inv.empty() && crit_inv.size() <= 2u) {
        const unsigned est_used =
            ceilDiv(crit_pos.size(), crit_fo) +
            std::min(nc_l2_need, nc_l3_need) +
            static_cast<unsigned>(crit_inv.size());
        if (est_used <= rep_fo_cap) {
            trunk_direct_loads = std::move(crit_inv);
            crit_inv.clear();
        }
    }

    std::vector<std::vector<ExtractedRepeaterTree::Leaf>> crit_pos_cl;
    std::vector<std::vector<ExtractedRepeaterTree::Leaf>> crit_inv_cl;
    if (!crit_pos.empty()) {
        kdPartition(crit_pos, 0, crit_pos.size(), crit_fo, gx, gy, crit_pos_cl);
    }
    if (!crit_inv.empty()) {
        kdPartition(crit_inv, 0, crit_inv.size(), crit_fo, gx, gy, crit_inv_cl);
    }

    // Verify critical clusters + direct loads + minimum non-critical super slots
    // fit under the L1 trunk.
    unsigned trunk_used =
        static_cast<unsigned>(trunk_direct_loads.size() + crit_pos_cl.size() +
                              crit_inv_cl.size());
    if (trunk_used + nc_l3_need > rep_fo_cap) {
        // Re-pack critical leaves at full rep_fo_cap if still too many.
        crit_pos_cl.clear();
        crit_inv_cl.clear();
        if (!crit_pos.empty()) {
            kdPartition(crit_pos, 0, crit_pos.size(), rep_fo_cap, gx, gy,
                        crit_pos_cl);
        }
        if (!crit_inv.empty()) {
            kdPartition(crit_inv, 0, crit_inv.size(), rep_fo_cap, gx, gy,
                        crit_inv_cl);
        }
        trunk_used = static_cast<unsigned>(trunk_direct_loads.size() +
                                           crit_pos_cl.size() +
                                           crit_inv_cl.size());
        if (trunk_used + nc_l3_need > rep_fo_cap) {
            return std::nullopt;
        }
    }

    const bool nc_fits_depth2 = (trunk_used + nc_l2_need <= rep_fo_cap);

    CandidateTopology cand;
    cand.kind = inv_trunk ? TopologyKind::BalancedInvTree
                          : TopologyKind::BalancedBufTree;
    cand.plan.net = tree.root_net;

    std::vector<std::size_t> trunk_children;

    auto emitLeafNode =
        [&](const std::vector<ExtractedRepeaterTree::Leaf>& cl, bool want_inv,
            int parent_x, int parent_y, double parent_bias,
            float cap_util) -> std::optional<std::size_t> {
        const auto [cx, cy] = clusterCentroid(cl);
        const int tx = static_cast<int>(
            std::llround(parent_bias * parent_x + (1.0 - parent_bias) * cx));
        const int ty = static_cast<int>(
            std::llround(parent_bias * parent_y + (1.0 - parent_bias) * cy));
        const float est_cap =
            estimateClusterCap(cl, tx, ty, c_per_m, scale.dbu_per_micron);
        const auto* rep = rlib.pickForCap(want_inv, est_cap, cap_util);
        if (!rep) {
            return std::nullopt;
        }
        BufferTreeNode node;
        node.master = rep->master;
        node.location =
            snapTarget(abacus, tx, ty, rep->master, scale.snapRadiusDbu(8.0));
        for (const auto& l : cl) {
            node.loads.push_back(l.iterm);
        }
        cand.plan.nodes.push_back(std::move(node));
        return cand.plan.nodes.size() - 1u;
    };

    // Level-2 critical leaf drivers:
    //   On INV trunk (-): pos (+) needs INV; inv (-) needs BUF.
    //   On BUF trunk (+): pos (+) needs BUF; inv (-) needs INV.
    for (const auto& cl : crit_pos_cl) {
        auto idx = emitLeafNode(cl, /*want_inv=*/inv_trunk, trunk_loc.x,
                                trunk_loc.y, 0.40, 0.50f);
        if (!idx) {
            return std::nullopt;
        }
        trunk_children.push_back(*idx);
    }
    for (const auto& cl : crit_inv_cl) {
        auto idx = emitLeafNode(cl, /*want_inv=*/!inv_trunk, trunk_loc.x,
                                trunk_loc.y, 0.40, 0.50f);
        if (!idx) {
            return std::nullopt;
        }
        trunk_children.push_back(*idx);
    }

    // Non-critical leaves (either Depth-2 directly under trunk, or Depth-3
    // under spatially-grouped L2 intermediate repeaters).
    auto emitNonCriticalTier =
        [&](std::vector<std::vector<ExtractedRepeaterTree::Leaf>>& clusters,
            bool leaf_is_inverted) -> bool {
        if (clusters.empty()) {
            return true;
        }
        if (nc_fits_depth2) {
            // Parity from trunk:
            //   inv_trunk (trunk=-): pos(+) needs INV, inv(-) needs BUF
            //   buf_trunk (trunk=+): pos(+) needs BUF, inv(-) needs INV
            const bool l2_is_inv = (inv_trunk != leaf_is_inverted);
            for (const auto& cl : clusters) {
                auto idx = emitLeafNode(cl, l2_is_inv, trunk_loc.x, trunk_loc.y,
                                        0.30, 0.60f);
                if (!idx) {
                    return false;
                }
                trunk_children.push_back(*idx);
            }
            return true;
        }

        // Hybrid Depth-3 overflow: group leaf clusters spatially into L2
        // intermediate super-clusters (each <= rep_fo_cap).
        // Parity table:
        //   inv_trunk(-), pos(+): L2 BUF(-) -> L3 INV(+)  (1^0^1 = 0)
        //   inv_trunk(-), inv(-): L2 INV(+) -> L3 INV(-)  (1^1^1 = 1)
        //   buf_trunk(+), pos(+): L2 BUF(+) -> L3 BUF(+)  (0^0^0 = 0)
        //   buf_trunk(+), inv(-): L2 BUF(+) -> L3 INV(-)  (0^0^1 = 1)
        const bool l2_is_inv = (inv_trunk && leaf_is_inverted);
        const bool l3_is_inv = (inv_trunk || leaf_is_inverted);

        struct ClusterItem {
            size_t idx = 0;
            int cx = 0;
            int cy = 0;
        };
        std::vector<ClusterItem> items;
        items.reserve(clusters.size());
        for (size_t i = 0; i < clusters.size(); ++i) {
            const auto [cx, cy] = clusterCentroid(clusters[i]);
            items.push_back({i, cx, cy});
        }
        std::vector<std::vector<ClusterItem>> super_groups;
        kdPartition(items, 0, items.size(), rep_fo_cap,
                    [](const ClusterItem& c) { return c.cx; },
                    [](const ClusterItem& c) { return c.cy; }, super_groups);

        for (const auto& sg : super_groups) {
            long long sx = 0, sy = 0;
            for (const auto& item : sg) {
                sx += item.cx;
                sy += item.cy;
            }
            const int scx = static_cast<int>(sx / static_cast<long long>(sg.size()));
            const int scy = static_cast<int>(sy / static_cast<long long>(sg.size()));
            const int l2_tx = static_cast<int>(
                std::llround(0.45 * trunk_loc.x + 0.55 * scx));
            const int l2_ty = static_cast<int>(
                std::llround(0.45 * trunk_loc.y + 0.55 * scy));
            const auto* l2_rep = rlib.pickStrong(l2_is_inv);
            if (!l2_rep) {
                return false;
            }
            const BufferLocation l2_loc = snapTarget(
                abacus, l2_tx, l2_ty, l2_rep->master, scale.snapRadiusDbu(8.0));

            std::vector<std::size_t> l2_children;
            l2_children.reserve(sg.size());
            for (const auto& item : sg) {
                auto cidx = emitLeafNode(clusters[item.idx], l3_is_inv,
                                         l2_loc.x, l2_loc.y, 0.30, 0.65f);
                if (!cidx) {
                    return false;
                }
                l2_children.push_back(*cidx);
            }

            BufferTreeNode l2_node;
            l2_node.master = l2_rep->master;
            l2_node.location = l2_loc;
            l2_node.children = std::move(l2_children);
            cand.plan.nodes.push_back(std::move(l2_node));
            trunk_children.push_back(cand.plan.nodes.size() - 1u);
        }
        return true;
    };

    if (!emitNonCriticalTier(nc_pos_cl, /*leaf_is_inverted=*/false) ||
        !emitNonCriticalTier(nc_inv_cl, /*leaf_is_inverted=*/true)) {
        return std::nullopt;
    }

    if (trunk_children.empty() && trunk_direct_loads.empty()) {
        return std::nullopt;
    }

    // Finally emit the Level-1 trunk node (postorder: all children precede it!).
    BufferTreeNode trunk_node;
    trunk_node.master = trunk_rep->master;
    trunk_node.location = trunk_loc;
    for (const auto& l : trunk_direct_loads) {
        trunk_node.loads.push_back(l.iterm);
    }
    trunk_node.children = std::move(trunk_children);
    cand.plan.nodes.push_back(std::move(trunk_node));
    return cand;
}

float readPinSlewLimit(sta::dbSta* sta, const sta::Pin* pin) {
    if (!sta || !pin) {
        return kInf;
    }
    sta::Slew sl;
    const sta::RiseFall* rf = nullptr;
    const sta::Scene* sc = nullptr;
    float lim = 0.0f, slk = 0.0f;
    sta->checkSlew(pin, sta->scenes(), sta::MinMax::max(), false, sl, lim, slk,
                   rf, sc);
    return (sc && std::isfinite(lim) && lim > 0.0f) ? lim : kInf;
}

float computeLocalStageCost(const IncrementalAbacus* abacus, int root_x,
                            int root_y, const TechDesignScale& scale) {
    const float d_fo4 = (scale.d_fo4 > 0.0f) ? scale.d_fo4 : 1.0e-11f;
    const double base_cost = 0.042 * double(d_fo4);
    if (!abacus || !abacus->active()) {
        return static_cast<float>(base_cost);
    }
    const double util = abacus->localDensityAt(
        root_x, root_y, scale.localDensityRadiusDbu(14.0), 4);
    const double t = std::clamp((util - 0.72) / 0.10, 0.0, 1.0);
    return static_cast<float>(base_cost + 0.067 * double(d_fo4) * t);
}

std::vector<DualPolarityDriverCandidate> buildDriverCandidates(
    const ExtractedRepeaterTree& tree, LocalConeEvaluator& eval,
    bool allow_sequential) {
    std::vector<DualPolarityDriverCandidate> out;
    auto* sta = eval.sta();
    auto* analysis = eval.analysis();
    auto* cells = eval.cells();
    if (!sta || !analysis || !tree.root_inst || !tree.root_driver_iterm) {
        return out;
    }
    auto* network = sta->getDbNetwork();
    auto* r_inst = tree.root_inst;
    auto* r_cur_m = r_inst->getMaster();
    auto* r_cur_lc = network->libertyCell(network->dbToSta(r_cur_m));
    const auto* cur_port =
        network->libertyPort(network->dbToSta(tree.root_driver_iterm));
    if (!r_cur_m || !r_cur_lc || !cur_port) {
        return out;
    }

    auto avgDataInCap = [](const sta::LibertyCell* lc) -> float {
        float sum = 0.0f;
        unsigned cnt = 0;
        if (!lc) {
            return 0.0f;
        }
        sta::LibertyCellPortIterator it(const_cast<sta::LibertyCell*>(lc));
        while (it.hasNext()) {
            auto* p = it.next();
            if (p && p->direction()->isAnyInput() && !p->isClock()) {
                sum += p->capacitance();
                ++cnt;
            }
        }
        return cnt > 0u ? (sum / float(cnt)) : 0.0f;
    };

    const TechDesignScale& scale = analysis->techScale();
    float up_res = (scale.r_typ > 0.0f) ? scale.r_typ : 1.0f;
    for (auto* it : r_inst->getITerms()) {
        if (it->getIoType() != odb::dbIoType::INPUT ||
            it->getSigType().isSupply() ||
            it->getSigType() == odb::dbSigType::CLOCK) {
            continue;
        }
        if (auto* in_net = it->getNet()) {
            for (auto* pit : in_net->getITerms()) {
                if (pit->getIoType() == odb::dbIoType::OUTPUT) {
                    if (const auto* lp =
                            network->libertyPort(network->dbToSta(pit))) {
                        const float r = lp->driveResistance();
                        if (std::isfinite(r) && r > 0.0f) {
                            up_res = std::max(up_res, r);
                        }
                    }
                    break;
                }
            }
        }
    }

    const float cur_in_cap = avgDataInCap(r_cur_lc);
    const bool is_seq = r_cur_lc->hasSequentials();
    const std::string port_name = cur_port->name();

    auto makeCand =
        [&](odb::dbMaster* m,
            const sta::LibertyCell* lc) -> std::optional<DualPolarityDriverCandidate> {
        if (!m || !lc) {
            return std::nullopt;
        }
        auto* out_p = lc->findLibertyPort(port_name.c_str());
        if (!out_p) {
            return std::nullopt;
        }
        const float intr_def = float(out_p->intrinsicDelay(sta));
        const float res_def = out_p->driveResistance();
        if (!std::isfinite(res_def) || res_def <= 0.0f) {
            return std::nullopt;
        }
        const float intr_r = float(out_p->intrinsicDelay(
            sta::RiseFall::rise(), sta::MinMax::max(), sta));
        const float intr_f = float(out_p->intrinsicDelay(
            sta::RiseFall::fall(), sta::MinMax::max(), sta));
        const float res_r =
            out_p->driveResistance(sta::RiseFall::rise(), sta::MinMax::max());
        const float res_f =
            out_p->driveResistance(sta::RiseFall::fall(), sta::MinMax::max());

        DualPolarityDriverCandidate dc;
        dc.master = m;
        dc.intrinsic_rise = std::isfinite(intr_r) ? intr_r : intr_def;
        dc.intrinsic_fall = std::isfinite(intr_f) ? intr_f : intr_def;
        dc.drive_res_rise =
            (std::isfinite(res_r) && res_r > 0.0f) ? res_r : res_def;
        dc.drive_res_fall =
            (std::isfinite(res_f) && res_f > 0.0f) ? res_f : res_def;
        float cap_lim = 0.0f;
        bool exists = false;
        out_p->capacitanceLimit(sta::MinMax::max(), cap_lim, exists);
        if (exists && std::isfinite(cap_lim) && cap_lim > 0.0f) {
            dc.max_cap = cap_lim;
        }
        const float d_in_cap = avgDataInCap(lc) - cur_in_cap;
        if (is_seq) {
            // Sequential launch delay does not pay D-pin arrival in this cycle;
            // apply only a small guard for previous-stage D-pin loading.
            dc.upstream_delay_penalty =
                0.10f * up_res * std::max(0.0f, d_in_cap);
        } else {
            const float coeff = d_in_cap >= 0.0f ? 0.55f : 0.35f;
            dc.upstream_delay_penalty = coeff * up_res * d_in_cap;
        }
        dc.area = double(m->getWidth()) * double(m->getHeight());
        return dc;
    };

    std::unordered_set<odb::dbMaster*> seen;
    if (auto cur_dc = makeCand(r_cur_m, r_cur_lc)) {
        out.push_back(*cur_dc);
        seen.insert(r_cur_m);
    }

    const bool can_resize =
        cells && !r_inst->isFixed() && !r_inst->isDoNotTouch() &&
        !analysis->resizeExcluded(r_inst) && (!is_seq || allow_sequential) &&
        !analysis->protectedInputs(r_inst, allow_sequential);
    if (!can_resize) {
        return out;
    }

    const int cur_vt = analysis->vtRank(r_cur_m);
    auto equivs = cells->equivalentCells(r_inst, /*allow_downsize=*/true);
    for (const auto* cm : equivs) {
        if (!cm || !cm->master || !cm->cell || !seen.insert(cm->master).second) {
            continue;
        }
        if (!compatibleCellMasters(r_cur_m, cm->master)) {
            continue;
        }
        if (analysis->vtRank(cm->master) < cur_vt) {
            continue;
        }
        if (auto dc = makeCand(cm->master, cm->cell)) {
            out.push_back(*dc);
        }
    }
    return out;
}

// Compute 1-hop downstream NLDM slew-recovery bonus (rise, fall) for a leaf
// terminal when repeater insertion restores transition time to ~1.18 * slew_typ.
std::pair<float, float> computeLeafBufferedSlewBonus(
    sta::dbSta* sta, odb::dbITerm* leaf_iterm, const TechDesignScale& scale) {
    if (!sta || !sta->graph() || !leaf_iterm) {
        return {0.0f, 0.0f};
    }
    auto* network = sta->getDbNetwork();
    const sta::Scene* scene = sta->cmdScene();
    if (!network || !scene || !sta->cmdMode() || !sta->cmdMode()->sdc()) {
        return {0.0f, 0.0f};
    }
    const auto* pvt =
        sta->cmdMode()->sdc()->operatingConditions(sta::MinMax::max());
    const sta::Pin* lpin = network->dbToSta(leaf_iterm);
    sta::Vertex* lv = lpin ? sta->graph()->pinLoadVertex(lpin) : nullptr;
    if (!lv) {
        return {0.0f, 0.0f};
    }
    const float d_fo4 = (scale.d_fo4 > 0.0f) ? scale.d_fo4 : 45e-12f;
    const float slew_typ = (scale.slew_typ > 0.0f) ? scale.slew_typ : d_fo4;
    const float clean_slew = 1.18f * slew_typ;

    std::array<const sta::TimingArc*, 2> worst_arc{nullptr, nullptr};
    std::array<float, 2> worst_out_cap{4.0f * scale.c_typ, 4.0f * scale.c_typ};
    std::array<float, 2> worst_to_slk{kInf, kInf};

    sta::VertexOutEdgeIterator eiter(lv, sta->graph());
    while (eiter.hasNext()) {
        sta::Edge* edge = eiter.next();
        if (!edge || edge->isWire() || edge->role()->isTimingCheck()) {
            continue;
        }
        sta::Vertex* to_v = edge->to(sta->graph());
        if (!to_v || !to_v->pin()) {
            continue;
        }
        float out_c = 4.0f * scale.c_typ;
        if (const auto* to_lp = network->libertyPort(to_v->pin())) {
            if (auto* dr_net = network->net(to_v->pin())) {
                float c_sum = 0.0f;
                sta::NetConnectedPinIterator* pit =
                    network->connectedPinIterator(dr_net);
                while (pit->hasNext()) {
                    const sta::Pin* p = pit->next();
                    if (p != to_v->pin()) {
                        if (const auto* lp = network->libertyPort(p)) {
                            c_sum += lp->capacitance();
                        }
                    }
                }
                delete pit;
                if (c_sum > 0.0f) {
                    out_c = c_sum + std::max(scale.c_wire_base * 0.25f,
                                             scale.c_typ);
                }
            }
            (void)to_lp;
        }
        const float to_slk = float(sta->slack(
            to_v->pin(), sta::RiseFallBoth::riseFall(), sta->scenes(),
            sta::MinMax::max()));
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
                worst_arc[rfi] = sarc;
                worst_out_cap[rfi] = out_c;
            }
        }
    }

    float bonus_r = 0.0f;
    float bonus_f = 0.0f;
    for (const sta::RiseFall* rf :
         {sta::RiseFall::rise(), sta::RiseFall::fall()}) {
        const int rfi = rf->index();
        if (!worst_arc[rfi]) {
            continue;
        }
        const float rx_slew = float(sta->slew(
            lv, rf->asRiseFallBoth(), sta->scenes(), sta::MinMax::max()));
        if (!std::isfinite(rx_slew) || rx_slew <= clean_slew) {
            continue;
        }
        auto* gm = worst_arc[rfi]->gateModel(scene, sta::MinMax::max());
        if (!gm) {
            continue;
        }
        float d_old = 0.0f, s_old = 0.0f;
        float d_new = 0.0f, s_new = 0.0f;
        gm->gateDelay(pvt, rx_slew, worst_out_cap[rfi], d_old, s_old);
        gm->gateDelay(pvt, clean_slew, worst_out_cap[rfi], d_new, s_new);
        if (std::isfinite(d_old) && std::isfinite(d_new) && d_old > d_new) {
            const float b =
                0.85f * std::min(d_old - d_new, 3.50f * d_fo4);
            if (rfi == sta::RiseFall::riseIndex()) {
                bonus_r = b;
            } else {
                bonus_f = b;
            }
        }
    }
    return {bonus_r, bonus_f};
}

// Build Topology D: Lillis-Cheng-Lin 2-Polarity Timing-Driven Joint
// (Driver Resize x Repeater Tree) Van Ginneken DP for medium-fanout trees
// (2 <= leaves <= 48).
std::optional<CandidateTopology> buildDualPolarityVg(
    const ExtractedRepeaterTree& tree, const RepeaterLibrary& rlib,
    LocalConeEvaluator& eval, unsigned root_fo_cap, unsigned rep_fo_cap,
    double r_per_m, double c_per_m, const TechDesignScale& scale,
    bool allow_sequential) {
    if (tree.leaves.size() < 2u || tree.leaves.size() > 48u ||
        rlib.all.empty()) {
        return std::nullopt;
    }
    auto* sta = eval.sta();
    auto* estimator = eval.estimator();
    auto* abacus = eval.abacus();
    auto* network = sta->getDbNetwork();

    DualPolarityVgInput in;
    in.root_net = tree.root_net;
    in.driver_inst = tree.root_inst;
    in.root_x = tree.root_x;
    in.root_y = tree.root_y;
    in.ref_fo4_delay = scale.d_fo4;
    in.ref_input_cap = scale.c_typ;
    in.ref_row_height_dbu = scale.row_h_dbu;
    in.wire_res_per_meter = r_per_m;
    in.wire_cap_per_meter = c_per_m;
    in.dbu_per_micron = scale.dbu_per_micron;
    in.max_buffers = std::clamp<unsigned>(
        static_cast<unsigned>(tree.leaves.size() / 2u) + 3u, 4u, 16u);
    in.max_depth = TechDesignScale::targetTreeDepth(tree.max_depth, 5u);
    in.max_fanout = std::min(rep_fo_cap, root_fo_cap);
    in.max_frontier = 42u;
    in.max_wire_step_dbu = scale.wireStepDbu(r_per_m, c_per_m, 0.18);
    in.stage_cost_sec =
        computeLocalStageCost(abacus, tree.root_x, tree.root_y, scale);
    in.try_timing_driven_topologies = true;
    in.repeaters = rlib.all;
    in.driver_candidates = buildDriverCandidates(tree, eval, allow_sequential);

    const int snap_r = scale.snapRadiusDbu(8.0);
    const int typ_w =
        rlib.all.front().master ? rlib.all.front().master->getWidth()
                                : scale.row_h_dbu;
    if (abacus && abacus->active()) {
        in.resolve_buffer_site = [abacus, typ_w, snap_r](int x, int y,
                                                         int& out_x,
                                                         int& out_y) -> bool {
            const auto site =
                abacus->queryBufferSite(x, y, typ_w, snap_r, 0.92);
            out_x = site.snapped_x;
            out_y = site.snapped_y;
            return site.place_buf_ok;
        };
    }

    if (tree.root_driver_iterm) {
        const sta::Pin* rp = network->dbToSta(tree.root_driver_iterm);
        in.slew_limit = readPinSlewLimit(sta, rp);
        if (const auto* lp = network->libertyPort(rp)) {
            in.driver_intrinsic = float(lp->intrinsicDelay(sta));
            in.driver_res = lp->driveResistance();
            float cap_lim = 0.0f;
            bool exists = false;
            lp->capacitanceLimit(sta::MinMax::max(), cap_lim, exists);
            if (exists && cap_lim > 0.0f) {
                in.driver_max_cap = cap_lim;
            }
        }
    }
    if (!std::isfinite(in.driver_res) || in.driver_res <= 0.0f) {
        in.driver_res = (scale.r_typ > 0.0f) ? scale.r_typ : 1.0f;
    }

    in.loads.reserve(tree.leaves.size());
    for (const auto& l : tree.leaves) {
        DualPolarityLoad dl;
        dl.term = l.iterm;
        dl.x = l.x;
        dl.y = l.y;
        dl.capacitance = l.capacitance;
        dl.required_slack = l.slack;
        dl.required_rise = l.slack_rise;
        dl.required_fall = l.slack_fall;
        if (tree.internal_repeaters.empty()) {
            const auto [br, bf] =
                computeLeafBufferedSlewBonus(sta, l.iterm, scale);
            dl.buffered_slew_bonus_rise = br;
            dl.buffered_slew_bonus_fall = bf;
        }
        dl.inverted = l.inverted;
        in.loads.push_back(dl);
    }

    auto vg_res = VanGinneken::solveDualPolarity(in, estimator);
    if (!vg_res.valid) {
        return std::nullopt;
    }
    for (auto& node : vg_res.plan.nodes) {
        node.location = snapTarget(abacus, node.location.x, node.location.y,
                                   node.master, snap_r);
    }
    CandidateTopology cand;
    cand.kind = TopologyKind::DualPolarityVgDp;
    cand.plan = std::move(vg_res.plan);
    return cand;
}

// Build Topology F: Hierarchical Super-Sink Clustering -> Unified Joint
// (Driver Resize x Timing-Driven Dual-Polarity VG-DP) for large-fanout trees
// (37 <= leaves <= 1024).
//
// Partitions leaves by (polarity x slack tier [Hot/Warm/Cool]) and KD-clusters
// them into M <= 64 super-sinks (keeping <= 4 ultra-critical Hot leaves raw so
// upper DP can drive them with 0 stages straight from an upsized root!), then
// evaluates BOTH H-INV (all-INV leaf drivers -> optimal 2-stage INV->INV trees)
// and H-BUF (BUF leaf drivers -> optimal 1-stage Hot + 2-stage Cool hybrid)
// through VanGinneken::solveDualPolarity and splices into ONE postorder plan!
std::vector<CandidateTopology> buildHierarchicalSuperSinkDp(
    const ExtractedRepeaterTree& tree, const RepeaterLibrary& rlib,
    LocalConeEvaluator& eval, unsigned root_fo_cap, unsigned rep_fo_cap,
    double r_per_m, double c_per_m, const TechDesignScale& scale,
    bool allow_sequential) {
    std::vector<CandidateTopology> results;
    if (tree.leaves.size() <= 36u || tree.leaves.size() > 1024u ||
        rlib.all.empty() || rep_fo_cap < 2u) {
        return results;
    }
    auto* sta = eval.sta();
    auto* estimator = eval.estimator();
    auto* abacus = eval.abacus();
    auto* network = sta->getDbNetwork();
    const float d_fo4 = (scale.d_fo4 > 0.0f) ? scale.d_fo4 : 1.0e-11f;
    const int dbu_per_um = std::max(1, scale.dbu_per_micron);
    const int snap_r = scale.snapRadiusDbu(8.0);

    // 1. Stratify leaves into (polarity x slack tier).
    std::array<std::array<std::vector<ExtractedRepeaterTree::Leaf>, 3>, 2>
        buckets;
    const float w = tree.worst_leaf_slack;
    const float hot_band = 0.83f * d_fo4;
    const float warm_band = 2.50f * d_fo4;
    unsigned total_hot = 0;
    for (const auto& l : tree.leaves) {
        const int pol = l.inverted ? 1 : 0;
        int tier = 2; // Cool
        if (std::isfinite(l.slack) && l.slack <= w + hot_band) {
            tier = 0; // Hot
            ++total_hot;
        } else if (std::isfinite(l.slack) && l.slack <= w + warm_band) {
            tier = 1; // Warm
        }
        buckets[pol][tier].push_back(l);
    }

    // Choose per-tier cluster sizes targeting <= 32 super-sinks (hard cap 64).
    // Bias Hot clusters toward low fanout (initial cap 6, relaxed only if total
    // super-sinks still exceed 44) while packing Cool clusters densely to keep
    // upper-tree capacitance light.
    std::array<unsigned, 3> tier_fo{
        std::min(rep_fo_cap, 6u),
        std::min(rep_fo_cap, 12u),
        std::min(rep_fo_cap, 16u),
    };
    const bool keep_hot_raw = (total_hot > 0u && total_hot <= 6u);
    auto estimateSuperSinks = [&]() -> unsigned {
        unsigned m = keep_hot_raw ? total_hot : 0u;
        for (int p = 0; p < 2; ++p) {
            for (int t = keep_hot_raw ? 1 : 0; t < 3; ++t) {
                const size_t sz = buckets[p][t].size();
                if (sz > 0) {
                    m += static_cast<unsigned>((sz + tier_fo[t] - 1u) /
                                               tier_fo[t]);
                }
            }
        }
        return m;
    };
    // Pack Cool clusters tightly first, then Warm, keeping Hot clusters light
    // unless the total super-sink count still exceeds 44. For giant trees
    // (> 256 leaves), allow Cool leaf clusters up to max(rep_fo_cap, 24) so
    // super-sink count stays <= 48 while Hot clusters remain light.
    const unsigned cool_fo_cap =
        (tree.leaves.size() > 256u) ? std::max(rep_fo_cap, 24u) : rep_fo_cap;
    while (estimateSuperSinks() > 32u && tier_fo[2] < cool_fo_cap) {
        tier_fo[2] = std::min(cool_fo_cap, tier_fo[2] + 2u);
    }
    while (estimateSuperSinks() > 36u && tier_fo[1] < rep_fo_cap) {
        tier_fo[1] = std::min(rep_fo_cap, tier_fo[1] + 2u);
    }
    while (estimateSuperSinks() > 44u && tier_fo[0] < rep_fo_cap) {
        tier_fo[0] = std::min(rep_fo_cap, tier_fo[0] + 2u);
    }
    if (estimateSuperSinks() > 64u) {
        return results;
    }

    struct SuperSink {
        bool is_direct_leaf = false;
        bool orig_inverted = false;
        int tier = 2;
        std::vector<ExtractedRepeaterTree::Leaf> leaves;
        int cx = 0;
        int cy = 0;
        float cluster_cap = 0.0f;
        double out_req_r = 0.0;
        double out_req_f = 0.0;
    };

    const double dbu_to_m = 1.0 / (std::max(1, dbu_per_um) * 1.0e6);
    std::vector<SuperSink> super_sinks;
    super_sinks.reserve(64);

    for (int p = 0; p < 2; ++p) {
        for (int t = 0; t < 3; ++t) {
            auto& b = buckets[p][t];
            if (b.empty()) {
                continue;
            }
            if (t == 0 && keep_hot_raw) {
                for (const auto& lf : b) {
                    SuperSink ss;
                    ss.is_direct_leaf = true;
                    ss.orig_inverted = lf.inverted;
                    ss.tier = 0;
                    ss.leaves.push_back(lf);
                    ss.cx = lf.x;
                    ss.cy = lf.y;
                    ss.cluster_cap = lf.capacitance;
                    ss.out_req_r = lf.slack_rise;
                    ss.out_req_f = lf.slack_fall;
                    super_sinks.push_back(std::move(ss));
                }
                continue;
            }
            std::vector<std::vector<ExtractedRepeaterTree::Leaf>> clusters;
            kdPartition(
                b, 0, b.size(), tier_fo[t],
                [](const ExtractedRepeaterTree::Leaf& l) { return l.x; },
                [](const ExtractedRepeaterTree::Leaf& l) { return l.y; },
                clusters);
            for (auto& cl : clusters) {
                if (cl.empty()) {
                    continue;
                }
                const auto [cx, cy] = clusterCentroid(cl);
                SuperSink ss;
                ss.is_direct_leaf = false;
                ss.orig_inverted = (p == 1);
                ss.tier = t;
                ss.cx = cx;
                ss.cy = cy;
                ss.cluster_cap =
                    estimateClusterCap(cl, cx, cy, c_per_m, dbu_per_um);
                double mr = std::numeric_limits<double>::infinity();
                double mf = std::numeric_limits<double>::infinity();
                for (const auto& lf : cl) {
                    const double dist_m =
                        double(std::abs(lf.x - cx) + std::abs(lf.y - cy)) *
                        dbu_to_m;
                    const double w_cap = dist_m * c_per_m;
                    const double w_res = dist_m * r_per_m;
                    const double elmore =
                        w_res * (double(lf.capacitance) + 0.5 * w_cap);
                    mr = std::min(mr, double(lf.slack_rise) - elmore);
                    mf = std::min(mf, double(lf.slack_fall) - elmore);
                }
                ss.out_req_r = std::isfinite(mr) ? mr : double(w);
                ss.out_req_f = std::isfinite(mf) ? mf : double(w);
                ss.leaves = std::move(cl);
                super_sinks.push_back(std::move(ss));
            }
        }
    }

    if (super_sinks.size() < 2u || super_sinks.size() > 64u) {
        return results;
    }

    const auto drv_cands = buildDriverCandidates(tree, eval, allow_sequential);
    const float stage_cost =
        computeLocalStageCost(abacus, tree.root_x, tree.root_y, scale);
    float slew_lim = kInf;
    float drv_intr = 0.0f;
    float drv_res = (scale.r_typ > 0.0f) ? scale.r_typ : 1.0f;
    float drv_max_cap = kInf;
    if (tree.root_driver_iterm) {
        const sta::Pin* rp = network->dbToSta(tree.root_driver_iterm);
        slew_lim = readPinSlewLimit(sta, rp);
        if (const auto* lp = network->libertyPort(rp)) {
            drv_intr = float(lp->intrinsicDelay(sta));
            const float r = lp->driveResistance();
            if (std::isfinite(r) && r > 0.0f) {
                drv_res = r;
            }
            float cap_lim = 0.0f;
            bool exists = false;
            lp->capacitanceLimit(sta::MinMax::max(), cap_lim, exists);
            if (exists && cap_lim > 0.0f) {
                drv_max_cap = cap_lim;
            }
        }
    }

    std::unordered_map<odb::dbObject*, size_t> tag_to_ss;
    tag_to_ss.reserve(super_sinks.size() * 2);
    for (size_t i = 0; i < super_sinks.size(); ++i) {
        tag_to_ss.emplace(super_sinks[i].leaves[0].iterm, i);
    }

    for (bool leaf_use_inv : {true, false}) {
        if (leaf_use_inv && rlib.invs.empty()) {
            continue;
        }
        if (!leaf_use_inv && rlib.bufs.empty()) {
            continue;
        }

        DualPolarityVgInput in;
        in.root_net = tree.root_net;
        in.driver_inst = tree.root_inst;
        in.root_x = tree.root_x;
        in.root_y = tree.root_y;
        in.driver_intrinsic = drv_intr;
        in.driver_res = drv_res;
        in.driver_max_cap = drv_max_cap;
        in.driver_candidates = drv_cands;
        in.slew_limit = slew_lim;
        in.ref_fo4_delay = scale.d_fo4;
        in.ref_input_cap = scale.c_typ;
        in.ref_row_height_dbu = scale.row_h_dbu;
        in.stage_cost_sec = stage_cost;
        in.try_timing_driven_topologies = true;
        in.wire_res_per_meter = r_per_m;
        in.wire_cap_per_meter = c_per_m;
        in.dbu_per_micron = dbu_per_um;
        in.max_buffers = std::min<unsigned>(
            16u, static_cast<unsigned>(super_sinks.size()));
        // Allow depth <= 3 in upper DP when super-sinks exceed rep_fo_cap
        // (e.g. 500-656 leaf trees whose root DFF max_cap requires a trunk
        // stage driving 2-3 upper INVs), collapsing depth 6-7 -> <= 4.
        in.max_depth = (super_sinks.size() > rep_fo_cap) ? 3u : 2u;
        in.max_fanout = std::min(rep_fo_cap, root_fo_cap);
        in.max_frontier = super_sinks.size() > 36u ? 28u : 36u;
        in.max_wire_step_dbu = scale.wireStepDbu(r_per_m, c_per_m, 0.22);
        in.repeaters = rlib.all;
        if (abacus && abacus->active()) {
            const int typ_w =
                rlib.all.front().master
                    ? rlib.all.front().master->getWidth()
                    : scale.row_h_dbu;
            in.resolve_buffer_site = [abacus, typ_w, snap_r](
                                         int x, int y, int& out_x,
                                         int& out_y) -> bool {
                const auto site =
                    abacus->queryBufferSite(x, y, typ_w, snap_r, 0.92);
                out_x = site.snapped_x;
                out_y = site.snapped_y;
                return site.place_buf_ok;
            };
        }
        in.loads.reserve(super_sinks.size());

        std::vector<const DualPolarityRepeater*> chosen_leaf_rep(
            super_sinks.size(), nullptr);
        std::vector<BufferLocation> chosen_leaf_loc(super_sinks.size());
        bool variant_ok = true;

        for (size_t i = 0; i < super_sinks.size(); ++i) {
            const auto& ss = super_sinks[i];
            DualPolarityLoad dl;
            dl.term = ss.leaves[0].iterm;
            if (ss.is_direct_leaf) {
                dl.x = ss.cx;
                dl.y = ss.cy;
                dl.capacitance = ss.cluster_cap;
                dl.required_rise = static_cast<float>(ss.out_req_r);
                dl.required_fall = static_cast<float>(ss.out_req_f);
                dl.required_slack = std::min(dl.required_rise, dl.required_fall);
                dl.inverted = ss.orig_inverted;
            } else {
                // Tier-differentiated sizing: aggressive low-slew drive on Hot
                // clusters (0.40), compact low-Cin drive on Cool clusters
                // (0.80) so non-critical side clusters do not choke upper trunk!
                const float tier_util =
                    (ss.tier == 0) ? 0.40f : ((ss.tier == 1) ? 0.55f : 0.80f);
                const auto* rep =
                    rlib.pickForCap(leaf_use_inv, ss.cluster_cap, tier_util);
                if (!rep || !rep->master) {
                    variant_ok = false;
                    break;
                }
                chosen_leaf_rep[i] = rep;
                chosen_leaf_loc[i] = snapTarget(abacus, ss.cx, ss.cy,
                                                rep->master, snap_r);
                const double intr_r = std::isfinite(rep->intrinsic_rise)
                                          ? double(rep->intrinsic_rise)
                                          : double(rep->intrinsic_delay);
                const double intr_f = std::isfinite(rep->intrinsic_fall)
                                          ? double(rep->intrinsic_fall)
                                          : double(rep->intrinsic_delay);
                const double res_r = std::isfinite(rep->drive_res_rise)
                                         ? double(rep->drive_res_rise)
                                         : double(rep->drive_res);
                const double res_f = std::isfinite(rep->drive_res_fall)
                                         ? double(rep->drive_res_fall)
                                         : double(rep->drive_res);
                const double d_r = intr_r + res_r * double(ss.cluster_cap);
                const double d_f = intr_f + res_f * double(ss.cluster_cap);
                dl.x = chosen_leaf_loc[i].x;
                dl.y = chosen_leaf_loc[i].y;
                dl.capacitance = rep->input_cap;
                if (rep->is_inverter) {
                    dl.required_rise = static_cast<float>(ss.out_req_f - d_f);
                    dl.required_fall = static_cast<float>(ss.out_req_r - d_r);
                    dl.inverted = !ss.orig_inverted;
                } else {
                    dl.required_rise = static_cast<float>(ss.out_req_r - d_r);
                    dl.required_fall = static_cast<float>(ss.out_req_f - d_f);
                    dl.inverted = ss.orig_inverted;
                }
                dl.required_slack = std::min(dl.required_rise, dl.required_fall);
            }
            in.loads.push_back(dl);
        }
        if (!variant_ok) {
            continue;
        }

        auto vg_res = VanGinneken::solveDualPolarity(in, estimator);
        if (!vg_res.valid) {
            continue;
        }

        // Splice leaf-driver BufferTreeNodes [0..num_leaf_nodes-1] underneath
        // the upper VG-DP nodes [num_leaf_nodes..] in exact postorder!
        CandidateTopology cand;
        cand.kind = TopologyKind::HierarchicalSuperSinkDp;
        cand.plan.net = tree.root_net;
        cand.plan.driver_replacement = vg_res.plan.driver_replacement;

        constexpr size_t kNoLeafNode = std::numeric_limits<size_t>::max();
        std::vector<size_t> ss_to_node(super_sinks.size(), kNoLeafNode);
        cand.plan.nodes.reserve(super_sinks.size() + vg_res.plan.nodes.size());

        for (size_t i = 0; i < super_sinks.size(); ++i) {
            if (super_sinks[i].is_direct_leaf) {
                continue;
            }
            BufferTreeNode lbtn;
            lbtn.master = chosen_leaf_rep[i]->master;
            lbtn.location = chosen_leaf_loc[i];
            lbtn.loads.reserve(super_sinks[i].leaves.size());
            for (const auto& lf : super_sinks[i].leaves) {
                lbtn.loads.push_back(lf.iterm);
            }
            ss_to_node[i] = cand.plan.nodes.size();
            cand.plan.nodes.push_back(std::move(lbtn));
        }

        const size_t upper_offset = cand.plan.nodes.size();
        bool splice_ok = true;
        for (const auto& un : vg_res.plan.nodes) {
            BufferTreeNode ubtn;
            ubtn.master = un.master;
            ubtn.location = snapTarget(abacus, un.location.x, un.location.y,
                                       un.master, snap_r);
            for (odb::dbObject* term : un.loads) {
                const auto it = tag_to_ss.find(term);
                if (it == tag_to_ss.end()) {
                    splice_ok = false;
                    break;
                }
                const size_t ss_idx = it->second;
                if (ss_to_node[ss_idx] == kNoLeafNode) {
                    ubtn.loads.push_back(term);
                } else {
                    ubtn.children.push_back(ss_to_node[ss_idx]);
                }
            }
            if (!splice_ok) {
                break;
            }
            for (size_t uchild : un.children) {
                ubtn.children.push_back(upper_offset + uchild);
            }
            cand.plan.nodes.push_back(std::move(ubtn));
        }
        if (splice_ok && !cand.plan.nodes.empty()) {
            results.push_back(std::move(cand));
        }
    }
    return results;
}

// Build Topology G: Critical-Branch Fast-Track Bypass (for deep multi-stage
// trees where demolishing the entire tree hurts hundreds of non-critical leaves).
// Detaches ONLY buried critical leaves (depth >= 3) and drives them through a
// fresh 1-stage LVT BUF/INV or 2-stage LVT INV->INV express lane tapped at
// root_net (or a depth-1 trunk net), leaving all existing repeaters and
// non-critical leaves completely untouched (zero dbNet::destroy!).
std::vector<CandidateTopology> buildCriticalBranchBypass(
    const ExtractedRepeaterTree& tree, const RepeaterLibrary& rlib,
    sta::dbSta* sta, unsigned rep_fo_cap, double c_per_m,
    const TechDesignScale& scale, const IncrementalAbacus* abacus) {
    std::vector<CandidateTopology> results;
    if (tree.max_depth < 3u || tree.internal_repeaters.size() < 3u ||
        tree.leaves.size() < 24u || rlib.all.empty() || rep_fo_cap < 2u ||
        !tree.root_net || !sta) {
        return results;
    }
    auto* network = sta->getDbNetwork();
    const float d_fo4 = (scale.d_fo4 > 0.0f) ? scale.d_fo4 : 1.0e-11f;
    const int dbu_per_um = std::max(1, scale.dbu_per_micron);
    const int snap_r = scale.snapRadiusDbu(8.0);

    auto countNetLoads = [](odb::dbNet* net) -> unsigned {
        unsigned cnt = 0;
        if (!net) {
            return cnt;
        }
        for (auto* it : net->getITerms()) {
            if (it->getIoType() == odb::dbIoType::INPUT ||
                it->getIoType() == odb::dbIoType::INOUT) {
                ++cnt;
            }
        }
        for (auto* bt : net->getBTerms()) {
            if (bt->getIoType() == odb::dbIoType::OUTPUT ||
                bt->getIoType() == odb::dbIoType::INOUT) {
                ++cnt;
            }
        }
        return cnt;
    };

    // Evaluate BOTH tap points when available:
    //   (1) root_net (shortest depth cut, using compact first-stage Cin), and
    //   (2) strongest depth-1 trunk repeater output (zero extra cap on a weak
    //       root sequential driver while still cutting 2-5 deep serial stages).
    struct TapPoint {
        odb::dbNet* net = nullptr;
        bool inverted = false;
        bool is_root = false;
        int x = 0;
        int y = 0;
        unsigned free_fo = 0;
        unsigned min_buried_depth = 3u;
    };
    std::vector<TapPoint> taps;
    {
        const unsigned root_loads = countNetLoads(tree.root_net);
        if (root_loads + 1u < rep_fo_cap) {
            taps.push_back({tree.root_net, false, true, tree.root_x,
                            tree.root_y, rep_fo_cap - root_loads, 3u});
        }
    }
    if (tree.max_depth >= 3u) {
        odb::dbNet* best_d1_net = nullptr;
        bool best_d1_inv = false;
        int best_d1_x = tree.root_x;
        int best_d1_y = tree.root_y;
        unsigned best_d1_free = 0;
        float best_d1_res = kInf;
        std::unordered_set<odb::dbInst*> rep_set(
            tree.internal_repeaters.begin(), tree.internal_repeaters.end());
        for (auto* it : tree.root_net->getITerms()) {
            if (it->getIoType() != odb::dbIoType::INPUT &&
                it->getIoType() != odb::dbIoType::INOUT) {
                continue;
            }
            auto* inst = it->getInst();
            if (!inst || !rep_set.contains(inst)) {
                continue;
            }
            odb::dbITerm* in_p = nullptr;
            odb::dbITerm* out_p = nullptr;
            if (!getSingleRepeaterPins(inst, in_p, out_p) || !out_p->getNet()) {
                continue;
            }
            odb::dbNet* out_n = out_p->getNet();
            const unsigned loads = countNetLoads(out_n);
            if (loads >= rep_fo_cap) {
                continue;
            }
            auto* lc = network->libertyCell(network->dbToSta(inst->getMaster()));
            const auto* lp = network->libertyPort(network->dbToSta(out_p));
            if (!lc || !lp) {
                continue;
            }
            const float r = lp->driveResistance();
            if (std::isfinite(r) && r > 0.0f && r < best_d1_res) {
                best_d1_res = r;
                best_d1_net = out_n;
                best_d1_inv = lc->isInverter();
                const auto [lx, ly] = itermLocation(out_p);
                best_d1_x = lx;
                best_d1_y = ly;
                best_d1_free = rep_fo_cap - loads;
            }
        }
        if (best_d1_net && best_d1_free >= 1u) {
            taps.push_back({best_d1_net, best_d1_inv, false, best_d1_x,
                            best_d1_y, best_d1_free,
                            tree.max_depth >= 4u ? 4u : 3u});
        }
    }
    if (taps.empty()) {
        return results;
    }

    auto gx = [](const ExtractedRepeaterTree::Leaf& l) { return l.x; };
    auto gy = [](const ExtractedRepeaterTree::Leaf& l) { return l.y; };

    for (const auto& tap : taps) {
        std::vector<ExtractedRepeaterTree::Leaf> buried;
        for (const auto& lf : tree.leaves) {
            if (lf.iterm && lf.depth >= tap.min_buried_depth &&
                std::isfinite(lf.slack) &&
                lf.slack <= tree.worst_leaf_slack + 1.50f * d_fo4 &&
                lf.iterm->getNet() != tap.net) {
                buried.push_back(lf);
            }
        }
        if (buried.empty()) {
            continue;
        }
        std::sort(buried.begin(), buried.end(),
                  [](const auto& a, const auto& b) {
                      return a.slack < b.slack;
                  });

        // Adaptive hot-subset sizing: never abandon giant trees (500+ leaves)
        // when many buried leaves share tight WNS slacks; cap cleanly to the
        // tightest <= 64 critical leaves (driven by 1-2 INV->INV express lanes).
        size_t n_tight = 0;
        const float tight_cut = buried[0].slack + 0.50f * d_fo4;
        for (const auto& lf : buried) {
            if (lf.slack <= tight_cut) {
                ++n_tight;
            } else {
                break;
            }
        }
        const size_t hard_cap =
            std::min<size_t>(64u, 4u * std::max<unsigned>(rep_fo_cap, 8u));
        // If > hard_cap buried leaves are tied at WNS, bypassing only a subset
        // leaves the remaining tied leaves slower due to tap load; skip bypass
        // and let full HierarchicalSuperSinkDp / InPlacePolaritySwap handle it!
        if (n_tight > hard_cap) {
            continue;
        }
        const size_t k = std::min<size_t>(
            std::min<size_t>(buried.size(), hard_cap),
            std::max<size_t>(std::min<size_t>(buried.size(), 8u), n_tight));

        {
            std::vector<ExtractedRepeaterTree::Leaf> same_pol;
            std::vector<ExtractedRepeaterTree::Leaf> opp_pol;
            std::vector<odb::dbITerm*> hot_iterms;
            hot_iterms.reserve(k);
            for (size_t i = 0; i < k; ++i) {
                hot_iterms.push_back(buried[i].iterm);
                if (buried[i].inverted == tap.inverted) {
                    same_pol.push_back(buried[i]);
                } else {
                    opp_pol.push_back(buried[i]);
                }
            }

            // Variant 1: 1-stage express lane (tap -> BUF -> same_pol,
            // tap -> INV -> opp_pol) with low critical fanout (<= 8).
            if (k <= 2u * std::min(rep_fo_cap, 10u)) {
                const unsigned v1_fo = std::min(rep_fo_cap, 8u);
                std::vector<std::vector<ExtractedRepeaterTree::Leaf>> sp_cl;
                std::vector<std::vector<ExtractedRepeaterTree::Leaf>> op_cl;
                if (!same_pol.empty()) {
                    kdPartition(same_pol, 0, same_pol.size(), v1_fo, gx, gy,
                                sp_cl);
                }
                if (!opp_pol.empty()) {
                    kdPartition(opp_pol, 0, opp_pol.size(), v1_fo, gx, gy,
                                op_cl);
                }
                const size_t n_slots = sp_cl.size() + op_cl.size();
                if (n_slots >= 1u && n_slots <= std::min(tap.free_fo, 2u) &&
                    (sp_cl.empty() || !rlib.bufs.empty()) &&
                    (op_cl.empty() || !rlib.invs.empty())) {
                    CandidateTopology cand;
                    cand.kind = TopologyKind::CriticalBranchBypass;
                    cand.bypass_tap_net = tap.net;
                    cand.bypass_leaves = hot_iterms;
                    cand.plan.net = tap.net;
                    bool ok = true;
                    const float v1_util = tap.is_root ? 0.62f : 0.42f;
                    auto addCluster =
                        [&](const std::vector<ExtractedRepeaterTree::Leaf>& cl,
                            bool use_inv) {
                            const auto [cx, cy] = clusterCentroid(cl);
                            const int tx = static_cast<int>(
                                std::llround(0.40 * tap.x + 0.60 * cx));
                            const int ty = static_cast<int>(
                                std::llround(0.40 * tap.y + 0.60 * cy));
                            const float cap = estimateClusterCap(
                                cl, tx, ty, c_per_m, dbu_per_um);
                            const auto* rep =
                                rlib.pickForCap(use_inv, cap, v1_util);
                            if (!rep || !rep->master) {
                                ok = false;
                                return;
                            }
                            BufferTreeNode node;
                            node.master = rep->master;
                            node.location = snapTarget(
                                abacus, tx, ty, rep->master, snap_r);
                            for (const auto& lf : cl) {
                                node.loads.push_back(lf.iterm);
                            }
                            cand.plan.nodes.push_back(std::move(node));
                        };
                    for (const auto& cl : sp_cl) {
                        addCluster(cl, /*use_inv=*/false);
                    }
                    for (const auto& cl : op_cl) {
                        addCluster(cl, /*use_inv=*/true);
                    }
                    if (ok && !cand.plan.nodes.empty()) {
                        results.push_back(std::move(cand));
                    }
                }
            }

            // Variant 2: 2-stage low-fanout INV->INV express highway
            // (tap -> 1-2 inv1 trunks -> low-fanout <=8 inv2 leaf clusters ->
            // same_pol, with opp_pol distributed across trunks). Cuts deep
            // multi-stage buffer chains down to 2 INV stages for up to 64 leaves.
            if (!same_pol.empty() && !rlib.invs.empty() && tap.free_fo >= 1u) {
                const unsigned leaf_fo = std::min(rep_fo_cap, 8u);
                std::vector<std::vector<ExtractedRepeaterTree::Leaf>> sp_cl;
                kdPartition(same_pol, 0, same_pol.size(), leaf_fo, gx, gy,
                            sp_cl);
                const size_t n_trunks =
                    ((sp_cl.size() > 4u ||
                      sp_cl.size() + opp_pol.size() > rep_fo_cap) &&
                     tap.free_fo >= 2u)
                        ? 2u
                        : 1u;
                if (sp_cl.size() <= n_trunks * 4u &&
                    sp_cl.size() + opp_pol.size() <= n_trunks * rep_fo_cap) {
                    CandidateTopology cand;
                    cand.kind = TopologyKind::CriticalBranchBypass;
                    cand.bypass_tap_net = tap.net;
                    cand.bypass_leaves = hot_iterms;
                    cand.plan.net = tap.net;

                    bool ok = true;
                    const float trunk_util = tap.is_root ? 0.68f : 0.45f;
                    // Partition leaf clusters AND opposite-polarity leaves
                    // cleanly across n_trunks (1 or 2), enforcing per-trunk
                    // fanout <= rep_fo_cap and modeling direct-leaf wire cap.
                    std::vector<size_t> cl_order(sp_cl.size());
                    for (size_t ci = 0; ci < sp_cl.size(); ++ci) {
                        cl_order[ci] = ci;
                    }
                    std::vector<size_t> opp_order(opp_pol.size());
                    for (size_t oi = 0; oi < opp_pol.size(); ++oi) {
                        opp_order[oi] = oi;
                    }
                    if (n_trunks == 2u) {
                        std::sort(cl_order.begin(), cl_order.end(),
                                  [&](size_t a, size_t b) {
                                      const auto ca = clusterCentroid(sp_cl[a]);
                                      const auto cb = clusterCentroid(sp_cl[b]);
                                      return (ca.first + ca.second) <
                                             (cb.first + cb.second);
                                  });
                        std::sort(opp_order.begin(), opp_order.end(),
                                  [&](size_t a, size_t b) {
                                      return (opp_pol[a].x + opp_pol[a].y) <
                                             (opp_pol[b].x + opp_pol[b].y);
                                  });
                    }
                    const size_t split =
                        (n_trunks == 2u) ? (cl_order.size() / 2u)
                                         : cl_order.size();
                    const size_t opp_split =
                        (n_trunks == 2u) ? (opp_order.size() / 2u)
                                         : opp_order.size();
                    for (size_t ti = 0; ti < n_trunks && ok; ++ti) {
                        const size_t lo = (ti == 0u) ? 0u : split;
                        const size_t hi = (ti == 0u) ? split : cl_order.size();
                        const size_t o_lo = (ti == 0u) ? 0u : opp_split;
                        const size_t o_hi =
                            (ti == 0u) ? opp_split : opp_order.size();
                        if (lo >= hi && o_lo >= o_hi) {
                            continue;
                        }
                        if ((hi - lo) + (o_hi - o_lo) > rep_fo_cap) {
                            ok = false;
                            break;
                        }
                        long long sx = 0, sy = 0, cnt = 0;
                        for (size_t idx = lo; idx < hi; ++idx) {
                            for (const auto& lf : sp_cl[cl_order[idx]]) {
                                sx += lf.x;
                                sy += lf.y;
                                ++cnt;
                            }
                        }
                        for (size_t oidx = o_lo; oidx < o_hi; ++oidx) {
                            const auto& lf = opp_pol[opp_order[oidx]];
                            sx += lf.x;
                            sy += lf.y;
                            ++cnt;
                        }
                        if (cnt == 0) {
                            continue;
                        }
                        const int all_cx = static_cast<int>(sx / cnt);
                        const int all_cy = static_cast<int>(sy / cnt);
                        const int inv1_tx = static_cast<int>(
                            std::llround(0.67 * tap.x + 0.33 * all_cx));
                        const int inv1_ty = static_cast<int>(
                            std::llround(0.67 * tap.y + 0.33 * all_cy));

                        float inv1_load_cap = 0.0f;
                        std::vector<size_t> inv1_children;
                        for (size_t idx = lo; idx < hi; ++idx) {
                            const auto& cl = sp_cl[cl_order[idx]];
                            const auto [cx, cy] = clusterCentroid(cl);
                            const int tx = static_cast<int>(
                                std::llround(0.33 * tap.x + 0.67 * cx));
                            const int ty = static_cast<int>(
                                std::llround(0.33 * tap.y + 0.67 * cy));
                            const float cap = estimateClusterCap(
                                cl, tx, ty, c_per_m, dbu_per_um);
                            const auto* rep2 =
                                rlib.pickForCap(/*is_inv=*/true, cap, 0.40f);
                            if (!rep2 || !rep2->master) {
                                ok = false;
                                break;
                            }
                            BufferTreeNode node;
                            node.master = rep2->master;
                            node.location = snapTarget(
                                abacus, tx, ty, rep2->master, snap_r);
                            for (const auto& lf : cl) {
                                node.loads.push_back(lf.iterm);
                            }
                            inv1_load_cap += rep2->input_cap;
                            const double seg_m =
                                double(std::abs(node.location.x - inv1_tx) +
                                       std::abs(node.location.y - inv1_ty)) /
                                (std::max(1, dbu_per_um) * 1.0e6);
                            inv1_load_cap += static_cast<float>(seg_m * c_per_m);
                            inv1_children.push_back(cand.plan.nodes.size());
                            cand.plan.nodes.push_back(std::move(node));
                        }
                        if (!ok) {
                            break;
                        }
                        for (size_t oidx = o_lo; oidx < o_hi; ++oidx) {
                            const auto& lf = opp_pol[opp_order[oidx]];
                            inv1_load_cap += lf.capacitance;
                            const double seg_m =
                                double(std::abs(lf.x - inv1_tx) +
                                       std::abs(lf.y - inv1_ty)) /
                                (std::max(1, dbu_per_um) * 1.0e6);
                            inv1_load_cap += static_cast<float>(seg_m * c_per_m);
                        }
                        const auto* rep1 = rlib.pickForCap(
                            /*is_inv=*/true, inv1_load_cap, trunk_util);
                        if (!rep1 || !rep1->master) {
                            ok = false;
                            break;
                        }
                        BufferTreeNode trunk;
                        trunk.master = rep1->master;
                        trunk.location = snapTarget(
                            abacus, inv1_tx, inv1_ty, rep1->master, snap_r);
                        trunk.children = std::move(inv1_children);
                        for (size_t oidx = o_lo; oidx < o_hi; ++oidx) {
                            trunk.loads.push_back(opp_pol[opp_order[oidx]].iterm);
                        }
                        cand.plan.nodes.push_back(std::move(trunk));
                    }
                    if (ok && !cand.plan.nodes.empty()) {
                        results.push_back(std::move(cand));
                    }
                }
            }
        }
    }
    return results;
}

// Atomically dissolve all internal repeaters & internal nets of `tree`,
// reconnecting every extracted leaf onto `tree.root_net`.
// When `destroy_removed` is false (speculative trial mode), old repeaters and
// emptied internal nets are disconnected and removed from Abacus WITHOUT
// calling dbInst/dbNet destroy — avoiding OpenDB's undo_deleteObject() which
// reallocates new dbIds/pointers and breaks GlobalRouter::getRoutes() & net order!
bool dissolveTreeInScope(const ExtractedRepeaterTree& tree,
                         LocalConeEvaluator::TrialScope& trial,
                         LocalConeEvaluator& eval,
                         bool destroy_removed = true) {
    if (tree.internal_repeaters.empty()) {
        return true;
    }
    auto* sta = eval.sta();
    auto* network = sta->getDbNetwork();
    auto* abacus = eval.abacus();
    sta::Net* root_sta_net = network->dbToSta(tree.root_net);

    trial.trackOriginalNet(tree.root_net);
    for (auto* inet : tree.internal_nets) {
        trial.trackOriginalNet(inet);
    }
    if (tree.root_inst) {
        trial.trackIncidentOriginalNets(tree.root_inst);
    }

    // 1. Disconnect all internal repeater signal pins.
    for (auto* rep : tree.internal_repeaters) {
        for (auto* it : rep->getITerms()) {
            if (it->getSigType().isSupply() || !it->getNet()) {
                continue;
            }
            sta->disconnectPin(network->dbToSta(it));
        }
    }

    // 2. Reconnect all extracted leaves onto root_net.
    for (const auto& leaf : tree.leaves) {
        if (!leaf.iterm) {
            return false;
        }
        if (leaf.iterm->getNet() == tree.root_net) {
            continue;
        }
        sta::Pin* sp = network->dbToSta(leaf.iterm);
        sta::Instance* s_inst = network->dbToSta(leaf.iterm->getInst());
        sta::Port* s_port = network->port(sp);
        if (leaf.iterm->getNet()) {
            sta->disconnectPin(sp);
        }
        sta->connectPin(s_inst, s_port, root_sta_net);
    }

    // 3. Remove internal repeaters from Abacus and (on final commit only)
    //    delete them from OpenDB/STA.
    for (auto* rep : tree.internal_repeaters) {
        if (abacus && abacus->active()) {
            abacus->removeCell(rep);
        }
        if (destroy_removed) {
            sta->deleteInstance(network->dbToSta(rep));
        }
    }

    // 4. Clean STA parasitics on emptied internal nets and (on final commit
    //    only) destroy those dbNet objects.
    for (auto* inet : tree.internal_nets) {
        if (inet && inet != tree.root_net && inet->getITerms().empty() &&
            inet->getBTerms().empty()) {
            eval.deleteNetParasitics(inet);
            if (destroy_removed) {
                odb::dbNet::destroy(inet);
            }
        }
    }
    return true;
}

void finalizeDestroyedTreeObjects(const ExtractedRepeaterTree& tree,
                                  LocalConeEvaluator& eval) {
    auto* sta = eval.sta();
    auto* network = sta->getDbNetwork();
    for (auto* rep : tree.internal_repeaters) {
        if (rep) {
            sta->deleteInstance(network->dbToSta(rep));
        }
    }
    for (auto* inet : tree.internal_nets) {
        if (inet && inet != tree.root_net && inet->getITerms().empty() &&
            inet->getBTerms().empty()) {
            eval.deleteNetParasitics(inet);
            if (auto* est = eval.estimator()) {
                if (auto* sn = network->dbToSta(inet)) {
                    est->eraseParasitics(sn);
                }
            }
            odb::dbNet::destroy(inet);
        }
    }
}

// Verify exact boolean polarity on every extracted leaf after rebuilding the
// repeater tree from root_net.
bool verifyTreePolarity(const ExtractedRepeaterTree& tree, sta::dbSta* sta) {
    auto* network = sta->getDbNetwork();
    std::unordered_map<odb::dbITerm*, bool> expected;
    expected.reserve(tree.leaves.size() * 2 + 8);
    for (const auto& l : tree.leaves) {
        expected.emplace(l.iterm, l.inverted);
    }

    std::unordered_map<odb::dbITerm*, bool> reached;
    reached.reserve(tree.leaves.size() * 2 + 8);

    std::queue<std::pair<odb::dbNet*, bool>> q;
    std::unordered_set<odb::dbNet*> visited_nets;
    q.emplace(tree.root_net, false);
    visited_nets.insert(tree.root_net);

    while (!q.empty()) {
        auto [net, parity] = q.front();
        q.pop();
        for (auto* it : net->getITerms()) {
            if (it->getIoType() != odb::dbIoType::INPUT &&
                it->getIoType() != odb::dbIoType::INOUT) {
                continue;
            }
            if (expected.contains(it)) {
                auto [pos, inserted] = reached.emplace(it, parity);
                if (!inserted || pos->second != expected[it]) {
                    return false;
                }
                continue;
            }
            auto* inst = it->getInst();
            if (!inst) {
                continue;
            }
            auto* lcell = network->libertyCell(network->dbToSta(inst->getMaster()));
            if (!lcell || (!lcell->isBuffer() && !lcell->isInverter())) {
                continue;
            }
            odb::dbITerm* in_p = nullptr;
            odb::dbITerm* out_p = nullptr;
            if (!getSingleRepeaterPins(inst, in_p, out_p) || !out_p->getNet()) {
                continue;
            }
            auto* next_net = out_p->getNet();
            if (visited_nets.insert(next_net).second) {
                q.emplace(next_net, lcell->isInverter() ? !parity : parity);
            }
        }
    }
    return reached.size() == expected.size();
}

struct WinningSnapshot {
    TopologyKind kind = TopologyKind::DissolveDirect;
    BufferTreePlan plan;
    std::vector<std::pair<odb::dbInst*, odb::dbMaster*>> inplace_swaps;
    std::vector<std::pair<odb::dbITerm*, odb::dbNet*>> inplace_retaps;
    odb::dbNet* bypass_tap_net = nullptr;
    std::vector<odb::dbITerm*> bypass_leaves;
    odb::dbMaster* root_master = nullptr;
    std::vector<std::pair<odb::dbInst*, odb::dbMaster*>> extra_resizes;
    LocalConeMetrics metrics;
    double score = -1e30;
};

// Apply an InPlacePolaritySwap plan inside an active TrialScope (zero new nets;
// uses direct swapMaster when pin names match, or same-location cell swap when
// BUF/INV output pin names differ across PDKs like Z vs ZN; optionally re-taps
// 1..4 direct intermediate leaves up to their parent net when polarity matches).
bool applyInPlacePolaritySwapInScope(
    const ExtractedRepeaterTree& tree,
    const std::vector<std::pair<odb::dbInst*, odb::dbMaster*>>& swaps,
    const std::vector<std::pair<odb::dbITerm*, odb::dbNet*>>& retaps,
    odb::dbMaster* root_master_override, LocalConeEvaluator::TrialScope& trial,
    LocalConeEvaluator& eval, const BufferInsertionOptions& naming,
    std::vector<odb::dbInst*>& out_live_reps,
    bool destroy_removed = true) {
    out_live_reps.clear();
    auto* block = eval.block();
    auto* sta = eval.sta();
    auto* network = sta->getDbNetwork();
    auto* abacus = eval.abacus();

    trial.trackOriginalNet(tree.root_net);
    for (auto* inet : tree.internal_nets) {
        trial.trackOriginalNet(inet);
    }
    if (tree.root_inst) {
        trial.trackIncidentOriginalNets(tree.root_inst);
    }

    std::unordered_map<odb::dbInst*, odb::dbMaster*> swap_map(swaps.begin(),
                                                              swaps.end());
    unsigned rep_idx = 0;
    for (auto* rep : tree.internal_repeaters) {
        const auto it = swap_map.find(rep);
        if (it == swap_map.end() || !it->second ||
            rep->getMaster() == it->second) {
            out_live_reps.push_back(rep);
            continue;
        }
        odb::dbMaster* target = it->second;
        trial.trackIncidentOriginalNets(rep);
        if (compatibleCellMasters(rep->getMaster(), target)) {
            const int old_w = static_cast<int>(rep->getMaster()->getWidth());
            const int new_w = static_cast<int>(target->getWidth());
            if (!replaceCell({rep, target})) {
                return false;
            }
            if (abacus && abacus->active() && new_w != old_w) {
                if (!abacus->resizeCell(rep, new_w)) {
                    return false;
                }
            }
            out_live_reps.push_back(rep);
        } else {
            // Different pin names (e.g. Z vs ZN): replace in place on the
            // exact same input/output nets at the exact same (x, y)!
            odb::dbITerm* old_in = nullptr;
            odb::dbITerm* old_out = nullptr;
            if (!getSingleRepeaterPins(rep, old_in, old_out) ||
                !old_in->getNet() || !old_out->getNet()) {
                return false;
            }
            odb::dbNet* in_net = old_in->getNet();
            odb::dbNet* out_net = old_out->getNet();
            int ox = 0, oy = 0;
            rep->getLocation(ox, oy);
            const auto orient = rep->getOrient();

            for (auto* iterm : rep->getITerms()) {
                if (iterm->getSigType().isSupply() || !iterm->getNet()) {
                    continue;
                }
                sta->disconnectPin(network->dbToSta(iterm));
            }
            if (abacus && abacus->active()) {
                abacus->removeCell(rep);
            }
            if (destroy_removed) {
                sta->deleteInstance(network->dbToSta(rep));
            }

            const std::string new_name = makeUniqueInstName(
                block,
                naming.buffer_name_prefix + "_ip" + std::to_string(++rep_idx));
            odb::dbInst* new_inst =
                odb::dbInst::create(block, target, new_name.c_str());
            if (!new_inst) {
                return false;
            }
            new_inst->setOrient(orient);
            new_inst->setLocation(ox, oy);
            new_inst->setPlacementStatus(odb::dbPlacementStatus::PLACED);

            odb::dbITerm* new_in = nullptr;
            odb::dbITerm* new_out = nullptr;
            if (!getSingleRepeaterPins(new_inst, new_in, new_out)) {
                return false;
            }
            sta::Instance* s_inst = network->dbToSta(new_inst);
            sta->connectPin(s_inst, network->port(network->dbToSta(new_in)),
                            network->dbToSta(in_net));
            sta->connectPin(s_inst, network->port(network->dbToSta(new_out)),
                            network->dbToSta(out_net));
            trial.trackCreatedInst(new_inst);
            if (abacus && abacus->active()) {
                if (!abacus->insertCell(new_inst, ox, oy)) {
                    return false;
                }
            }
            out_live_reps.push_back(new_inst);
        }
    }

    for (const auto& [lf, target_net] : retaps) {
        if (!lf || !target_net || lf->getNet() == target_net) {
            continue;
        }
        trial.trackOriginalNet(target_net);
        if (lf->getNet()) {
            trial.trackOriginalNet(lf->getNet());
            sta->disconnectPin(network->dbToSta(lf));
        }
        sta->connectPin(network->dbToSta(lf->getInst()),
                        network->port(network->dbToSta(lf)),
                        network->dbToSta(target_net));
    }

    if (tree.root_inst && root_master_override &&
        tree.root_inst->getMaster() != root_master_override) {
        const int old_w =
            static_cast<int>(tree.root_inst->getMaster()->getWidth());
        const int new_w = static_cast<int>(root_master_override->getWidth());
        if (!replaceCell({tree.root_inst, root_master_override})) {
            return false;
        }
        if (abacus && abacus->active() && new_w != old_w) {
            if (!abacus->resizeCell(tree.root_inst, new_w)) {
                return false;
            }
        }
    }

    if (!trial.legalizePending()) {
        return false;
    }
    if (!verifyTreePolarity(tree, sta)) {
        return false;
    }
    return true;
}

// Fast 0.1ms NLDM analytic logical-effort co-sizing of new repeaters and root
// driver inside an active TrialScope after 1 Steiner refreshLocal() call.
// Replaces 96 expensive full-cone OpenSTA updateTiming() probes with exact
// Liberty table interpolation + 1 single final OpenSTA verification refresh!
bool analyticSizeRepeaterTree(const ExtractedRepeaterTree& tree,
                              const std::vector<odb::dbInst*>& live_reps,
                              LocalConeEvaluator::TrialScope& trial,
                              LocalConeEvaluator& eval,
                              const RepeaterLibrary& rlib,
                              bool allow_sequential) {
    auto* sta = eval.sta();
    auto* analysis = eval.analysis();
    auto* cells = eval.cells();
    auto* abacus = eval.abacus();
    if (!sta || !analysis || !cells) {
        return false;
    }
    auto* network = sta->getDbNetwork();
    auto* scene = sta->cmdScene();
    const auto& scenes = sta->scenes();

    std::unordered_map<odb::dbNet*, float> extra_cap_delta;
    std::vector<std::pair<odb::dbInst*, odb::dbMaster*>> planned_swaps;

    // Mark nets feeding critical leaves bottom-up so criticality is known in
    // O(tree_size) without needing a full-chip findRequireds() on Refresh #1!
    std::unordered_set<odb::dbNet*> crit_nets;
    {
        std::unordered_map<odb::dbNet*, odb::dbInst*> out_net_to_rep;
        out_net_to_rep.reserve(live_reps.size() * 2 + 4);
        for (odb::dbInst* rep : live_reps) {
            odb::dbITerm* in_p = nullptr;
            odb::dbITerm* out_p = nullptr;
            if (rep && getSingleRepeaterPins(rep, in_p, out_p) &&
                out_p->getNet()) {
                out_net_to_rep.emplace(out_p->getNet(), rep);
            }
        }
        const TechDesignScale& scale = analysis->techScale();
        const float crit_branch_band = 1.67f * scale.d_fo4;
        std::queue<odb::dbNet*> cq;
        for (const auto& lf : tree.leaves) {
            if (lf.iterm && lf.iterm->getNet() &&
                (!std::isfinite(lf.slack) ||
                 lf.slack <= tree.worst_leaf_slack + crit_branch_band)) {
                if (crit_nets.insert(lf.iterm->getNet()).second) {
                    cq.push(lf.iterm->getNet());
                }
            }
        }
        while (!cq.empty()) {
            odb::dbNet* cn = cq.front();
            cq.pop();
            const auto it = out_net_to_rep.find(cn);
            if (it == out_net_to_rep.end()) {
                continue;
            }
            odb::dbITerm* in_p = nullptr;
            odb::dbITerm* out_p = nullptr;
            if (getSingleRepeaterPins(it->second, in_p, out_p) &&
                in_p->getNet() && crit_nets.insert(in_p->getNet()).second) {
                cq.push(in_p->getNet());
            }
        }
    }

    const TechDesignScale& scale = analysis->techScale();
    const float slew_fallback =
        (scale.slew_typ > 0.0f) ? scale.slew_typ : scale.d_fo4;
    const float r_fallback = (scale.r_typ > 0.0f) ? scale.r_typ : 1.0f;
    const float c_floor = std::max(1e-18f, 0.25f * scale.c_typ);

    auto readPinSlewAndLimit = [&](const sta::Pin* pin, float& out_slew,
                                   float& out_limit) {
        out_slew = slew_fallback;
        out_limit = kInf;
        if (!pin) {
            return;
        }
        if (auto* g = sta->graph()) {
            sta::Vertex *pv = nullptr, *pbv = nullptr;
            g->pinVertices(pin, pv, pbv);
            if (pv) {
                sta->findDelays(pv);
            }
            if (pbv) {
                sta->findDelays(pbv);
            }
        }
        sta::Slew sl;
        const sta::RiseFall* rf = nullptr;
        const sta::Scene* sc = nullptr;
        float lim = 0.0f, slk = 0.0f;
        sta->checkSlew(pin, scenes, sta::MinMax::max(), false, sl, lim, slk, rf,
                       sc);
        if (sc) {
            if (std::isfinite(float(sl)) && float(sl) > 0.0f) {
                out_slew = float(sl);
            }
            if (std::isfinite(lim) && lim > 0.0f) {
                out_limit = lim;
            }
        }
    };

    // 1. Bottom-up postorder co-sizing of all live repeaters (leaves -> trunk).
    for (odb::dbInst* rep : live_reps) {
        if (!rep || rep->isFixed() || rep->isDoNotTouch()) {
            continue;
        }
        odb::dbITerm* in_p = nullptr;
        odb::dbITerm* out_p = nullptr;
        if (!getSingleRepeaterPins(rep, in_p, out_p) || !in_p->getNet() ||
            !out_p->getNet()) {
            continue;
        }
        auto* cur_m = rep->getMaster();
        auto* cur_lc = network->libertyCell(network->dbToSta(cur_m));
        if (!cur_lc || (!cur_lc->isBuffer() && !cur_lc->isInverter())) {
            continue;
        }
        const bool is_inv = cur_lc->isInverter();
        const auto& ladder = is_inv ? rlib.invs : rlib.bufs;
        if (ladder.empty()) {
            continue;
        }

        const sta::Pin* sta_in = network->dbToSta(in_p);
        const sta::Pin* sta_out = network->dbToSta(out_p);
        float load_cap =
            sta->graphDelayCalc()->loadCap(sta_out, scene, sta::MinMax::max());
        if (!std::isfinite(load_cap) || load_cap < 0.0f) {
            load_cap = 0.0f;
        }
        if (auto it = extra_cap_delta.find(out_p->getNet());
            it != extra_cap_delta.end()) {
            load_cap = std::max(c_floor, load_cap + it->second);
        }

        float in_slew = slew_fallback, dummy_lim = kInf;
        float dummy_slew = slew_fallback, out_slew_lim = kInf;
        readPinSlewAndLimit(sta_in, in_slew, dummy_lim);
        readPinSlewAndLimit(sta_out, dummy_slew, out_slew_lim);

        float parent_res = r_fallback;
        for (auto* pit : in_p->getNet()->getITerms()) {
            if (pit->getIoType() == odb::dbIoType::OUTPUT) {
                if (const auto* lp =
                        network->libertyPort(network->dbToSta(pit))) {
                    const float r = lp->driveResistance();
                    if (std::isfinite(r) && r > 0.0f) {
                        parent_res = r;
                    }
                }
                break;
            }
        }

        const float cur_in_cap = itermPinCap(network, in_p);
        odb::dbMaster* best_m = cur_m;
        float best_in_cap = cur_in_cap;
        double best_cost = 1e30;

        for (const auto& cand : ladder) {
            if (!cand.master || !compatibleCellMasters(cur_m, cand.master)) {
                continue;
            }
            if (std::isfinite(cand.max_cap) && load_cap > cand.max_cap * 0.88f) {
                continue;
            }
            auto* cand_lc = network->libertyCell(network->dbToSta(cand.master));
            sta::LibertyPort* ci = nullptr;
            sta::LibertyPort* co = nullptr;
            if (!cand_lc) {
                continue;
            }
            cand_lc->bufferPorts(ci, co);
            if (!ci || !co) {
                continue;
            }
            detail::CellModel cm{cand.master, cand_lc, ci, co, cand.area,
                                 cand.max_cap};
            const auto [d, s] = analysis->predictedTiming(cm, load_cap, in_slew);
            if (!std::isfinite(d) || !std::isfinite(s)) {
                continue;
            }
            double slew_pen = 0.0;
            if (std::isfinite(out_slew_lim) && s > out_slew_lim * 0.78f) {
                slew_pen = double(s - out_slew_lim * 0.78f) * 6.0;
            }
            // Logical-effort upstream loading weight: respect parent drive
            // resistance on critical branches (preventing X32 overshoot on
            // modest DFF/logic roots) while keeping slack-rich branches compact.
            const bool on_crit_branch = crit_nets.contains(out_p->getNet());
            const double up_w = on_crit_branch ? 0.35 : 0.55;
            const double cost = double(d) +
                                up_w * double(parent_res) * double(cand.input_cap) +
                                slew_pen;
            if (cost < best_cost) {
                best_cost = cost;
                best_m = cand.master;
                best_in_cap = cand.input_cap;
            }
        }

        if (best_m && best_m != cur_m) {
            planned_swaps.emplace_back(rep, best_m);
            extra_cap_delta[in_p->getNet()] += (best_in_cap - cur_in_cap);
        }
    }

    // 2. Co-size root_inst analytically for the new root_net load!
    if (tree.root_inst && tree.root_driver_iterm &&
        !tree.root_inst->isFixed() && !tree.root_inst->isDoNotTouch() &&
        !analysis->resizeExcluded(tree.root_inst)) {
        auto* r_inst = tree.root_inst;
        auto* r_cur_m = r_inst->getMaster();
        auto* r_cur_lc = network->libertyCell(network->dbToSta(r_cur_m));
        const bool ok_seq =
            r_cur_lc && (!r_cur_lc->hasSequentials() || allow_sequential);
        if (ok_seq && !analysis->protectedInputs(r_inst, allow_sequential)) {
            const sta::Pin* r_out_pin = network->dbToSta(tree.root_driver_iterm);
            float r_cap = sta->graphDelayCalc()->loadCap(r_out_pin, scene,
                                                         sta::MinMax::max());
            if (!std::isfinite(r_cap) || r_cap < 0.0f) {
                r_cap = 0.0f;
            }
            if (auto it = extra_cap_delta.find(tree.root_net);
                it != extra_cap_delta.end()) {
                r_cap = std::max(c_floor, r_cap + it->second);
            }
            float r_in_slew = slew_fallback;
            float r_out_slew = slew_fallback, r_slew_lim = kInf;
            readPinSlewAndLimit(r_out_pin, r_out_slew, r_slew_lim);
            float worst_in_slew = 0.0f;
            float up_res = r_fallback;
            for (auto* it : r_inst->getITerms()) {
                if (it->getIoType() != odb::dbIoType::INPUT ||
                    it->getSigType().isSupply() ||
                    it->getSigType() == odb::dbSigType::CLOCK) {
                    continue;
                }
                float sl = slew_fallback, lim = kInf;
                readPinSlewAndLimit(network->dbToSta(it), sl, lim);
                worst_in_slew = std::max(worst_in_slew, sl);
                if (auto* in_net = it->getNet()) {
                    for (auto* pit : in_net->getITerms()) {
                        if (pit->getIoType() == odb::dbIoType::OUTPUT) {
                            if (const auto* lp = network->libertyPort(
                                    network->dbToSta(pit))) {
                                const float r = lp->driveResistance();
                                if (std::isfinite(r) && r > 0.0f) {
                                    up_res = std::max(up_res, r);
                                }
                            }
                            break;
                        }
                    }
                }
            }
            if (worst_in_slew > 0.0f) {
                r_in_slew = worst_in_slew;
            }

            auto equivs =
                cells->equivalentCells(r_inst, /*allow_downsize=*/false);
            const int cur_vt = analysis->vtRank(r_cur_m);
            odb::dbMaster* best_rm = r_cur_m;
            double best_rcost = 1e30;
            auto sumInCap = [](const sta::LibertyCell* lc) {
                float s = 0.0f;
                if (!lc) {
                    return s;
                }
                sta::LibertyCellPortIterator it(
                    const_cast<sta::LibertyCell*>(lc));
                while (it.hasNext()) {
                    auto* p = it.next();
                    if (p && p->direction()->isAnyInput() && !p->isClock()) {
                        s += p->capacitance();
                    }
                }
                return s;
            };
            const float cur_r_incap = sumInCap(r_cur_lc);

            auto evalRootModel = [&](const detail::CellModel& cm) {
                if (!cm.master || !cm.cell ||
                    !compatibleCellMasters(r_cur_m, cm.master)) {
                    return;
                }
                if (analysis->vtRank(cm.master) < cur_vt) {
                    return;
                }
                if (std::isfinite(cm.max_cap) && r_cap > cm.max_cap * 0.90f &&
                    cm.master != r_cur_m) {
                    return;
                }
                const auto [d, s] =
                    analysis->predictedTiming(cm, r_cap, r_in_slew);
                if (!std::isfinite(d) || !std::isfinite(s)) {
                    return;
                }
                double slew_pen = 0.0;
                if (std::isfinite(r_slew_lim) && s > r_slew_lim * 0.80f) {
                    slew_pen = double(s - r_slew_lim * 0.80f) * 6.0;
                }
                const float d_incap =
                    std::max(0.0f, sumInCap(cm.cell) - cur_r_incap);
                const double cost =
                    double(d) + 0.25 * double(up_res) * double(d_incap) +
                    slew_pen;
                if (cost < best_rcost) {
                    best_rcost = cost;
                    best_rm = cm.master;
                }
            };

            // Include current master in comparison so we never degrade root.
            for (const auto& cm : analysis->cellChoices()) {
                if (cm.master == r_cur_m) {
                    evalRootModel(cm);
                    break;
                }
            }
            for (const auto* cm : equivs) {
                if (cm) {
                    evalRootModel(*cm);
                }
            }
            if (best_rm && best_rm != r_cur_m) {
                planned_swaps.emplace_back(r_inst, best_rm);
            }
        }
    }

    if (planned_swaps.empty()) {
        return false;
    }

    // Apply all analytic co-sizing swaps in ONE child EcoTransaction merged
    // cleanly into TrialScope!
    EcoTransaction sz_tx(eval.block());
    bool sz_abacus = false;
    if (abacus && abacus->active()) {
        abacus->beginTx();
        sz_abacus = true;
    }
    bool any_applied = false;
    for (const auto& [inst, target] : planned_swaps) {
        if (!inst || !target || inst->getMaster() == target) {
            continue;
        }
        const int old_w = static_cast<int>(inst->getMaster()->getWidth());
        const int new_w = static_cast<int>(target->getWidth());
        if (!replaceCell({inst, target})) {
            continue;
        }
        trial.trackIncidentOriginalNets(inst);
        if (sz_abacus && new_w != old_w) {
            if (!abacus->resizeCell(inst, new_w)) {
                sz_tx.rollback();
                abacus->rollbackTx();
                return false;
            }
        }
        any_applied = true;
    }
    if (sz_abacus && any_applied) {
        std::vector<odb::dbInst*> moved;
        abacus->applyPendingToDb(&moved);
        for (auto* mi : moved) {
            trial.trackIncidentOriginalNets(mi);
        }
    }
    sz_tx.commit();
    if (sz_abacus) {
        abacus->commitTx();
    }
    return any_applied;
}

// Apply a BufferTreePlan (and optional root/extra master swaps) inside an
// active TrialScope, returning the newly created repeater instances.
bool applyCandidateInScope(
    const ExtractedRepeaterTree& tree, const BufferTreePlan& plan,
    odb::dbMaster* root_master_override,
    const std::vector<std::pair<odb::dbInst*, odb::dbMaster*>>& extra_resizes,
    LocalConeEvaluator::TrialScope& trial, LocalConeEvaluator& eval,
    const BufferInsertionOptions& naming,
    std::vector<odb::dbInst*>& out_new_reps,
    bool destroy_removed = true) {
    out_new_reps.clear();
    if (!dissolveTreeInScope(tree, trial, eval, destroy_removed)) {
        return false;
    }

    auto* abacus = eval.abacus();
    if (!plan.nodes.empty()) {
        // Strip driver_replacement before applyBufferTree so root resize is
        // executed through applyMaster below with proper Abacus width tracking.
        BufferTreePlan topo_plan = plan;
        topo_plan.driver_replacement.reset();
        BufferTreeEdits edits;
        try {
            edits = applyBufferTree(topo_plan, naming);
        } catch (...) {
            return false;
        }
        out_new_reps.reserve(edits.insertions.size());
        for (size_t i = 0; i < edits.insertions.size(); ++i) {
            const auto& ins = edits.insertions[i];
            if (!ins.ok() || !ins.buffer || !ins.output_net) {
                return false;
            }
            trial.trackCreatedInst(ins.buffer);
            trial.trackCreatedNet(ins.output_net);
            if (abacus && abacus->active()) {
                const auto& loc = topo_plan.nodes[i].location;
                if (!abacus->insertCell(ins.buffer, loc.x, loc.y)) {
                    return false;
                }
            } else {
                ins.buffer->setPlacementStatus(odb::dbPlacementStatus::PLACED);
            }
            out_new_reps.push_back(ins.buffer);
        }
    }

    auto applyMaster = [&](odb::dbInst* inst, odb::dbMaster* target) -> bool {
        if (!inst || !target || inst->getMaster() == target) {
            return true;
        }
        trial.trackIncidentOriginalNets(inst);
        const int old_w = static_cast<int>(inst->getMaster()->getWidth());
        const int new_w = static_cast<int>(target->getWidth());
        if (!replaceCell({inst, target})) {
            return false;
        }
        if (abacus && abacus->active() && new_w != old_w) {
            if (!abacus->resizeCell(inst, new_w)) {
                return false;
            }
        }
        return true;
    };

    odb::dbMaster* eff_root_master = root_master_override;
    if (!eff_root_master && plan.driver_replacement &&
        plan.driver_replacement->instance == tree.root_inst) {
        eff_root_master = plan.driver_replacement->master;
    }
    if (tree.root_inst && eff_root_master) {
        if (!applyMaster(tree.root_inst, eff_root_master)) {
            return false;
        }
    }
    for (const auto& [inst, m] : extra_resizes) {
        if (!applyMaster(inst, m)) {
            return false;
        }
    }

    if (!trial.legalizePending()) {
        return false;
    }
    if (!verifyTreePolarity(tree, eval.sta())) {
        return false;
    }
    return true;
}

// Apply a CriticalBranchBypass plan inside an active TrialScope WITHOUT
// dissolving or destroying any existing repeaters or nets: detaches ONLY
// `bypass_leaves` from their buried depth>=3 nets, taps them onto `tap_net`,
// and inserts the 1..4 fast-track bypass repeaters via applyBufferTree().
bool applyCriticalBypassInScope(
    const ExtractedRepeaterTree& tree, odb::dbNet* tap_net,
    const std::vector<odb::dbITerm*>& bypass_leaves, const BufferTreePlan& plan,
    odb::dbMaster* root_master_override, LocalConeEvaluator::TrialScope& trial,
    LocalConeEvaluator& eval, const BufferInsertionOptions& naming,
    std::vector<odb::dbInst*>& out_new_reps) {
    out_new_reps.clear();
    if (!tap_net || bypass_leaves.empty() || plan.nodes.empty()) {
        return false;
    }
    auto* sta = eval.sta();
    auto* network = sta->getDbNetwork();
    auto* abacus = eval.abacus();

    trial.trackOriginalNet(tree.root_net);
    trial.trackOriginalNet(tap_net);
    if (tree.root_inst) {
        trial.trackIncidentOriginalNets(tree.root_inst);
    }

    sta::Net* tap_sta_net = network->dbToSta(tap_net);
    for (auto* lf : bypass_leaves) {
        if (!lf) {
            return false;
        }
        if (auto* old_net = lf->getNet()) {
            trial.trackOriginalNet(old_net);
            if (old_net == tap_net) {
                continue;
            }
            sta->disconnectPin(network->dbToSta(lf));
        }
        sta->connectPin(network->dbToSta(lf->getInst()),
                        network->port(network->dbToSta(lf)), tap_sta_net);
    }

    BufferTreePlan topo_plan = plan;
    topo_plan.net = tap_net;
    topo_plan.driver_replacement.reset();
    BufferTreeEdits edits;
    try {
        edits = applyBufferTree(topo_plan, naming);
    } catch (...) {
        return false;
    }
    out_new_reps.reserve(edits.insertions.size());
    for (size_t i = 0; i < edits.insertions.size(); ++i) {
        const auto& ins = edits.insertions[i];
        if (!ins.ok() || !ins.buffer || !ins.output_net) {
            return false;
        }
        trial.trackCreatedInst(ins.buffer);
        trial.trackCreatedNet(ins.output_net);
        if (abacus && abacus->active()) {
            const auto& loc = topo_plan.nodes[i].location;
            if (!abacus->insertCell(ins.buffer, loc.x, loc.y)) {
                return false;
            }
        } else {
            ins.buffer->setPlacementStatus(odb::dbPlacementStatus::PLACED);
        }
        out_new_reps.push_back(ins.buffer);
    }

    if (tree.root_inst && root_master_override &&
        tree.root_inst->getMaster() != root_master_override) {
        trial.trackIncidentOriginalNets(tree.root_inst);
        const int old_w =
            static_cast<int>(tree.root_inst->getMaster()->getWidth());
        const int new_w = static_cast<int>(root_master_override->getWidth());
        if (!replaceCell({tree.root_inst, root_master_override})) {
            return false;
        }
        if (abacus && abacus->active() && new_w != old_w) {
            if (!abacus->resizeCell(tree.root_inst, new_w)) {
                return false;
            }
        }
    }

    if (!trial.legalizePending()) {
        return false;
    }
    if (!verifyTreePolarity(tree, sta)) {
        return false;
    }
    return true;
}

} // namespace

std::optional<ExtractedRepeaterTree> RepeaterTreeOpt::extractTree(
    odb::dbNet* seed_net, sta::dbSta* sta,
    const detail::DesignAnalysis& analysis,
    const DesignConstraints& constraints, const RepeaterTreeOptOptions& opts) {
    if (!seed_net || !sta || seed_net->isSpecial() ||
        seed_net->getSigType().isSupply() || seed_net->isDoNotTouch()) {
        return std::nullopt;
    }
    auto* network = sta->getDbNetwork();
    if (isClockNet(sta, network, seed_net)) {
        return std::nullopt;
    }

    std::unordered_set<odb::dbInst*> excluded_insts(
        constraints.excluded_instances.begin(),
        constraints.excluded_instances.end());

    // 1. Walk UP from seed_net through eligible repeaters to find the true
    //    non-repeater root_net!
    odb::dbNet* cur_net = seed_net;
    std::unordered_set<odb::dbNet*> up_visited;
    for (unsigned hop = 0; hop < opts.max_depth + 4u; ++hop) {
        if (!up_visited.insert(cur_net).second) {
            return std::nullopt;
        }
        odb::dbITerm* drvr_it = nullptr;
        unsigned drvr_cnt = 0;
        for (auto* it : cur_net->getITerms()) {
            if (it->getIoType() == odb::dbIoType::OUTPUT) {
                drvr_it = it;
                ++drvr_cnt;
            }
        }
        if (drvr_cnt != 1u || !drvr_it) {
            break;
        }
        auto* drvr_inst = drvr_it->getInst();
        bool dummy_inv = false;
        odb::dbITerm* in_p = nullptr;
        odb::dbITerm* out_p = nullptr;
        odb::dbNet* out_n = nullptr;
        if (!isRemovableRepeater(drvr_inst, sta, network, analysis,
                                 excluded_insts, dummy_inv, in_p, out_p,
                                 out_n)) {
            break;
        }
        auto* parent_net = in_p->getNet();
        if (!parent_net || parent_net->isSpecial() ||
            parent_net->getSigType().isSupply() || parent_net->isDoNotTouch() ||
            isClockNet(sta, network, parent_net)) {
            break;
        }
        cur_net = parent_net;
    }

    ExtractedRepeaterTree tree;
    tree.root_net = cur_net;

    // Identify root driver (ITerm or input BTerm) and direct output BTerms.
    unsigned root_drivers = 0;
    for (auto* it : tree.root_net->getITerms()) {
        if (it->getIoType() == odb::dbIoType::OUTPUT) {
            tree.root_driver_iterm = it;
            tree.root_inst = it->getInst();
            ++root_drivers;
        }
    }
    for (auto* bt : tree.root_net->getBTerms()) {
        if (bt->getIoType() == odb::dbIoType::INPUT) {
            tree.root_driver_bterm = bt;
            ++root_drivers;
        } else if (bt->getIoType() == odb::dbIoType::OUTPUT ||
                   bt->getIoType() == odb::dbIoType::INOUT) {
            ++tree.root_direct_bterm_loads;
        }
    }
    if (root_drivers != 1u) {
        return std::nullopt;
    }
    if (tree.root_driver_iterm) {
        const auto [rx, ry] = itermLocation(tree.root_driver_iterm);
        tree.root_x = rx;
        tree.root_y = ry;
    } else if (tree.root_driver_bterm) {
        const auto [rx, ry] = btermLocation(tree.root_driver_bterm);
        tree.root_x = rx;
        tree.root_y = ry;
    }

    const float root_arrival = tree.root_driver_iterm
                                   ? pinMaxArrival(
                                         sta, network->dbToSta(
                                                  tree.root_driver_iterm))
                                   : pinMaxArrival(
                                         sta, network->dbToSta(
                                                  tree.root_driver_bterm));

    // 2. Polarity-aware BFS downward through all eligible BUF/INV repeaters.
    struct QueueItem {
        odb::dbNet* net = nullptr;
        unsigned depth = 0;
        bool inverted = false;
    };
    std::queue<QueueItem> q;
    std::unordered_set<odb::dbNet*> visited_nets;
    std::unordered_set<odb::dbInst*> visited_reps;
    std::unordered_set<odb::dbITerm*> seen_leaves;

    q.push({tree.root_net, 0u, false});
    visited_nets.insert(tree.root_net);
    tree.worst_leaf_slack = kInf;

    while (!q.empty()) {
        const QueueItem cur = q.front();
        q.pop();
        tree.max_depth = std::max(tree.max_depth, cur.depth);

        for (auto* it : cur.net->getITerms()) {
            if (it->getIoType() != odb::dbIoType::INPUT &&
                it->getIoType() != odb::dbIoType::INOUT) {
                continue;
            }
            if (it->getModNet() != nullptr) {
                // Hierarchical boundary pin: cannot safely reconnect across nets.
                return std::nullopt;
            }
            auto* inst = it->getInst();
            bool is_inv = false;
            odb::dbITerm* in_p = nullptr;
            odb::dbITerm* out_p = nullptr;
            odb::dbNet* out_n = nullptr;
            const bool can_expand =
                cur.depth < opts.max_depth &&
                tree.internal_repeaters.size() < opts.max_internal_repeaters &&
                isRemovableRepeater(inst, sta, network, analysis,
                                    excluded_insts, is_inv, in_p, out_p, out_n);

            if (can_expand && !visited_nets.contains(out_n) &&
                !visited_reps.contains(inst)) {
                visited_reps.insert(inst);
                visited_nets.insert(out_n);
                tree.internal_repeaters.push_back(inst);
                tree.internal_nets.push_back(out_n);
                if (is_inv) {
                    ++tree.inv_count;
                }
                q.push({out_n, cur.depth + 1u,
                        is_inv ? !cur.inverted : cur.inverted});
            } else {
                if (!seen_leaves.insert(it).second) {
                    // Reconvergent multi-path into the same leaf pin: abort.
                    return std::nullopt;
                }
                if (tree.leaves.size() >= opts.max_leaves) {
                    return std::nullopt;
                }
                const auto [lx, ly] = itermLocation(it);
                const sta::Pin* sp = network->dbToSta(it);
                const float slk = pinSetupSlack(sta, sp);
                const float slk_r = float(sta->slack(
                    sp, sta::RiseFallBoth::rise(), sta->scenes(),
                    sta::MinMax::max()));
                const float slk_f = float(sta->slack(
                    sp, sta::RiseFallBoth::fall(), sta->scenes(),
                    sta::MinMax::max()));
                const float cap = itermPinCap(network, it);
                ExtractedRepeaterTree::Leaf lf{
                    it,
                    lx,
                    ly,
                    slk,
                    std::isfinite(slk_r) ? slk_r : slk,
                    std::isfinite(slk_f) ? slk_f : slk,
                    cap,
                    cur.inverted,
                    cur.depth};
                tree.leaves.push_back(lf);
                if (std::isfinite(slk)) {
                    tree.worst_leaf_slack = std::min(tree.worst_leaf_slack, slk);
                }
            }
        }
    }

    if (tree.leaves.empty() || !std::isfinite(tree.worst_leaf_slack)) {
        return std::nullopt;
    }
    // Compute exact critical-leaf tree delay AFTER final worst_leaf_slack is known.
    const float delay_leaf_band = 1.00f * analysis.techScale().d_fo4;
    for (const auto& lf : tree.leaves) {
        if (std::isfinite(lf.slack) &&
            lf.slack <= tree.worst_leaf_slack + delay_leaf_band) {
            const float arr = pinMaxArrival(sta, network->dbToSta(lf.iterm));
            tree.estimated_tree_delay =
                std::max(tree.estimated_tree_delay,
                         std::max(0.0f, arr - root_arrival));
        }
    }
    return tree;
}

RepeaterTreeOptResult RepeaterTreeOpt::run(
    LocalConeEvaluator& evaluator, const DesignConstraints& constraints,
    const std::function<void()>& authoritative_gr_refresh,
    const std::function<void(const std::vector<odb::dbNet*>&)>&
        on_commit_dirty_nets,
    const RepeaterTreeOptOptions& opts) {
    const auto t_start = std::chrono::steady_clock::now();
    RepeaterTreeOptResult res;

    auto* block = evaluator.block();
    auto* sta = evaluator.sta();
    auto* analysis = evaluator.analysis();
    auto* common = evaluator.common();
    if (!block || !sta || !analysis || !common) {
        return res;
    }
    auto* network = sta->getDbNetwork();
    auto* abacus = evaluator.abacus();
    auto* estimator = evaluator.estimator();

    const TechDesignScale& scale = analysis->techScale();
    const float d_fo4 = (scale.d_fo4 > 0.0f) ? scale.d_fo4 : 1.0e-11f;
    const float noise = scale.noiseFloor();
    const float eff_crit_leaf_band =
        (opts.crit_leaf_band >= 0.0f) ? opts.crit_leaf_band : (1.08f * d_fo4);
    const float eff_min_local_gain =
        (opts.min_local_gain >= 0.0f) ? opts.min_local_gain : (0.067f * d_fo4);
    const float eff_min_local_gain_gr =
        (opts.min_local_gain_gr_mode >= 0.0f) ? opts.min_local_gain_gr_mode
                                              : (0.20f * d_fo4);
    const float eff_min_gr_gain =
        (opts.min_gr_gain >= 0.0f) ? opts.min_gr_gain : (1.5f * noise);

    const unsigned opt_fo =
        opts.max_fanout_per_repeater > 0
            ? opts.max_fanout_per_repeater
            : scale.repeaterFanoutCap(common->max_fanout);
    const unsigned rep_fo_cap = std::max(2u, opt_fo);

    // Wire signal RC for Steiner cap estimation & DualPolarityVgDp.
    double wire_r_per_m = 0.0;
    double wire_c_per_m = 0.0;
    if (estimator && sta->cmdScene()) {
        const double er = estimator->wireSignalResistance(sta->cmdScene());
        const double ec = estimator->wireSignalCapacitance(sta->cmdScene());
        if (std::isfinite(er) && er > 0.0) {
            wire_r_per_m = er;
        }
        if (std::isfinite(ec) && ec > 0.0) {
            wire_c_per_m = ec;
        }
    }

    // Unified scale-derived gain acceptance gate shared across local Steiner
    // trial selection, pre-GR TrialScope commit, and post-GR confirmation.
    auto passesRepeaterGainGate = [&](bool inplace, unsigned tree_depth,
                                      int delta_buf, bool strict_gr,
                                      bool enforce_growth_cap, float base_tns,
                                      float dw, float dt, float dc, float dct,
                                      float min_loc, float min_gr) -> bool {
        const float abs_tns = std::abs(base_tns);
        const bool small_design = !strict_gr && (abs_tns < 83.3f * d_fo4);
        if (inplace) {
            const float sig_ip_tns =
                small_design ? (0.167f * d_fo4)
                             : std::max(8.33f * d_fo4, 0.01f * abs_tns);
            return dw >= -0.5f * noise &&
                   ((dw >= 0.05f * d_fo4 && dt >= -0.167f * d_fo4) ||
                    (dc >= 0.25f * d_fo4 && dt >= sig_ip_tns));
        }
        if (small_design) {
            if (enforce_growth_cap && delta_buf > 0 &&
                !(dc >= 0.033f * d_fo4 &&
                  (dw >= 0.033f * d_fo4 ||
                   dt >= 0.25f * d_fo4 * float(delta_buf)))) {
                return false;
            }
            const float cone_bar = enforce_growth_cap ? min_loc : min_gr;
            return (dw >= 0.033f * d_fo4 && dc >= 0.033f * d_fo4) ||
                   (dw >= -noise && dc >= cone_bar && dt >= -0.083f * d_fo4) ||
                   (std::isfinite(dct) && dw >= -noise && dc >= -noise &&
                    dct >= 2.0f * min_loc);
        }
        const float wns_thresh =
            strict_gr ? std::max(min_gr, 0.083f * d_fo4) : (0.05f * d_fo4);
        // When a topology strictly lifts global WNS, allow a bounded,
        // TNS-proportional non-critical side-leaf trade-off instead of
        // rejecting +5..30ps WNS breakthroughs over a 0.2% side-TNS dip.
        const float tns_dip_lim =
            (delta_buf > 0)
                ? std::max(2.0f * d_fo4, 0.005f * abs_tns)
                : std::max(2.0f * d_fo4, 0.01f * abs_tns);
        if (dw >= wns_thresh && dc >= 0.083f * d_fo4 && dt >= -tns_dip_lim) {
            return true;
        }
        if (delta_buf > 0) {
            // Smooth per-repeater ROI without a hard delta_buf > 6 cliff so
            // severely under-buffered 100-656 leaf trees can rebuild cleanly.
            const float req_cone = std::max(min_loc, 0.40f * d_fo4);
            const float req_tns =
                std::max(1.20f * d_fo4 * float(delta_buf),
                         std::min(4.00f * d_fo4, 0.002f * abs_tns));
            if (dw >= -0.5f * noise && dc >= req_cone && dt >= req_tns) {
                return true;
            }
            // Strong deep-tree cone breakthrough (depth >= 4 with >= 0.75*FO4
            // coneWNS gain, or depth >= 3 with >= 1.50*FO4 coneWNS gain) with
            // positive net TNS ROI per added repeater.
            if (tree_depth >= 4u && dw >= -0.5f * noise &&
                dc >= 0.75f * d_fo4 &&
                dt >= 0.60f * d_fo4 * float(delta_buf)) {
                return true;
            }
            if (tree_depth >= 3u && dw >= -0.5f * noise &&
                dc >= 1.50f * d_fo4 &&
                dt >= 0.80f * d_fo4 * float(delta_buf)) {
                return true;
            }
            return false;
        }
        if (tree_depth >= 3u && delta_buf <= -2 && dw >= -0.5f * noise &&
            dc >= 0.33f * d_fo4 && dt >= 0.33f * d_fo4) {
            return true;
        }
        const float sig_tns = std::max(5.83f * d_fo4, 0.004f * abs_tns);
        return dw >= -0.5f * noise && dc >= 0.167f * d_fo4 && dt >= sig_tns;
    };

    const RepeaterLibrary rlib = buildRepeaterLibrary(*analysis, sta);
    if (rlib.bufs.empty() && rlib.invs.empty()) {
        return res;
    }

    // 1. Discover and rank all critical repeater trees across the chip.
    struct SeedTree {
        uint32_t root_net_id = 0;
        float worst_slack = kInf;
        float tree_delay = 0.0f;
        unsigned rep_count = 0;
        unsigned depth = 0;
        size_t leaves = 0;
        float priority = kInf;
    };
    std::vector<SeedTree> seeds;
    std::unordered_set<uint32_t> seen_roots;

    const float init_wns = float(sta->worstSlack(sta::MinMax::max()));
    const float slack_limit =
        opts.slack_cutoff < 0.0f
            ? opts.slack_cutoff
            : std::min(opts.slack_cutoff,
                       init_wns < 0.0f ? std::min(0.0f, init_wns * 0.15f)
                                       : 0.0f);
    // Still capture every negative-slack tree up to slack_cutoff!
    const float eff_cutoff = std::max(opts.slack_cutoff, slack_limit);

    const std::unordered_set<odb::dbInst*> fast_excluded_insts(
        constraints.excluded_instances.begin(),
        constraints.excluded_instances.end());
    auto findCandidateRootNet = [&](odb::dbNet* seed) -> odb::dbNet* {
        odb::dbNet* cur = seed;
        std::unordered_set<odb::dbNet*> up_seen;
        for (unsigned hop = 0; hop < opts.max_depth + 4u; ++hop) {
            if (!up_seen.insert(cur).second) {
                return nullptr;
            }
            odb::dbITerm* drvr_it = nullptr;
            unsigned drvr_cnt = 0;
            for (auto* it : cur->getITerms()) {
                if (it->getIoType() == odb::dbIoType::OUTPUT) {
                    drvr_it = it;
                    ++drvr_cnt;
                }
            }
            if (drvr_cnt != 1u || !drvr_it) {
                break;
            }
            bool dummy_inv = false;
            odb::dbITerm *in_p = nullptr, *out_p = nullptr;
            odb::dbNet* out_n = nullptr;
            if (!isRemovableRepeater(drvr_it->getInst(), sta, network,
                                     *analysis, fast_excluded_insts, dummy_inv,
                                     in_p, out_p, out_n)) {
                break;
            }
            auto* parent_net = in_p->getNet();
            if (!parent_net || parent_net->isSpecial() ||
                parent_net->getSigType().isSupply() ||
                parent_net->isDoNotTouch() ||
                isClockNet(sta, network, parent_net)) {
                break;
            }
            cur = parent_net;
        }
        return cur;
    };

    double t_extract_ms = 0.0;
    double t_build_ms = 0.0;
    double t_eval_ms = 0.0;
    double t_polish_ms = 0.0;
    const auto nowMs = []() {
        return std::chrono::duration<double, std::milli>(
                   std::chrono::steady_clock::now().time_since_epoch())
            .count();
    };
    const double t_ext0 = nowMs();
    for (auto* net : block->getNets()) {
        if (!net || net->isSpecial() || net->getSigType().isSupply() ||
            net->isDoNotTouch() || isClockNet(sta, network, net)) {
            continue;
        }
        odb::dbNet* cand_root = findCandidateRootNet(net);
        if (!cand_root || !seen_roots.insert(cand_root->getId()).second) {
            continue;
        }
        // Quick root driver slack screen before full BFS extraction.
        const sta::Pin* drvr_pin = nullptr;
        for (auto* it : cand_root->getITerms()) {
            if (it->getIoType() == odb::dbIoType::OUTPUT) {
                drvr_pin = network->dbToSta(it);
                break;
            }
        }
        if (!drvr_pin) {
            for (auto* bt : cand_root->getBTerms()) {
                if (bt->getIoType() == odb::dbIoType::INPUT) {
                    drvr_pin = network->dbToSta(bt);
                    break;
                }
            }
        }
        if (!drvr_pin) {
            continue;
        }
        const float dslk = pinSetupSlack(sta, drvr_pin);
        if (!std::isfinite(dslk) || dslk >= eff_cutoff) {
            continue;
        }

        auto extracted =
            extractTree(cand_root, sta, *analysis, constraints, opts);
        if (!extracted) {
            continue;
        }
        const bool meets_depth =
            extracted->max_depth >= opts.min_depth &&
            extracted->internal_repeaters.size() >= opts.min_internal_repeaters;
        const bool eligible_unbuf =
            extracted->internal_repeaters.size() <= 1u &&
            opts.include_unbuffered_medium_nets && !opts.dissolve_only &&
            extracted->leaves.size() >= 2u && extracted->leaves.size() <= 700u &&
            extracted->estimated_tree_delay >=
                std::max(opts.min_tree_delay, 0.72f * d_fo4);
        if (!meets_depth && !eligible_unbuf) {
            continue;
        }
        if (extracted->worst_leaf_slack >= eff_cutoff) {
            continue;
        }
        if (!opts.dissolve_only &&
            extracted->estimated_tree_delay < opts.min_tree_delay) {
            continue;
        }
        ++res.trees_extracted;
        // True WNS-band + high-depth ranking: critical trees within
        // 1.33 * d_fo4 of WNS come first, with high-depth / high-fanout trees
        // prioritized without looser non-WNS trees displacing #1 WNS paths.
        const float seed_wns_band = 1.33f * d_fo4;
        const bool in_wns_band =
            (init_wns < 0.0f) &&
            (extracted->worst_leaf_slack <= init_wns + seed_wns_band);
        const float wns_band_bonus =
            in_wns_band
                ? std::max(scale.clk_period, 35.0f * d_fo4)
                : 0.0f;
        const float monster_bonus =
            (extracted->max_depth >= 3u && extracted->leaves.size() <= 160u)
                ? (1.10f * d_fo4)
                : (extracted->max_depth >= 3u
                       ? (0.55f * d_fo4)
                       : (extracted->max_depth >= 2u ? (0.33f * d_fo4) : 0.25f * d_fo4));
        const float capped_delay =
            std::min(extracted->estimated_tree_delay, 6.67f * d_fo4);
        const float prio = extracted->worst_leaf_slack -
                           0.45f * capped_delay - monster_bonus - wns_band_bonus;
        seeds.push_back({extracted->root_net->getId(),
                         extracted->worst_leaf_slack,
                         extracted->estimated_tree_delay,
                         static_cast<unsigned>(extracted->internal_repeaters.size()),
                         extracted->max_depth, extracted->leaves.size(), prio});
    }

    std::sort(seeds.begin(), seeds.end(),
              [](const SeedTree& a, const SeedTree& b) {
                  return a.priority < b.priority;
              });

    static uint64_t s_uid = 0;
    const unsigned max_to_try =
        std::min<unsigned>(opts.max_trees, static_cast<unsigned>(seeds.size()));
    unsigned monster_diag_logged = 0u;
    const bool trace_misses = std::getenv("ECC_TREE_MISS_TRACE") != nullptr;
    unsigned consecutive_misses = 0u;
    unsigned giant_consecutive_misses = 0u;
    constexpr unsigned kGiantLeafThreshold = 64u;
    constexpr unsigned kGiantMissCap = 6u;

    for (unsigned si = 0;
         si < static_cast<unsigned>(seeds.size()) &&
         res.trees_attempted < max_to_try &&
         res.trees_committed < opts.max_commits;
         ++si) {
        if (opts.max_gr_rollbacks > 0u &&
            res.gr_rollbacks >= opts.max_gr_rollbacks) {
            spdlog::info("RepeaterTreeOpt GR-rollback cap {} reached after "
                         "{} tried / {} committed",
                         opts.max_gr_rollbacks, res.trees_attempted,
                         res.trees_committed);
            break;
        }
        if (opts.max_consecutive_misses > 0u &&
            consecutive_misses >= opts.max_consecutive_misses &&
            res.trees_attempted >= 8u) {
            spdlog::info("RepeaterTreeOpt stagnation cap {} reached after "
                         "{} tried / {} committed",
                         opts.max_consecutive_misses, res.trees_attempted,
                         res.trees_committed);
            break;
        }
        if (opts.time_budget_sec > 0.0) {
            const double elapsed_s =
                std::chrono::duration<double>(
                    std::chrono::steady_clock::now() - t_start)
                    .count();
            if (elapsed_s >= opts.time_budget_sec) {
                spdlog::info("RepeaterTreeOpt time budget {:.1f}s reached after "
                             "{} tried / {} committed",
                             opts.time_budget_sec, res.trees_attempted,
                             res.trees_committed);
                break;
            }
        }
        auto* root_net = odb::dbNet::getValidNet(block, seeds[si].root_net_id);
        if (!root_net) {
            continue;
        }
        auto tree_opt = extractTree(root_net, sta, *analysis, constraints, opts);
        if (!tree_opt) {
            continue;
        }
        const auto& tree = *tree_opt;
        const bool is_giant_tree = (tree.leaves.size() > kGiantLeafThreshold);
        if (is_giant_tree && giant_consecutive_misses >= kGiantMissCap) {
            continue;
        }
        if (tree.worst_leaf_slack >= eff_cutoff) {
            continue;
        }
        const bool tree_meets_depth =
            tree.max_depth >= opts.min_depth &&
            tree.internal_repeaters.size() >= opts.min_internal_repeaters;
        const bool tree_unbuf_ok =
            tree.internal_repeaters.size() <= 1u &&
            opts.include_unbuffered_medium_nets && !opts.dissolve_only &&
            tree.leaves.size() >= 2u && tree.leaves.size() <= 700u;
        if (!tree_meets_depth && !tree_unbuf_ok) {
            continue;
        }
        ++res.trees_attempted;

        const unsigned root_fo_cap =
            rep_fo_cap > tree.root_direct_bterm_loads
                ? (rep_fo_cap - tree.root_direct_bterm_loads)
                : 0u;
        if (root_fo_cap == 0u) {
            continue;
        }

        // Collect original nets and watched leaf pins for exact cone evaluation.
        std::vector<odb::dbNet*> orig_nets;
        std::vector<odb::dbNet*> root_fanin_nets;
        orig_nets.reserve(tree.internal_nets.size() + 8);
        orig_nets.push_back(tree.root_net);
        for (auto* inet : tree.internal_nets) {
            orig_nets.push_back(inet);
        }
        if (tree.root_inst) {
            for (auto* it : tree.root_inst->getITerms()) {
                if (auto* n = it->getNet(); n && !n->isSpecial() &&
                                            !n->getSigType().isSupply()) {
                    if (std::find(orig_nets.begin(), orig_nets.end(), n) ==
                        orig_nets.end()) {
                        orig_nets.push_back(n);
                    }
                    if (it->getIoType() == odb::dbIoType::INPUT &&
                        n != tree.root_net) {
                        root_fanin_nets.push_back(n);
                    }
                }
            }
        }

        std::vector<odb::dbITerm*> watched_iterms;
        watched_iterms.reserve(tree.leaves.size());
        for (const auto& l : tree.leaves) {
            watched_iterms.push_back(l.iterm);
        }
        std::vector<odb::dbBTerm*> watched_bterms;
        for (auto* bt : tree.root_net->getBTerms()) {
            if (bt->getIoType() == odb::dbIoType::OUTPUT ||
                bt->getIoType() == odb::dbIoType::INOUT) {
                watched_bterms.push_back(bt);
            }
        }

        // Build topology candidate portfolio BEFORE base_probe so empty
        // portfolios skip baseline probing and InPlacePolaritySwap sees clean
        // live required times. Allow full rebuild up to 260 leaves (covering
        // 100-256 leaf under-buffered decoder/multiplier trees) and rely on
        // surgical CriticalBranchBypass + InPlacePolaritySwap above 260 leaves.
        const bool allow_full_rebuild = (tree.leaves.size() <= 260u);
        const double t_bld0 = nowMs();
        if (t_extract_ms == 0.0) {
            t_extract_ms = t_bld0 - t_ext0;
        }
        std::vector<CandidateTopology> portfolio;
        if (opts.enable_critical_branch_bypass && !opts.dissolve_only) {
            auto bp_cands = buildCriticalBranchBypass(
                tree, rlib, sta, rep_fo_cap, wire_c_per_m, scale, abacus);
            for (auto& bc : bp_cands) {
                portfolio.push_back(std::move(bc));
            }
        }
        if (opts.enable_dissolve && allow_full_rebuild) {
            if (auto c = buildDissolveDirect(tree, rlib, root_fo_cap,
                                             rep_fo_cap, wire_c_per_m, scale,
                                             abacus)) {
                portfolio.push_back(std::move(*c));
            }
        }
        if (opts.enable_inplace_polarity_swap) {
            if (auto c = buildInPlacePolaritySwap(tree, rlib, sta, rep_fo_cap,
                                                  scale)) {
                portfolio.push_back(std::move(*c));
            }
        }
        if (opts.enable_parallel_single && tree.leaves.size() <= 64u) {
            if (auto c = buildParallelSingleStage(
                    tree, rlib, root_fo_cap, rep_fo_cap, eff_crit_leaf_band,
                    wire_c_per_m, scale, abacus)) {
                portfolio.push_back(std::move(*c));
            }
        }
        if (opts.enable_balanced_inv_tree && allow_full_rebuild) {
            if (auto c = buildBalancedTree(
                    tree, rlib, /*inv_trunk=*/true, root_fo_cap, rep_fo_cap,
                    eff_crit_leaf_band, wire_c_per_m, scale, abacus)) {
                portfolio.push_back(std::move(*c));
            }
        }
        if (opts.enable_balanced_buf_tree && allow_full_rebuild) {
            if (auto c = buildBalancedTree(
                    tree, rlib, /*inv_trunk=*/false, root_fo_cap, rep_fo_cap,
                    eff_crit_leaf_band, wire_c_per_m, scale, abacus)) {
                portfolio.push_back(std::move(*c));
            }
        }
        if (opts.enable_dual_polarity_vg) {
            if (auto c = buildDualPolarityVg(
                    tree, rlib, evaluator, root_fo_cap, rep_fo_cap,
                    wire_r_per_m, wire_c_per_m, scale,
                    common->allow_sequential_resize)) {
                portfolio.push_back(std::move(*c));
            }
        }
        if (opts.enable_hierarchical_super_sink_dp &&
            tree.leaves.size() <= 700u) {
            auto ss_cands = buildHierarchicalSuperSinkDp(
                tree, rlib, evaluator, root_fo_cap, rep_fo_cap, wire_r_per_m,
                wire_c_per_m, scale, common->allow_sequential_resize);
            for (auto& sc : ss_cands) {
                portfolio.push_back(std::move(sc));
            }
        }

        t_build_ms += nowMs() - t_bld0;
        if (portfolio.empty()) {
            continue;
        }
        const double t_ev0 = nowMs();

        const LocalConeMetrics gr_baseline =
            evaluator.measureCone(watched_iterms, watched_bterms, orig_nets);
        const FrozenConeBoundary frozen_bound =
            evaluator.snapshotConeBoundary(watched_iterms, watched_bterms,
                                           root_fanin_nets,
                                           /*ensure_requireds=*/false,
                                           tree.root_inst);
        LocalConeMetrics steiner_baseline = gr_baseline;
        LocalConeMetrics frozen_base =
            evaluator.measureFrozenCone(frozen_bound, orig_nets);
        bool have_exact_steiner_global = !evaluator.hasGrRoutes();
        bool requireds_dirty = false;
        if (evaluator.hasGrRoutes()) {
            LocalConeEvaluator::TrialScope base_probe(evaluator, orig_nets);
            base_probe.refreshLocal({}, /*update_requireds=*/false,
                                    /*run_find_all_arrivals=*/false,
                                    /*topology_changed=*/false);
            frozen_base = base_probe.measureFrozen(frozen_bound);
            steiner_baseline.cone_worst_slack = frozen_base.cone_worst_slack;
            steiner_baseline.cone_tns = frozen_base.cone_tns;
            steiner_baseline.local_slew_vios = frozen_base.local_slew_vios;
            steiner_baseline.local_cap_vios = frozen_base.local_cap_vios;
            steiner_baseline.local_fanout_vios = frozen_base.local_fanout_vios;
            steiner_baseline.worst_slew_ratio = frozen_base.worst_slew_ratio;
            steiner_baseline.worst_cap_ratio = frozen_base.worst_cap_ratio;
            steiner_baseline.worst_fanout_ratio =
                frozen_base.worst_fanout_ratio;
            base_probe.rollback(/*update_requireds=*/false,
                                /*run_find_all_arrivals=*/false,
                                /*topology_changed=*/false);
            requireds_dirty = true;
        }

        std::optional<WinningSnapshot> best_win;
        const char* diag_kind = "none";
        float diag_dcone = -1e9f;
        float diag_dwns = 0.0f;
        float diag_dtns = 0.0f;
        const char* diag_reason = "no_cand";

        double orig_rep_area = 0.0;
        for (auto* ir : tree.internal_repeaters) {
            if (ir && ir->getMaster()) {
                orig_rep_area += detail::area(ir->getMaster());
            }
        }
        const double orig_root_area =
            (tree.root_inst && tree.root_inst->getMaster())
                ? detail::area(tree.root_inst->getMaster())
                : 0.0;

        int eff_max_growth = opts.max_net_buffer_growth_per_tree;
        if (tree.max_depth <= 1u) {
            eff_max_growth = opts.max_net_buffer_growth_depth1;
        } else if (tree.max_depth == 2u) {
            eff_max_growth = opts.max_net_buffer_growth_depth2;
        }
        if (eff_max_growth > 0) {
            const unsigned target_fo =
                std::clamp<unsigned>(rep_fo_cap / 2u, 6u, 8u);
            const int ideal_reps = static_cast<int>(
                (tree.leaves.size() + target_fo - 1u) / target_fo);
            const int deficit_growth =
                std::max(0, ideal_reps -
                                static_cast<int>(tree.internal_repeaters.size())) +
                4;
            eff_max_growth =
                std::max(eff_max_growth, std::min(28, deficit_growth));
        }
        if (opts.max_total_net_buffer_growth >= 0) {
            const int rem_growth =
                std::max(0, opts.max_total_net_buffer_growth -
                                res.net_repeater_delta);
            eff_max_growth = std::min(eff_max_growth, rem_growth);
        }
        const bool tree_in_wns_band =
            (steiner_baseline.global_wns < 0.0f) &&
            (tree.worst_leaf_slack <=
             steiner_baseline.global_wns + 2.0f * d_fo4);

        std::unordered_map<odb::dbNet*, LocalConeMetrics> bypass_base_cache;
        for (const auto& cand : portfolio) {
            const bool is_inplace =
                (cand.kind == TopologyKind::InPlacePolaritySwap);
            const bool is_bypass =
                (cand.kind == TopologyKind::CriticalBranchBypass);
            const int net_buf_delta =
                is_inplace
                    ? 0
                    : (is_bypass
                           ? static_cast<int>(cand.plan.nodes.size())
                           : (static_cast<int>(cand.plan.nodes.size()) -
                              static_cast<int>(
                                  tree.internal_repeaters.size())));
            auto traceCandidate = [&](const char* why, float dc = 0, float dw = 0,
                                      float dt = 0) {
                if (trace_misses) {
                    spdlog::info("TREE_GATE trial={} kind={} delta_buf={} reason={} "
                                 "dc_ps={:.2f} dw_ps={:.2f} dt_ps={:.2f}",
                                 res.trees_attempted, topologyName(cand.kind), net_buf_delta,
                                 why, dc * 1e12, dw * 1e12, dt * 1e12);
                }
            };
            if (opts.dissolve_only && net_buf_delta > 0) {
                traceCandidate("dissolve_only");
                continue;
            }
            if (net_buf_delta > eff_max_growth) {
                traceCandidate("growth_cap");
                if (diag_dcone < -1e8f) {
                    diag_kind = topologyName(cand.kind);
                    diag_reason = "buf_growth_cap";
                }
                continue;
            }

            const uint64_t tag = ++s_uid;
            BufferInsertionOptions naming;
            naming.buffer_name_prefix = "rtopt_b" + std::to_string(tag);
            naming.net_name_prefix = "rtopt_n" + std::to_string(tag);

            std::vector<odb::dbNet*> cand_orig_nets;
            if (is_bypass) {
                std::unordered_set<odb::dbNet*> bseen;
                auto addBNet = [&](odb::dbNet* n) {
                    if (n && !n->isSpecial() && bseen.insert(n).second) {
                        cand_orig_nets.push_back(n);
                    }
                };
                addBNet(cand.bypass_tap_net);
                for (auto* fn : root_fanin_nets) {
                    addBNet(fn);
                }
                for (auto* lf : cand.bypass_leaves) {
                    if (lf) {
                        addBNet(lf->getNet());
                    }
                }
            }
            const std::vector<odb::dbNet*>& trial_nets =
                is_bypass ? cand_orig_nets : orig_nets;
            const bool cand_topo_changed =
                !is_inplace || !cand.inplace_retaps.empty();

            LocalConeEvaluator::TrialScope trial(evaluator, trial_nets);
            LocalConeMetrics cand_frozen_base = frozen_base;
            if (is_bypass && evaluator.hasGrRoutes()) {
                auto bbit = bypass_base_cache.find(cand.bypass_tap_net);
                if (bbit != bypass_base_cache.end()) {
                    cand_frozen_base = bbit->second;
                } else {
                    evaluator.refreshLocalNets(
                        trial_nets, /*topology_changed=*/false,
                        /*update_requireds=*/false,
                        /*run_find_all_arrivals=*/false);
                    cand_frozen_base = trial.measureFrozen(frozen_bound);
                    bypass_base_cache.emplace(cand.bypass_tap_net,
                                              cand_frozen_base);
                }
            }
            std::vector<odb::dbInst*> new_reps;
            bool ok = false;
            if (is_inplace) {
                ok = applyInPlacePolaritySwapInScope(
                    tree, cand.inplace_swaps, cand.inplace_retaps, nullptr,
                    trial, evaluator, naming, new_reps,
                    /*destroy_removed=*/false);
            } else if (is_bypass) {
                ok = applyCriticalBypassInScope(
                    tree, cand.bypass_tap_net, cand.bypass_leaves, cand.plan,
                    nullptr, trial, evaluator, naming, new_reps);
            } else {
                ok = applyCandidateInScope(tree, cand.plan, nullptr, {}, trial,
                                           evaluator, naming, new_reps,
                                           /*destroy_removed=*/false);
            }
            if (!ok) {
                traceCandidate("apply_fail");
                if (diag_dcone < -1e8f) {
                    diag_kind = topologyName(cand.kind);
                    diag_reason = "apply_fail";
                }
                trial.rollback(/*update_requireds=*/false,
                               /*run_find_all_arrivals=*/false,
                               cand_topo_changed);
                requireds_dirty = true;
                continue;
            }

            // Refresh #1: exact live Steiner loadCap & forward slew for
            // analytic sizing (skip backward findRequireds & full-chip arrivals!).
            trial.refreshLocal({}, /*update_requireds=*/false,
                               /*run_find_all_arrivals=*/false,
                               cand_topo_changed);

            // Fast 0.1ms NLDM analytic logical-effort co-sizing of repeaters + root.
            const bool sized_any = analyticSizeRepeaterTree(
                tree, new_reps, trial, evaluator, rlib,
                common->allow_sequential_resize);
            if (sized_any) {
                trial.refreshLocal({}, /*update_requireds=*/false,
                                   /*run_find_all_arrivals=*/false,
                                   /*topology_changed=*/false);
            }

            // Stage-1 fast O(cone) frozen-boundary filter (<0.3ms, zero
            // full-chip findRequireds()!): reject losing / DRV-violating
            // topologies immediately without touching 300k chip vertices!
            LocalConeMetrics fm = trial.measureFrozen(frozen_bound);
            float f_dcone =
                fm.cone_worst_slack - cand_frozen_base.cone_worst_slack;

            // Zero-findRequireds() frozen-cone 1-hop coordinate polish on
            // promising candidates (including near-miss deep topologies within
            // 0.6*d_fo4): walk backward from the worst-slack leaf up to
            // root_inst so we focus strictly on the bottleneck chain repeaters!
            if (f_dcone >= -0.25f * d_fo4 && !new_reps.empty()) {
                std::vector<odb::dbInst*> focus_reps;
                focus_reps.reserve(5);
                std::unordered_set<odb::dbInst*> rep_pool(new_reps.begin(),
                                                          new_reps.end());
                std::unordered_set<odb::dbInst*> added_focus;
                // Find the worst-slack leaf pin and walk up its live driver chain.
                odb::dbITerm* worst_lf_it = nullptr;
                float worst_lf_s = kInf;
                for (const auto& lf : tree.leaves) {
                    if (lf.iterm && std::isfinite(lf.slack) &&
                        lf.slack < worst_lf_s) {
                        worst_lf_s = lf.slack;
                        worst_lf_it = lf.iterm;
                    }
                }
                if (worst_lf_it && worst_lf_it->getNet()) {
                    odb::dbNet* cur_n = worst_lf_it->getNet();
                    for (unsigned hop = 0; hop < 12u && cur_n &&
                                           focus_reps.size() < 5u;
                         ++hop) {
                        odb::dbInst* drv = nullptr;
                        for (auto* it : cur_n->getITerms()) {
                            if (it->getIoType() == odb::dbIoType::OUTPUT) {
                                drv = it->getInst();
                                break;
                            }
                        }
                        if (!drv || !rep_pool.contains(drv) ||
                            !added_focus.insert(drv).second) {
                            break;
                        }
                        focus_reps.push_back(drv);
                        odb::dbITerm *ip = nullptr, *op = nullptr;
                        cur_n = getSingleRepeaterPins(drv, ip, op) ? ip->getNet()
                                                                   : nullptr;
                    }
                }
                if (tree.root_inst && added_focus.insert(tree.root_inst).second) {
                    focus_reps.push_back(tree.root_inst);
                }
                for (auto it = new_reps.rbegin();
                     it != new_reps.rend() && focus_reps.size() < 6u; ++it) {
                    if (*it && added_focus.insert(*it).second) {
                        focus_reps.push_back(*it);
                    }
                }
                LocalTuneOptions rt_polish;
                rt_polish.max_rounds = 1;
                rt_polish.max_insts = 4;
                rt_polish.max_candidates_per_inst = 3;
                rt_polish.allow_downsize = true;
                rt_polish.allow_sequential = common->allow_sequential_resize;
                rt_polish.check_hold = opts.check_hold;
                const double t_pol0 = nowMs();
                trial.polishFrozenCone(focus_reps, frozen_bound, rt_polish);
                t_polish_ms += nowMs() - t_pol0;
                fm = trial.measureFrozen(frozen_bound);
                f_dcone =
                    fm.cone_worst_slack - cand_frozen_base.cone_worst_slack;
            }
            const bool f_drv_ok =
                !opts.check_drv ||
                (fm.totalLocalDrv() <= cand_frozen_base.totalLocalDrv() &&
                 fm.worst_slew_ratio <=
                     std::max(cand_frozen_base.worst_slew_ratio + 0.03f, 0.96f) &&
                 fm.worst_cap_ratio <=
                     std::max(cand_frozen_base.worst_cap_ratio + 0.03f, 0.97f) &&
                 fm.worst_fanout_ratio <=
                     std::max(cand_frozen_base.worst_fanout_ratio, 1.0f));
            const float f_hold_floor =
                std::min(frozen_bound.ref_global_hold_wns, 0.0f) -
                1.5f * noise;
            const bool f_hold_ok =
                !opts.check_hold || (fm.global_hold_wns >= f_hold_floor);
            const bool use_gr_strict = evaluator.hasGrRoutes();
            const float eff_local_gain =
                use_gr_strict
                    ? std::max(eff_min_local_gain, eff_min_local_gain_gr)
                    : eff_min_local_gain;
            const float f_dctns = fm.cone_tns - cand_frozen_base.cone_tns;
            const bool pass_fast_cone =
                f_drv_ok && f_hold_ok &&
                (f_dcone >= 0.45f * eff_local_gain ||
                 (f_dcone >= -noise && f_dctns >= 6.0f * d_fo4) ||
                 (net_buf_delta <= -2 && f_dcone >= -1.5f * noise));
            if (!pass_fast_cone) {
                traceCandidate(!f_hold_ok ? "hold" : !f_drv_ok ? "drv" : "fast_cone", f_dcone, 0, f_dctns);
                if (f_dcone > diag_dcone) {
                    diag_dcone = f_dcone;
                    diag_dwns = 0.0f;
                    diag_dtns = fm.cone_tns - frozen_base.cone_tns;
                    diag_kind = topologyName(cand.kind);
                    diag_reason = !f_hold_ok ? "hold"
                                : !f_drv_ok  ? "drv"
                                             : "fast_cone";
                }
                trial.rollback(/*update_requireds=*/false,
                               /*run_find_all_arrivals=*/false,
                               cand_topo_changed);
                requireds_dirty = true;
                continue;
            }

            // Stage-2 exact global STA verification ONLY on fast-cone winners!
            double new_rep_area = 0.0;
            for (auto* nr : new_reps) {
                if (nr && nr->getMaster()) {
                    new_rep_area += detail::area(nr->getMaster());
                }
            }
            const double new_root_area =
                (tree.root_inst && tree.root_inst->getMaster())
                    ? detail::area(tree.root_inst->getMaster())
                    : orig_root_area;
            WinningSnapshot cand_snap;
            cand_snap.kind = cand.kind;
            if (is_inplace) {
                for (size_t i = 0; i < tree.internal_repeaters.size() &&
                                   i < new_reps.size();
                     ++i) {
                    cand_snap.inplace_swaps.emplace_back(
                        tree.internal_repeaters[i], new_reps[i]->getMaster());
                }
                cand_snap.inplace_retaps = cand.inplace_retaps;
            } else {
                cand_snap.plan = cand.plan;
                if (is_bypass) {
                    cand_snap.bypass_tap_net = cand.bypass_tap_net;
                    cand_snap.bypass_leaves = cand.bypass_leaves;
                }
                for (size_t i = 0;
                     i < new_reps.size() && i < cand_snap.plan.nodes.size();
                     ++i) {
                    cand_snap.plan.nodes[i].master = new_reps[i]->getMaster();
                    int lx = 0, ly = 0;
                    new_reps[i]->getLocation(lx, ly);
                    cand_snap.plan.nodes[i].location = {lx, ly};
                }
            }
            cand_snap.root_master =
                tree.root_inst ? tree.root_inst->getMaster() : nullptr;

            sta->updateTiming(false);
            sta->findRequireds();
            const LocalConeMetrics m =
                trial.measure(watched_iterms, watched_bterms);
            trial.rollback(/*update_requireds=*/false,
                           /*run_find_all_arrivals=*/false, cand_topo_changed);
            requireds_dirty = true;

            LocalConeMetrics cand_exact_base = steiner_baseline;
            if (is_bypass && evaluator.hasGrRoutes()) {
                LocalConeEvaluator::TrialScope bypass_base_probe(
                    evaluator, trial_nets);
                bypass_base_probe.refreshLocal({}, /*update_requireds=*/true,
                                               /*run_find_all_arrivals=*/true,
                                               /*topology_changed=*/false);
                cand_exact_base =
                    bypass_base_probe.measure(watched_iterms, watched_bterms);
                bypass_base_probe.rollback(/*update_requireds=*/false,
                                           /*run_find_all_arrivals=*/false,
                                           /*topology_changed=*/false);
            } else if (!have_exact_steiner_global) {
                LocalConeEvaluator::TrialScope exact_base_probe(evaluator,
                                                                orig_nets);
                exact_base_probe.refreshLocal({}, /*update_requireds=*/true,
                                              /*run_find_all_arrivals=*/true,
                                              /*topology_changed=*/false);
                steiner_baseline =
                    exact_base_probe.measure(watched_iterms, watched_bterms);
                exact_base_probe.rollback(/*update_requireds=*/false,
                                          /*run_find_all_arrivals=*/false,
                                          /*topology_changed=*/false);
                have_exact_steiner_global = true;
                cand_exact_base = steiner_baseline;
            }

            const float hold_floor =
                std::min(cand_exact_base.global_hold_wns, 0.0f) - 1.5f * noise;
            const bool hold_ok =
                !opts.check_hold || (m.global_hold_wns >= hold_floor);
            const bool drv_ok =
                !opts.check_drv ||
                (m.totalLocalDrv() <= cand_exact_base.totalLocalDrv() &&
                 m.worst_slew_ratio <=
                     std::max(cand_exact_base.worst_slew_ratio + 0.03f, 0.96f) &&
                 m.worst_cap_ratio <=
                     std::max(cand_exact_base.worst_cap_ratio + 0.03f, 0.97f) &&
                 m.worst_fanout_ratio <=
                     std::max(cand_exact_base.worst_fanout_ratio, 1.0f));
            const bool global_safe =
                m.global_wns >= cand_exact_base.global_wns - 2.0f * noise;

            const float d_cone_wns =
                m.cone_worst_slack - cand_exact_base.cone_worst_slack;
            const float d_cone_tns = m.cone_tns - cand_exact_base.cone_tns;
            const float d_glob_wns = m.global_wns - cand_exact_base.global_wns;
            const float d_glob_tns = m.global_tns - cand_exact_base.global_tns;

            (void)tree_in_wns_band;
            const bool local_improved = passesRepeaterGainGate(
                is_inplace, tree.max_depth, net_buf_delta, use_gr_strict,
                /*enforce_growth_cap=*/true, cand_exact_base.global_tns,
                d_glob_wns, d_glob_tns, d_cone_wns, d_cone_tns, eff_local_gain,
                eff_min_gr_gain);
            const bool growth_roi_ok = local_improved || (net_buf_delta <= 0);

            if (d_cone_wns > diag_dcone) {
                diag_dcone = d_cone_wns;
                diag_dwns = d_glob_wns;
                diag_dtns = d_glob_tns;
                diag_kind = topologyName(cand.kind);
                if (!hold_ok) {
                    diag_reason = "hold";
                } else if (!drv_ok) {
                    diag_reason = "drv";
                } else if (!global_safe) {
                    diag_reason = "glob_wns";
                } else if (!growth_roi_ok) {
                    diag_reason = "growth_roi";
                } else if (!local_improved) {
                    diag_reason = "no_gain";
                } else {
                    diag_reason = "ok";
                }
            }

            traceCandidate(!hold_ok ? "hold" : !drv_ok ? "drv" : !global_safe
                               ? "global_wns" : !growth_roi_ok ? "growth_roi"
                               : !local_improved ? "no_gain" : "passed",
                           d_cone_wns, d_glob_wns, d_glob_tns);
            if (hold_ok && drv_ok && global_safe && local_improved) {
                const double net_area_delta =
                    (is_bypass ? new_rep_area
                               : (new_rep_area - orig_rep_area)) +
                    (new_root_area - orig_root_area);
                const double norm_area_cost =
                    std::max(0.0, net_area_delta) /
                    std::max(1.0, scale.a_typ_dbu2);
                const double inv_fo4 = 1.0 / double(d_fo4);
                const double score =
                    double(d_glob_wns) * inv_fo4 * 490.0 +
                    double(d_cone_wns) * inv_fo4 * 280.0 +
                    double(d_glob_tns) * inv_fo4 * 70.0 +
                    double(d_cone_tns) * inv_fo4 * 17.5 -
                    4.0 * norm_area_cost;
                if (!best_win || score > best_win->score) {
                    cand_snap.metrics = m;
                    cand_snap.score = score;
                    best_win = std::move(cand_snap);
                }
            }
        }

        t_eval_ms += nowMs() - t_ev0;
        if (!best_win) {
            if (requireds_dirty) {
                sta->updateTiming(false);
                sta->findRequireds();
            }
            if (is_giant_tree) {
                ++giant_consecutive_misses;
            } else {
                ++consecutive_misses;
            }
            if (trace_misses) {
                spdlog::info("TREE_MISS trial={} streak={} giant={} root={} depth={} "
                             "leaves={} plans={} best={} reason={} dc_ps={:.2f} "
                             "dw_ps={:.2f} dt_ps={:.2f} base_tns_ps={:.2f}", res.trees_attempted,
                             consecutive_misses, is_giant_tree, tree.root_net->getName(),
                             tree.max_depth, tree.leaves.size(), portfolio.size(), diag_kind,
                             diag_reason, diag_dcone * 1e12, diag_dwns * 1e12,
                             diag_dtns * 1e12, steiner_baseline.global_tns * 1e12);
            }
            if (tree.max_depth >= 3u && monster_diag_logged < 6u) {
                ++monster_diag_logged;
                spdlog::info(
                    "RepeaterTreeOpt diag-skip root={} depth={} leaves={} "
                    "reps={} slk={:.3f}ns delay={:.1f}ps best=[{} "
                    "dCone={:+.1f}ps dWNS={:+.1f}ps dTNS={:+.1f}ps rej={}]",
                    tree.root_net->getName(), tree.max_depth,
                    tree.leaves.size(), tree.internal_repeaters.size(),
                    tree.worst_leaf_slack * 1e9f,
                    tree.estimated_tree_delay * 1e12f, diag_kind,
                    diag_dcone > -1e8f ? diag_dcone * 1e12f : 0.0f,
                    diag_dwns * 1e12f, diag_dtns * 1e12f, diag_reason);
            }
            continue;
        }

        // 2. Verification & Commit of the Single Winner!
        const bool has_auth_gr = static_cast<bool>(authoritative_gr_refresh);
        const bool was_inplace =
            (best_win->kind == TopologyKind::InPlacePolaritySwap);
        const bool was_bypass =
            (best_win->kind == TopologyKind::CriticalBranchBypass);
        const int win_net_buf_delta =
            was_inplace
                ? 0
                : (was_bypass
                       ? static_cast<int>(best_win->plan.nodes.size())
                       : (static_cast<int>(best_win->plan.nodes.size()) -
                          static_cast<int>(tree.internal_repeaters.size())));

        auto recordCommittedWin = [&](const std::vector<odb::dbNet*>& dirty,
                                      const LocalConeMetrics& base_m,
                                      const LocalConeMetrics& post_m) {
            if (is_giant_tree) {
                giant_consecutive_misses = 0u;
            } else {
                consecutive_misses = 0u;
            }
            ++res.trees_committed;
            const unsigned n_ins =
                was_inplace ? static_cast<unsigned>(tree.internal_repeaters.size())
                            : static_cast<unsigned>(best_win->plan.nodes.size());
            const unsigned n_rem =
                was_bypass ? 0u
                           : static_cast<unsigned>(tree.internal_repeaters.size());
            if (!was_inplace) {
                res.inserted_repeaters += n_ins;
                res.removed_repeaters += n_rem;
                res.net_repeater_delta +=
                    static_cast<int>(n_ins) - static_cast<int>(n_rem);
            }
            switch (best_win->kind) {
            case TopologyKind::DissolveDirect:
                ++res.dissolved_wins;
                break;
            case TopologyKind::InPlacePolaritySwap:
                ++res.inplace_polarity_wins;
                break;
            case TopologyKind::ParallelSingleStage:
                ++res.parallel_single_wins;
                break;
            case TopologyKind::BalancedInvTree:
                ++res.balanced_inv_wins;
                break;
            case TopologyKind::BalancedBufTree:
                ++res.balanced_buf_wins;
                break;
            case TopologyKind::DualPolarityVgDp:
                ++res.dual_pol_vg_wins;
                break;
            case TopologyKind::HierarchicalSuperSinkDp:
                ++res.super_sink_dp_wins;
                break;
            case TopologyKind::CriticalBranchBypass:
                ++res.critical_bypass_wins;
                break;
            }
            if (on_commit_dirty_nets) {
                on_commit_dirty_nets(dirty);
            }
            const float d_c = post_m.cone_worst_slack - base_m.cone_worst_slack;
            spdlog::info(
                "RepeaterTreeOpt commit [{}] root={} depth={} leaves={} "
                "reps={}->{} coneWNS={:+.1f}ps globWNS={:.4f}->{:.4f}ns "
                "globTNS={:.2f}->{:.2f}ns",
                topologyName(best_win->kind), tree.root_net->getName(),
                tree.max_depth, tree.leaves.size(),
                was_bypass ? static_cast<unsigned>(tree.internal_repeaters.size())
                           : n_rem,
                was_bypass ? static_cast<unsigned>(tree.internal_repeaters.size() +
                                                   n_ins)
                           : n_ins,
                d_c * 1e12f, base_m.global_wns * 1e9f,
                post_m.global_wns * 1e9f, base_m.global_tns * 1e9f,
                post_m.global_tns * 1e9f);
        };

        if (!has_auth_gr) {
            // Pre-full-GR mode: evaluate and commit inside ONE single RAII
            // TrialScope with GR observers paused, comparing apples-to-apples
            // against steiner_baseline (zero unpaused gr_tx rollback, zero
            // Steiner-vs-GR global DRV mismatch!).
            const uint64_t tag = ++s_uid;
            BufferInsertionOptions naming;
            naming.buffer_name_prefix = "rtopt_b" + std::to_string(tag);
            naming.net_name_prefix = "rtopt_n" + std::to_string(tag);

            LocalConeEvaluator::TrialScope commit_trial(
                evaluator, orig_nets, /*pause_gr_observers=*/true);
            std::vector<odb::dbInst*> new_reps;
            bool applied_ok = false;
            if (was_inplace) {
                applied_ok = applyInPlacePolaritySwapInScope(
                    tree, best_win->inplace_swaps, best_win->inplace_retaps,
                    best_win->root_master, commit_trial, evaluator, naming,
                    new_reps, /*destroy_removed=*/false);
            } else if (was_bypass) {
                applied_ok = applyCriticalBypassInScope(
                    tree, best_win->bypass_tap_net, best_win->bypass_leaves,
                    best_win->plan, best_win->root_master, commit_trial,
                    evaluator, naming, new_reps);
            } else {
                applied_ok = applyCandidateInScope(
                    tree, best_win->plan, best_win->root_master,
                    best_win->extra_resizes, commit_trial, evaluator, naming,
                    new_reps, /*destroy_removed=*/false);
            }
            if (!applied_ok) {
                commit_trial.rollback(/*update_requireds=*/true);
                continue;
            }
            commit_trial.refreshLocal({}, /*update_requireds=*/true);
            const LocalConeMetrics post_m =
                commit_trial.measure(watched_iterms, watched_bterms);
            const float hold_floor =
                std::min(steiner_baseline.global_hold_wns, 0.0f) - 1.5f * noise;
            const bool post_hold_ok =
                !opts.check_hold || (post_m.global_hold_wns >= hold_floor);
            const bool post_drv_ok =
                !opts.check_drv ||
                (post_m.totalLocalDrv() <= steiner_baseline.totalLocalDrv() &&
                 post_m.worst_slew_ratio <=
                     std::max(steiner_baseline.worst_slew_ratio + 0.03f,
                              0.96f) &&
                 post_m.worst_cap_ratio <=
                     std::max(steiner_baseline.worst_cap_ratio + 0.03f,
                              0.97f) &&
                 post_m.worst_fanout_ratio <=
                     std::max(steiner_baseline.worst_fanout_ratio, 1.0f));
            const float d_wns =
                post_m.global_wns - steiner_baseline.global_wns;
            const float d_tns =
                post_m.global_tns - steiner_baseline.global_tns;
            const float d_cone =
                post_m.cone_worst_slack - steiner_baseline.cone_worst_slack;
            const float d_ctns =
                post_m.cone_tns - steiner_baseline.cone_tns;
            const bool post_gain_ok = passesRepeaterGainGate(
                was_inplace, tree.max_depth, win_net_buf_delta,
                evaluator.hasGrRoutes(), /*enforce_growth_cap=*/false,
                steiner_baseline.global_tns, d_wns, d_tns, d_cone, d_ctns,
                eff_min_local_gain, eff_min_gr_gain);
            if (post_hold_ok && post_drv_ok && post_gain_ok) {
                // Only destroy removed dbInst/dbNet objects AFTER acceptance
                // inside a child EcoTransaction merged into commit_trial so a
                // rejected trial NEVER triggers OpenDB undo_deleteObject()!
                if (!was_bypass) {
                    EcoTransaction del_tx(block);
                    if (was_inplace) {
                        std::unordered_set<odb::dbInst*> live_set(
                            new_reps.begin(), new_reps.end());
                        for (auto* rep : tree.internal_repeaters) {
                            if (rep && !live_set.contains(rep)) {
                                sta->deleteInstance(network->dbToSta(rep));
                            }
                        }
                    } else {
                        finalizeDestroyedTreeObjects(tree, evaluator);
                    }
                    del_tx.commit();
                }
                auto dirty_nets = commit_trial.commit();
                recordCommittedWin(dirty_nets, steiner_baseline, post_m);
            } else {
                commit_trial.rollback(/*update_requireds=*/true);
            }
            continue;
        }

        // Live-GR mode (authoritative_gr_refresh supplied): apply with GR
        // observers active, run authoritative incremental GR, and verify.
        std::vector<std::string> orig_net_names;
        orig_net_names.reserve(orig_nets.size());
        std::unordered_set<std::string> orig_net_name_set;
        for (auto* n : orig_nets) {
            if (n) {
                std::string nm = n->getName();
                if (orig_net_name_set.insert(nm).second) {
                    orig_net_names.push_back(std::move(nm));
                }
            }
        }
        const unsigned pre_slew_vios = sta->maxSlewViolationCount();
        const unsigned pre_cap_vios = sta->maxCapacitanceViolationCount();
        const unsigned pre_fo_vios =
            sta->fanoutViolationCount(sta::MinMax::max(), sta->modes());

        EcoTransaction gr_tx(block);
        bool gr_abacus_tx = false;
        if (abacus && abacus->active()) {
            abacus->beginTx();
            gr_abacus_tx = true;
        }

        std::vector<odb::dbNet*> dirty_nets;
        std::vector<odb::dbInst*> committed_live_reps;
        bool applied_ok = false;
        {
            const uint64_t tag = ++s_uid;
            BufferInsertionOptions naming;
            naming.buffer_name_prefix = "rtopt_b" + std::to_string(tag);
            naming.net_name_prefix = "rtopt_n" + std::to_string(tag);

            LocalConeEvaluator::TrialScope commit_trial(
                evaluator, orig_nets, /*pause_gr_observers=*/false);
            if (was_inplace) {
                applied_ok = applyInPlacePolaritySwapInScope(
                    tree, best_win->inplace_swaps, best_win->inplace_retaps,
                    best_win->root_master, commit_trial, evaluator, naming,
                    committed_live_reps, /*destroy_removed=*/false);
            } else if (was_bypass) {
                applied_ok = applyCriticalBypassInScope(
                    tree, best_win->bypass_tap_net, best_win->bypass_leaves,
                    best_win->plan, best_win->root_master, commit_trial,
                    evaluator, naming, committed_live_reps);
            } else {
                applied_ok = applyCandidateInScope(
                    tree, best_win->plan, best_win->root_master,
                    best_win->extra_resizes, commit_trial, evaluator, naming,
                    committed_live_reps, /*destroy_removed=*/false);
            }
            if (applied_ok) {
                dirty_nets = commit_trial.commit();
            } else {
                commit_trial.rollback();
            }
        }

        if (!applied_ok) {
            gr_tx.rollback();
            if (gr_abacus_tx) {
                abacus->rollbackTx();
            }
            if (requireds_dirty) {
                sta->findRequireds();
            }
            continue;
        }

        // Suspend BEFORE GR refresh so dbGuide updates never enter gr_tx (or merge
        // into an enclosing pass1/pass2 parent transaction).
        gr_tx.suspend();
        authoritative_gr_refresh();

        const LocalConeMetrics post_gr =
            evaluator.measureCone(watched_iterms, watched_bterms, dirty_nets);
        const unsigned post_slew_vios = sta->maxSlewViolationCount();
        const unsigned post_cap_vios = sta->maxCapacitanceViolationCount();
        const unsigned post_fo_vios =
            sta->fanoutViolationCount(sta::MinMax::max(), sta->modes());

        const float gr_hold_floor =
            std::min(gr_baseline.global_hold_wns, 0.0f) - 1.5f * noise;
        const bool gr_hold_ok =
            !opts.check_hold || (post_gr.global_hold_wns >= gr_hold_floor);
        const bool gr_drv_ok =
            !opts.check_drv ||
            (post_slew_vios <= pre_slew_vios &&
             post_cap_vios <= pre_cap_vios && post_fo_vios <= pre_fo_vios);
        const float d_gr_wns = post_gr.global_wns - gr_baseline.global_wns;
        const float d_gr_tns = post_gr.global_tns - gr_baseline.global_tns;
        const float d_gr_cone_wns =
            post_gr.cone_worst_slack - gr_baseline.cone_worst_slack;

        const bool gr_gain_ok = passesRepeaterGainGate(
            was_inplace, tree.max_depth, win_net_buf_delta,
            /*strict_gr=*/evaluator.hasGrRoutes(), /*enforce_growth_cap=*/false,
            gr_baseline.global_tns, d_gr_wns, d_gr_tns, d_gr_cone_wns,
            /*dct=*/-kInf, eff_min_local_gain, eff_min_gr_gain);

        if (gr_hold_ok && gr_drv_ok && gr_gain_ok) {
            if (!was_bypass) {
                EcoTransaction del_tx(block);
                if (was_inplace) {
                    std::unordered_set<odb::dbInst*> live_set(
                        committed_live_reps.begin(), committed_live_reps.end());
                    for (auto* rep : tree.internal_repeaters) {
                        if (rep && !live_set.contains(rep)) {
                            sta->deleteInstance(network->dbToSta(rep));
                        }
                    }
                } else {
                    finalizeDestroyedTreeObjects(tree, evaluator);
                }
                del_tx.commit();
            }
            gr_tx.commit();
            if (gr_abacus_tx) {
                abacus->commitTx();
            }
            recordCommittedWin(dirty_nets, gr_baseline, post_gr);
        } else {
            for (auto* dn : dirty_nets) {
                if (dn && !orig_net_name_set.contains(dn->getName())) {
                    evaluator.deleteNetParasitics(dn);
                    if (estimator && network) {
                        if (auto* sn = network->dbToSta(dn)) {
                            estimator->eraseParasitics(sn);
                        }
                    }
                }
            }
            gr_tx.rollback();
            if (gr_abacus_tx) {
                abacus->rollbackTx();
            }
            std::vector<odb::dbNet*> restored_nets;
            restored_nets.reserve(orig_net_names.size());
            for (const auto& nm : orig_net_names) {
                if (auto* rn = block->findNet(nm.c_str())) {
                    restored_nets.push_back(rn);
                }
            }
            evaluator.markNetsDirtyForGr(restored_nets,
                                         /*created_insts=*/false);
            authoritative_gr_refresh();
            ++res.gr_rollbacks;
            if (tree.max_depth >= 3u && monster_diag_logged < 6u) {
                ++monster_diag_logged;
                spdlog::info(
                    "RepeaterTreeOpt diag-grrb [{}] root={} depth={} leaves={} "
                    "reps={}->{} dWNS={:+.1f}ps dTNS={:+.1f}ps dCone={:+.1f}ps "
                    "drv={}->{} hold={:.4f}ns",
                    topologyName(best_win->kind), tree.root_net->getName(),
                    tree.max_depth, tree.leaves.size(),
                    tree.internal_repeaters.size(),
                    was_inplace ? tree.internal_repeaters.size()
                                : best_win->plan.nodes.size(),
                    d_gr_wns * 1e12f, d_gr_tns * 1e12f, d_gr_cone_wns * 1e12f,
                    pre_slew_vios + pre_cap_vios + pre_fo_vios,
                    post_slew_vios + post_cap_vios + post_fo_vios,
                    post_gr.global_hold_wns * 1e9f);
            }
        }
    }

    res.elapsed_ms = std::chrono::duration<double, std::milli>(
                         std::chrono::steady_clock::now() - t_start)
                         .count();
    spdlog::info(
        "RepeaterTreeOpt summary: extracted={} tried={} committed={} "
        "gr_rb={} wins=[dissolve={} ip_pol={} par1={} inv2={} buf2={} vg2p={} "
        "ss_dp={} bypass={}] reps=-{}/+{} (net={:+d}) elapsed={:.2f}s "
        "(ext={:.2f}s bld={:.2f}s ev={:.2f}s pol={:.2f}s)",
        res.trees_extracted, res.trees_attempted, res.trees_committed,
        res.gr_rollbacks, res.dissolved_wins, res.inplace_polarity_wins,
        res.parallel_single_wins, res.balanced_inv_wins, res.balanced_buf_wins,
        res.dual_pol_vg_wins, res.super_sink_dp_wins, res.critical_bypass_wins,
        res.removed_repeaters, res.inserted_repeaters, res.net_repeater_delta,
        res.elapsed_ms / 1000.0, t_extract_ms / 1000.0, t_build_ms / 1000.0,
        t_eval_ms / 1000.0, t_polish_ms / 1000.0);
    return res;
}

} // namespace ecc
