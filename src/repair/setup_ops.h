// SPDX-FileCopyrightText: 2026 ICT, CAS
// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "actions/incremental_abacus.h"
#include "actions/netlist.h"
#include "algorithms/cell_candidates.h"
#include "design_analysis.h"

#include <array>
#include <cstdint>
#include <functional>
#include <optional>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace rsz {
class Resizer;
} // namespace rsz

namespace ecc::setup_ops {

// Cached truth-table-exact input pin symmetries for combinational LibertyCells.
// Supports both single-pin swaps (p_a <-> p_b) and 2-pin symmetric group swaps
// ((p_a0, p_a1) <-> (p_b0, p_b1), e.g. AOI22 / OAI22 / AOI221 / AOI222).
class PinSymmetryCache {
  public:
    struct PinSwapSpec {
        // 1 pair for single-pin swap; 2 pairs for symmetric 2-pin group swap.
        uint8_t count = 1;
        std::array<std::pair<const sta::LibertyPort*, const sta::LibertyPort*>, 2>
            pairs{};
    };

    const std::vector<PinSwapSpec>& symmetries(const sta::LibertyCell* cell);

  private:
    std::unordered_map<const sta::LibertyCell*, std::vector<PinSwapSpec>> cache_;
};

struct PinSwapPlan {
    odb::dbInst* inst = nullptr;
    uint8_t count = 1;
    std::array<std::pair<odb::dbITerm*, odb::dbITerm*>, 2> pin_pairs{};
};

struct PinSwapMove {
    PinSwapPlan plan;
    std::string action_key;
    double active_slack_gain = 0.0;
    std::vector<std::pair<odb::dbNet*, float>> upstream_cap_deltas;
};

bool applyPinSwap(sta::dbSta* sta, const PinSwapPlan& plan);

std::vector<PinSwapMove> probePinSwapMoves(
    detail::DesignAnalysis& analysis, PinSymmetryCache& sym_cache,
    sta::dbSta* sta, const detail::NetState& state,
    const std::unordered_map<odb::dbNet*, const detail::NetState*>& net_to_state,
    const std::unordered_map<odb::dbInst*, const detail::NetState*>& driven_by_inst);

// Endpoint capture flip-flop swap optimizing library setup/recovery check time
// + D-pin capacitance while protecting Q-pin output launch slack.
struct EndpointFFMove {
    odb::dbInst* inst = nullptr;
    odb::dbMaster* master = nullptr;
    odb::dbNet* data_net = nullptr;
    sta::Vertex* ep_vertex = nullptr;
    float orig_slack = 0.0f;
    double active_slack_gain = 0.0;
    double added_area = 0.0;
    double added_leakage = 0.0;
    bool zero_displacement = false;
    bool is_vt = false;
    std::string action_key;
    std::vector<std::pair<odb::dbNet*, float>> upstream_cap_deltas;
};

std::vector<EndpointFFMove> probeEndpointFFMoves(
    detail::DesignAnalysis& analysis, detail::CellCandidates& cells,
    sta::dbSta* sta,
    const std::vector<std::pair<sta::Vertex*, float>>& active_endpoints,
    const std::unordered_map<odb::dbNet*, const detail::NetState*>& net_to_state,
    const RepairCommonOptions& common, float effective_target,
    float wns_guard_floor, bool zero_displacement_only, bool vt_only = false);

// Atomic 2-stage coupled (prev_inst, cur_inst) resize breaking X0P5 -> X0P5
// chicken-and-egg lockups on deep arithmetic chains.
struct CompoundPairPlan {
    odb::dbInst* prev_inst = nullptr;
    odb::dbMaster* prev_master = nullptr;
    odb::dbInst* cur_inst = nullptr;
    odb::dbMaster* cur_master = nullptr;
};

struct CompoundPairMove {
    CompoundPairPlan plan;
    std::string action_key;
    double active_slack_gain = 0.0;
    double added_area = 0.0;
    double added_leakage = 0.0;
    bool zero_displacement = false;
    std::vector<std::pair<odb::dbNet*, float>> upstream_cap_deltas;
};

bool applyCompoundPair(const CompoundPairPlan& plan);

std::vector<CompoundPairMove> probeCompoundPairMoves(
    detail::DesignAnalysis& analysis, detail::CellCandidates& cells,
    sta::dbSta* sta, const detail::NetState& state,
    const std::unordered_map<odb::dbNet*, const detail::NetState*>& net_to_state,
    const std::unordered_map<odb::dbInst*, const detail::NetState*>& driven_by_inst,
    const RepairCommonOptions& common, bool zero_displacement_only,
    bool require_load_check);

// Redundant single-buffer bypass/removal (Unbuffer) & multi-stage daisy-chain
// buffer tree collapse + critical-fast-track re-synthesis (SuperNetTreeRebuffer).
struct UnbufferPlan {
    odb::dbInst* buffer_inst = nullptr;
    odb::dbNet* survivor_net = nullptr;
    odb::dbNet* removed_net = nullptr;
    std::optional<CellReplacement> upstream_driver_replacement;
};

struct UnbufferMove {
    UnbufferPlan plan;
    std::string action_key;
    double active_slack_gain = 0.0;
    double real_after_min_slack = 0.0;
    double added_area = 0.0;
    double added_leakage = 0.0;
    std::vector<odb::dbInst*> touched_insts;
    std::vector<odb::dbNet*> touched_nets;
    std::vector<std::pair<odb::dbNet*, float>> upstream_cap_deltas;
};

bool applyUnbuffer(sta::dbSta* sta, const UnbufferPlan& plan);

std::vector<UnbufferMove> probeUnbufferMoves(
    detail::DesignAnalysis& analysis, detail::CellCandidates& cells,
    sta::dbSta* sta, const detail::NetState& buf_out_state,
    const std::unordered_map<odb::dbNet*, const detail::NetState*>& net_to_state,
    const std::function<float(odb::dbObject*, float)>& active_load_slack,
    const RepairCommonOptions& common, float wns_guard_floor,
    bool post_gr_focus = false);

struct TreeRebufferPlan {
    odb::dbNet* root_net = nullptr;
    std::vector<odb::dbInst*> removed_buffers;
    std::vector<odb::dbNet*> removed_nets;
    std::vector<odb::dbITerm*> reconnected_leaf_iterms;
    BufferTreePlan new_tree;
};

struct TreeRebufferMove {
    TreeRebufferPlan plan;
    std::string action_key;
    double active_slack_gain = 0.0;
    double real_after_min_slack = 0.0;
    double added_area = 0.0;
    double added_leakage = 0.0;
    int net_buffer_delta = 0;
    unsigned new_buffer_count = 0;
    std::vector<odb::dbInst*> locked_insts;
    std::vector<odb::dbNet*> locked_nets;
    std::vector<std::pair<odb::dbNet*, float>> upstream_cap_deltas;
};

BufferTreeEdits applyTreeRebuffer(
    sta::dbSta* sta, const TreeRebufferPlan& plan,
    const BufferInsertionOptions& naming,
    std::vector<odb::dbInst*>* out_extra_removed = nullptr);

std::vector<TreeRebufferMove> probeTreeRebufferMoves(
    detail::DesignAnalysis& analysis, detail::CellCandidates& cells,
    sta::dbSta* sta, const detail::NetState& root_state,
    const std::unordered_map<odb::dbNet*, const detail::NetState*>& net_to_state,
    const std::unordered_map<odb::dbInst*, const detail::NetState*>& driven_by_inst,
    const std::function<float(odb::dbObject*, float)>& active_load_slack,
    const RepairCommonOptions& common, float wns_guard_floor,
    bool star_flatten_only = false,
    bool zero_displacement_only = false,
    bool post_gr_focus = false);

// Distributed 2-stage tapered inverter-pair repeaters (INV_1 at 1/3 -> INV_2 at 2/3)
// represented directly as a 2-node postorder BufferTreePlan!
struct InverterPairMove {
    BufferTreePlan plan;
    std::string action_key;
    double active_slack_gain = 0.0;
    double real_after_min_slack = 0.0;
    double added_area = 0.0;
    double added_leakage = 0.0;
};

std::vector<InverterPairMove> probeInverterPairMoves(
    detail::DesignAnalysis& analysis, sta::dbSta* sta,
    const detail::NetState& state,
    const std::unordered_map<odb::dbInst*, const detail::NetState*>& driven_by_inst,
    const std::function<float(odb::dbObject*, float)>& active_load_slack,
    const RepairCommonOptions& common, float wns_guard_floor);

// Zero-extra-stage SplitLoad: isolates the slack-easiest non-critical loads of
// a high-fanout driver behind 1 LVT buffer while leaving the critical loads
// directly driven with zero added stage delay.
struct SplitLoadMove {
    BufferTreePlan plan;
    std::string action_key;
    double active_slack_gain = 0.0;
    double real_after_min_slack = 0.0;
    double added_area = 0.0;
    double added_leakage = 0.0;
};

std::vector<SplitLoadMove> probeSplitLoadMoves(
    detail::DesignAnalysis& analysis, sta::dbSta* sta,
    const detail::NetState& state,
    const std::function<float(odb::dbObject*, float)>& active_load_slack,
    const RepairCommonOptions& common, float wns_guard_floor,
    const IncrementalAbacus* abacus = nullptr);

// Exact-Arc Bottom-Up Van Ginneken DP Rebuffering (unifying multi-buffer tree
// insertion & OpenROAD Rebuffer::rebufferPin on both unbuffered critical nets
// and multi-branch fanout trees):
//   - Exact per-load (rise, fall) required-arrival slack relative to driver
//   - Exact BufferedNet wire/via Elmore RC + long-wire stepping
//   - Branch-isolation & series-repeater Pareto DP over LVT buffer ladder
//   - Exact arc_delay_calc_->gateDelay() on actual critical TimingArc at root
//   - Area-aware slack-relaxation selection -> native BufferTreePlan
struct VgRebufferMove {
    BufferTreePlan plan;
    std::string action_key;
    double active_slack_gain = 0.0;
    double real_after_min_slack = 0.0;
    double added_area = 0.0;
    double added_leakage = 0.0;
    unsigned buffer_count = 0;
    bool has_driver_resize = false;
    std::vector<std::pair<odb::dbNet*, float>> upstream_cap_deltas;
};

std::vector<VgRebufferMove> probeVgRebufferMoves(
    detail::DesignAnalysis& analysis, detail::CellCandidates& cells, sta::dbSta* sta,
    rsz::Resizer* resizer, const detail::NetState& state,
    const std::unordered_map<odb::dbNet*, const detail::NetState*>& net_to_state,
    const std::unordered_map<odb::dbInst*, const detail::NetState*>& driven_by_inst,
    const std::function<float(odb::dbObject*, float)>& active_load_slack,
    const RepairCommonOptions& common, float wns_guard_floor,
    unsigned max_buffers_per_net = 8u, const IncrementalAbacus* abacus = nullptr,
    bool keep_single_buffer = false);

// Combinational gate cloning (CloneGate) for max-drive-locked critical fanout
// trees where series buffering adds unacceptable intrinsic buffer delay.
struct CloneGatePlan {
    odb::dbInst* orig_inst = nullptr;
    odb::dbNet* orig_net = nullptr;
    odb::dbMaster* orig_master = nullptr; // optional resize of orig_inst
    odb::dbMaster* clone_master = nullptr;
    BufferLocation clone_loc;
    std::vector<odb::dbITerm*> moved_loads;
};

struct CloneGateMove {
    CloneGatePlan plan;
    std::string action_key;
    double active_slack_gain = 0.0;
    double real_after_min_slack = 0.0;
    double added_area = 0.0;
    double added_leakage = 0.0;
    std::vector<std::pair<odb::dbNet*, float>> upstream_cap_deltas;
};

odb::dbInst* applyCloneGate(sta::dbSta* sta, const CloneGatePlan& plan,
                            const std::string& clone_name,
                            const std::string& net_name);

std::vector<CloneGateMove> probeCloneGateMoves(
    detail::DesignAnalysis& analysis, detail::CellCandidates& cells,
    sta::dbSta* sta, const detail::NetState& state,
    const std::unordered_map<odb::dbNet*, const detail::NetState*>& net_to_state,
    const std::unordered_map<odb::dbInst*, const detail::NetState*>& driven_by_inst,
    const std::function<float(odb::dbObject*, float)>& active_load_slack,
    const RepairCommonOptions& common, float wns_guard_floor,
    const IncrementalAbacus* abacus = nullptr, bool post_gr_focus = true);

// Multi-stage (3..7 levels) Logical-Effort tapered chain co-sizing breaking
// deep X0P5 -> X0P5 -> ... -> X0P5 Nash-equilibrium lockups atomically.
struct ChainResizePlan {
    std::vector<CellReplacement> replacements;
};

struct ChainResizeMove {
    ChainResizePlan plan;
    std::string action_key;
    double active_slack_gain = 0.0;
    double added_area = 0.0;
    double added_leakage = 0.0;
    bool zero_displacement = false;
    std::vector<odb::dbInst*> locked_insts;
    std::vector<odb::dbNet*> locked_nets;
    std::vector<std::pair<odb::dbNet*, float>> upstream_cap_deltas;
};

bool applyChainResize(const ChainResizePlan& plan);

std::vector<ChainResizeMove> probeChainResizeMoves(
    detail::DesignAnalysis& analysis, detail::CellCandidates& cells,
    sta::dbSta* sta, const detail::NetState& state,
    const std::unordered_map<odb::dbNet*, const detail::NetState*>& net_to_state,
    const std::unordered_map<odb::dbInst*, const detail::NetState*>& driven_by_inst,
    const std::function<float(odb::dbObject*, float)>& active_load_slack,
    const RepairCommonOptions& common, bool zero_displacement_only,
    float wns_guard_floor);

// 64-bit truth-table-verified local boolean restructuring on critical cones:
//   1. InvPairBypass:      INV_1 -> INV_2 (fanout 1) collapsed to direct wire
//   2. AssociativePinPush: 2-level associative late-input stage bypass
//   3. GateInvFusion:      Gate -> INV (fanout 1) fused into single negated gate
class LogicTruthCache {
  public:
    struct CellTruthEntry {
        odb::dbMaster* master = nullptr;
        const sta::LibertyCell* cell = nullptr;
        const sta::LibertyPort* out_port = nullptr;
        std::vector<const sta::LibertyPort*> in_ports;
        uint64_t truth = 0;
        double area = 0.0;
        float max_cap = 0.0f;
    };

    void ensureBuilt(const detail::DesignAnalysis& analysis, sta::dbSta* sta);
    const std::vector<CellTruthEntry>& entriesForInputCount(size_t n_in) const;

  private:
    bool built_ = false;
    std::array<std::vector<CellTruthEntry>, 5> by_inputs_; // index = 1..4 inputs
};

// Lightweight local peephole logic restructuring (truth-table verified).
//
// TODO(logic-restructure / ABC integration):
//   Current implementation intentionally restricts itself to safe fanout-1
//   micro-peepholes (InvPairBypass, GateInvFusion, same-master 2-level
//   AssociativePinPush). Full arrival-driven logic restructuring — including
//   K-cut AIG rewriting/refactoring, arrival-aware wide/high-stack gate
//   decomposition (e.g. NAND4/NOR4/AOI222/OAOI211 late-pin extraction),
//   multi-fanout critical-branch duplication + remapping, and physically aware
//   technology remapping — should be implemented via real ABC integration
//   rather than ad-hoc hand-coded cell-pair rules.
enum class RestructureKind : uint8_t {
    InvPairBypass = 0,
    AssociativePinPush = 1,
    GateInvFusion = 2,
};

struct LogicRestructurePlan {
    RestructureKind kind = RestructureKind::AssociativePinPush;
    // InvPairBypass:
    odb::dbInst* inv1 = nullptr;
    odb::dbInst* inv2 = nullptr;
    odb::dbNet* survivor_net = nullptr;
    odb::dbNet* mid_net = nullptr;
    odb::dbNet* out_net = nullptr;
    std::optional<CellReplacement> upstream_driver_replacement;

    // AssociativePinPush:
    odb::dbITerm* late_pin_on_g1 = nullptr;
    odb::dbITerm* early_pin_on_g2 = nullptr;

    // GateInvFusion:
    odb::dbInst* g1_inst = nullptr;
    odb::dbInst* inv_inst = nullptr;
    odb::dbMaster* fused_master = nullptr;
    std::string fused_out_mterm;
    // Maps fused_master input MTerm name -> source dbNet*
    std::vector<std::pair<std::string, odb::dbNet*>> fused_inputs;
};

struct LogicRestructureMove {
    LogicRestructurePlan plan;
    std::string action_key;
    double active_slack_gain = 0.0;
    double real_after_min_slack = 0.0;
    double added_area = 0.0;
    double added_leakage = 0.0;
    bool zero_displacement = false;
    std::vector<odb::dbInst*> locked_insts;
    std::vector<odb::dbNet*> locked_nets;
    std::vector<std::pair<odb::dbNet*, float>> upstream_cap_deltas;
};

bool applyLogicRestructure(sta::dbSta* sta, const LogicRestructurePlan& plan,
                           const std::string& new_inst_name,
                           odb::dbInst*& out_created_inst);

std::vector<LogicRestructureMove> probeLogicRestructureMoves(
    detail::DesignAnalysis& analysis, detail::CellCandidates& cells,
    LogicTruthCache& truth_cache, sta::dbSta* sta,
    const detail::NetState& state,
    const std::unordered_map<odb::dbNet*, const detail::NetState*>& net_to_state,
    const std::unordered_map<odb::dbInst*, const detail::NetState*>& driven_by_inst,
    const std::function<float(odb::dbObject*, float)>& active_load_slack,
    const RepairCommonOptions& common, bool zero_displacement_only,
    float wns_guard_floor);

// Timing-driven critical combinational gate relocation for detoured or long-span
// nets (pulls critical gate toward its critical input-output Steiner segment).
struct GateMovePlan {
    odb::dbInst* inst = nullptr;
    BufferLocation target_loc;
};

struct GateMoveMove {
    GateMovePlan plan;
    std::string action_key;
    double active_slack_gain = 0.0;
    double real_after_min_slack = 0.0;
    std::vector<odb::dbInst*> locked_insts;
    std::vector<odb::dbNet*> locked_nets;
};

bool applyGateMove(const GateMovePlan& plan,
                   const std::function<void(odb::dbInst*)>& place_fn);

std::vector<GateMoveMove> probeGateMoveMoves(
    detail::DesignAnalysis& analysis, sta::dbSta* sta,
    const detail::NetState& state,
    const std::unordered_map<odb::dbNet*, const detail::NetState*>& net_to_state,
    const std::unordered_map<odb::dbInst*, const detail::NetState*>& driven_by_inst,
    const std::function<float(odb::dbObject*, float)>& active_load_slack,
    float wns_guard_floor);

} // namespace ecc::setup_ops
