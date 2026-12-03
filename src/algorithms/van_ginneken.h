// SPDX-FileCopyrightText: 2026 ICT, CAS
// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "repair/config.h"
#include "design_analysis.h"
#include "actions/netlist.h"
#include <span>

#include <functional>
#include <limits>
#include <string>
#include <vector>

namespace est {
class EstimateParasitics;
} // namespace est
namespace odb {
class dbBlock;
class dbInst;
class dbMaster;
class dbNet;
class dbObject;
} // namespace odb
namespace sta {
class dbSta;
}
namespace rsz {
class Resizer;
}

namespace ecc {

struct DualPolarityLoad {
    odb::dbObject* term = nullptr;
    int x = 0;
    int y = 0;
    float capacitance = 0.0f;
    float required_slack = 0.0f;
    float required_rise = std::numeric_limits<float>::quiet_NaN();
    float required_fall = std::numeric_limits<float>::quiet_NaN();
    // Downstream 1-hop NLDM delay recovery unlocked once at least one repeater
    // shields this load from an overloaded high-slew root net (credited once).
    float buffered_slew_bonus_rise = 0.0f;
    float buffered_slew_bonus_fall = 0.0f;
    bool inverted = false;
};

struct DualPolarityRepeater {
    odb::dbMaster* master = nullptr;
    float input_cap = 0.0f;
    float intrinsic_delay = 0.0f;
    float drive_res = 0.0f;
    float intrinsic_rise = std::numeric_limits<float>::quiet_NaN();
    float intrinsic_fall = std::numeric_limits<float>::quiet_NaN();
    float drive_res_rise = std::numeric_limits<float>::quiet_NaN();
    float drive_res_fall = std::numeric_limits<float>::quiet_NaN();
    float max_cap = std::numeric_limits<float>::infinity();
    double area = 0.0;
    bool is_inverter = false;
};

struct DualPolarityDriverCandidate {
    odb::dbMaster* master = nullptr;
    float intrinsic_rise = 0.0f;
    float intrinsic_fall = 0.0f;
    float drive_res_rise = 0.0f;
    float drive_res_fall = 0.0f;
    float max_cap = std::numeric_limits<float>::infinity();
    // Upstream arrival impact from changing driver input pin cap:
    //   R_upstream * (C_in(master) - C_in(current_master)).
    float upstream_delay_penalty = 0.0f;
    double area = 0.0;
};

struct DualPolarityVgInput {
    odb::dbNet* root_net = nullptr;
    odb::dbInst* driver_inst = nullptr;
    int root_x = 0;
    int root_y = 0;
    float driver_intrinsic = 0.0f;
    float driver_res = 0.0f;
    float driver_max_cap = std::numeric_limits<float>::infinity();
    // Optional joint (Drive, VT) equivalent candidates for root driver.
    // When non-empty, DP jointly optimizes (driver_master, repeater_tree)
    // across the root Pareto frontier in O(|E(root)| * |F_0|).
    std::vector<DualPolarityDriverCandidate> driver_candidates;
    float slew_limit = std::numeric_limits<float>::infinity();
    // Optional process scale anchors (<= 0 auto-derives from repeaters & wire RC).
    float ref_fo4_delay = 0.0f;
    float ref_input_cap = 0.0f;
    int ref_row_height_dbu = 0;
    // < 0 => auto-derived as 0.042 * ref_fo4_delay.
    float stage_cost_sec = -1.0f;
    bool try_timing_driven_topologies = true;
    double wire_res_per_meter = 0.0;
    double wire_cap_per_meter = 0.0;
    int dbu_per_micron = 1000;
    unsigned max_buffers = 10;
    unsigned max_depth = 3;
    unsigned max_fanout = 20;
    unsigned max_frontier = 48;
    // <= 0 => auto-derived as 0.18 * L_opt (Bakoglu optimal repeater spacing).
    int max_wire_step_dbu = 0;
    // < 0 => auto-derived as 1.5 * ref_input_cap.
    float min_exposed_cap_margin = -1.0f;
    // Optional dual-state spatial feasibility callback: returns true and fills
    // (out_x, out_y) when a repeater may legally be placed near (x, y); returns
    // false in dense hotspots while still allowing wire-only DP states through.
    std::function<bool(int x, int y, int& out_x, int& out_y)>
        resolve_buffer_site;
    std::vector<DualPolarityLoad> loads;
    std::vector<DualPolarityRepeater> repeaters;
};

struct DualPolarityVgResult {
    bool valid = false;
    BufferTreePlan plan;
    double root_slack = -std::numeric_limits<double>::infinity();
    double root_cap = 0.0;
    unsigned repeater_count = 0;
    unsigned topology_used = 0;
};

// CPU/CUDA Van Ginneken candidates over placement Steiner trees.
struct VgSolutions {
    std::vector<BufferTreePlan> plans;
    unsigned nets_collected = 0;
    std::string backend_used = "cpu";
    std::string cuda_fallback;
};

class VanGinneken {
  public:
    // Solve exactly the supplied net snapshots; goal scheduling belongs to the repair
    // layer. Does not edit OpenDB, open an ECO, refresh STA or commit. max_buffers is
    // an execution limit and is deliberately not applied here. Throws on invalid
    // inputs/solver failures. Plans expire after design edits.
    static VgSolutions solve(odb::dbBlock* block, sta::dbSta* sta,
                             std::span<const detail::NetState> states,
                             rsz::Resizer* resizer, const VgOptions& options = {},
                             const DesignConstraints& constraints = {});

    // Lillis-Cheng-Lin 2-polarity Van Ginneken DP unifying BUF and INV
    // repeaters over a placement Steiner tree with exact per-load polarity,
    // near-driver wire segment discretization, minimum exposed-cap filtering,
    // and fanout-cap enforcement.
    static DualPolarityVgResult
    solveDualPolarity(const DualPolarityVgInput& input,
                      est::EstimateParasitics* estimator = nullptr);
};

} // namespace ecc
