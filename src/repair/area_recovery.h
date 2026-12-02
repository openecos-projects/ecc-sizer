// SPDX-FileCopyrightText: 2026 ICT, CAS
// SPDX-License-Identifier: Apache-2.0
// AreaRecovery: interleaved area & whitespace recovery engine.
// Combines three non-expanding / net-reducing recovery passes synchronized
// with IncrementalAbacus & EcoTransaction:
//   1. OverdriveTrim : trim oversized gates on any path (including negative
//                      slack) where a smaller cell strictly improves 2-stage
//                      delay (upstream C_in relief > self delay delta)
//   2. AreaDownsize  : positive-slack area & subrow-density weighted downsizing
//                      with stage-delay growth guard, slack floor, strict DRV
//                      cushion, and 1-hop non-overlap batching
//   3. BufferPrune   : positive-slack redundant buffer removal via
//                      applyUnbuffer with merged-net DRV/fanout/hold protection
#pragma once

#include "actions/incremental_abacus.h"
#include "design_analysis.h"
#include "repair/runtime.h"

#include <functional>
#include <string>
#include <vector>

namespace ecc {

struct AreaRecoveryOptions {
    RepairCommonOptions common;

    bool run_overdrive_trim = true;
    bool run_positive_resize = true;
    bool run_delete_buffer = true;
    bool recover_vt_leakage = false;

    // Positive-slack floor (seconds) preserved after downsizing / unbuffering.
    float slack_floor = 45e-12f;
    // Strict slew/cap ratio ceiling (relative to limit) after recovery so we
    // never introduce signoff GR DRV violations.
    float drv_cushion = 0.50f;
    // Max net HPWL (microns) eligible for downsizing / buffer deletion so long
    // congested wires never lose drive strength or repeaters before signoff GR.
    double max_resize_hpwl_um = 80.0;
    double max_unbuffer_hpwl_um = 60.0;
    // Reference standard cell delay (seconds); <= 0 auto-calibrates from lib.
    float std_delay_sec = 0.0f;

    unsigned max_overdrive_passes = 1;
    unsigned max_resize_passes = 3;
    unsigned max_unbuffer_passes = 2;
    unsigned resize_batch_size = 256;
    unsigned unbuffer_batch_size = 24;
    unsigned max_rejections_per_pass = 6;

    // Strict timing non-regression tolerances (seconds).
    float wns_tolerance = 0.5e-12f;
    float tns_tolerance = 5e-12f;

    void validate() const;
};

struct AreaRecoveryRuntime {
    RepairRuntime base;
    // Optional live IncrementalAbacus; when active, every downsize / buffer
    // removal immediately releases subrow sites and updates row utilization.
    IncrementalAbacus* abacus = nullptr;
    // Refresh callback invoked after committing/rolling back a batch
    // (parameter: restoring == true when restoring after rollback).
    std::function<void(bool)> refresh;
    // Optional dirty-tracking hooks for caller (e.g. ConeOptRepairer).
    std::function<void(odb::dbInst*)> on_inst_modified;
    std::function<void(odb::dbNet*)> on_net_modified;
};

struct AreaRecoveryResult {
    bool ok = false;
    std::string message;

    unsigned overdrive_resized = 0;
    unsigned area_resized = 0;
    unsigned vt_recovered = 0;
    unsigned deleted_buffers = 0;
    unsigned accepted_batches = 0;
    unsigned rejected_batches = 0;
    unsigned refreshes = 0;

    double area_before = 0.0;
    double area_after = 0.0;
    double util_before = 0.0;
    double util_after = 0.0;
    double elapsed_ms = 0.0;

    DesignMetrics before;
    DesignMetrics after;
};

class AreaRecoveryRepairer {
  public:
    static AreaRecoveryResult run(odb::dbBlock* block, sta::dbSta* sta,
                                  const AreaRecoveryOptions& options = {},
                                  const AreaRecoveryRuntime& runtime = {});
};

} // namespace ecc
