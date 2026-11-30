// SPDX-FileCopyrightText: 2026 ICT, CAS
// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "design_analysis.h"

namespace ecc {
struct SetupRepairResult {
    bool ok = false;
    bool converged = false;
    std::string message;
    unsigned accepted_batches = 0;
    unsigned rejected_batches = 0;
    unsigned attempted_batches = 0;
    unsigned skipped_duplicate_batches = 0;
    unsigned refreshes = 0;
    unsigned rollback_refreshes = 0;
    double candidate_ms = 0;
    double prepare_ms = 0;
    double refresh_ms = 0;
    double measure_ms = 0;
    unsigned inserted_buffers = 0;
    unsigned resized_cells = 0;
    unsigned downsized_loads = 0;
    unsigned vt_swaps = 0;
    DesignMetrics before;
    DesignMetrics after;
};

struct SetupRepairExecutionPolicy {
    // Skip runtime.prepare() on every trial and run it once at the end when
    // edits were committed.
    bool placement_final = false;
    // Skip runtime.prepare() completely (including at the end).
    bool skip_prepare = false;
};

// Setup repair with cell replacement and side-load buffering. Shares
// OpenDB/STA models with DRV repair.
// Input must have current RC/STA; runtime.prepare legalizes each candidate ECO
// unless deferred/skipped by SetupRepairExecutionPolicy.
// Failed trials restore topology and placement immediately. With deferred
// refresh, STA is refreshed after the next edit or before returning; baseline
// metrics/plans are reused only while the committed design stays unchanged.
// Path/VG/GOBI are independent timing strategies selected by the application.
class SetupRepairer {
  public:
    static SetupRepairResult run(odb::dbBlock* block, sta::dbSta* sta,
                                 const std::function<void()>& refresh,
                                 const SetupRepairOptions& options = {},
                                 const RepairRuntime& runtime = {},
                                 const SetupRepairExecutionPolicy& policy = {});
};
} // namespace ecc
