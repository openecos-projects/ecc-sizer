// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "actions/placement.h"
#include "repair/config.h"

#include <functional>

namespace ecc {
class DesignSession;

struct ResizerUtilLimit {
    double phys_util = 0.0;
    double rsz_max_util_pct = 0.0;
};

// Compute the OpenROAD Resizer utilization ceiling (as both fraction and
// -max_utilization percentage in (0, 100]) corresponding to target_phys_util
// on deduplicated physical placeable row area, and apply it to Resizer.
ResizerUtilLimit applyResizerPhysicalUtilLimit(DesignSession& session,
                                               double target_phys_util);

// Run OpenROAD `repair_design -slew_margin <M> -cap_margin <M> -verbose`,
// reconnect supplies, then legalize and refresh parasitics/STA.
// Defaults to 0.945 physical row utilization ceiling to reserve headroom for
// downstream setup/hold repair and routing.
void runOrdDesign(DesignSession& session, const OrdFlowSettings& settings,
                  const std::function<void()>& place_and_refresh,
                  double target_phys_util = 0.945);

// Run OpenROAD `repair_timing -setup -setup_margin <M> -skip_pin_swap -verbose`,
// reconnect supplies, then legalize and refresh parasitics/STA.
void runOrdSetup(DesignSession& session, const OrdFlowSettings& settings,
                 const std::function<void()>& place_and_refresh);

// Run dual-pass OpenROAD hold repair:
//   2x (before_pass + repair_timing -hold -hold_margin <M> -skip_pin_swap -verbose
//       + reconnect supplies + legalize + parasitics/STA refresh)
// Logs dual-corner (typ setup + min hold) slacks when both scenes exist.
void runOrdHold(DesignSession& session, const HoldRepairSettings& settings,
                const std::function<void()>& place_and_refresh,
                const std::function<void()>& before_pass = {});
} // namespace ecc
