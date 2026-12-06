// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "repair/config.h"

#include <functional>

namespace ecc {
class DesignSession;

// Run OpenROAD `repair_design -slew_margin <M> -cap_margin <M> -verbose`,
// reconnect supplies, then legalize and refresh parasitics/STA.
void runOrdDesign(DesignSession& session, const OrdFlowSettings& settings,
                  const std::function<void()>& place_and_refresh);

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
