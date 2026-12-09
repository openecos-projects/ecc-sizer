// SPDX-License-Identifier: Apache-2.0
#pragma once
#include <vector>
namespace odb {
class dbBlock;
class dbInst;
} // namespace odb
namespace dpl {
class Opendp;
}
namespace ecc {
enum class PlacementLegalizer { OpenDP, Abacus };

struct PhysicalUtilization {
    double placeable_area_dbu2 = 0.0;
    double movable_area_dbu2 = 0.0;
    double fixed_area_dbu2 = 0.0;
    double util = 0.0;
};

// Compute exact movable-cell utilization against physical row area minus
// fixed-instance and hard-blockage overlap (matching DPL/legalizer capacity).
PhysicalUtilization computePhysicalRowUtilization(odb::dbBlock* block);

// Legalize and validate; protect DNT/explicit exclusions without changing
// their persistent placement status. Throws on failure. May run inside an ECO.
void legalizeRepairPlacement(odb::dbBlock* block, dpl::Opendp* placer,
                             const std::vector<odb::dbInst*>& protected_instances = {},
                             bool incremental = false,
                             PlacementLegalizer legalizer = PlacementLegalizer::OpenDP,
                             unsigned padding_sites = 0);
} // namespace ecc
