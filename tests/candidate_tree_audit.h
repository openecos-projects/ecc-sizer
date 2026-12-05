// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "repair/repeater_tree_opt.h"
namespace ecc::audit {
struct TreeCandidate {
    std::string name, key;
    std::function<bool(double&)> apply;
};
// Tree builders expose a topology. Their first common gain estimate is the
// frozen-boundary slack after the topology has been applied and locally sized.
std::vector<TreeCandidate> treeCandidates(odb::dbBlock*, sta::dbSta*,
                                          est::EstimateParasitics*, RepairCommonOptions,
                                          DesignConstraints, double* frozen_hold_price_ps = nullptr);
} // namespace ecc::audit
