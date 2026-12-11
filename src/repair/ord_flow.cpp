// SPDX-License-Identifier: Apache-2.0
#include "repair/ord_flow.h"

#include "design_session.h"

#include <algorithm>
#include <exception>
#include <iomanip>
#include <locale>
#include <sstream>
#include <string>
#include <string_view>
#include <vector>

#include "db_sta/dbSta.hh"
#include "ord/Design.h"
#include "rsz/Resizer.hh"
#include "spdlog/spdlog.h"
#include "sta/GraphClass.hh"
#include "sta/MinMax.hh"
#include "sta/Scene.hh"

namespace ecc {
namespace {
std::string formatMargin(double value) {
    std::ostringstream oss;
    oss.imbue(std::locale::classic());
    oss << std::setprecision(12) << value;
    return oss.str();
}

void reportHoldSlacks(DesignSession& session, const char* label) {
    auto* sta = session.timing();
    if (!sta) {
        return;
    }
    const double hold_wns = double(sta->worstSlack(sta::MinMax::min())) * 1e9;
    const double hold_tns = double(sta->totalNegativeSlack(sta::MinMax::min())) * 1e9;
    const double setup_wns = double(sta->worstSlack(sta::MinMax::max())) * 1e9;
    const double setup_tns = double(sta->totalNegativeSlack(sta::MinMax::max())) * 1e9;
    spdlog::info("Hold {}: hold WNS={:.3f}ns TNS={:.3f}ns; setup WNS={:.3f}ns "
                 "TNS={:.3f}ns",
                 label, hold_wns, hold_tns, setup_wns, setup_tns);
    auto* typ_scene = sta->findScene("typ");
    auto* min_scene = sta->findScene("min");
    if (typ_scene && min_scene) {
        sta::Slack typ_wns = 0.0f;
        sta::Slack min_wns = 0.0f;
        sta::Vertex* ignored = nullptr;
        sta->worstSlack(typ_scene, sta::MinMax::max(), typ_wns, ignored);
        sta->worstSlack(min_scene, sta::MinMax::min(), min_wns, ignored);
        spdlog::info("dual_corner_slack typ_setup_wns={:.3f} ns min_hold_wns={:.3f} ns",
                     double(typ_wns) * 1e9, double(min_wns) * 1e9);
    }
}
bool isResizerBudgetError(const std::exception& exc) {
    const std::string_view msg(exc.what());
    return msg.find("RSZ-0060") != std::string_view::npos ||
           msg.find("RSZ-0050") != std::string_view::npos;
}
} // namespace

ResizerUtilLimit applyResizerPhysicalUtilLimit(DesignSession& session,
                                               double target_phys_util) {
    ResizerUtilLimit out;
    auto* block = session.block();
    auto* resizer = session.design().getResizer();
    if (!block || !resizer || target_phys_util <= 0.0) {
        return out;
    }
    const PhysicalUtilization phys = computePhysicalRowUtilization(block);
    out.phys_util = phys.util;
    const double free_budget_dbu2 = std::max(
        0.0, target_phys_util * phys.placeable_area_dbu2 - phys.movable_area_dbu2);
    const double dbu_per_um =
        std::max(1.0, double(block->getDbUnitsPerMicron()));
    const double dbu_per_m = dbu_per_um * 1e6;
    const double free_budget_m2 = free_budget_dbu2 / (dbu_per_m * dbu_per_m);

    const double cur_rsz_util = resizer->utilization();
    const double core_area_m2 = resizer->coreArea();
    if (core_area_m2 > 0.0) {
        const double cur_rsz_area_m2 = cur_rsz_util * core_area_m2;
        const double rsz_max_util = std::clamp(
            (cur_rsz_area_m2 + free_budget_m2) / core_area_m2, 1e-4, 1.0);
        resizer->setMaxUtilization(rsz_max_util);
        out.rsz_max_util_pct = rsz_max_util * 100.0;
    }
    return out;
}

void runOrdDesign(DesignSession& session, const OrdFlowSettings& settings,
                  const std::function<void()>& place_and_refresh,
                  double target_phys_util) {
    settings.validate();
    session.prepareForOpenRoadRepair();
    const ResizerUtilLimit limit =
        applyResizerPhysicalUtilLimit(session, target_phys_util);
    if (limit.phys_util >= target_phys_util) {
        spdlog::warn("repair_design skipped: physical utilization {:.1f}% >= "
                     "{:.1f}% cap",
                     100.0 * limit.phys_util, 100.0 * target_phys_util);
        return;
    }
    try {
        if (limit.rsz_max_util_pct > 0.0) {
            session.command({"repair_design", "-slew_margin",
                             formatMargin(settings.slew_margin), "-cap_margin",
                             formatMargin(settings.cap_margin),
                             "-max_utilization",
                             formatMargin(limit.rsz_max_util_pct), "-verbose"});
        } else {
            session.command({"repair_design", "-slew_margin",
                             formatMargin(settings.slew_margin), "-cap_margin",
                             formatMargin(settings.cap_margin), "-verbose"});
        }
    } catch (const std::exception& exc) {
        if (isResizerBudgetError(exc)) {
            spdlog::warn("repair_design stopped on utilization/buffer limit ({}); "
                         "keeping edits and legalizing",
                         exc.what());
        } else {
            throw;
        }
    }
    session.reconnectSupplies();
    if (place_and_refresh) {
        place_and_refresh();
    }
}

void runOrdSetup(DesignSession& session, const OrdFlowSettings& settings,
                 const std::function<void()>& place_and_refresh) {
    settings.validate();
    session.prepareForOpenRoadRepair();
    const ResizerUtilLimit limit =
        applyResizerPhysicalUtilLimit(session, /*target_phys_util=*/0.970);
    try {
        if (limit.rsz_max_util_pct > 0.0) {
            session.command({"repair_timing", "-setup", "-setup_margin",
                             formatMargin(settings.setup_margin),
                             "-max_utilization",
                             formatMargin(limit.rsz_max_util_pct),
                             "-skip_pin_swap", "-verbose"});
        } else {
            session.command({"repair_timing", "-setup", "-setup_margin",
                             formatMargin(settings.setup_margin),
                             "-skip_pin_swap", "-verbose"});
        }
    } catch (const std::exception& exc) {
        if (isResizerBudgetError(exc)) {
            spdlog::warn("repair_timing -setup stopped on utilization/buffer limit ({}); "
                         "keeping edits and legalizing",
                         exc.what());
        } else {
            throw;
        }
    }
    session.reconnectSupplies();
    if (place_and_refresh) {
        place_and_refresh();
    }
}

void runOrdHold(DesignSession& session, const HoldRepairSettings& settings,
                const std::function<void()>& place_and_refresh,
                const std::function<void()>& before_pass) {
    settings.validate();
    const std::string margin = formatMargin(settings.margin);
    reportHoldSlacks(session, "before");
    for (unsigned pass = 0; pass < 2; ++pass) {
        if (before_pass) {
            before_pass();
        }
        session.prepareForOpenRoadRepair();
        const ResizerUtilLimit limit =
            applyResizerPhysicalUtilLimit(session, /*target_phys_util=*/0.970);
        bool budget_reached = false;
        try {
            if (limit.rsz_max_util_pct > 0.0) {
                session.command({"repair_timing", "-hold", "-hold_margin",
                                 margin, "-max_utilization",
                                 formatMargin(limit.rsz_max_util_pct),
                                 "-skip_pin_swap", "-verbose"});
            } else {
                session.command({"repair_timing", "-hold", "-hold_margin",
                                 margin, "-skip_pin_swap", "-verbose"});
            }
        } catch (const std::exception& exc) {
            if (isResizerBudgetError(exc)) {
                // OpenROAD raises RSZ-0060 (max buffer count) or RSZ-0050 (max
                // utilization) after inserting hold buffers into OpenDB. Keep
                // the repaired netlist, legalize, and finish this pass cleanly.
                spdlog::warn("Hold pass {} stopped on budget limit ({}, "
                             "start_phys_util={:.1f}%); keeping inserted hold "
                             "buffers and legalizing",
                             pass + 1, exc.what(), 100.0 * limit.phys_util);
                budget_reached = true;
            } else {
                throw;
            }
        }
        session.reconnectSupplies();
        if (place_and_refresh) {
            place_and_refresh();
        }
        reportHoldSlacks(session, pass == 0 ? "pass 1" : "pass 2");
        if (budget_reached) {
            break;
        }
    }
}
} // namespace ecc
