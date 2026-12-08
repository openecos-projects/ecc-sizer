// SPDX-License-Identifier: Apache-2.0
#include "repair/ord_flow.h"

#include "design_session.h"

#include <exception>
#include <iomanip>
#include <locale>
#include <sstream>
#include <string>
#include <string_view>

#include "db_sta/dbSta.hh"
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
} // namespace

void runOrdDesign(DesignSession& session, const OrdFlowSettings& settings,
                  const std::function<void()>& place_and_refresh) {
    settings.validate();
    session.prepareForOpenRoadRepair();
    session.command({"repair_design", "-slew_margin", formatMargin(settings.slew_margin),
                     "-cap_margin", formatMargin(settings.cap_margin), "-verbose"});
    session.reconnectSupplies();
    if (place_and_refresh) {
        place_and_refresh();
    }
}

void runOrdSetup(DesignSession& session, const OrdFlowSettings& settings,
                 const std::function<void()>& place_and_refresh) {
    settings.validate();
    session.prepareForOpenRoadRepair();
    session.command({"repair_timing", "-setup", "-setup_margin",
                     formatMargin(settings.setup_margin), "-skip_pin_swap", "-verbose"});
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
        bool budget_reached = false;
        try {
            session.command({"repair_timing", "-hold", "-hold_margin", margin,
                             "-skip_pin_swap", "-verbose"});
        } catch (const std::exception& exc) {
            const std::string_view msg(exc.what());
            if (msg.find("RSZ-0060") != std::string_view::npos ||
                msg.find("RSZ-0050") != std::string_view::npos) {
                // OpenROAD raises RSZ-0060 (max buffer count) or RSZ-0050 (max
                // utilization) after inserting hold buffers into OpenDB. Keep
                // the repaired netlist, legalize, and finish this pass cleanly.
                spdlog::warn("Hold pass {} stopped on budget limit ({}); "
                             "keeping inserted hold buffers and legalizing",
                             pass + 1, msg);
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
