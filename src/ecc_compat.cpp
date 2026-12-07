// SPDX-License-Identifier: Apache-2.0
#include "ecc_compat.h"

#include "option_line.h"

#include <algorithm>
#include <charconv>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

#include "spdlog/spdlog.h"

namespace ecc {
namespace {

int parseStrictInt(const std::string& key, const std::string& value) {
    int parsed = 0;
    const auto [end, ec] =
        std::from_chars(value.data(), value.data() + value.size(), parsed);
    if (ec != std::errc{} || end != value.data() + value.size()) {
        throw std::invalid_argument("invalid integer for " + key + ": " + value);
    }
    return parsed;
}

double parseStrictDouble(const std::string& key, const std::string& value) {
    double parsed = 0.0;
    const auto [end, ec] =
        std::from_chars(value.data(), value.data() + value.size(), parsed);
    if (ec != std::errc{} || end != value.data() + value.size() ||
        !std::isfinite(parsed)) {
        throw std::invalid_argument("invalid numeric value for " + key + ": " + value);
    }
    return parsed;
}

std::string resolveWithPrefix(const std::string& prefix, const std::string& path) {
    if (prefix.empty() || path.empty()) {
        return path;
    }
    const std::filesystem::path p(path);
    if (p.is_absolute()) {
        return path;
    }
    return (std::filesystem::path(prefix) / p).string();
}

} // namespace

bool isLegacyEccInvocation(int argc, char** argv) {
    for (int i = 1; i < argc; ++i) {
        const std::string_view arg(argv[i]);
        if (arg == "-env" || arg == "-f") {
            return true;
        }
    }
    return false;
}

LegacyEccOptions parseLegacyEccFiles(const std::string& env_path,
                                     const std::string& cmd_path,
                                     unsigned default_sta_threads) {
    std::ifstream env_file(env_path);
    if (!env_file) {
        throw std::runtime_error("cannot open env file: " + env_path);
    }
    std::ifstream cmd_file(cmd_path);
    if (!cmd_file) {
        throw std::runtime_error("cannot open cmd file: " + cmd_path);
    }

    std::string lef_prefix;
    std::string lib_prefix;
    std::vector<std::string> raw_lefs;
    std::vector<std::string> raw_libs;
    std::vector<std::string> raw_min_libs;
    std::string rc_file;
    std::string spef_file;
    std::string gr_guide_file;
    int num_vt = 1;
    std::string suffix_hvt;
    std::string suffix_nvt;
    std::string suffix_lvt;

    std::string line;
    while (std::getline(env_file, line)) {
        const OptionLine opt = parseOptionLine(line);
        if (opt.key.empty()) {
            continue;
        }
        if (opt.key == "-lef" && opt.has_value) {
            raw_lefs.push_back(opt.value);
        } else if (opt.key == "-lefPath" && opt.has_value) {
            lef_prefix = opt.value;
        } else if (opt.key == "-lib" && opt.has_value) {
            raw_libs.push_back(opt.value);
        } else if (opt.key == "-libpath" && opt.has_value) {
            lib_prefix = opt.value;
        } else if ((opt.key == "-minlib" || opt.key == "-hold_lib") && opt.has_value) {
            raw_min_libs.push_back(opt.value);
        } else if (opt.key == "-setRCFile" && opt.has_value) {
            rc_file = opt.value;
        } else if (opt.key == "-spef" && opt.has_value) {
            spef_file = opt.value;
        } else if (opt.key == "-tclFile") {
            // Accepted for ECC compatibility; OpenROAD is embedded directly.
        } else if (opt.key == "-num_vt" && opt.has_value) {
            num_vt = parseStrictInt(opt.key, opt.value);
            if (num_vt < 0) {
                throw std::invalid_argument("-num_vt must be non-negative");
            }
        } else if (opt.key == "-suffix_hvt" && opt.has_value) {
            suffix_hvt = opt.value;
        } else if (opt.key == "-suffix_nvt" && opt.has_value) {
            suffix_nvt = opt.value;
        } else if (opt.key == "-suffix_lvt" && opt.has_value) {
            suffix_lvt = opt.value;
        } else {
            spdlog::debug("Ignoring legacy env option: {}", opt.key);
        }
    }

    LegacyEccOptions result;
    result.repair.sta_threads = std::max(1u, default_sta_threads);

    bool preplace = false;
    bool preplace_gain = false;
    bool remove_buffers = false;
    bool midplace = false;
    bool resyn = false;
    bool legalize_only = false;
    bool hold_only = false;
    bool setup_polish = false;
    bool placement_wire_rc_explicit = false;
    std::optional<unsigned> dp_padding_override;
    std::optional<double> hold_margin_override;
    std::optional<double> setup_margin_override;
    std::optional<double> gr_adjustment_override;

    while (std::getline(cmd_file, line)) {
        const OptionLine opt = parseOptionLine(line);
        if (opt.key.empty()) {
            continue;
        }
        if (opt.key == "-useOpenSTA") {
            // Always uses embedded OpenSTA.
        } else if (opt.key == "-wns_vg_hold_roi") {
            const int val = parseStrictInt(opt.key, opt.value);
            if (val != 0 && val != 1) {
                throw std::invalid_argument("-wns_vg_hold_roi must be 0 or 1");
            }
            result.repair.wns_vg_hold_roi = val == 1;
        } else if (opt.key == "-use_gr_rc" && opt.has_value) {
            const int val = parseStrictInt(opt.key, opt.value);
            if (val != 0 && val != 1) {
                throw std::invalid_argument("-use_gr_rc must be 0 or 1");
            }
            result.inputs.global_routing = (val == 1);
        } else if (opt.key == "-gr_adjustment" && opt.has_value) {
            const double val = parseStrictDouble(opt.key, opt.value);
            if (val < 0.0 || val >= 1.0) {
                throw std::invalid_argument("-gr_adjustment must be in [0, 1)");
            }
            gr_adjustment_override = val;
        } else if (opt.key == "-gr_rc_congestion_iterations" && opt.has_value) {
            const int val = parseStrictInt(opt.key, opt.value);
            if (val <= 0) {
                throw std::invalid_argument(
                    "-gr_rc_congestion_iterations must be positive");
            }
            result.inputs.gr_congestion_iterations = val;
        } else if (opt.key == "-top" && opt.has_value) {
            result.top_module = opt.value;
        } else if (opt.key == "-def" && opt.has_value) {
            result.inputs.def = opt.value;
        } else if (opt.key == "-v" && opt.has_value) {
            result.verilog_file = opt.value;
        } else if (opt.key == "-sdc" && opt.has_value) {
            result.inputs.sdc = opt.value;
        } else if (opt.key == "-spef" && opt.has_value) {
            spef_file = opt.value;
        } else if (opt.key == "-gr_guide" && opt.has_value) {
            gr_guide_file = opt.value;
        } else if (opt.key == "-setRCFile" && opt.has_value) {
            rc_file = opt.value;
        } else if (opt.key == "-outputPath" && opt.has_value) {
            result.output_dir = opt.value;
        } else if (opt.key == "-def_out_path" && opt.has_value) {
            result.inputs.def_out_path = opt.value;
        } else if (opt.key == "-verilog_out_path" && opt.has_value) {
            result.inputs.verilog_out_path = opt.value;
        } else if (opt.key == "-min_route_layer" && opt.has_value) {
            result.inputs.min_route_layer = opt.value;
        } else if (opt.key == "-max_route_layer" && opt.has_value) {
            result.inputs.max_route_layer = opt.value;
        } else if (opt.key == "-dp_padding" && opt.has_value) {
            const int val = parseStrictInt(opt.key, opt.value);
            if (val < 0) {
                throw std::invalid_argument("-dp_padding must be non-negative");
            }
            dp_padding_override = static_cast<unsigned>(val);
        } else if (opt.key == "-preplace_gain") {
            preplace = true;
            preplace_gain = true;
        } else if (opt.key == "-preplace") {
            preplace = true;
        } else if (opt.key == "-remove_buffers") {
            remove_buffers = true;
        } else if (opt.key == "-midplace") {
            midplace = true;
        } else if (opt.key == "-resyn") {
            resyn = true;
        } else if (opt.key == "-resyn_enable" && opt.has_value) {
            const int val = parseStrictInt(opt.key, opt.value);
            if (val != 0 && val != 1) {
                throw std::invalid_argument("-resyn_enable must be 0 or 1");
            }
            result.repair.resyn.enable = (val == 1);
        } else if (opt.key == "-resyn_force" && opt.has_value) {
            const int val = parseStrictInt(opt.key, opt.value);
            if (val != 0 && val != 1) {
                throw std::invalid_argument("-resyn_force must be 0 or 1");
            }
            result.repair.resyn.force = (val == 1);
        } else if (opt.key == "-resyn_max_util" && opt.has_value) {
            const double val = parseStrictDouble(opt.key, opt.value);
            if (val <= 0.0 || val > 1.0) {
                throw std::invalid_argument("-resyn_max_util must be in (0, 1]");
            }
            result.repair.resyn.max_utilization = val;
        } else if (opt.key == "-resyn_max_util_delta" && opt.has_value) {
            const double val = parseStrictDouble(opt.key, opt.value);
            if (val <= 0.0 || val > 1.0) {
                throw std::invalid_argument(
                    "-resyn_max_util_delta must be in (0, 1]");
            }
            result.repair.resyn.max_util_delta = val;
        } else if (opt.key == "-resyn_area_weight" && opt.has_value) {
            const double val = parseStrictDouble(opt.key, opt.value);
            if (val < 0.0) {
                throw std::invalid_argument("-resyn_area_weight must be >= 0");
            }
            result.repair.resyn.area_delay_weight = val;
        } else if (opt.key == "-legalize_only") {
            legalize_only = true;
        } else if (opt.key == "-hold_only") {
            hold_only = true;
        } else if (opt.key == "-setup_polish") {
            setup_polish = true;
        } else if (opt.key == "-hold_margin" && opt.has_value) {
            const double val = parseStrictDouble(opt.key, opt.value);
            if (val < 0.0) {
                throw std::invalid_argument("-hold_margin must be non-negative");
            }
            hold_margin_override = val;
        } else if (opt.key == "-setup_margin" && opt.has_value) {
            const double val = parseStrictDouble(opt.key, opt.value);
            if (val < 0.0) {
                throw std::invalid_argument("-setup_margin must be non-negative");
            }
            setup_margin_override = val;
        } else if (opt.key == "-placement_wire_rc_corner" && opt.has_value) {
            result.inputs.placement_wire_rc_corner = opt.value;
        } else if (opt.key == "-placement_wire_resistance_ohm_per_um" &&
                   opt.has_value) {
            const double val = parseStrictDouble(opt.key, opt.value);
            if (val <= 0.0) {
                throw std::invalid_argument(
                    "-placement_wire_resistance_ohm_per_um must be positive");
            }
            result.inputs.placement_wire_r_ohm_per_um = val;
            placement_wire_rc_explicit = true;
        } else if (opt.key == "-placement_wire_capacitance_pf_per_um" &&
                   opt.has_value) {
            const double val = parseStrictDouble(opt.key, opt.value);
            if (val <= 0.0) {
                throw std::invalid_argument(
                    "-placement_wire_capacitance_pf_per_um must be positive");
            }
            result.inputs.placement_wire_c_pf_per_um = val;
            placement_wire_rc_explicit = true;
        } else {
            spdlog::debug("Ignoring legacy cmd option: {}", opt.key);
        }
    }

    for (const auto& lef : raw_lefs) {
        result.inputs.lef.push_back(resolveWithPrefix(lef_prefix, lef));
    }
    for (const auto& lib : raw_libs) {
        result.inputs.liberty.push_back(resolveWithPrefix(lib_prefix, lib));
    }
    for (const auto& min_lib : raw_min_libs) {
        result.inputs.min_liberty.push_back(resolveWithPrefix(lib_prefix, min_lib));
    }
    result.inputs.rc = rc_file;
    result.inputs.spef = spef_file;
    result.inputs.gr_guide = gr_guide_file;

    // ECC preflight probe (`Sizer -env /dev/null -f /dev/null`): both files
    // opened cleanly and supplied no design inputs. Exit 0 cleanly.
    if (result.inputs.def.empty() && result.inputs.lef.empty() &&
        result.inputs.liberty.empty() && result.inputs.min_liberty.empty() &&
        result.inputs.sdc.empty() && !preplace && !remove_buffers &&
        !midplace && !resyn && !hold_only && !legalize_only &&
        !placement_wire_rc_explicit) {
        result.mode = LegacyEccMode::PreflightNoop;
        return result;
    }

    if (placement_wire_rc_explicit &&
        (result.inputs.placement_wire_r_ohm_per_um <= 0.0 ||
         result.inputs.placement_wire_c_pf_per_um <= 0.0)) {
        throw std::invalid_argument(
            "-placement_wire_resistance_ohm_per_um and "
            "-placement_wire_capacitance_pf_per_um must be specified together "
            "and be positive");
    }

    const unsigned exclusive_modes =
        unsigned(preplace) + unsigned(remove_buffers) + unsigned(midplace) +
        unsigned(resyn) + unsigned(hold_only) + unsigned(legalize_only);
    if (exclusive_modes > 1) {
        throw std::invalid_argument(
            "-preplace, -remove_buffers, -midplace, -resyn, -hold_only, and "
            "-legalize_only are mutually exclusive");
    }

    if (result.inputs.def.empty()) {
        throw std::invalid_argument("legacy ECC mode requires -def in cmd file");
    }
    if (result.inputs.lef.empty()) {
        throw std::invalid_argument("legacy ECC mode requires -lef in env file");
    }
    if (result.inputs.liberty.empty()) {
        throw std::invalid_argument("legacy ECC mode requires -lib in env file");
    }
    if (!legalize_only && result.inputs.sdc.empty()) {
        throw std::invalid_argument("legacy ECC mode requires -sdc in cmd file");
    }

    if (num_vt >= 2) {
        const std::string slots[3] = {suffix_hvt, suffix_nvt, suffix_lvt};
        const int limit = std::min(num_vt, 3);
        std::vector<std::string> suffixes;
        for (int idx = 0; idx < limit; ++idx) {
            if (!slots[idx].empty()) {
                suffixes.push_back(slots[idx]);
            }
        }
        if (suffixes.size() >= 2) {
            result.repair.common.vt_suffixes = std::move(suffixes);
        }
    }

    result.dp_padding = dp_padding_override.value_or(1u);
    if (hold_margin_override) {
        result.repair.hold.margin = *hold_margin_override;
    }
    if (setup_margin_override) {
        result.repair.ord.setup_margin = *setup_margin_override;
    }

    const std::string stem = !result.top_module.empty()
                                 ? result.top_module
                                 : std::filesystem::path(result.inputs.def).stem().string();
    const std::filesystem::path out_dir =
        result.output_dir.empty() ? std::filesystem::path(".")
                                  : std::filesystem::path(result.output_dir);
    result.output_prefix = (out_dir / (stem + ".size")).string();
    result.explicit_outputs =
        !result.inputs.def_out_path.empty() || !result.inputs.verilog_out_path.empty();
    if (result.explicit_outputs) {
        result.inputs.write_odb = false;
    }

    if (preplace) {
        result.mode =
            preplace_gain ? LegacyEccMode::PreplaceGain : LegacyEccMode::Preplace;
        result.inputs.global_routing = false;
        result.repair.common.max_fanout = 32;
    } else if (remove_buffers) {
        result.mode = LegacyEccMode::RemoveBuffers;
        result.inputs.global_routing = false;
    } else if (midplace) {
        result.mode = LegacyEccMode::Midplace;
        result.inputs.global_routing = false;
    } else if (resyn) {
        result.mode = LegacyEccMode::Resyn;
    } else if (hold_only) {
        result.mode = LegacyEccMode::HoldOnly;
    } else if (legalize_only) {
        result.mode = LegacyEccMode::LegalizeOnly;
    } else if (setup_polish) {
        result.mode = LegacyEccMode::SetupPolish;
        result.repair.common.tolerances.check_hold = false;
        result.repair.common.tolerances.check_drv = true;
        result.repair.common.allow_sequential_resize = true;
        result.repair.setup.max_area_growth.reset();
        result.repair.buffer.path.max_area_growth.reset();
        result.repair.buffer.path.rollback_on_final_placement = false;
        result.repair.buffer.path.use_dap = true;
        result.repair.buffer.path.max_paths = 32;
        result.repair.buffer.path.max_trials = 60;
        result.repair.buffer.path.search_patience = 16;
        result.repair.buffer.path.placement = PathPlacement::Final;
        if (result.inputs.global_routing) {
            result.repair.buffer.path.verification = PathVerification::Final;
            result.inputs.gr_adjustment = gr_adjustment_override.value_or(0.1);
        }
    } else {
        result.mode = LegacyEccMode::PostCtsSetup;
        result.repair.common.tolerances.check_hold = false;
        result.repair.common.tolerances.check_drv = false;
        result.repair.common.allow_sequential_resize = true;
        result.repair.setup.max_area_growth.reset();
        result.repair.buffer.path.max_area_growth.reset();
        result.repair.buffer.path.rollback_on_final_placement = false;
        result.repair.buffer.path.use_dap = true;
        result.repair.buffer.path.max_paths = 32;
        result.repair.buffer.path.max_trials = 120;
        result.repair.buffer.path.search_patience = 24;
        result.repair.buffer.path.placement = PathPlacement::Final;
        if (result.inputs.global_routing) {
            result.repair.buffer.path.verification = PathVerification::Final;
            result.inputs.gr_adjustment = gr_adjustment_override.value_or(0.1);
        }
    }
    if (gr_adjustment_override && result.inputs.global_routing) {
        result.inputs.gr_adjustment = *gr_adjustment_override;
    }

    result.repair.validate();
    return result;
}

LegacyEccOptions parseLegacyEccArgs(int argc, char** argv,
                                    unsigned default_sta_threads) {
    std::string env_path;
    std::string cmd_path;
    for (int i = 1; i < argc; ++i) {
        const std::string arg = argv[i];
        if (arg == "-env") {
            if (i + 1 >= argc) {
                throw std::invalid_argument("missing value for -env");
            }
            env_path = argv[++i];
        } else if (arg == "-f") {
            if (i + 1 >= argc) {
                throw std::invalid_argument("missing value for -f");
            }
            cmd_path = argv[++i];
        } else if (arg == "-profile") {
            if (i + 1 < argc && argv[i + 1][0] != '-') {
                ++i;
            }
        } else {
            throw std::invalid_argument("unknown legacy option: " + arg);
        }
    }
    if (env_path.empty() || cmd_path.empty()) {
        throw std::invalid_argument(
            "legacy ECC mode requires both -env <env_file> and -f <cmd_file>");
    }
    return parseLegacyEccFiles(env_path, cmd_path, default_sta_threads);
}

} // namespace ecc
