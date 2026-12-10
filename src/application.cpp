// SPDX-License-Identifier: Apache-2.0
#include "repair/buffer.h"
#include "design_session.h"
#include "ecc_compat.h"

#include <algorithm>
#include <charconv>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <functional>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string_view>
#include <thread>
#include <tuple>
#include <unordered_map>
#include <unordered_set>

#include "db_sta/dbNetwork.hh"
#include "db_sta/dbSta.hh"
#include "dpl/Opendp.h"
#include "odb/db.h"
#include "ord/Design.h"
#include "ord/OpenRoad.hh"
#include "est/EstimateParasitics.h"
#include "repair/config.h"
#include "repair/drv.h"
#include "repair/ord_flow.h"
#include "repair/useful_skew.h"
#include "sta/Units.hh"
#include "repair/abc_resyn.h"
#include "repair/area_recovery.h"
#include "repair/cone_opt.h"
#include "repair/sensitivity.h"
#include "algorithms/gobi.h"
#include "algorithms/gobi_cuda.h"
#include "parasitics.h"
#include "actions/incremental_abacus.h"
#include "actions/netlist.h"
#include "actions/placement.h"
#include "repair/setup.h"
#include "algorithms/van_ginneken.h"
#include "rsz/Resizer.hh"
#include "spdlog/sinks/basic_file_sink.h"
#include "spdlog/sinks/stdout_color_sinks.h"
#include "spdlog/spdlog.h"
#include <fmt/ranges.h>
#include "sta/Liberty.hh"
#include "sta/Mode.hh"
#include "sta/Sdc.hh"

namespace ecc {
enum class Stage {
    Drv,
    Setup,
    FwdSlew,
    SensSetup,
    SensPower,
    AreaRecovery,
    ConeOpt,
    Path,
    Pbbi,
    Vg,
    Gobi,
    Ord,
    OrdDesign,
    OrdSetup,
    Power,
    Fanout,
    Legalize,
    Hold,
    Preplace,
    PreplaceGain,
    RemoveBuffers,
    Midplace,
    Resyn
};
struct StageName {
    std::string_view name;
    Stage stage;
};
constexpr StageName stage_names[] = {
    {"drv", Stage::Drv},               {"setup", Stage::Setup},
    {"fwd-slew", Stage::FwdSlew},      {"sens-setup", Stage::SensSetup},
    {"sens-power", Stage::SensPower},  {"area-recovery", Stage::AreaRecovery},
    {"arearecovery", Stage::AreaRecovery}, {"cone-opt", Stage::ConeOpt},
    {"path", Stage::Path},             {"vg", Stage::Vg},
    {"pbbi", Stage::Pbbi},
    {"gobi", Stage::Gobi},             {"ord", Stage::Ord},
    {"ord-design", Stage::OrdDesign},  {"ord-setup", Stage::OrdSetup},
    {"power", Stage::Power},           {"fanout", Stage::Fanout},
    {"legalize", Stage::Legalize},     {"hold", Stage::Hold},
    {"preplace", Stage::Preplace},     {"preplace-gain", Stage::PreplaceGain},
    {"remove-buffers", Stage::RemoveBuffers}, {"midplace", Stage::Midplace},
    {"resyn", Stage::Resyn}};

struct Options {
    DesignInputs inputs;
    PlacementLegalizer legalizer = PlacementLegalizer::OpenDP;
    unsigned dp_padding = 0;
    RepairConfig repair;
    std::vector<Stage> stages{Stage::Drv, Stage::Setup};
    std::string output;
    std::string log;
    spdlog::level::level_enum level = spdlog::level::info;
    bool help = false;
    bool preflight_noop = false;
    bool setup_polish = false;
};

constexpr auto help = R"(Usage:
  Sizer design.tcl [--flow drv,setup|vg|path|gobi|pbbi] [--output PREFIX]
  Sizer --def design.def --lef tech.lef --lef cells.lef --lib cells.lib --sdc design.sdc
  Sizer --odb design.odb --lib cells.lib --sdc design.sdc
  Sizer -env <env_file> -f <cmd_file>

The default flow is drv,setup (electrical repair followed by setup repair).
--flow accepts comma-separated stages, e.g. path,drv,setup,power.
Stages: drv, setup, fwd-slew, sens-setup, sens-power, area-recovery, cone-opt,
        path, vg, gobi, pbbi, ord, ord-design, ord-setup, power, fanout,
        legalize, hold, preplace, preplace-gain, remove-buffers, midplace,
        resyn.
Inputs are loaded once; every stage sees the preceding committed design.

Options:
  --lef FILE             Repeat for LEFs, technology first
  --lib FILE             Repeat for Liberty libraries
  --sdc FILE             Constraints (required for direct DEF/ODB input)
  --rc FILE              Optional OpenROAD RC Tcl; otherwise derive RC from LEF
  --legalizer NAME       opendp (default) or abacus, with OpenDP fallback
  --dp-padding N         Right-side site padding for DreamPlace legalization
  --spef FILE            Use extracted parasitics (postroute)
  --gr-guide FILE        Use external 3D global-routing guide for parasitics
  --global-routing       Estimate RC from global routing instead of placement
  --gr-adjustment F      Global routing layer capacity adjustment in [0, 1)
  --gr-congestion-iterations N  Global routing congestion iterations (default: 10)
  --min-route-layer NAME Minimum routing layer for global routing
  --max-route-layer NAME Maximum routing layer for global routing
  --output PREFIX        Write PREFIX.def/.v/.odb (default: <design>.sized)
  --threads N            STA worker count (default: available hardware threads)
  --config FILE          Optional advanced repair key=value configuration
  --set KEY=VALUE        Advanced override; overrides configuration files
  --log FILE             Also write Sizer messages to a file
  --log-level LEVEL      Sizer logging: debug, info, warn, error, off
  --help                 Show this help

Input Tcl uses standard OpenROAD read_* commands; paths are relative to the
working directory. Tcl may also specify dont_use/dont_touch and wire RC.
VG/Path/GOBI/PBBI use placement RC. All repair uses one STA scene (except
dual-corner hold/OpenROAD flows). GOBI requires CUDA.
OpenROAD diagnostics retain their own controls.
)";

static std::vector<Stage> parseStages(const std::string& value) {
    std::vector<Stage> stages;
    size_t begin = 0;
    do {
        const auto end = value.find(',', begin);
        const auto name = value.substr(begin, end - begin);
        const auto found =
            std::find_if(std::begin(stage_names), std::end(stage_names),
                         [&](const auto& item) { return item.name == name; });
        if (found == std::end(stage_names)) {
            throw std::invalid_argument("unknown flow stage: " + name);
        }
        stages.push_back(found->stage);
        if (end == std::string::npos) {
            break;
        }
        begin = end + 1;
    } while (true);
    return stages;
}

static bool isPreplacement(Stage stage) {
    return stage == Stage::Preplace || stage == Stage::PreplaceGain ||
           stage == Stage::RemoveBuffers;
}

static bool isMidplace(Stage stage) {
    return stage == Stage::Midplace;
}

static bool requiresPlacementRc(Stage stage) {
    return stage == Stage::Vg || stage == Stage::Gobi || stage == Stage::Pbbi ||
           stage == Stage::Midplace;
}

static bool hasPathStage(const std::vector<Stage>& stages) {
    return std::find(stages.begin(), stages.end(), Stage::Path) != stages.end();
}

static void validateFlow(const Options& options) {
    const bool preplace =
        std::any_of(options.stages.begin(), options.stages.end(), isPreplacement);
    if (preplace && options.stages.size() != 1) {
        throw std::invalid_argument(
            "preplace is an independent flow on an unplaced design");
    }
    const bool has_external_rc =
        !options.inputs.spef.empty() || !options.inputs.gr_guide.empty();
    if (preplace && (has_external_rc || options.inputs.global_routing)) {
        throw std::invalid_argument(
            "preplace uses zero wire RC, without SPEF or global routing");
    }
    const bool midplace =
        std::any_of(options.stages.begin(), options.stages.end(), isMidplace);
    if (midplace && options.stages.size() != 1) {
        throw std::invalid_argument(
            "midplace is an independent flow on an unlegalized mid-placement design");
    }
    const bool placement_only =
        std::any_of(options.stages.begin(), options.stages.end(), requiresPlacementRc);
    if (placement_only && (has_external_rc || options.inputs.global_routing)) {
        throw std::invalid_argument(
            "buffer requires placement RC; use drv, setup, power or hold for "
            "postroute/global-routing repair");
    }
    if (hasPathStage(options.stages) &&
        (has_external_rc ||
         (options.inputs.global_routing &&
          options.repair.buffer.path.incremental_parasitics))) {
        throw std::invalid_argument(
            "buffer requires placement RC; use drv, setup, power or hold for "
            "postroute/global-routing repair");
    }
}

static unsigned defaultStaThreads() {
    if (const char* env = std::getenv("OMP_NUM_THREADS")) {
        const std::string_view sv(env);
        unsigned parsed = 0;
        const auto [end, ec] =
            std::from_chars(sv.data(), sv.data() + sv.size(), parsed);
        if (ec == std::errc{} && end == sv.data() + sv.size() && parsed > 0 &&
            parsed <= unsigned(std::numeric_limits<int>::max())) {
            return parsed;
        }
    }
    return std::min(8u, std::max(1u, std::thread::hardware_concurrency()));
}

static Options parseOptions(int argc, char** argv) {
    const unsigned default_threads = defaultStaThreads();
    if (isLegacyEccInvocation(argc, argv)) {
        const auto legacy = parseLegacyEccArgs(argc, argv, default_threads);
        Options result;
        if (legacy.mode == LegacyEccMode::PreflightNoop) {
            result.preflight_noop = true;
            return result;
        }
        result.inputs = legacy.inputs;
        result.repair = legacy.repair;
        result.legalizer = PlacementLegalizer::Abacus;
        result.dp_padding = legacy.dp_padding;
        result.output = legacy.output_prefix;
        switch (legacy.mode) {
        case LegacyEccMode::PreflightNoop:
            result.preflight_noop = true;
            return result;
        case LegacyEccMode::Preplace:
            result.stages = {Stage::Preplace};
            break;
        case LegacyEccMode::PreplaceGain:
            result.stages = {Stage::PreplaceGain};
            break;
        case LegacyEccMode::RemoveBuffers:
            result.stages = {Stage::RemoveBuffers};
            break;
        case LegacyEccMode::Midplace:
            result.stages = {Stage::Midplace};
            break;
        case LegacyEccMode::Resyn:
            result.stages = {Stage::Resyn};
            break;
        case LegacyEccMode::HoldOnly:
            result.stages = {Stage::Hold};
            break;
        case LegacyEccMode::LegalizeOnly:
            result.stages = {Stage::Legalize};
            break;
        case LegacyEccMode::PostCtsSetup:
            result.stages = {Stage::FwdSlew, Stage::OrdDesign, Stage::ConeOpt,
                             Stage::Legalize};
            break;
        case LegacyEccMode::SetupPolish:
            result.setup_polish = true;
            result.stages = {Stage::FwdSlew, Stage::OrdDesign, Stage::ConeOpt,
                             Stage::Legalize};
            break;
        }
        validateFlow(result);
        return result;
    }

    Options result;
    result.repair.sta_threads = default_threads;
    std::vector<std::string> configs, overrides;
    for (int i = 1; i < argc; ++i) {
        const std::string arg = argv[i];
        const auto value = [&]() -> std::string {
            if (i + 1 >= argc || std::string_view(argv[i + 1]).starts_with("--")) {
                throw std::invalid_argument("missing value for " + arg);
            }
            return argv[++i];
        };
        if (arg == "--help" || arg == "-h") {
            result.help = true;
        } else if (arg == "--def") {
            result.inputs.def = value();
        } else if (arg == "--odb") {
            result.inputs.odb = value();
        } else if (arg == "--lef") {
            result.inputs.lef.push_back(value());
        } else if (arg == "--lib") {
            result.inputs.liberty.push_back(value());
        } else if (arg == "--sdc") {
            result.inputs.sdc = value();
        } else if (arg == "--rc") {
            result.inputs.rc = value();
        } else if (arg == "--spef") {
            result.inputs.spef = value();
        } else if (arg == "--gr-guide") {
            result.inputs.gr_guide = value();
        } else if (arg == "--global-routing") {
            result.inputs.global_routing = true;
        } else if (arg == "--gr-adjustment") {
            const std::string raw = value();
            size_t end = 0;
            const double adj = std::stod(raw, &end);
            if (end != raw.size() || !std::isfinite(adj) || adj < 0.0 || adj >= 1.0) {
                throw std::invalid_argument(
                    "invalid --gr-adjustment (expected value in [0, 1)): " + raw);
            }
            result.inputs.gr_adjustment = adj;
        } else if (arg == "--gr-congestion-iterations") {
            const std::string raw = value();
            int iters = 0;
            const auto [end, ec] =
                std::from_chars(raw.data(), raw.data() + raw.size(), iters);
            if (ec != std::errc{} || end != raw.data() + raw.size() || iters <= 0) {
                throw std::invalid_argument(
                    "invalid --gr-congestion-iterations (expected positive integer): " +
                    raw);
            }
            result.inputs.gr_congestion_iterations = iters;
        } else if (arg == "--min-route-layer") {
            result.inputs.min_route_layer = value();
        } else if (arg == "--max-route-layer") {
            result.inputs.max_route_layer = value();
        } else if (arg == "--dp-padding") {
            const std::string raw = value();
            unsigned padding = 0;
            const auto [end, ec] =
                std::from_chars(raw.data(), raw.data() + raw.size(), padding);
            if (ec != std::errc{} || end != raw.data() + raw.size()) {
                throw std::invalid_argument(
                    "invalid --dp-padding (expected non-negative integer): " + raw);
            }
            result.dp_padding = padding;
        } else if (arg == "--legalizer") {
            const auto name = value();
            if (name == "opendp") {
                result.legalizer = PlacementLegalizer::OpenDP;
            } else if (name == "abacus") {
                result.legalizer = PlacementLegalizer::Abacus;
            } else {
                throw std::invalid_argument("unknown legalizer: " + name);
            }
        } else if (arg == "--flow") {
            result.stages = parseStages(value());
        } else if (arg == "--output") {
            result.output = value();
        } else if (arg == "--threads") {
            overrides.push_back("runtime.sta_threads=" + value());
        } else if (arg == "--config") {
            configs.push_back(value());
        } else if (arg == "--set") {
            overrides.push_back(value());
        } else if (arg == "--log") {
            result.log = value();
        } else if (arg == "--log-level") {
            const auto level = value();
            if (level != "debug" && level != "info" && level != "warn" &&
                level != "error" && level != "off") {
                throw std::invalid_argument("invalid log level: " + level);
            }
            result.level = spdlog::level::from_str(level);
        } else if (arg.starts_with('-')) {
            throw std::invalid_argument("unknown option: " + arg);
        } else {
            if (!result.inputs.script.empty()) {
                throw std::invalid_argument("supply only one design Tcl script");
            }
            result.inputs.script = arg;
        }
    }
    if (result.help) {
        return result;
    }
    const auto& in = result.inputs;
    if (unsigned(!in.script.empty()) + unsigned(!in.def.empty()) +
            unsigned(!in.odb.empty()) !=
        1) {
        throw std::invalid_argument("supply one design Tcl script, --def, or --odb");
    }
    if (!in.script.empty() && (!in.lef.empty() || !in.liberty.empty())) {
        throw std::invalid_argument(
            "read LEF/Liberty in the design script or use direct DEF/ODB "
            "input");
    }
    if (in.script.empty() && (in.liberty.empty() || in.sdc.empty())) {
        throw std::invalid_argument("direct DEF/ODB input requires --lib and --sdc");
    }
    if (!in.def.empty() && in.lef.empty()) {
        throw std::invalid_argument("DEF input requires --lef (technology first)");
    }
    for (const auto& path : configs) {
        result.repair.readFile(path);
    }
    for (const auto& override : overrides) {
        const auto split = override.find('=');
        if (split == std::string::npos) {
            throw std::invalid_argument("expected --set KEY=VALUE: " + override);
        }
        result.repair.set(override.substr(0, split), override.substr(split + 1));
    }
    result.repair.validate();
    validateFlow(result);
    if (result.output.empty()) {
        const auto& input = !in.script.empty() ? in.script
                            : !in.odb.empty()  ? in.odb
                                               : in.def;
        result.output = std::filesystem::path(input).stem().string() + ".sized";
    }
    // Do not overwrite an input ODB/DEF through an output-prefix alias.
    for (const auto& input : {in.odb, in.def}) {
        if (input.empty()) {
            continue;
        }
        const auto output =
            result.output + std::filesystem::path(input).extension().string();
        if (std::filesystem::weakly_canonical(input) ==
            std::filesystem::weakly_canonical(output)) {
            throw std::invalid_argument("output prefix would overwrite input: " +
                                        input);
        }
    }
    return result;
}

template <class Result> void report(const std::string& stage, const Result& result) {
    if (!result.ok) {
        throw std::runtime_error(stage + ": " + result.message);
    }
    spdlog::info("{}: {}", stage, result.message);
}

void report(const std::string& stage, const BufferRepairResult& result) {
    report<BufferRepairResult>(stage, result);
    if (stage != "path") {
        spdlog::info("Buffer solve: strategy={} backend={} nets={} plans={} "
                     "buffers={} collect={:.6f}s solve={:.6f}s apply={:.6f}s "
                     "fallback=\"{}\"",
                     stage, result.backend_used, result.nets_collected,
                     result.plans_collected, result.inserted_buffers,
                     result.collect_ms / 1000, result.solve_ms / 1000,
                     result.apply_ms / 1000, result.cuda_fallback);
    }
}

static void logBufferEvent(const BufferEvent& event) {
    using Kind = BufferEvent::Kind;
    switch (event.kind) {
    case Kind::SearchStarted:
        spdlog::info("Path search started: WNS={:.6f}ns TNS={:.6f}ns provisional={}",
                     event.setup_wns * 1e9, event.setup_tns * 1e9,
                     event.placement_provisional);
        break;
    case Kind::CandidatesCollected:
        spdlog::debug("Path candidates: wave={} total={}", event.wave_candidates,
                      event.candidates);
        break;
    case Kind::BatchBackoff:
        spdlog::debug("Path batch rejected: retrying candidates individually");
        break;
    case Kind::SearchFinished:
        spdlog::info("Path search finished: trials={} rejected={} buffers={} "
                     "WNS={:.6f}ns TNS={:.6f}ns provisional={}",
                     event.attempted_trials, event.rejected_trials,
                     event.inserted_buffers, event.setup_wns * 1e9,
                     event.setup_tns * 1e9, event.placement_provisional);
        break;
    case Kind::FinalPlacementStarted:
        spdlog::info("Path final placement started: provisional_buffers={}",
                     event.inserted_buffers);
        break;
    case Kind::FinalPlacementAccepted:
    case Kind::FinalPlacementRolledBack:
        spdlog::info(
            "Path final placement {}: buffers={} WNS={:.6f}ns TNS={:.6f}ns",
            event.kind == Kind::FinalPlacementAccepted ? "accepted" : "rolled back",
            event.inserted_buffers, event.setup_wns * 1e9, event.setup_tns * 1e9);
        break;
    }
}

// Application owns the session and stage services. The callbacks capture this
// stable object and are consumed synchronously by repair/algorithm calls.
class ApplicationFlow {
  public:
    explicit ApplicationFlow(const Options& policy)
        : options(policy), session(options.inputs), block(session.block()),
          sta(session.timing()), preplace(isPreplacement(options.stages.front())),
          midplace(isMidplace(options.stages.front())),
          refresh([this]() { session.refresh(); }),
          placeAndRefresh([this]() {
              runtime.prepare();
              refresh();
          }),
          placeAndFullRefresh([this]() {
              runtime.prepare();
              if (options.inputs.global_routing && !session.hasExtractedParasitics()) {
                  session.refreshFullGlobalRouting();
              } else {
                  refresh();
              }
          }) {}
    ApplicationFlow(const ApplicationFlow&) = delete;
    ApplicationFlow& operator=(const ApplicationFlow&) = delete;

    void run() {
        initialize();
        // Keep callbacks alive across edits AND ECO undo. SPEF nets retain
        // extracted RC; edited topology is re-estimated by OpenROAD.
        std::unique_ptr<est::IncrementalParasiticsGuard> extracted_updates;
        if (session.hasExtractedParasitics()) {
            extracted_updates = std::make_unique<est::IncrementalParasiticsGuard>(
                session.design().getResizer()->getEstimateParasitics());
        }
        for (size_t idx = 0; idx < options.stages.size(); ++idx) {
            const auto stage = options.stages[idx];
            const auto begin = std::chrono::steady_clock::now();
            const auto name =
                std::find_if(std::begin(stage_names), std::end(stage_names),
                             [&](const auto& item) { return item.stage == stage; })
                    ->name;
            spdlog::info("Starting {}", name);
            execute(stage, idx);
            reportStage(name, begin);
        }
        session.write(options.output);
    }

  private:
    void initialize() {
        const bool allows_multi_scene =
            !options.stages.empty() &&
            std::all_of(options.stages.begin(), options.stages.end(), [](Stage s) {
                return s == Stage::Hold || s == Stage::Legalize ||
                       s == Stage::OrdDesign || s == Stage::OrdSetup ||
                       s == Stage::Preplace || s == Stage::PreplaceGain ||
                       s == Stage::RemoveBuffers || s == Stage::Midplace;
            });
        if (sta->scenes().size() != 1 && !allows_multi_scene) {
            throw std::runtime_error("repair currently requires one STA scene");
        }
        session.design().getOpenRoad()->setThreadCount(
            static_cast<int>(options.repair.sta_threads), /*print_info=*/false);
        const bool placement_only = std::any_of(
            options.stages.begin(), options.stages.end(), requiresPlacementRc);
        const bool has_external_rc =
            !options.inputs.spef.empty() || !options.inputs.gr_guide.empty();
        if ((placement_only &&
             (has_external_rc || options.inputs.global_routing ||
              session.hasExtractedParasitics())) ||
            (hasPathStage(options.stages) &&
             (has_external_rc || session.hasExtractedParasitics() ||
              (options.inputs.global_routing &&
               options.repair.buffer.path.incremental_parasitics)))) {
            throw std::invalid_argument(
                "buffer requires placement RC; use drv, setup, power or hold "
                "for postroute/global-routing repair");
        }
        const auto& common = options.repair.common;
        // Tcl set_dont_use updates Resizer's set, not LibertyCell::dontUse().
        // Carry it into Sizer-owned searches without duplicating parsing or
        // changing the Liberty model. The input script has finished here.
        auto* network = sta->getDbNetwork();
        auto* resizer = session.design().getResizer();
        for (auto* lib : block->getDataBase()->getLibs()) {
            for (auto* master : lib->getMasters()) {
                auto* cell = network->libertyCell(network->dbToSta(master));
                if (cell && resizer->dontUse(cell)) {
                    runtime.constraints.excluded_masters.push_back(master);
                }
            }
        }
        for (auto* inst : block->getInsts()) {
            if (inst->isDoNotTouch()) {
                runtime.constraints.excluded_instances.push_back(inst);
            }
        }
        runtime.prepare = [this]() {
            if (options.inputs.global_routing && !session.hasExtractedParasitics()) {
                session.suspendIncrementalGr();
            }
            legalizeRepairPlacement(block, session.design().getOpendp(),
                                    runtime.constraints.excluded_instances, false,
                                    options.legalizer, options.dp_padding);
        };
        runtime.place_new_instance = [this](odb::dbInst* inst) {
            session.placeNewInstance(inst);
        };
        auto* top = sta->network()->cell(sta->network()->topInstance());
        sta->cmdSdc()->fanoutLimit(top, sta::MinMax::max(), limit, has_limit);
        // A convenience default must never relax an input SDC constraint.
        sta->setFanoutLimit(top, sta::MinMax::max(),
                            has_limit ? std::min(limit, float(common.max_fanout))
                                      : common.max_fanout,
                            sta->cmdSdc());
        if (!preplace) {
            session.initializeParasitics();
            if (midplace) {
                const std::string clocks = session.command({"all_clocks"});
                if (!clocks.empty()) {
                    session.command({"unset_propagated_clock", clocks});
                }
                refresh();
            } else if (session.hasExtractedParasitics()) {
                refresh();
            } else {
                // Skip startup full-chip re-legalization when the input DEF is
                // already strictly legal (e.g. Hold-only reading a dense Setup
                // Sizer DEF where ConeOpt adapted right_pad 1 -> 0). Forcing
                // dp_padding=1 on entry would scramble tens of thousands of
                // cells before Stage::Hold or UsefulSkew even begins.
                bool input_legal = false;
                if (!block->getRows().empty()) {
                    try {
                        session.design().getOpendp()->checkPlacement(false);
                        input_legal = true;
                    } catch (const std::exception&) {
                        input_legal = false;
                    }
                }
                if (input_legal) {
                    spdlog::info("Input placement passed check_placement; "
                                 "skipping startup re-legalization");
                    refresh();
                } else {
                    placeAndRefresh();
                }
            }
        } else if (session.hasExtractedParasitics()) {
            throw std::invalid_argument(
                "preplace uses zero wire RC, without SPEF or global routing");
        }
    }

    bool hasOptimizationStageAfter(size_t index) const {
        for (size_t next = index + 1; next < options.stages.size(); ++next) {
            if (options.stages[next] != Stage::Legalize) {
                return true;
            }
        }
        return false;
    }

    void runBuffer(Stage strategy, size_t stage_index) {
        BufferRuntime buffer_runtime;
        static_cast<RepairRuntime&>(buffer_runtime) = runtime;
        if (strategy == Stage::Pbbi) {
            report("pbbi", BufferRepairer::run(
                               block, sta, refresh, session.design().getResizer(),
                               options.repair.pbbiOptions(), buffer_runtime));
            return;
        }
        if (strategy == Stage::Vg) {
            report("vg", BufferRepairer::run(
                             block, sta, refresh, session.design().getResizer(),
                             options.repair.vgOptions(), buffer_runtime));
            return;
        }
        if (strategy == Stage::Gobi) {
            report("gobi", BufferRepairer::run(
                               block, sta, refresh, session.design().getResizer(),
                               options.repair.gobiOptions(), buffer_runtime));
            return;
        }
        auto path = options.repair.pathOptions();
        const auto report_path = [&](const BufferRepairResult& result) {
            report("path", result);
            spdlog::debug("Path work: candidates={:.3f}s prepare={:.3f}s "
                          "refresh={:.3f}s measure={:.3f}s final={:.3f}s "
                          "refreshes={} rollback_refreshes={}",
                          result.candidate_ms / 1000, result.prepare_ms / 1000,
                          result.refresh_ms / 1000, result.measure_ms / 1000,
                          result.final_placement.elapsed_ms / 1000, result.refreshes,
                          result.rollback_refreshes);
            spdlog::debug("Path candidates breakdown: path_sampling={:.3f}s "
                          "tree_planning_prediction={:.3f}s",
                          result.search.sampling_ms / 1000, result.search.tree_ms / 1000);
            if (path.search_patience) {
                spdlog::debug("Path search patience: remaining={:.3f}/{} exhausted={}",
                              result.remaining_patience, *path.search_patience,
                              result.stopped_on_low_progress);
            }
        };
        buffer_runtime.trial_observer = [](unsigned index,
                                           const BufferTrialResult& trial) {
            if (trial.rejection_reasons.empty()) {
                spdlog::info("Path commit: trial={} buffers=+{} WNS={:.6f}ns "
                             "TNS={:.6f}ns provisional={}",
                             index, trial.buffers, double(trial.after.setup_wns) * 1e9,
                             double(trial.after.setup_tns) * 1e9,
                             trial.placement_provisional);
            }
            if (!spdlog::should_log(spdlog::level::debug)) {
                return;
            }
            spdlog::debug(
                "Path trial {}: accepted={} buffers={} provisional={} "
                "full_rc_rechecked={} metrics_complete={} reasons=[{}]; global gain "
                "WNS={:+.6f}ns "
                "TNS={:+.6f}ns; objective gain WNS={:+.6f}ns TNS={:+.6f}ns; "
                "required gain WNS={:.6f}ns TNS={:.6f}ns; "
                "prepare={:.1f}ms refresh={:.1f}ms measure={:.1f}ms",
                index, trial.rejection_reasons.empty(), trial.buffers,
                trial.placement_provisional, trial.rechecked_full_rc,
                trial.metrics_complete, fmt::join(trial.rejection_reasons, ","),
                (double(trial.after.setup_wns) - trial.before.setup_wns) * 1e9,
                (double(trial.after.setup_tns) - trial.before.setup_tns) * 1e9,
                (trial.objective_wns_after - trial.objective_wns_before) * 1e9,
                (trial.objective_tns_after - trial.objective_tns_before) * 1e9,
                trial.required_wns_gain * 1e9, trial.required_tns_gain * 1e9,
                trial.prepare_ms, trial.refresh_ms, trial.measure_ms);
            for (const auto& candidate : trial.candidates) {
                spdlog::debug("Path candidate: trial={} net={} master={} driver={} "
                              "loads={} planned_buffers={} position=({}, {}) "
                              "generation={}",
                              index, candidate.net, candidate.master,
                              candidate.driver_master.empty() ? "-"
                                                              : candidate.driver_master,
                              candidate.loads, candidate.planned_buffers, candidate.x,
                              candidate.y, candidate.generation);
            }
        };
        buffer_runtime.event_observer = logBufferEvent;
        if (path.incremental_parasitics) {
            PlacementParasiticUpdater incremental(
                block, sta, session.design().getResizer()->getEstimateParasitics());
            buffer_runtime.verification_refresh = refresh;
            buffer_runtime.incremental_verification = [&]() {
                incremental.verifyTiming();
            };
            buffer_runtime.analysis_changes = [&]() {
                return incremental.takeAnalysisChanges();
            };
            report_path(BufferRepairer::run(
                               block, sta,
                               [&]() {
                                   session.reconnectSupplies();
                                   incremental.updateVerified();
                               },
                               session.design().getResizer(), path, buffer_runtime));
            const auto& stats = incremental.statistics();
            spdlog::debug("Path incremental update: geometry={:.3f}s RC={:.3f}s "
                          "STA={:.3f}s updates={} verifications={}",
                          stats.geometry_ms / 1000, stats.rc_ms / 1000,
                          stats.sta_ms / 1000, stats.updates, stats.verifications);
        } else {
            if (path.verification == PathVerification::Final) {
                if (options.inputs.global_routing) {
                    if (!path.rollback_on_final_placement &&
                        !hasOptimizationStageAfter(stage_index)) {
                        buffer_runtime.verification_refresh = [this]() {
                            session.refreshPlacementQuick();
                        };
                    } else {
                        buffer_runtime.verification_refresh = [this]() {
                            session.refreshFullGlobalRouting();
                        };
                    }
                } else {
                    buffer_runtime.verification_refresh = refresh;
                }
            }
            report_path(BufferRepairer::run(block, sta, refresh,
                                            session.design().getResizer(), path,
                                            buffer_runtime));
        }
    }

    void buildMidplaceSpatialHfnTrees() {
        auto* network = sta->getDbNetwork();
        struct BufChoice {
            odb::dbMaster* master = nullptr;
            double r_drv = 0.0;
            double in_cap = 0.0;
            double intrinsic = 0.0;
            double trunk_delay = 0.0;
            double leaf_delay = 0.0;
        };
        auto* resizer = session.design().getResizer();
        std::vector<BufChoice> raw_bufs;
        for (auto* lib : block->getDataBase()->getLibs()) {
            for (auto* master : lib->getMasters()) {
                auto* cell = network->libertyCell(network->dbToSta(master));
                if (!master->isFrozen() || !master->isCore() || !cell ||
                    cell->dontUse() || !cell->isBuffer() ||
                    (resizer && resizer->dontUse(cell)) ||
                    std::find(runtime.constraints.excluded_masters.begin(),
                              runtime.constraints.excluded_masters.end(),
                              master) != runtime.constraints.excluded_masters.end()) {
                    continue;
                }
                sta::LibertyPort* in_port = nullptr;
                sta::LibertyPort* out_port = nullptr;
                cell->bufferPorts(in_port, out_port);
                if (!in_port || !out_port) {
                    continue;
                }
                const double r_drv = out_port->driveResistance();
                const double in_cap = in_port->capacitance();
                const double intrinsic =
                    static_cast<double>(out_port->intrinsicDelay(sta));
                if (!std::isfinite(r_drv) || r_drv <= 0.0 ||
                    !std::isfinite(in_cap) || in_cap <= 0.0 ||
                    !std::isfinite(intrinsic) || intrinsic <= 0.0) {
                    continue;
                }
                raw_bufs.push_back({master, r_drv, in_cap, intrinsic, 0.0, 0.0});
            }
        }
        if (raw_bufs.empty()) {
            spdlog::warn("midplace-hfn: no usable buffer masters found");
            return;
        }
        // Filter out delay cells purely by Liberty physics (intrinsic delay >
        // 3x minimum normal buffer delay) without relying on cell name patterns.
        double min_intrinsic = raw_bufs.front().intrinsic;
        for (const auto& b : raw_bufs) {
            min_intrinsic = std::min(min_intrinsic, b.intrinsic);
        }
        std::vector<BufChoice> bufs;
        bufs.reserve(raw_bufs.size());
        for (const auto& b : raw_bufs) {
            if (b.intrinsic <= 3.0 * min_intrinsic) {
                bufs.push_back(b);
            }
        }
        if (bufs.empty()) {
            bufs = std::move(raw_bufs);
        }
        // Calibrate representative trunk/leaf loads and upstream driver
        // resistance directly from the library's median buffer pin cap and
        // drive resistance so buffer selection is technology-node agnostic.
        std::vector<double> caps, rdrvs;
        caps.reserve(bufs.size());
        rdrvs.reserve(bufs.size());
        for (const auto& b : bufs) {
            caps.push_back(b.in_cap);
            rdrvs.push_back(b.r_drv);
        }
        std::sort(caps.begin(), caps.end());
        std::sort(rdrvs.begin(), rdrvs.end());
        const double med_in_cap = caps[caps.size() / 2];
        const double med_r_drv = rdrvs[rdrvs.size() / 2];
        const double trunk_load = 100.0 * med_in_cap;
        const double leaf_load = 25.0 * med_in_cap;
        const double upstream_r = 2.0 * med_r_drv;
        for (auto& b : bufs) {
            b.trunk_delay = b.intrinsic + b.r_drv * trunk_load;
            b.leaf_delay =
                b.intrinsic + b.r_drv * leaf_load + upstream_r * b.in_cap;
        }
        // Trunk buffer: fastest stage delay at heavy trunk load.
        const BufChoice trunk_choice = *std::min_element(
            bufs.begin(), bufs.end(),
            [](const BufChoice& a, const BufChoice& b) {
                if (a.trunk_delay != b.trunk_delay) {
                    return a.trunk_delay < b.trunk_delay;
                }
                return a.master->getName() < b.master->getName();
            });
        // Leaf buffer: smallest-area compact buffer (<= 55% of trunk footprint)
        // within 1.55x of best delay at a local leaf cluster load, avoiding
        // severe area bloat in dense datapaths while keeping leaf slew tight.
        // Falls back to unconstrained area if no compact buffer exists.
        double min_leaf_delay = bufs.front().leaf_delay;
        for (const auto& b : bufs) {
            min_leaf_delay = std::min(min_leaf_delay, b.leaf_delay);
        }
        const auto master_area = [](odb::dbMaster* m) {
            return uint64_t(m->getWidth()) * m->getHeight();
        };
        const uint64_t trunk_area = master_area(trunk_choice.master);
        const uint64_t max_compact_leaf_area = (trunk_area * 55) / 100;
        BufChoice leaf_choice = trunk_choice;
        bool has_leaf = false;
        auto pick_leaf = [&](uint64_t area_cap, double delay_mult) {
            for (const auto& b : bufs) {
                if (b.leaf_delay > min_leaf_delay * delay_mult) {
                    continue;
                }
                if (area_cap > 0 && master_area(b.master) > area_cap) {
                    continue;
                }
                if (!has_leaf ||
                    master_area(b.master) < master_area(leaf_choice.master) ||
                    (master_area(b.master) == master_area(leaf_choice.master) &&
                     b.leaf_delay < leaf_choice.leaf_delay)) {
                    leaf_choice = b;
                    has_leaf = true;
                }
            }
        };
        pick_leaf(max_compact_leaf_area, 1.55);
        if (!has_leaf) {
            pick_leaf(0, 1.55);
        }

        const std::unordered_set<odb::dbInst*> excluded_insts(
            runtime.constraints.excluded_instances.begin(),
            runtime.constraints.excluded_instances.end());
        const odb::Rect core = block->getCoreArea();
        const int dbu = std::max(1, block->getDbUnitsPerMicron());
        const auto clamp_core = [&](int x, int y) -> BufferLocation {
            return {std::clamp(x, core.xMin(), core.xMax()),
                    std::clamp(y, core.yMin(), core.yMax())};
        };
        const auto obj_center = [&](odb::dbObject* obj) -> std::pair<int, int> {
            if (obj->getObjectType() == odb::dbITermObj) {
                auto* iterm = static_cast<odb::dbITerm*>(obj);
                auto* inst = iterm->getInst();
                const odb::Rect box = inst->getBBox()->getBox();
                return {(box.xMin() + box.xMax()) / 2,
                        (box.yMin() + box.yMax()) / 2};
            }
            if (obj->getObjectType() == odb::dbBTermObj) {
                auto* bterm = static_cast<odb::dbBTerm*>(obj);
                const odb::Rect box = bterm->getBBox();
                return {(box.xMin() + box.xMax()) / 2,
                        (box.yMin() + box.yMax()) / 2};
            }
            return {(core.xMin() + core.xMax()) / 2,
                    (core.yMin() + core.yMax()) / 2};
        };

        // Precompute per-net load counts so we can promote cascade-HFN loads
        // (e.g., an inverter or gate that itself drives a high-fanout net).
        // Anchor spatial cluster span to standard-cell row height so HPWL
        // partitioning scales naturally across process nodes.
        int64_t row_h = 0;
        for (auto* row : block->getRows()) {
            if (row && row->getSite() && row->getSite()->getHeight() > 0) {
                row_h = row->getSite()->getHeight();
                break;
            }
        }
        if (row_h <= 0) {
            row_h = std::max<int64_t>(1, leaf_choice.master->getHeight());
        }
        constexpr size_t kHfnNetThreshold = 32;
        constexpr size_t kLeafMaxFanout = 18;
        constexpr size_t kTrunkMaxFanout = 12;
        constexpr size_t kCascadeHfnThreshold = 24;
        const int64_t kLeafMaxHpwl = int64_t(285) * row_h;
        const int64_t kTrunkMaxHpwl = int64_t(500) * row_h;

        auto collect_driver_and_loads =
            [](odb::dbNet* net, odb::dbObject*& driver,
               std::vector<odb::dbObject*>& loads) -> bool {
            driver = nullptr;
            loads.clear();
            for (auto* iterm : net->getITerms()) {
                const auto io = iterm->getIoType();
                if (io == odb::dbIoType::OUTPUT) {
                    if (driver) {
                        return false;
                    }
                    driver = iterm;
                } else if (io == odb::dbIoType::INPUT) {
                    loads.push_back(iterm);
                } else {
                    return false;
                }
            }
            for (auto* bterm : net->getBTerms()) {
                const auto io = bterm->getIoType();
                if (io == odb::dbIoType::INPUT) {
                    if (driver) {
                        return false;
                    }
                    driver = bterm;
                } else if (io == odb::dbIoType::OUTPUT) {
                    loads.push_back(bterm);
                } else {
                    return false;
                }
            }
            return driver != nullptr;
        };

        std::unordered_map<odb::dbNet*, size_t> initial_load_counts;
        std::vector<odb::dbNet*> hfn_nets;
        for (auto* net : block->getNets()) {
            if (net->isSpecial() || net->getSigType().isSupply() ||
                net->isDoNotTouch() ||
                sta->isClock(network->dbToSta(net), sta->cmdMode())) {
                continue;
            }
            odb::dbObject* drv = nullptr;
            std::vector<odb::dbObject*> net_loads;
            if (!collect_driver_and_loads(net, drv, net_loads)) {
                continue;
            }
            if (drv->getObjectType() == odb::dbITermObj &&
                excluded_insts.count(
                    static_cast<odb::dbITerm*>(drv)->getInst())) {
                continue;
            }
            initial_load_counts[net] = net_loads.size();
            if (net_loads.size() > kHfnNetThreshold) {
                hfn_nets.push_back(net);
            }
        }
        if (hfn_nets.empty()) {
            return;
        }
        std::sort(hfn_nets.begin(), hfn_nets.end(),
                  [&](odb::dbNet* a, odb::dbNet* b) {
                      const size_t ca = initial_load_counts[a];
                      const size_t cb = initial_load_counts[b];
                      if (ca != cb) {
                          return ca > cb;
                      }
                      return a->getName() < b->getName();
                  });

        struct PlacedPin {
            odb::dbObject* pin = nullptr;
            int x = 0;
            int y = 0;
            uint32_t id = 0;
        };
        std::function<void(std::vector<PlacedPin>&, size_t, size_t, size_t,
                           int64_t, std::vector<std::vector<PlacedPin>>&)>
            partition_rec = [&](std::vector<PlacedPin>& items, size_t begin,
                                size_t end, size_t max_group, int64_t max_hpwl,
                                std::vector<std::vector<PlacedPin>>& out) {
                const size_t n = end - begin;
                if (n == 0) {
                    return;
                }
                int min_x = items[begin].x, max_x = items[begin].x;
                int min_y = items[begin].y, max_y = items[begin].y;
                for (size_t i = begin + 1; i < end; ++i) {
                    min_x = std::min(min_x, items[i].x);
                    max_x = std::max(max_x, items[i].x);
                    min_y = std::min(min_y, items[i].y);
                    max_y = std::max(max_y, items[i].y);
                }
                const int64_t dx = int64_t(max_x) - min_x;
                const int64_t dy = int64_t(max_y) - min_y;
                if (n <= max_group && (n <= 4 || dx + dy <= max_hpwl)) {
                    out.emplace_back(items.begin() + begin,
                                     items.begin() + end);
                    return;
                }
                const bool split_x = (dx >= dy);
                const size_t mid = begin + n / 2;
                std::nth_element(
                    items.begin() + begin, items.begin() + mid,
                    items.begin() + end,
                    [split_x](const PlacedPin& a, const PlacedPin& b) {
                        const int pa = split_x ? a.x : a.y;
                        const int pb = split_x ? b.x : b.y;
                        if (pa != pb) {
                            return pa < pb;
                        }
                        const int sa = split_x ? a.y : a.x;
                        const int sb = split_x ? b.y : b.x;
                        if (sa != sb) {
                            return sa < sb;
                        }
                        return a.id < b.id;
                    });
                partition_rec(items, begin, mid, max_group, max_hpwl, out);
                partition_rec(items, mid, end, max_group, max_hpwl, out);
            };

        const auto insert_cluster =
            [&](odb::dbNet* net, const std::vector<PlacedPin>& cluster,
                odb::dbMaster* master, int& out_x,
                int& out_y) -> odb::dbITerm* {
            int64_t sx = 0, sy = 0;
            std::vector<odb::dbObject*> pins;
            pins.reserve(cluster.size());
            for (const auto& item : cluster) {
                sx += item.x;
                sy += item.y;
                pins.push_back(item.pin);
            }
            const BufferLocation loc = clamp_core(
                int(sx / int64_t(cluster.size())),
                int(sy / int64_t(cluster.size())));
            out_x = loc.x;
            out_y = loc.y;
            BufferInsertionOptions opts;
            opts.location = loc;
            opts.buffer_name_prefix = "midhfn";
            opts.net_name_prefix = "midhfn_net";
            auto res = OpenDbBufferInserter::insertBufferBeforeLoads(
                net, pins, master, opts);
            if (!res) {
                throw std::runtime_error("midplace-hfn: " + res.message);
            }
            return res.input_pin;
        };

        const auto is_cascade_hfn_sink = [&](odb::dbObject* obj) -> bool {
            if (obj->getObjectType() != odb::dbITermObj) {
                return false;
            }
            auto* iterm = static_cast<odb::dbITerm*>(obj);
            auto* inst = iterm->getInst();
            for (auto* pin : inst->getITerms()) {
                if (pin->getIoType() == odb::dbIoType::OUTPUT) {
                    if (auto* out_net = pin->getNet()) {
                        auto it = initial_load_counts.find(out_net);
                        if (it != initial_load_counts.end() &&
                            it->second >= kCascadeHfnThreshold) {
                            return true;
                        }
                    }
                }
            }
            return false;
        };

        unsigned nets_rebuilt = 0;
        unsigned bufs_inserted = 0;
        unsigned max_depth = 0;
        EcoTransaction tx(block);
        for (auto* net : hfn_nets) {
            odb::dbObject* driver = nullptr;
            std::vector<odb::dbObject*> net_loads;
            if (!collect_driver_and_loads(net, driver, net_loads) ||
                net_loads.size() <= kLeafMaxFanout) {
                continue;
            }
            std::vector<PlacedPin> normal_loads;
            std::vector<PlacedPin> priority_loads;
            normal_loads.reserve(net_loads.size());
            uint32_t seq_id = 0;
            for (auto* load : net_loads) {
                const auto [lx, ly] = obj_center(load);
                PlacedPin pp{load, lx, ly, seq_id++};
                if (is_cascade_hfn_sink(load)) {
                    priority_loads.push_back(pp);
                } else {
                    normal_loads.push_back(pp);
                }
            }

            std::vector<PlacedPin> level_nodes;
            unsigned depth = 0;
            if (!normal_loads.empty()) {
                std::vector<std::vector<PlacedPin>> leaf_clusters;
                partition_rec(normal_loads, 0, normal_loads.size(),
                              kLeafMaxFanout, kLeafMaxHpwl, leaf_clusters);
                level_nodes.reserve(leaf_clusters.size());
                uint32_t next_id = 0;
                for (const auto& cluster : leaf_clusters) {
                    int cx = 0, cy = 0;
                    auto* in_pin = insert_cluster(net, cluster,
                                                  leaf_choice.master, cx, cy);
                    level_nodes.push_back({in_pin, cx, cy, next_id++});
                    ++bufs_inserted;
                }
                depth = 1;
                while (level_nodes.size() > kTrunkMaxFanout) {
                    std::vector<std::vector<PlacedPin>> trunk_clusters;
                    partition_rec(level_nodes, 0, level_nodes.size(),
                                  kTrunkMaxFanout, kTrunkMaxHpwl,
                                  trunk_clusters);
                    std::vector<PlacedPin> next_level;
                    next_level.reserve(trunk_clusters.size());
                    uint32_t tid = 0;
                    for (const auto& cluster : trunk_clusters) {
                        int cx = 0, cy = 0;
                        auto* in_pin = insert_cluster(
                            net, cluster, trunk_choice.master, cx, cy);
                        next_level.push_back({in_pin, cx, cy, tid++});
                        ++bufs_inserted;
                    }
                    level_nodes = std::move(next_level);
                    ++depth;
                }
            }

            // If there are many cascade-HFN priority sinks (e.g., 40+ decoder
            // gates on a wide bus), cluster them into a shallow trunk layer so
            // the root buffer never exceeds kTrunkMaxFanout.
            std::vector<PlacedPin> priority_nodes = std::move(priority_loads);
            while (priority_nodes.size() > 4) {
                std::vector<std::vector<PlacedPin>> prio_clusters;
                partition_rec(priority_nodes, 0, priority_nodes.size(),
                              kTrunkMaxFanout, kTrunkMaxHpwl, prio_clusters);
                std::vector<PlacedPin> next_prio;
                next_prio.reserve(prio_clusters.size());
                uint32_t pid = 0;
                for (const auto& cluster : prio_clusters) {
                    int cx = 0, cy = 0;
                    auto* in_pin = insert_cluster(
                        net, cluster, trunk_choice.master, cx, cy);
                    next_prio.push_back({in_pin, cx, cy, pid++});
                    ++bufs_inserted;
                }
                priority_nodes = std::move(next_prio);
                depth = std::max(depth, 1u);
            }

            // Merge remaining top-level nodes and ensure root fanout stays
            // strictly <= kTrunkMaxFanout.
            std::vector<PlacedPin> top_nodes = std::move(level_nodes);
            for (const auto& item : priority_nodes) {
                top_nodes.push_back(item);
            }
            while (top_nodes.size() > kTrunkMaxFanout) {
                std::vector<std::vector<PlacedPin>> top_clusters;
                partition_rec(top_nodes, 0, top_nodes.size(), kTrunkMaxFanout,
                              kTrunkMaxHpwl, top_clusters);
                std::vector<PlacedPin> next_top;
                next_top.reserve(top_clusters.size());
                uint32_t tid = 0;
                for (const auto& cluster : top_clusters) {
                    int cx = 0, cy = 0;
                    auto* in_pin = insert_cluster(
                        net, cluster, trunk_choice.master, cx, cy);
                    next_top.push_back({in_pin, cx, cy, tid++});
                    ++bufs_inserted;
                }
                top_nodes = std::move(next_top);
                ++depth;
            }

            // Protect weak root drivers (e.g., DFFQX0P5 or small gates) with a
            // single root trunk buffer placed right at the driver.
            double drv_r = 0.0;
            if (driver->getObjectType() == odb::dbITermObj) {
                auto* drv_iterm = static_cast<odb::dbITerm*>(driver);
                if (auto* lp = network->libertyPort(network->dbToSta(drv_iterm))) {
                    drv_r = lp->driveResistance();
                }
            }
            const size_t root_fanout = top_nodes.size();
            const bool weak_driver =
                (drv_r <= 0.0) || (drv_r > trunk_choice.r_drv * 2.5);
            if (root_fanout > 2 && (weak_driver || root_fanout > 6)) {
                std::vector<odb::dbObject*> root_loads;
                root_loads.reserve(root_fanout);
                for (const auto& item : top_nodes) {
                    root_loads.push_back(item.pin);
                }
                const auto [dx, dy] = obj_center(driver);
                BufferInsertionOptions opts;
                opts.location = clamp_core(dx, dy);
                opts.buffer_name_prefix = "midhfn_root";
                opts.net_name_prefix = "midhfn_rnet";
                auto res = OpenDbBufferInserter::insertBufferBeforeLoads(
                    net, root_loads, trunk_choice.master, opts);
                if (!res) {
                    throw std::runtime_error("midplace-hfn root: " +
                                             res.message);
                }
                ++bufs_inserted;
                ++depth;
            }
            max_depth = std::max(max_depth, depth);
            ++nets_rebuilt;
        }
        tx.commit();
        spdlog::info(
            "midplace-hfn: rebuilt {} high-fanout nets with {} buffers "
            "(max_depth={}, leaf={}, trunk={})",
            nets_rebuilt, bufs_inserted, max_depth,
            leaf_choice.master->getName(), trunk_choice.master->getName());
    }

    void runFanout() {
        odb::dbMaster* buffer = nullptr;
        for (auto* lib : block->getDataBase()->getLibs()) {
            for (auto* master : lib->getMasters()) {
                auto* cell = sta->getDbNetwork()->libertyCell(
                    sta->getDbNetwork()->dbToSta(master));
                if (!master->isFrozen() || !master->isCore() || !cell ||
                    cell->dontUse() || !cell->isBuffer() ||
                    std::find(runtime.constraints.excluded_masters.begin(),
                              runtime.constraints.excluded_masters.end(),
                              master) != runtime.constraints.excluded_masters.end()) {
                    continue;
                }
                const auto area = [](auto* m) {
                    return uint64_t(m->getWidth()) * m->getHeight();
                };
                if (!buffer || area(master) < area(buffer) ||
                    (area(master) == area(buffer) &&
                     master->getName() < buffer->getName())) {
                    buffer = master;
                }
            }
        }
        if (!buffer) {
            throw std::runtime_error("no usable buffer master for fanout repair");
        }
        FanoutRepairOptions fanout;
        fanout.max_fanout = options.repair.common.max_fanout;
        if (has_limit) {
            fanout.max_fanout =
                std::min(fanout.max_fanout, unsigned(std::max(0.0f, limit)));
        }
        for (auto* net : block->getNets()) {
            if (sta->isClock(sta->getDbNetwork()->dbToSta(net), sta->cmdMode())) {
                fanout.excluded_nets.push_back(net);
            }
        }
        const auto result = FanoutRepairer::run(block, buffer, fanout);
        if (!result) {
            throw std::runtime_error("fanout: " + result.message);
        }
        placeAndRefresh();
        spdlog::info("Fanout repair inserted {} buffers",
                     result.inserted_buffers.size());
    }

    bool legalizeAndDetectMove() {
        std::vector<std::tuple<unsigned, int, int, odb::dbOrientType>> before;
        before.reserve(block->getInsts().size());
        for (auto* inst : block->getInsts()) {
            int x = 0;
            int y = 0;
            inst->getLocation(x, y);
            before.emplace_back(inst->getId(), x, y, inst->getOrient());
        }
        runtime.prepare();
        if (before.size() != block->getInsts().size()) {
            return true;
        }
        size_t idx = 0;
        for (auto* inst : block->getInsts()) {
            int x = 0;
            int y = 0;
            inst->getLocation(x, y);
            const auto& [id, bx, by, bo] = before[idx++];
            if (id != inst->getId() || x != bx || y != by || inst->getOrient() != bo) {
                return true;
            }
        }
        return false;
    }

    void execute(Stage stage, size_t stage_index) {
        if (stage != Stage::Legalize) {
            last_cone_opt_legalized_ = false;
            last_cone_opt_pad_sites_ = 0;
        }
        switch (stage) {
        case Stage::Drv:
            report("drv", DrvRepairer::run(block, sta, refresh,
                                           options.repair.drvOptions(), runtime));
            break;
        case Stage::Setup:
            report("setup", SetupRepairer::run(block, sta, refresh,
                                               options.repair.setupOptions(), runtime));
            break;
        case Stage::FwdSlew: {
            const bool gr_mode =
                options.inputs.global_routing && !session.hasExtractedParasitics();
            const bool was_gr_clean = session.isGrClean();
            IncrementalAbacus fwd_abacus;
            std::unordered_map<uint32_t, odb::dbMaster*> orig_masters;
            const bool use_inc_abacus =
                gr_mode && was_gr_clean && !preplace &&
                fwd_abacus.init(block, runtime.constraints.excluded_instances,
                                options.dp_padding);
            if (use_inc_abacus) {
                orig_masters.reserve(block->getInsts().size());
                for (auto* inst : block->getInsts()) {
                    if (inst && inst->getMaster()) {
                        orig_masters.emplace(inst->getId(), inst->getMaster());
                    }
                }
            }
            if (gr_mode) {
                session.suspendIncrementalGr();
            }
            SensitivitySetupOptions fwd_options;
            fwd_options.common = options.repair.common;
            fwd_options.side_load_slack_margin =
                options.repair.common.load_downsize_slack_margin;
            fwd_options.run_timing_tiers = false;
            fwd_options.final_legalize = (!preplace && !use_inc_abacus);
            const auto res = SensitivitySetupRepairer::run(
                block, sta, [this]() { session.refreshTimingOnly(); }, fwd_options,
                runtime);
            report("fwd-slew", res);
            const bool next_is_ord =
                (stage_index + 1 < options.stages.size() &&
                 (options.stages[stage_index + 1] == Stage::OrdDesign ||
                  options.stages[stage_index + 1] == Stage::OrdSetup));
            const unsigned total_edits = res.fwd_slew_resized + res.resized_cells;
            if (gr_mode) {
                if (total_edits == 0 && was_gr_clean) {
                    session.resumeIncrementalGr();
                    session.markGrClean();
                } else if (total_edits > 0 && use_inc_abacus) {
                    std::vector<odb::dbInst*> resized_insts;
                    bool ok = true;
                    for (auto* inst : block->getInsts()) {
                        if (!inst || !inst->getMaster()) {
                            continue;
                        }
                        const auto it = orig_masters.find(inst->getId());
                        if (it == orig_masters.end()) {
                            ok = false;
                            break;
                        }
                        if (it->second != inst->getMaster()) {
                            resized_insts.push_back(inst);
                            const int old_w =
                                static_cast<int>(it->second->getWidth());
                            const int new_w =
                                static_cast<int>(inst->getMaster()->getWidth());
                            if (new_w != old_w &&
                                !fwd_abacus.resizeCell(inst, new_w)) {
                                ok = false;
                                break;
                            }
                        }
                    }
                    std::vector<odb::dbInst*> moved_insts;
                    if (ok) {
                        fwd_abacus.applyPendingToDb(&moved_insts);
                        ok = fwd_abacus.verifyLegal();
                    }
                    if (ok) {
                        try {
                            session.design().getOpendp()->checkPlacement(false);
                        } catch (const std::exception& err) {
                            spdlog::warn(
                                "fwd-slew: incremental Abacus check_placement "
                                "failed ({}); falling back to full legalize",
                                err.what());
                            ok = false;
                        }
                    }
                    if (ok) {
                        session.resumeIncrementalGr();
                        std::vector<odb::dbInst*> dirty_insts = resized_insts;
                        dirty_insts.insert(dirty_insts.end(),
                                           moved_insts.begin(), moved_insts.end());
                        session.markInstancesDirtyForIncrementalGr(dirty_insts);
                        session.refresh();
                        session.markGrClean();
                        const double dbu = std::max(
                            1.0, double(block->getDbUnitsPerMicron()));
                        spdlog::info(
                            "fwd-slew: incremental Abacus legalized "
                            "({} resized, {} moved, max_disp={:.2f}um) "
                            "+ incremental GR refresh",
                            resized_insts.size(), moved_insts.size(),
                            fwd_abacus.maxDisplacementDbu() / dbu);
                    } else {
                        runtime.prepare();
                        if (!next_is_ord) {
                            session.refreshFullGlobalRouting();
                        }
                    }
                } else if (!next_is_ord) {
                    session.refreshFullGlobalRouting();
                }
            } else if (total_edits > 0) {
                refresh();
            }
            break;
        }
        case Stage::SensSetup: {
            if (options.inputs.global_routing && !session.hasExtractedParasitics()) {
                session.suspendIncrementalGr();
            }
            SensitivitySetupOptions sens_options;
            sens_options.common = options.repair.common;
            sens_options.side_load_slack_margin =
                options.repair.common.load_downsize_slack_margin;
            report("sens-setup",
                   SensitivitySetupRepairer::run(
                       block, sta, [this]() { session.refreshTimingOnly(); },
                       sens_options, runtime));
            if (options.inputs.global_routing && !session.hasExtractedParasitics()) {
                session.refreshFullGlobalRouting();
            } else {
                refresh();
            }
            break;
        }
        case Stage::ConeOpt: {
            ConeOptOptions cone_options;
            cone_options.wns_vg_hold_roi = options.repair.wns_vg_hold_roi;
            cone_options.common = options.repair.common;
            cone_options.side_load_slack_margin =
                options.repair.common.load_downsize_slack_margin;
            cone_options.max_area_growth = options.repair.buffer.path.max_area_growth;
            cone_options.max_inserted_buffers =
                options.repair.buffer.max_inserted_buffers;
            cone_options.dap_area_weight = options.repair.buffer.path.dap_area_weight;
            if (options.setup_polish) {
                cone_options.run_zero_disp_prepass = true;
                cone_options.run_wide_band = false;
                cone_options.run_tns_band = true;
                cone_options.run_wns_focus = true;
                cone_options.run_area_recovery = false;
                cone_options.run_post_legalize_polish = true;
                cone_options.zero_disp_max_trials = 25;
                cone_options.tns_band_max_trials = 30;
                cone_options.wns_focus_max_trials = 45;
                cone_options.polish_max_trials = 20;
                cone_options.common.tolerances.check_drv = true;
            }
            if (session.hasExtractedParasitics() &&
                options.inputs.gr_guide.empty()) {
                cone_options.common.actions.buffer = false;
            }
            ConeOptRuntime cone_runtime;
            static_cast<RepairRuntime&>(cone_runtime) = runtime;
            if (!session.hasExtractedParasitics()) {
                cone_runtime.fast_refresh = [this]() {
                    session.refreshTimingOnly();
                };
            }
            session.resetRefreshProfile();
            cone_runtime.incremental_refresh =
                [this](bool update_arrivals, bool update_requireds,
                       bool check_supplies) {
                    session.refreshIncremental(update_arrivals, update_requireds,
                                               check_supplies);
                };
            cone_runtime.reconnect_supplies = [this]() {
                session.reconnectSupplies();
            };
            cone_runtime.refresh_profile_summary = [this]() {
                return session.formatRefreshProfile();
            };
            cone_runtime.authoritative_refresh = [this]() {
                if (options.inputs.global_routing &&
                    !session.hasExtractedParasitics()) {
                    session.refreshFullGlobalRouting();
                } else {
                    refresh();
                }
            };
            cone_runtime.congestion_refresh = [this](int min_iters) {
                if (options.inputs.global_routing &&
                    !session.hasExtractedParasitics()) {
                    session.refreshFullGlobalRouting(min_iters);
                } else {
                    refresh();
                }
            };
            cone_runtime.suspend_incremental_gr = [this]() {
                if (options.inputs.global_routing &&
                    !session.hasExtractedParasitics()) {
                    session.suspendIncrementalGr();
                }
            };
            cone_runtime.resume_incremental_gr = [this]() {
                if (options.inputs.global_routing &&
                    !session.hasExtractedParasitics()) {
                    session.resumeIncrementalGr();
                }
            };
            cone_runtime.parasitics_estimator = session.parasiticsEstimator();
            cone_runtime.set_local_eval_paused = [this](bool paused) {
                session.setLocalEvalPaused(paused);
            };
            cone_runtime.mark_nets_dirty_for_gr =
                [this](const std::vector<odb::dbNet*>& nets, bool created_insts) {
                    session.markNetsDirtyForIncrementalGr(nets, created_insts);
                };
            cone_runtime.drain_dirty_analysis_ids =
                [this](std::unordered_set<uint32_t>& net_ids,
                       std::unordered_set<uint32_t>& inst_ids) {
                    session.drainDirtyAnalysisIds(net_ids, inst_ids);
                };
            cone_runtime.dp_padding = options.dp_padding;
            const auto cone_result =
                ConeOptRepairer::run(block, sta, refresh,
                                     session.design().getResizer(), cone_options,
                                     cone_runtime);
            last_cone_opt_legalized_ = cone_result.final_legalized;
            last_cone_opt_pad_sites_ = cone_result.final_legalized_pad_sites;
            report("cone-opt", cone_result);
            break;
        }
        case Stage::SensPower: {
            if (options.inputs.global_routing && !session.hasExtractedParasitics()) {
                session.suspendIncrementalGr();
            }
            SensitivityPowerOptions sens_power_options;
            sens_power_options.common = options.repair.common;
            sens_power_options.slack_margin = options.repair.power.slack_margin;
            sens_power_options.min_relative_improvement =
                options.repair.power.min_relative_improvement;
            sens_power_options.min_absolute_improvement =
                options.repair.power.min_absolute_improvement;
            report("sens-power",
                   SensitivityPowerRepairer::run(
                       block, sta, [this]() { session.refreshTimingOnly(); },
                       sens_power_options, runtime));
            if (options.inputs.global_routing && !session.hasExtractedParasitics()) {
                session.refreshFullGlobalRouting();
            } else {
                refresh();
            }
            break;
        }
        case Stage::AreaRecovery: {
            AreaRecoveryOptions rec_opts;
            rec_opts.common = options.repair.common;
            rec_opts.recover_vt_leakage = true;
            IncrementalAbacus rec_ab;
            const bool ab_ok = rec_ab.init(
                block, runtime.constraints.excluded_instances,
                options.dp_padding);
            AreaRecoveryRuntime rec_rt;
            rec_rt.base = runtime;
            rec_rt.abacus = ab_ok ? &rec_ab : nullptr;
            rec_rt.refresh = [this](bool) { refresh(); };
            const auto rr =
                AreaRecoveryRepairer::run(block, sta, rec_opts, rec_rt);
            const double dbu = std::max(1.0, double(block->getDbUnitsPerMicron()));
            const double dbu2 = dbu * dbu;
            spdlog::info(
                "area-recovery summary: od={} rsz={} vt={} del_buf={} "
                "area {:.1f}->{:.1f}um2 util {:.1f}%->{:.1f}% ({:.2f}s)",
                rr.overdrive_resized, rr.area_resized, rr.vt_recovered,
                rr.deleted_buffers, rr.area_before / dbu2, rr.area_after / dbu2,
                rr.util_before * 100.0, rr.util_after * 100.0,
                rr.elapsed_ms / 1000.0);
            report("area-recovery", rr);
            break;
        }
        case Stage::Path:
        case Stage::Pbbi:
        case Stage::Vg:
        case Stage::Gobi:
            runBuffer(stage, stage_index);
            break;
        case Stage::Ord:
            report("ord", OrdDrvRepairer::run(block, sta, refresh,
                                              options.repair.drvOptions(), runtime));
            break;
        case Stage::OrdDesign: {
            const bool has_cone_opt_after =
                std::find(options.stages.begin() + static_cast<ptrdiff_t>(stage_index) + 1,
                          options.stages.end(), Stage::ConeOpt) != options.stages.end();
            if (!has_cone_opt_after) {
                runOrdDesign(session, options.repair.ord, placeAndFullRefresh);
                break;
            }
            const bool gr_mode =
                options.inputs.global_routing && !session.hasExtractedParasitics();
            if (gr_mode && !session.isGrClean()) {
                session.refreshFullGlobalRouting();
            }
            sta->checkSlewsPreamble();
            sta->checkCapacitancesPreamble(sta->scenes());
            sta->checkFanoutPreamble();
            const unsigned drv_before =
                sta->maxSlewViolationCount() +
                sta->maxCapacitanceViolationCount() +
                sta->fanoutViolationCount(sta::MinMax::max(), sta->modes());
            const float wns_before = float(sta->worstSlack(sta::MinMax::max()));

            IncrementalAbacus ord_abacus;
            std::unordered_map<uint32_t, std::pair<std::string, int>> pre_insts;
            const bool use_inc_abacus =
                gr_mode && !preplace &&
                ord_abacus.init(block, runtime.constraints.excluded_instances,
                                options.dp_padding);
            if (use_inc_abacus) {
                pre_insts.reserve(block->getInsts().size());
                for (auto* inst : block->getInsts()) {
                    if (inst && inst->getMaster()) {
                        pre_insts.emplace(
                            inst->getId(),
                            std::make_pair(
                                inst->getName(),
                                static_cast<int>(inst->getMaster()->getWidth())));
                    }
                }
            }

            EcoTransaction ord_tx(block);
            auto ord_place_and_refresh = [&]() {
                if (!use_inc_abacus) {
                    placeAndFullRefresh();
                    return;
                }
                session.resumeIncrementalGr();
                unsigned inserted_cnt = 0;
                unsigned resized_cnt = 0;
                bool ok = true;
                size_t matched_pre = 0;
                for (auto* inst : block->getInsts()) {
                    if (!inst || !inst->getMaster()) {
                        continue;
                    }
                    const int cur_w =
                        static_cast<int>(inst->getMaster()->getWidth());
                    const auto it = pre_insts.find(inst->getId());
                    if (it == pre_insts.end()) {
                        int x = 0, y = 0;
                        inst->getLocation(x, y);
                        if (!ord_abacus.insertCell(inst, x, y)) {
                            ok = false;
                            break;
                        }
                        ++inserted_cnt;
                    } else if (it->second.first != inst->getName()) {
                        ok = false;
                        break;
                    } else {
                        ++matched_pre;
                        if (it->second.second != cur_w) {
                            if (!ord_abacus.resizeCell(inst, cur_w)) {
                                ok = false;
                                break;
                            }
                            ++resized_cnt;
                        }
                    }
                }
                if (ok && matched_pre != pre_insts.size()) {
                    ok = false;
                }
                std::vector<odb::dbInst*> moved_insts;
                if (ok) {
                    ord_abacus.applyPendingToDb(&moved_insts);
                    ok = ord_abacus.verifyLegal();
                }
                if (ok) {
                    try {
                        session.design().getOpendp()->checkPlacement(false);
                    } catch (const std::exception& err) {
                        spdlog::warn(
                            "ord-design: incremental Abacus check_placement "
                            "failed ({}); falling back to full legalize + GR",
                            err.what());
                        ok = false;
                    }
                }
                if (ok) {
                    session.markInstancesDirtyForIncrementalGr(moved_insts);
                    session.refresh();
                    session.markGrClean();
                    const double dbu = std::max(
                        1.0, double(block->getDbUnitsPerMicron()));
                    spdlog::info(
                        "ord-design: incremental Abacus legalized "
                        "(+{} bufs, {} resized, {} moved, max_disp={:.2f}um) "
                        "+ incremental GR refresh",
                        inserted_cnt, resized_cnt, moved_insts.size(),
                        ord_abacus.maxDisplacementDbu() / dbu);
                    return;
                }
                placeAndFullRefresh();
            };
            runOrdDesign(session, options.repair.ord, ord_place_and_refresh);
            sta->checkSlewsPreamble();
            sta->checkCapacitancesPreamble(sta->scenes());
            sta->checkFanoutPreamble();
            const unsigned drv_after =
                sta->maxSlewViolationCount() +
                sta->maxCapacitanceViolationCount() +
                sta->fanoutViolationCount(sta::MinMax::max(), sta->modes());
            const float wns_after = float(sta->worstSlack(sta::MinMax::max()));
            const bool sabotaged =
                (drv_before == 0 &&
                 (drv_after > 0 || wns_after < wns_before - 20e-12f)) ||
                (drv_after >= drv_before && wns_after < wns_before - 40e-12f) ||
                (wns_after < wns_before - 120e-12f);
            if (sabotaged) {
                spdlog::warn(
                    "ord-design degraded design (WNS {:.4f}->{:.4f}ns, "
                    "DRV {}->{}); rolling back pre-cone-opt repair_design",
                    double(wns_before) * 1e9, double(wns_after) * 1e9,
                    drv_before, drv_after);
                if (gr_mode) {
                    session.suspendIncrementalGr();
                }
                ord_tx.rollback();
                placeAndFullRefresh();
            } else {
                ord_tx.commit();
            }
            break;
        }
        case Stage::OrdSetup:
            runOrdSetup(session, options.repair.ord, placeAndFullRefresh);
            break;
        case Stage::Power:
            report("power", PowerRepairer::run(block, sta, refresh,
                                               options.repair.powerOptions(), runtime));
            break;
        case Stage::Fanout:
            runFanout();
            break;
        case Stage::Hold: {
            const bool gr_mode =
                options.inputs.global_routing && !session.hasExtractedParasitics();
            if (gr_mode && !session.isGrClean()) {
                session.refreshFullGlobalRouting();
            }
            bool placement_known_legal = false;
            if (!preplace && !block->getRows().empty()) {
                try {
                    session.design().getOpendp()->checkPlacement(false);
                    placement_known_legal = true;
                } catch (const std::exception&) {
                    placement_known_legal = false;
                }
            }

            struct HoldInstSnap {
                std::string name;
                int width = 0;
                int x = 0;
                int y = 0;
            };
            std::unordered_map<uint32_t, HoldInstSnap> pre_insts;
            IncrementalAbacus hold_abacus;
            bool use_inc_abacus =
                !preplace &&
                hold_abacus.init(block, runtime.constraints.excluded_instances,
                                 options.dp_padding);

            if (!preplace && session.hasSeededGlobalRouting()) {
                const double hold_margin_s =
                    sta->units()->timeUnit()->userToSta(
                        options.repair.hold.margin);
                (void)runZeroDispSameFootprintPolish(
                    session, hold_margin_s,
                    runtime.constraints.excluded_instances);
            }

            if (options.repair.hold.useful_skew && use_inc_abacus) {
                UsefulSkewSettings uskew_cfg;
                uskew_cfg.enabled = true;
                uskew_cfg.hold_margin_s =
                    sta->units()->timeUnit()->userToSta(
                        options.repair.hold.margin);
                const auto uskew_res = runDualCornerUsefulSkew(
                    session, uskew_cfg, &hold_abacus,
                    runtime.constraints.excluded_instances, gr_mode);
                if (uskew_res.placement_legalized) {
                    placement_known_legal = true;
                }
            }

            // On dense designs (>88% physical row util), reclaim non-critical
            // whitespace via downsizing BEFORE OpenROAD hold buffering.
            // Buffer deletion is disabled so hold paths are never sped up.
            if (!preplace) {
                const PhysicalUtilization pre_hold_phys =
                    computePhysicalRowUtilization(block);
                if (pre_hold_phys.util > 0.88) {
                    AreaRecoveryOptions hold_ar_opts;
                    hold_ar_opts.common = options.repair.common;
                    hold_ar_opts.run_overdrive_trim = true;
                    hold_ar_opts.run_positive_resize = true;
                    hold_ar_opts.run_delete_buffer = false;
                    hold_ar_opts.recover_vt_leakage = false;
                    hold_ar_opts.max_overdrive_passes = 1u;
                    hold_ar_opts.max_resize_passes = 3u;
                    hold_ar_opts.max_unbuffer_passes = 0u;
                    AreaRecoveryRuntime hold_ar_rt;
                    hold_ar_rt.base = runtime;
                    hold_ar_rt.abacus = use_inc_abacus ? &hold_abacus : nullptr;
                    hold_ar_rt.refresh = [&](bool) {
                        session.refresh();
                        if (gr_mode) {
                            session.markGrClean();
                        }
                    };
                    hold_ar_rt.on_inst_modified = [&](odb::dbInst* inst) {
                        if (gr_mode && inst) {
                            session.markInstancesDirtyForIncrementalGr({inst});
                        }
                    };
                    const auto ar_res = AreaRecoveryRepairer::run(
                        block, sta, hold_ar_opts, hold_ar_rt);
                    if (ar_res.ok &&
                        (ar_res.overdrive_resized + ar_res.area_resized) > 0u) {
                        const PhysicalUtilization post_ar_phys =
                            computePhysicalRowUtilization(block);
                        spdlog::info(
                            "hold: pre-hold area recovery reclaimed whitespace "
                            "(od={}, rsz={}, phys_util={:.1f}%->{:.1f}%)",
                            ar_res.overdrive_resized, ar_res.area_resized,
                            100.0 * pre_hold_phys.util,
                            100.0 * post_ar_phys.util);
                        if (use_inc_abacus) {
                            placement_known_legal = hold_abacus.verifyLegal();
                        }
                    }
                }
            }

            auto snapshot_before_pass = [&]() {
                pre_insts.clear();
                pre_insts.reserve(block->getInsts().size());
                for (auto* inst : block->getInsts()) {
                    if (!inst || !inst->getMaster()) {
                        continue;
                    }
                    int x = 0, y = 0;
                    inst->getLocation(x, y);
                    pre_insts.emplace(
                        inst->getId(),
                        HoldInstSnap{
                            inst->getName(),
                            static_cast<int>(inst->getMaster()->getWidth()),
                            x, y});
                }
            };

            auto hold_place_and_refresh = [&]() {
                std::vector<odb::dbInst*> inserted;
                std::vector<odb::dbInst*> resized;
                std::vector<odb::dbInst*> moved_by_rsz;
                size_t matched_pre = 0;
                bool id_reused_or_removed = false;

                for (auto* inst : block->getInsts()) {
                    if (!inst || !inst->getMaster()) {
                        continue;
                    }
                    const int cur_w =
                        static_cast<int>(inst->getMaster()->getWidth());
                    int cur_x = 0, cur_y = 0;
                    inst->getLocation(cur_x, cur_y);
                    const auto it = pre_insts.find(inst->getId());
                    if (it == pre_insts.end()) {
                        inserted.push_back(inst);
                    } else if (it->second.name != inst->getName()) {
                        id_reused_or_removed = true;
                    } else {
                        ++matched_pre;
                        if (it->second.width != cur_w) {
                            resized.push_back(inst);
                        }
                        if (it->second.x != cur_x || it->second.y != cur_y) {
                            moved_by_rsz.push_back(inst);
                        }
                    }
                }
                if (matched_pre != pre_insts.size()) {
                    id_reused_or_removed = true;
                }

                const bool zero_edits =
                    inserted.empty() && resized.empty() &&
                    moved_by_rsz.empty() && !id_reused_or_removed;
                if (zero_edits && placement_known_legal) {
                    if (gr_mode) {
                        session.resumeIncrementalGr();
                        session.markGrClean();
                    }
                    spdlog::info(
                        "hold: pass made 0 netlist/placement edits; skipping "
                        "legalization");
                    return;
                }

                bool inc_ok = false;
                if (use_inc_abacus && !id_reused_or_removed) {
                    if (gr_mode) {
                        session.resumeIncrementalGr();
                    }
                    hold_abacus.beginTx();
                    bool tx_open = true;
                    bool ok = true;
                    for (auto* inst : inserted) {
                        int x = 0, y = 0;
                        inst->getLocation(x, y);
                        if (!hold_abacus.insertCell(inst, x, y)) {
                            ok = false;
                            break;
                        }
                    }
                    if (ok) {
                        for (auto* inst : resized) {
                            const int cur_w = static_cast<int>(
                                inst->getMaster()->getWidth());
                            if (!hold_abacus.resizeCell(inst, cur_w)) {
                                ok = false;
                                break;
                            }
                        }
                    }
                    if (ok) {
                        for (auto* inst : moved_by_rsz) {
                            int x = 0, y = 0;
                            inst->getLocation(x, y);
                            if (!hold_abacus.moveCell(inst, x, y)) {
                                ok = false;
                                break;
                            }
                        }
                    }
                    std::vector<odb::dbInst*> moved_insts;
                    if (ok) {
                        hold_abacus.applyPendingToDb(&moved_insts);
                        ok = hold_abacus.verifyLegal();
                    }
                    if (ok) {
                        try {
                            session.design().getOpendp()->checkPlacement(false);
                        } catch (const std::exception& err) {
                            spdlog::warn(
                                "hold: incremental Abacus check_placement "
                                "failed ({}); retrying/falling back",
                                err.what());
                            ok = false;
                        }
                    }
                    if (!ok) {
                        hold_abacus.rollbackTx();
                        tx_open = false;
                        if (hold_abacus.rightPadSites() > 0 &&
                            hold_abacus.init(
                                block, runtime.constraints.excluded_instances,
                                /*right_pad_sites=*/0)) {
                            moved_insts.clear();
                            hold_abacus.applyPendingToDb(&moved_insts);
                            ok = hold_abacus.verifyLegal();
                            if (ok) {
                                try {
                                    session.design().getOpendp()->checkPlacement(
                                        false);
                                } catch (const std::exception& err) {
                                    spdlog::warn(
                                        "hold: pad=0 incremental Abacus "
                                        "check_placement failed ({}); falling "
                                        "back to full legalizer",
                                        err.what());
                                    ok = false;
                                }
                            }
                        }
                    }
                    if (ok) {
                        if (tx_open) {
                            hold_abacus.commitTx();
                        }
                        placement_known_legal = true;
                        inc_ok = true;
                        if (gr_mode) {
                            std::vector<odb::dbInst*> dirty_insts = moved_insts;
                            dirty_insts.insert(dirty_insts.end(),
                                               inserted.begin(),
                                               inserted.end());
                            dirty_insts.insert(dirty_insts.end(),
                                               resized.begin(), resized.end());
                            dirty_insts.insert(dirty_insts.end(),
                                               moved_by_rsz.begin(),
                                               moved_by_rsz.end());
                            session.markInstancesDirtyForIncrementalGr(
                                dirty_insts);
                        }
                        session.refresh();
                        if (gr_mode) {
                            session.markGrClean();
                        }
                        const double dbu = std::max(
                            1.0, double(block->getDbUnitsPerMicron()));
                        spdlog::info(
                            "hold: incremental Abacus legalized (+{} bufs, {} "
                            "resized, {} moved, right_pad={}, max_disp={:.2f}um)",
                            inserted.size(), resized.size(), moved_insts.size(),
                            hold_abacus.rightPadSites(),
                            hold_abacus.maxDisplacementDbu() / dbu);
                    } else {
                        use_inc_abacus = false;
                    }
                }

                if (!inc_ok) {
                    placeAndFullRefresh();
                    placement_known_legal = true;
                    use_inc_abacus =
                        !preplace &&
                        hold_abacus.init(
                            block, runtime.constraints.excluded_instances,
                            options.dp_padding);
                }
            };

            runOrdHold(session, options.repair.hold, hold_place_and_refresh,
                       snapshot_before_pass);
            break;
        }
        case Stage::Preplace:
        case Stage::PreplaceGain: {
            session.command({"set_wire_rc"});
            const std::string clocks = session.command({"all_clocks"});
            if (!clocks.empty()) {
                session.command({"unset_propagated_clock", clocks});
            }
            if (stage == Stage::PreplaceGain) {
                session.command({"repair_design", "-pre_placement"});
            } else {
                session.command({"repair_design"});
            }
            session.reconnectSupplies();
            break;
        }
        case Stage::RemoveBuffers: {
            std::vector<std::pair<odb::dbNet*, bool>> saved_inout_dt;
            auto* resizer = session.design().getResizer();
            auto* netw = sta->getDbNetwork();
            for (odb::dbBTerm* bterm : block->getBTerms()) {
                if (bterm->getIoType() == odb::dbIoType::INOUT &&
                    !bterm->getSigType().isSupply()) {
                    if (odb::dbNet* dnet = bterm->getNet()) {
                        if (dnet->isSpecial() ||
                            dnet->getSigType().isSupply()) {
                            continue;
                        }
                        const bool prev = dnet->isDoNotTouch();
                        saved_inout_dt.emplace_back(dnet, prev);
                        dnet->setDoNotTouch(true);
                        if (resizer) {
                            resizer->setDontTouch(netw->dbToSta(dnet), true);
                        }
                    }
                }
            }
            session.command({"set_wire_rc"});
            const std::string clocks = session.command({"all_clocks"});
            if (!clocks.empty()) {
                session.command({"unset_propagated_clock", clocks});
            }
            session.command({"remove_buffers"});
            for (const auto& [dnet, prev] : saved_inout_dt) {
                dnet->setDoNotTouch(prev);
                if (resizer) {
                    resizer->setDontTouch(netw->dbToSta(dnet), prev);
                }
            }
            session.reconnectSupplies();
            break;
        }
        case Stage::Resyn: {
            ResynSettings resyn_opts = options.repair.resyn;
            resyn_opts.force = true;
            const ResynResult res = AbcResynRepairer::run(
                block, sta, session.design().getResizer(),
                session.design().getLogger(), resyn_opts);
            if (res.committed) {
                session.reconnectSupplies();
                placeAndRefresh();
            }
            break;
        }
        case Stage::Midplace: {
            // Mid-placement physical HFN tree rebuild + DRV + sensitivity sizing
            // using real placement RC on an unlegalized coarse-GP layout (no
            // legalization or check_placement so cells keep GP coordinates and
            // newly inserted tree buffers stay at spatial cluster centroids).
            // After the initial HFN+sizing pass exposes true logic-topology
            // bottlenecks, diagnostic-gated ABC critical-cone resynthesis runs
            // when needed, followed by a clean HFN+sizing pass for Phase-2 GP.
            // Protect bidirectional INOUT port nets from unidirectional buffering.
            std::vector<std::pair<odb::dbNet*, bool>> saved_inout_dt;
            auto* resizer = session.design().getResizer();
            auto* netw = sta->getDbNetwork();
            for (odb::dbBTerm* bterm : block->getBTerms()) {
                if (bterm->getIoType() == odb::dbIoType::INOUT &&
                    !bterm->getSigType().isSupply()) {
                    if (odb::dbNet* dnet = bterm->getNet()) {
                        if (dnet->isSpecial() ||
                            dnet->getSigType().isSupply()) {
                            continue;
                        }
                        const bool prev = dnet->isDoNotTouch();
                        saved_inout_dt.emplace_back(dnet, prev);
                        dnet->setDoNotTouch(true);
                        if (resizer) {
                            resizer->setDontTouch(netw->dbToSta(dnet), true);
                        }
                    }
                }
            }
            const std::string clocks = session.command({"all_clocks"});
            if (!clocks.empty()) {
                session.command({"unset_propagated_clock", clocks});
            }
            auto computeCoreUtil = [&]() -> double {
                const odb::Rect core = block->getCoreArea();
                const double core_area = static_cast<double>(core.dx()) *
                                         static_cast<double>(core.dy());
                if (core_area <= 0.0) {
                    return 0.0;
                }
                double cell_area = 0.0;
                for (odb::dbInst* inst : block->getInsts()) {
                    odb::dbMaster* m = inst->getMaster();
                    if (!m || !m->isCore() || m->isFiller() ||
                        m->getType() == odb::dbMasterType::CORE_TIEHIGH ||
                        m->getType() == odb::dbMasterType::CORE_TIELOW) {
                        continue;
                    }
                    cell_area += static_cast<double>(m->getWidth()) *
                                 static_cast<double>(m->getHeight());
                }
                return cell_area / core_area;
            };
            auto runMidplacePass = [&]() {
                buildMidplaceSpatialHfnTrees();
                refresh();
                runOrdDesign(session, options.repair.ord, refresh);
                const double cur_util = computeCoreUtil();
                SensitivitySetupOptions sens_options;
                sens_options.common = options.repair.common;
                sens_options.common.allow_sequential_resize = true;
                sens_options.side_load_slack_margin =
                    options.repair.common.load_downsize_slack_margin;
                sens_options.drive_upsize_slack_fraction = 0.25f;
                if (cur_util >= 0.84) {
                    sens_options.max_drive_upsizes = 120;
                    sens_options.max_area_growth = 0.015;
                } else if (cur_util >= 0.78) {
                    sens_options.max_drive_upsizes = 250;
                    sens_options.max_area_growth = 0.03;
                } else if (cur_util >= 0.70) {
                    sens_options.max_drive_upsizes = 600;
                    sens_options.max_area_growth = 0.05;
                } else {
                    sens_options.max_drive_upsizes = 1200;
                    sens_options.max_area_growth = 0.08;
                }
                sens_options.final_legalize = false;
                report("midplace-sens",
                       SensitivitySetupRepairer::run(
                           block, sta, [this]() { session.refreshTimingOnly(); },
                           sens_options, runtime));
                refresh();
            };

            runMidplacePass();

            if (options.repair.resyn.enable || options.repair.resyn.force) {
                const ResynResult resyn_res = AbcResynRepairer::run(
                    block, sta, session.design().getResizer(),
                    session.design().getLogger(), options.repair.resyn);
                if (resyn_res.committed) {
                    session.reconnectSupplies();
                    session.command({"remove_buffers"});
                    runMidplacePass();
                }
            }

            sta->checkSlewsPreamble();
            sta->checkCapacitancesPreamble(sta->scenes());
            sta->checkFanoutPreamble();
            const unsigned residual_drv =
                sta->maxSlewViolationCount() +
                sta->maxCapacitanceViolationCount() +
                sta->fanoutViolationCount(sta::MinMax::max(), sta->modes());
            if (residual_drv > 0) {
                runOrdDesign(session, options.repair.ord, refresh);
            }
            for (const auto& [dnet, prev] : saved_inout_dt) {
                dnet->setDoNotTouch(prev);
                if (resizer) {
                    resizer->setDontTouch(netw->dbToSta(dnet), prev);
                }
            }
            session.reconnectSupplies();
            break;
        }
        case Stage::Legalize: {
            const bool was_gr_clean = session.isGrClean();
            bool moved = false;
            bool already_legal = false;
            if (last_cone_opt_legalized_) {
                const unsigned pad_done = last_cone_opt_pad_sites_;
                last_cone_opt_legalized_ = false;
                last_cone_opt_pad_sites_ = 0;
                try {
                    session.design().getOpendp()->checkPlacement(false);
                    already_legal = true;
                    if (pad_done >= options.dp_padding) {
                        spdlog::info(
                            "Legalize: cone-opt incremental Abacus placement "
                            "(right_pad={} sites) passed check_placement; "
                            "skipping full re-legalization",
                            pad_done);
                    } else {
                        spdlog::info(
                            "Legalize: cone-opt incremental Abacus placement "
                            "(adapted right_pad={} < requested dp_padding={}) "
                            "passed check_placement; skipping full re-legalization",
                            pad_done, options.dp_padding);
                    }
                } catch (const std::exception& err) {
                    spdlog::warn(
                        "Legalize: cone-opt incremental check_placement failed ({}); "
                        "falling back to full legalizer",
                        err.what());
                }
            }
            if (!already_legal) {
                moved = legalizeAndDetectMove();
            }
            if (!moved && was_gr_clean && options.inputs.global_routing &&
                !session.hasExtractedParasitics()) {
                session.resumeIncrementalGr();
                spdlog::info("Legalize: placement unchanged and GR already clean; "
                             "skipping redundant global_route");
            } else if (options.inputs.global_routing &&
                       !session.hasExtractedParasitics()) {
                if (!hasOptimizationStageAfter(stage_index)) {
                    if (moved) {
                        session.refreshPlacementQuick();
                    } else {
                        spdlog::info("Legalize: final stage with placement unchanged; "
                                     "skipping exit global_route");
                    }
                } else {
                    session.refreshFullGlobalRouting();
                }
            } else {
                refresh();
            }
            break;
        }
        }
    }

    void reportStage(std::string_view name,
                     std::chrono::steady_clock::time_point begin) {
        if (!preplace && !midplace) {
            session.command({"check_placement"});
        }
        sta->checkFanoutPreamble();
        const auto elapsed =
            std::chrono::duration<double>(std::chrono::steady_clock::now() - begin)
                .count();
        spdlog::info("{} finished in {:.3f}s; setup WNS={:.6f}ns TNS={:.6f}ns; slew={} "
                     "cap={} fanout={}",
                     name, elapsed, double(sta->worstSlack(sta::MinMax::max())) * 1e9,
                     double(sta->totalNegativeSlack(sta::MinMax::max())) * 1e9,
                     sta->maxSlewViolationCount(), sta->maxCapacitanceViolationCount(),
                     sta->fanoutViolationCount(sta::MinMax::max(), sta->modes()));
    }

    const Options& options;
    DesignSession session;
    odb::dbBlock* block;
    sta::dbSta* sta;
    RepairRuntime runtime;
    float limit = 0;
    bool has_limit = false;
    bool last_cone_opt_legalized_ = false;
    unsigned last_cone_opt_pad_sites_ = 0;
    const bool preplace;
    const bool midplace;
    const std::function<void()> refresh, placeAndRefresh, placeAndFullRefresh;
};

static void run(const Options& options) {
    if (std::find(options.stages.begin(), options.stages.end(), Stage::Gobi) !=
            options.stages.end() &&
        !gobi::gobiCudaAvailable()) {
        throw std::runtime_error("GOBI requires a CUDA build and a usable CUDA device");
    }
    ApplicationFlow(options).run();
}
} // namespace ecc

int main(int argc, char** argv) {
    try {
        auto options = ecc::parseOptions(argc, argv);
        if (options.help) {
            spdlog::set_pattern("%v");
            spdlog::info("{}", ecc::help);
            return 0;
        }
        if (options.preflight_noop) {
            return 0;
        }
        std::vector<spdlog::sink_ptr> sinks{
            std::make_shared<spdlog::sinks::stderr_color_sink_mt>()};
        if (!options.log.empty()) {
            sinks.push_back(
                std::make_shared<spdlog::sinks::basic_file_sink_mt>(options.log, true));
        }
        auto logger =
            std::make_shared<spdlog::logger>("sizer", sinks.begin(), sinks.end());
        logger->set_pattern("[%l] %v");
        logger->set_level(options.level);
        logger->flush_on(spdlog::level::info);
        spdlog::set_default_logger(logger);
        ecc::run(options);
        return 0;
    } catch (const std::exception& error) {
        // Errors remain visible even if normal application logging is disabled.
        spdlog::default_logger()->set_level(spdlog::level::err);
        spdlog::error("{}", error.what());
        return 1;
    }
}
