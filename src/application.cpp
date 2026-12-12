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
#include "sta/Clock.hh"
#include "sta/Graph.hh"
#include "sta/GraphDelayCalc.hh"
#include "sta/Liberty.hh"
#include "sta/Mode.hh"
#include "sta/Scene.hh"
#include "sta/Sdc.hh"
#include "sta/TimingArc.hh"
#include "sta/TimingModel.hh"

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
            fwd_abacus.setPreferZeroDispInsert(
                options.repair.common.whitespace_insert);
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
            if (cone_result.final_legalized && options.inputs.global_routing &&
                !session.hasExtractedParasitics()) {
                session.markGrClean();
            }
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
            rec_ab.setPreferZeroDispInsert(
                options.repair.common.whitespace_insert);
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
            ord_abacus.setPreferZeroDispInsert(
                options.repair.common.whitespace_insert);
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
            double ord_clk_period_s = 1.0e-9;
            {
                double min_p = std::numeric_limits<double>::infinity();
                for (sta::Mode* m : sta->modes()) {
                    if (!m || !m->sdc()) {
                        continue;
                    }
                    for (sta::Clock* clk : m->sdc()->clocks()) {
                        if (!clk || clk->isVirtual()) {
                            continue;
                        }
                        const double p = double(clk->period());
                        if (std::isfinite(p) && p > 0.0) {
                            min_p = std::min(min_p, p);
                        }
                    }
                }
                if (std::isfinite(min_p) && min_p > 0.0) {
                    ord_clk_period_s = min_p;
                }
            }
            const bool major_drv_fix =
                drv_before >= 10u && drv_after < drv_before &&
                (drv_before - drv_after) >= 10u &&
                (double(drv_before - drv_after) / double(drv_before) >= 0.25);
            const float wns_tol =
                major_drv_fix
                    ? float(std::min(350e-12,
                                     std::max(120e-12,
                                              0.12 * ord_clk_period_s)))
                    : 120e-12f;
            const bool sabotaged =
                (drv_before == 0 &&
                 (drv_after > 0 || wns_after < wns_before - 20e-12f)) ||
                (drv_after >= drv_before && wns_after < wns_before - 40e-12f) ||
                (wns_after < wns_before - wns_tol);
            if (sabotaged) {
                spdlog::warn(
                    "ord-design degraded design (WNS {:.4f}->{:.4f}ns, "
                    "DRV {}->{}, tol={:.0f}ps); rolling back pre-cone-opt "
                    "repair_design",
                    double(wns_before) * 1e9, double(wns_after) * 1e9,
                    drv_before, drv_after, double(wns_tol) * 1e12);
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
            const unsigned hold_pad =
                (!preplace &&
                 computePhysicalRowUtilization(block).util >= 0.75)
                    ? 0u
                    : options.dp_padding;
            IncrementalAbacus hold_abacus;
            hold_abacus.setPreferZeroDispInsert(
                options.repair.common.whitespace_insert,
                /*max_row_radius=*/8, /*max_l1_rows=*/12);
            bool use_inc_abacus =
                !preplace &&
                hold_abacus.init(block, runtime.constraints.excluded_instances,
                                 hold_pad);

            const double eff_hold_margin_ui = std::max(
                0.0, options.repair.hold.margin - options.repair.hold.deadband);
            if (!preplace && session.hasSeededGlobalRouting()) {
                const double hold_margin_s =
                    sta->units()->timeUnit()->userToSta(eff_hold_margin_ui);
                (void)runZeroDispSameFootprintPolish(
                    session, hold_margin_s,
                    runtime.constraints.excluded_instances);
            }

            if (options.repair.hold.useful_skew && use_inc_abacus) {
                UsefulSkewSettings uskew_cfg;
                uskew_cfg.enabled = true;
                uskew_cfg.hold_margin_s =
                    sta->units()->timeUnit()->userToSta(eff_hold_margin_ui);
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
                if (pre_hold_phys.util > 0.80) {
                    AreaRecoveryOptions hold_ar_opts;
                    hold_ar_opts.common = options.repair.common;
                    hold_ar_opts.run_overdrive_trim = true;
                    hold_ar_opts.run_positive_resize = true;
                    hold_ar_opts.run_delete_buffer = false;
                    hold_ar_opts.recover_vt_leakage = false;
                    hold_ar_opts.max_overdrive_passes = 1u;
                    hold_ar_opts.max_resize_passes = 3u;
                    hold_ar_opts.max_unbuffer_passes = 0u;
                    if (pre_hold_phys.util >= 0.88) {
                        hold_ar_opts.drv_cushion = 0.72f;
                    }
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

                // Pre-hold Anti-Detour Fragile-Driver 1-Step Upsize:
                // On near-critical paths (<14% clock period), weak minimum-drive
                // cells with high output resistance can suffer severe stage
                // delay blowups once detailed routing adds detour capacitance.
                // Upsize only the highest-detour-risk weak drivers by 1 compact
                // step within a strict <=0.8% area / 94.5% physical util budget
                // BEFORE hold buffering (so hold pass cleans any fast-path side
                // effects automatically).
                const PhysicalUtilization ad_phys =
                    computePhysicalRowUtilization(block);
                if (use_inc_abacus && ad_phys.util < 0.945 &&
                    ad_phys.placeable_area_dbu2 > 0.0) {
                    auto* ad_netw = sta->getDbNetwork();
                    auto* ad_rsz = session.design().getResizer();
                    sta::Scene* setup_sc = sta->findScene("typ");
                    if (!setup_sc && !sta->scenes().empty()) {
                        setup_sc = sta->scenes().front();
                    }
                    double ad_clk_s = 1.0e-9;
                    {
                        double mc = std::numeric_limits<double>::infinity();
                        for (sta::Mode* m : sta->modes()) {
                            if (!m || !m->sdc()) {
                                continue;
                            }
                            for (sta::Clock* clk : m->sdc()->clocks()) {
                                if (!clk || clk->isVirtual()) {
                                    continue;
                                }
                                const double p = double(clk->period());
                                if (std::isfinite(p) && p > 0.0) {
                                    mc = std::min(mc, p);
                                }
                            }
                        }
                        if (std::isfinite(mc) && mc > 0.0) {
                            ad_clk_s = mc;
                        }
                    }
                    if (ad_netw && setup_sc) {
                        sta::SceneSeq setup_scs{setup_sc};
                        const sta::Pvt* ad_pvt =
                            setup_sc->sdc()
                                ? setup_sc->sdc()->operatingConditions(
                                      sta::MinMax::max())
                                : nullptr;
                        sta::LibertyLibrarySeq eq_libs;
                        for (auto* lib :
                             setup_sc->libertyLibraries(sta::MinMax::max())) {
                            if (lib) {
                                eq_libs.push_back(lib);
                            }
                        }
                        if (!eq_libs.empty()) {
                            sta->makeEquivCells(&eq_libs, nullptr);
                        }
                        auto evalArc = [&](sta::LibertyCell* lc,
                                           const char* in_n, const char* out_n,
                                           float in_sl, float load_c,
                                           double& d_out) -> bool {
                            if (!lc || !in_n || !out_n) {
                                return false;
                            }
                            auto* sc_lc =
                                lc->sceneCell(setup_sc, sta::MinMax::max());
                            if (!sc_lc) {
                                sc_lc = lc;
                            }
                            auto* ip = sc_lc->findLibertyPort(in_n);
                            auto* op = sc_lc->findLibertyPort(out_n);
                            if (!ip || !op) {
                                return false;
                            }
                            double worst_d = 0.0;
                            int cnt = 0;
                            for (auto* aset : sc_lc->timingArcSets(ip, op)) {
                                if (!aset) {
                                    continue;
                                }
                                for (auto* arc : aset->arcs()) {
                                    auto* model = dynamic_cast<
                                        const sta::GateTimingModel*>(
                                        arc->model());
                                    if (!model) {
                                        continue;
                                    }
                                    float d = 0.0f, s = 0.0f;
                                    model->gateDelay(ad_pvt, in_sl, load_c, d,
                                                     s);
                                    if (std::isfinite(d) && d > 0.0f) {
                                        worst_d = std::max(worst_d, double(d));
                                        ++cnt;
                                    }
                                }
                            }
                            if (cnt == 0) {
                                return false;
                            }
                            d_out = worst_d;
                            return true;
                        };
                        auto compatPins = [](odb::dbMaster* a,
                                             odb::dbMaster* b) -> bool {
                            if (!a || !b || !b->isCore() ||
                                a->getSite() != b->getSite() ||
                                a->getHeight() != b->getHeight()) {
                                return false;
                            }
                            unsigned na = 0, nb = 0;
                            for (auto* mt : a->getMTerms()) {
                                if (mt->getSigType().isSupply()) {
                                    continue;
                                }
                                ++na;
                                auto* bmt = b->findMTerm(mt->getConstName());
                                if (!bmt ||
                                    bmt->getIoType() != mt->getIoType()) {
                                    return false;
                                }
                            }
                            for (auto* mt : b->getMTerms()) {
                                if (!mt->getSigType().isSupply()) {
                                    ++nb;
                                }
                            }
                            return na == nb && na > 0u;
                        };
                        const std::unordered_set<odb::dbInst*> ad_excl(
                            runtime.constraints.excluded_instances.begin(),
                            runtime.constraints.excluded_instances.end());
                        sta->ensureGraph();
                        auto* ad_graph = sta->graph();
                        struct FragileCand {
                            odb::dbInst* inst = nullptr;
                            odb::dbMaster* master = nullptr;
                            double detour_save = 0.0;
                            double area_delta = 0.0;
                            double worst_slk = 0.0;
                        };
                        std::vector<FragileCand> fcands;
                        const double near_band = 0.14 * ad_clk_s;
                        const double risk_thresh = 0.12 * ad_clk_s;
                        for (auto* inst : block->getInsts()) {
                            if (!inst || !inst->getMaster() ||
                                inst->isFixed() || inst->isDoNotTouch() ||
                                ad_excl.contains(inst) ||
                                !inst->getMaster()->isCore()) {
                                continue;
                            }
                            auto* lc = ad_netw->libertyCell(inst);
                            if (!lc || lc->hasSequentials() ||
                                lc->isClockGate()) {
                                continue;
                            }
                            odb::dbITerm* crit_out = nullptr;
                            double worst_slk =
                                std::numeric_limits<double>::infinity();
                            for (auto* it : inst->getITerms()) {
                                if (!it || !it->getNet() ||
                                    it->getIoType() != odb::dbIoType::OUTPUT) {
                                    continue;
                                }
                                const sta::Pin* sp = ad_netw->dbToSta(it);
                                if (!sp || sta->isClock(sp, sta->cmdMode())) {
                                    continue;
                                }
                                const double sl = double(sta->slack(
                                    sp, sta::RiseFallBoth::riseFall(),
                                    setup_scs, sta::MinMax::max()));
                                if (std::isfinite(sl) && sl < worst_slk) {
                                    worst_slk = sl;
                                    crit_out = it;
                                }
                            }
                            if (!crit_out || !std::isfinite(worst_slk) ||
                                worst_slk >= near_band) {
                                continue;
                            }
                            odb::dbITerm* crit_in = nullptr;
                            sta::Vertex* crit_in_v = nullptr;
                            double worst_in_slk =
                                std::numeric_limits<double>::infinity();
                            for (auto* it : inst->getITerms()) {
                                if (!it || !it->getNet() ||
                                    it->getIoType() != odb::dbIoType::INPUT) {
                                    continue;
                                }
                                const sta::Pin* sp = ad_netw->dbToSta(it);
                                auto* iv =
                                    sp ? ad_graph->pinLoadVertex(sp) : nullptr;
                                if (!iv) {
                                    continue;
                                }
                                const double sl = double(sta->slack(
                                    sp, sta::RiseFallBoth::riseFall(),
                                    setup_scs, sta::MinMax::max()));
                                if (std::isfinite(sl) && sl < worst_in_slk) {
                                    worst_in_slk = sl;
                                    crit_in = it;
                                    crit_in_v = iv;
                                }
                            }
                            if (!crit_in || !crit_in_v) {
                                continue;
                            }
                            const sta::Pin* sta_out =
                                ad_netw->dbToSta(crit_out);
                            const float out_cap =
                                sta->graphDelayCalc()->loadCap(
                                    sta_out, setup_sc, sta::MinMax::max());
                            const float in_slew = sta::delayAsFloat(sta->slew(
                                crit_in_v, sta::RiseFallBoth::riseFall(),
                                setup_scs, sta::MinMax::max()));
                            if (!std::isfinite(out_cap) || out_cap <= 0.0f ||
                                !std::isfinite(in_slew) || in_slew < 0.0f) {
                                continue;
                            }
                            const std::string in_n =
                                crit_in->getMTerm()->getName();
                            const std::string out_n =
                                crit_out->getMTerm()->getName();
                            const float detour_cap = 1.6f * out_cap;
                            double orig_d = 0.0;
                            if (!evalArc(lc, in_n.c_str(), out_n.c_str(),
                                         in_slew, detour_cap, orig_d) ||
                                orig_d < risk_thresh) {
                                continue;
                            }
                            auto* orig_in_lp =
                                lc->findLibertyPort(in_n.c_str());
                            const double orig_cin =
                                (orig_in_lp && orig_in_lp->capacitance() > 0.0f)
                                    ? double(orig_in_lp->capacitance())
                                    : 1e-15;
                            auto* orig_m = inst->getMaster();
                            const double orig_w = double(orig_m->getWidth());
                            const double orig_a =
                                orig_w * double(orig_m->getHeight());
                            auto* eq_cells = sta->equivCells(lc);
                            if (!eq_cells) {
                                continue;
                            }
                            // Pick the narrowest equivalent master that cuts
                            // detour-projected delay by >=25% with modest width
                            // growth (<= 2.2x width and <= 2.5x input cap).
                            odb::dbMaster* best_m = nullptr;
                            double best_save = 0.0;
                            double best_w = std::numeric_limits<double>::max();
                            for (sta::LibertyCell* clc : *eq_cells) {
                                if (!clc || clc == lc || clc->dontUse() ||
                                    (ad_rsz && ad_rsz->dontUse(clc))) {
                                    continue;
                                }
                                odb::dbMaster* cm = ad_netw->staToDb(clc);
                                if (!cm || cm == orig_m ||
                                    !compatPins(orig_m, cm) ||
                                    double(cm->getWidth()) > 2.2 * orig_w) {
                                    continue;
                                }
                                if (auto* cip =
                                        clc->findLibertyPort(in_n.c_str())) {
                                    if (double(cip->capacitance()) >
                                        2.5 * orig_cin) {
                                        continue;
                                    }
                                }
                                double cd = 0.0;
                                if (!evalArc(clc, in_n.c_str(), out_n.c_str(),
                                             in_slew, detour_cap, cd)) {
                                    continue;
                                }
                                if (cd > 0.75 * orig_d) {
                                    continue;
                                }
                                const double save = orig_d - cd;
                                const double cw = double(cm->getWidth());
                                if (!best_m || cw < best_w ||
                                    (cw == best_w && save > best_save)) {
                                    best_m = cm;
                                    best_save = save;
                                    best_w = cw;
                                }
                            }
                            if (best_m) {
                                const double new_a =
                                    double(best_m->getWidth()) *
                                    double(best_m->getHeight());
                                fcands.push_back(
                                    {inst, best_m, best_save,
                                     std::max(0.0, new_a - orig_a), worst_slk});
                            }
                        }
                        if (!fcands.empty()) {
                            std::sort(fcands.begin(), fcands.end(),
                                      [](const FragileCand& a,
                                         const FragileCand& b) {
                                          if (a.detour_save != b.detour_save) {
                                              return a.detour_save >
                                                     b.detour_save;
                                          }
                                          return a.worst_slk < b.worst_slk;
                                      });
                            double area_budget = std::min(
                                0.008 * ad_phys.placeable_area_dbu2,
                                std::max(0.0, 0.945 * ad_phys.placeable_area_dbu2 -
                                                  ad_phys.movable_area_dbu2));
                            std::vector<FragileCand> chosen;
                            for (const auto& fc : fcands) {
                                if (chosen.size() >= 96u) {
                                    break;
                                }
                                if (fc.area_delta > area_budget) {
                                    continue;
                                }
                                area_budget -= fc.area_delta;
                                chosen.push_back(fc);
                            }
                            if (!chosen.empty()) {
                                sta::Slack wns_bef_s = 0.0f;
                                sta::Vertex* wns_bef_v = nullptr;
                                sta->worstSlack(setup_sc, sta::MinMax::max(),
                                                wns_bef_s, wns_bef_v);
                                const double wns_bef = double(wns_bef_s);
                                std::vector<std::pair<odb::dbInst*, odb::dbMaster*>>
                                    prev_masters;
                                prev_masters.reserve(chosen.size());
                                hold_abacus.beginTx();
                                bool ad_ok = true;
                                std::vector<odb::dbInst*> dirty_ad;
                                for (const auto& fc : chosen) {
                                    prev_masters.emplace_back(
                                        fc.inst, fc.inst->getMaster());
                                    fc.inst->swapMaster(fc.master);
                                    dirty_ad.push_back(fc.inst);
                                    if (fc.master->getWidth() !=
                                        prev_masters.back().second->getWidth()) {
                                        if (!hold_abacus.resizeCell(
                                                fc.inst,
                                                static_cast<int>(
                                                    fc.master->getWidth()))) {
                                            ad_ok = false;
                                            break;
                                        }
                                    }
                                }
                                std::vector<odb::dbInst*> ad_moved;
                                if (ad_ok) {
                                    hold_abacus.applyPendingToDb(&ad_moved);
                                    ad_ok = hold_abacus.verifyLegal();
                                }
                                if (ad_ok) {
                                    try {
                                        session.design()
                                            .getOpendp()
                                            ->checkPlacement(false);
                                    } catch (const std::exception&) {
                                        ad_ok = false;
                                    }
                                }
                                if (ad_ok) {
                                    if (gr_mode) {
                                        dirty_ad.insert(dirty_ad.end(),
                                                        ad_moved.begin(),
                                                        ad_moved.end());
                                        session
                                            .markInstancesDirtyForIncrementalGr(
                                                dirty_ad);
                                    }
                                    session.refresh();
                                    if (gr_mode) {
                                        session.markGrClean();
                                    }
                                    sta::Slack wns_aft_s = 0.0f;
                                    sta::Vertex* wns_aft_v = nullptr;
                                    sta->worstSlack(setup_sc,
                                                    sta::MinMax::max(),
                                                    wns_aft_s, wns_aft_v);
                                    const double wns_aft = double(wns_aft_s);
                                    if (std::isfinite(wns_bef) &&
                                        std::isfinite(wns_aft) &&
                                        wns_aft >= wns_bef - 10.0e-12) {
                                        hold_abacus.commitTx();
                                        placement_known_legal = true;
                                        spdlog::info(
                                            "hold: pre-hold anti-detour "
                                            "upsized {} fragile weak drivers "
                                            "(moved={}, setup WNS "
                                            "{:.3f}->{:.3f}ns)",
                                            chosen.size(), ad_moved.size(),
                                            wns_bef * 1e9, wns_aft * 1e9);
                                    } else {
                                        ad_ok = false;
                                    }
                                }
                                if (!ad_ok) {
                                    for (auto it = prev_masters.rbegin();
                                         it != prev_masters.rend(); ++it) {
                                        it->first->swapMaster(it->second);
                                    }
                                    hold_abacus.rollbackTx();
                                    session.refresh();
                                    if (gr_mode) {
                                        session.markGrClean();
                                    }
                                }
                            }
                        }
                    }
                }
            }

            // Protect top setup-critical movable instances from displacement
            // during hold buffer insertion (capped at 20% of movable cells so
            // incremental Abacus retains ample legalization freedom).
            std::vector<odb::dbInst*> hold_protected_insts =
                runtime.constraints.excluded_instances;
            if (!preplace && use_inc_abacus) {
                double hold_clk_s = 1.0e-9;
                {
                    double min_p = std::numeric_limits<double>::infinity();
                    for (sta::Mode* m : sta->modes()) {
                        if (!m || !m->sdc()) continue;
                        for (sta::Clock* clk : m->sdc()->clocks()) {
                            if (!clk || clk->isVirtual()) continue;
                            const double cp = double(clk->period());
                            if (std::isfinite(cp) && cp > 0.0) {
                                min_p = std::min(min_p, cp);
                            }
                        }
                    }
                    if (std::isfinite(min_p) && min_p > 0.0) {
                        hold_clk_s = min_p;
                    }
                }
                const double cur_wns = double(sta->worstSlack(sta::MinMax::max()));
                const double lock_thresh =
                    std::max(cur_wns + 0.15 * hold_clk_s, 0.12 * hold_clk_s);
                auto* netw_lk = sta->getDbNetwork();
                std::unordered_set<odb::dbInst*> already_prot(
                    hold_protected_insts.begin(), hold_protected_insts.end());
                std::vector<std::pair<double, odb::dbInst*>> crit_cands;
                size_t movable_cnt = 0;
                for (auto* inst : block->getInsts()) {
                    if (!inst || !inst->getMaster() || inst->isFixed() ||
                        inst->isDoNotTouch() || already_prot.contains(inst)) {
                        continue;
                    }
                    auto* master = inst->getMaster();
                    if (!master->isCore() || master->isFiller() ||
                        master->isEndCap() ||
                        master->getType() == odb::dbMasterType::CORE_WELLTAP) {
                        continue;
                    }
                    ++movable_cnt;
                    double worst_slk = std::numeric_limits<double>::infinity();
                    for (auto* it : inst->getITerms()) {
                        if (!it || it->getIoType() != odb::dbIoType::OUTPUT) {
                            continue;
                        }
                        if (auto* pin = netw_lk->dbToSta(it)) {
                            const double slk = double(sta->slack(
                                pin, sta::RiseFallBoth::riseFall(),
                                sta->scenes(), sta::MinMax::max()));
                            if (std::isfinite(slk)) {
                                worst_slk = std::min(worst_slk, slk);
                            }
                        }
                    }
                    if (worst_slk <= lock_thresh) {
                        crit_cands.emplace_back(worst_slk, inst);
                    }
                }
                if (!crit_cands.empty() && movable_cnt > 0) {
                    const size_t max_lock =
                        std::max<size_t>(1, movable_cnt / 5u);
                    if (crit_cands.size() > max_lock) {
                        std::nth_element(
                            crit_cands.begin(),
                            crit_cands.begin() + max_lock, crit_cands.end(),
                            [](const auto& a, const auto& b) {
                                return a.first < b.first;
                            });
                        crit_cands.resize(max_lock);
                    }
                    for (const auto& [slk_v, inst] : crit_cands) {
                        (void)slk_v;
                        hold_protected_insts.push_back(inst);
                    }
                    if (hold_abacus.init(block, hold_protected_insts,
                                         hold_pad)) {
                        spdlog::info(
                            "hold: locked {} setup-critical instances "
                            "({:.1f}% of {} movable, slack <= {:.3f}ns) "
                            "against hold displacement",
                            crit_cands.size(),
                            100.0 * double(crit_cands.size()) /
                                double(movable_cnt),
                            movable_cnt, lock_thresh * 1e9);
                    } else {
                        hold_protected_insts =
                            runtime.constraints.excluded_instances;
                        use_inc_abacus = hold_abacus.init(
                            block, hold_protected_insts, hold_pad);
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

            auto hold_place_and_refresh =
                [&](EcoTransaction* tx_to_suspend = nullptr,
                    bool* out_abacus_reinit = nullptr) -> bool {
                if (out_abacus_reinit) {
                    *out_abacus_reinit = false;
                }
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
                    return true;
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
                        // Retry with wider zero-disp search radius (and pad=0
                        // if padded) on our own IncrementalAbacus before ever
                        // dropping to full-chip legalization.
                        auto retryHoldAbacus = [&](unsigned pad_sites,
                                                   int row_rad, int l1_rows) {
                            hold_abacus.setPreferZeroDispInsert(true, row_rad,
                                                                l1_rows);
                            const bool reinit =
                                (pad_sites != hold_abacus.rightPadSites());
                            if (reinit) {
                                if (!hold_abacus.init(
                                        block, hold_protected_insts,
                                        pad_sites)) {
                                    return false;
                                }
                                moved_insts.clear();
                                hold_abacus.applyPendingToDb(&moved_insts);
                                bool rok = hold_abacus.verifyLegal();
                                if (rok) {
                                    try {
                                        session.design()
                                            .getOpendp()
                                            ->checkPlacement(false);
                                    } catch (const std::exception&) {
                                        rok = false;
                                    }
                                }
                                if (rok && out_abacus_reinit) {
                                    *out_abacus_reinit = true;
                                }
                                return rok;
                            }
                            hold_abacus.beginTx();
                            bool rok = true;
                            for (auto* inst : inserted) {
                                int x = 0, y = 0;
                                inst->getLocation(x, y);
                                if (!hold_abacus.insertCell(inst, x, y)) {
                                    rok = false;
                                    break;
                                }
                            }
                            if (rok) {
                                for (auto* inst : resized) {
                                    const int cw = static_cast<int>(
                                        inst->getMaster()->getWidth());
                                    if (!hold_abacus.resizeCell(inst, cw)) {
                                        rok = false;
                                        break;
                                    }
                                }
                            }
                            if (rok) {
                                for (auto* inst : moved_by_rsz) {
                                    int x = 0, y = 0;
                                    inst->getLocation(x, y);
                                    if (!hold_abacus.moveCell(inst, x, y)) {
                                        rok = false;
                                        break;
                                    }
                                }
                            }
                            moved_insts.clear();
                            if (rok) {
                                hold_abacus.applyPendingToDb(&moved_insts);
                                rok = hold_abacus.verifyLegal();
                            }
                            if (rok) {
                                try {
                                    session.design()
                                        .getOpendp()
                                        ->checkPlacement(false);
                                } catch (const std::exception&) {
                                    rok = false;
                                }
                            }
                            if (rok) {
                                tx_open = true;
                                return true;
                            }
                            hold_abacus.rollbackTx();
                            return false;
                        };
                        ok = retryHoldAbacus(hold_abacus.rightPadSites(), 16,
                                             24);
                        if (!ok && hold_abacus.rightPadSites() > 0) {
                            ok = retryHoldAbacus(/*pad_sites=*/0, 16, 24);
                        }
                        hold_abacus.setPreferZeroDispInsert(
                            options.repair.common.whitespace_insert, 8, 12);
                    }
                    if (ok) {
                        if (tx_open) {
                            hold_abacus.commitTx();
                        }
                        placement_known_legal = true;
                        inc_ok = true;
                        if (tx_to_suspend && tx_to_suspend->active()) {
                            tx_to_suspend->suspend();
                        }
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
                    if (tx_to_suspend && tx_to_suspend->active()) {
                        tx_to_suspend->suspend();
                    }
                    placeAndFullRefresh();
                    placement_known_legal = true;
                    use_inc_abacus =
                        !preplace &&
                        hold_abacus.init(
                            block, hold_protected_insts,
                            hold_pad);
                    if (out_abacus_reinit) {
                        *out_abacus_reinit = true;
                    }
                }
                return inc_ok;
            };

            const double hold_margin_s =
                sta->units()->timeUnit()->userToSta(eff_hold_margin_ui);
            auto* network = sta->getDbNetwork();
            auto* resizer = session.design().getResizer();
            odb::dbMaster* pin_hold_buf = nullptr;
            double pin_buf_cin = 0.0;
            double pin_buf_delay = 0.0;
            double pin_buf_max_cap = std::numeric_limits<double>::infinity();
            if (!preplace) {
                odb::dbSite* row_site =
                    block->getRows().empty()
                        ? nullptr
                        : block->getRows().begin()->getSite();
                double min_buf_cin = std::numeric_limits<double>::infinity();
                struct BufChoice {
                    odb::dbMaster* master = nullptr;
                    double cin = 0.0;
                    double intr_delay = 0.0;
                    double max_cap = std::numeric_limits<double>::infinity();
                };
                std::vector<BufChoice> buf_choices;
                if (auto* db = block->getDb()) {
                    for (auto* lib : db->getLibs()) {
                        for (auto* m : lib->getMasters()) {
                            if (!m || !m->isCore() ||
                                (row_site && m->getSite() != row_site)) {
                                continue;
                            }
                            if (std::find(
                                    runtime.constraints.excluded_masters
                                        .begin(),
                                    runtime.constraints.excluded_masters.end(),
                                    m) !=
                                runtime.constraints.excluded_masters.end()) {
                                continue;
                            }
                            auto* lc = network->libertyCell(network->dbToSta(m));
                            if (!lc || lc->dontUse() ||
                                (resizer && resizer->dontUse(lc)) ||
                                !lc->isBuffer() || lc->hasSequentials()) {
                                continue;
                            }
                            sta::LibertyPort *in_p = nullptr, *out_p = nullptr;
                            lc->bufferPorts(in_p, out_p);
                            if (!in_p || !out_p) {
                                continue;
                            }
                            const double cin =
                                double(in_p->capacitance(sta::MinMax::max()));
                            const double dly =
                                double(out_p->intrinsicDelay(sta));
                            if (!std::isfinite(cin) || cin <= 0.0 ||
                                !std::isfinite(dly) || dly <= 0.0) {
                                continue;
                            }
                            float cap_lim = 0.0f;
                            bool cap_lim_exists = false;
                            out_p->capacitanceLimit(sta::MinMax::max(), cap_lim,
                                                    cap_lim_exists);
                            const double max_cap =
                                (cap_lim_exists && std::isfinite(cap_lim) &&
                                 cap_lim > 0.0f)
                                    ? double(cap_lim)
                                    : std::numeric_limits<double>::infinity();
                            min_buf_cin = std::min(min_buf_cin, cin);
                            buf_choices.push_back({m, cin, dly, max_cap});
                        }
                    }
                }
                double best_delay_density = -1.0;
                for (const auto& bc : buf_choices) {
                    if (bc.cin > min_buf_cin * 1.50) {
                        continue;
                    }
                    const double width =
                        std::max(1.0, double(bc.master->getWidth()));
                    const double density = bc.intr_delay / width;
                    const bool better =
                        (density > best_delay_density * (1.0 + 1e-6)) ||
                        (std::abs(density - best_delay_density) <=
                             best_delay_density * 1e-6 &&
                         pin_hold_buf &&
                         (bc.intr_delay > pin_buf_delay ||
                          (bc.intr_delay == pin_buf_delay &&
                           bc.master->getName() < pin_hold_buf->getName())));
                    if (better) {
                        best_delay_density = density;
                        pin_hold_buf = bc.master;
                        pin_buf_cin = bc.cin;
                        pin_buf_delay = bc.intr_delay;
                        pin_buf_max_cap = bc.max_cap;
                    }
                }
            }

            // Tier-2 smaller-delay low-leakage min-Cin hold buffer (100%
            // Liberty-derived) for hold-violating endpoints with tighter setup
            // headroom that cannot afford pin_hold_buf's 2x guard without
            // risking setup! Constrained to <= 1.5x pin_hold_buf's leakage so
            // hold fixing never inserts high-leakage LVT/SLVT buffers.
            odb::dbMaster* small_hold_buf = nullptr;
            double small_buf_cin = std::numeric_limits<double>::infinity();
            double small_buf_delay = std::numeric_limits<double>::infinity();
            double small_buf_max_cap = std::numeric_limits<double>::infinity();
            if (!preplace && pin_hold_buf) {
                const auto* pin_lc =
                    network->libertyCell(network->dbToSta(pin_hold_buf));
                const double pin_buf_leak =
                    pin_lc ? detail::DesignAnalysis::cellLeakage(pin_lc) : 0.0;
                for (auto* lib : block->getDataBase()->getLibs()) {
                    for (auto* m : lib->getMasters()) {
                        if (!m || !m->isFrozen() || !m->isCore() ||
                            m == pin_hold_buf) {
                            continue;
                        }
                        if (std::find(runtime.constraints.excluded_masters.begin(),
                                      runtime.constraints.excluded_masters.end(),
                                      m) !=
                            runtime.constraints.excluded_masters.end()) {
                            continue;
                        }
                        auto* lc = network->libertyCell(network->dbToSta(m));
                        if (!lc || lc->dontUse() ||
                            (resizer && resizer->dontUse(lc)) ||
                            !lc->isBuffer() || lc->hasSequentials()) {
                            continue;
                        }
                        if (pin_buf_leak > 0.0 &&
                            detail::DesignAnalysis::cellLeakage(lc) >
                                pin_buf_leak * 1.50) {
                            continue;
                        }
                        sta::LibertyPort *in_p = nullptr, *out_p = nullptr;
                        lc->bufferPorts(in_p, out_p);
                        if (!in_p || !out_p) {
                            continue;
                        }
                        const double cin =
                            double(in_p->capacitance(sta::MinMax::max()));
                        const double dly =
                            double(out_p->intrinsicDelay(sta));
                        if (!std::isfinite(cin) || cin <= 0.0 ||
                            !std::isfinite(dly) || dly <= 0.0) {
                            continue;
                        }
                        if (cin > pin_buf_cin * 1.35 ||
                            dly >= pin_buf_delay * 0.92) {
                            continue;
                        }
                        float cap_lim = 0.0f;
                        bool cap_lim_exists = false;
                        out_p->capacitanceLimit(sta::MinMax::max(), cap_lim,
                                                cap_lim_exists);
                        const double max_cap =
                            (cap_lim_exists && std::isfinite(cap_lim) &&
                             cap_lim > 0.0f)
                                ? double(cap_lim)
                                : std::numeric_limits<double>::infinity();
                        const bool better =
                            !small_hold_buf ||
                            (dly < small_buf_delay * (1.0 - 1e-6)) ||
                            (std::abs(dly - small_buf_delay) <=
                                 small_buf_delay * 1e-6 &&
                             (cin < small_buf_cin ||
                              (cin == small_buf_cin &&
                               m->getName() < small_hold_buf->getName())));
                        if (better) {
                            small_hold_buf = m;
                            small_buf_cin = cin;
                            small_buf_delay = dly;
                            small_buf_max_cap = max_cap;
                        }
                    }
                }
            }

            // Intermediate compact delay buffer: strictly narrower than
            // pin_hold_buf with medium delay (0.25x..0.72x of pin_hold_buf) so
            // medium hold violations fit narrower whitespace gaps without
            // needing wide maximum-delay cells.
            odb::dbMaster* mid_hold_buf = nullptr;
            double mid_buf_cin = std::numeric_limits<double>::infinity();
            double mid_buf_delay = 0.0;
            double mid_buf_max_cap = std::numeric_limits<double>::infinity();
            if (!preplace && pin_hold_buf) {
                const auto* pin_lc =
                    network->libertyCell(network->dbToSta(pin_hold_buf));
                const double pin_buf_leak =
                    pin_lc ? detail::DesignAnalysis::cellLeakage(pin_lc) : 0.0;
                const int pin_w = static_cast<int>(pin_hold_buf->getWidth());
                odb::dbSite* row_site =
                    block->getRows().empty()
                        ? nullptr
                        : block->getRows().begin()->getSite();
                double best_mid_score = -1.0;
                for (auto* lib : block->getDataBase()->getLibs()) {
                    for (auto* m : lib->getMasters()) {
                        if (!m || !m->isCore() || m == pin_hold_buf ||
                            m == small_hold_buf ||
                            (row_site && m->getSite() != row_site) ||
                            static_cast<int>(m->getWidth()) >= pin_w) {
                            continue;
                        }
                        if (std::find(runtime.constraints.excluded_masters.begin(),
                                      runtime.constraints.excluded_masters.end(),
                                      m) !=
                            runtime.constraints.excluded_masters.end()) {
                            continue;
                        }
                        auto* lc = network->libertyCell(network->dbToSta(m));
                        if (!lc || lc->dontUse() ||
                            (resizer && resizer->dontUse(lc)) ||
                            !lc->isBuffer() || lc->hasSequentials()) {
                            continue;
                        }
                        if (pin_buf_leak > 0.0 &&
                            detail::DesignAnalysis::cellLeakage(lc) >
                                pin_buf_leak * 1.50) {
                            continue;
                        }
                        sta::LibertyPort *in_p = nullptr, *out_p = nullptr;
                        lc->bufferPorts(in_p, out_p);
                        if (!in_p || !out_p) {
                            continue;
                        }
                        const double cin =
                            double(in_p->capacitance(sta::MinMax::max()));
                        const double dly =
                            double(out_p->intrinsicDelay(sta));
                        if (!std::isfinite(cin) || cin <= 0.0 ||
                            !std::isfinite(dly) || dly <= 0.0 ||
                            cin > pin_buf_cin * 1.35) {
                            continue;
                        }
                        if (dly < pin_buf_delay * 0.25 ||
                            dly > pin_buf_delay * 0.72) {
                            continue;
                        }
                        float cap_lim = 0.0f;
                        bool cap_lim_exists = false;
                        out_p->capacitanceLimit(sta::MinMax::max(), cap_lim,
                                                cap_lim_exists);
                        const double max_cap =
                            (cap_lim_exists && std::isfinite(cap_lim) &&
                             cap_lim > 0.0f)
                                ? double(cap_lim)
                                : std::numeric_limits<double>::infinity();
                        // Prefer smallest width first, then highest delay/width
                        const double width_inv =
                            1.0 / std::max(1.0, double(m->getWidth()));
                        const double score =
                            width_inv * 1e6 + dly / std::max(1.0, double(m->getWidth()));
                        if (score > best_mid_score) {
                            best_mid_score = score;
                            mid_hold_buf = m;
                            mid_buf_cin = cin;
                            mid_buf_delay = dly;
                            mid_buf_max_cap = max_cap;
                        }
                    }
                }
            }

            // Tier-3 smallest-delay low-Cin hold buffer (100% Liberty-derived,
            // allowing faster VT cells) exclusively for tight-setup hold
            // endpoints & scoring-guided hold-vs-setup tradeoffs where Tier-0/1
            // buffers would violate setup.
            odb::dbMaster* tight_hold_buf = nullptr;
            double tight_buf_cin = std::numeric_limits<double>::infinity();
            double tight_buf_delay = std::numeric_limits<double>::infinity();
            double tight_buf_max_cap = std::numeric_limits<double>::infinity();
            if (!preplace && pin_hold_buf) {
                odb::dbSite* row_site =
                    block->getRows().empty()
                        ? nullptr
                        : block->getRows().begin()->getSite();
                double min_legal_cin = pin_buf_cin;
                if (small_hold_buf && small_buf_cin < min_legal_cin) {
                    min_legal_cin = small_buf_cin;
                }
                for (auto* lib : block->getDataBase()->getLibs()) {
                    for (auto* m : lib->getMasters()) {
                        if (!m || !m->isCore() ||
                            (row_site && m->getSite() != row_site)) {
                            continue;
                        }
                        if (std::find(runtime.constraints.excluded_masters.begin(),
                                      runtime.constraints.excluded_masters.end(),
                                      m) !=
                            runtime.constraints.excluded_masters.end()) {
                            continue;
                        }
                        auto* lc = network->libertyCell(network->dbToSta(m));
                        if (!lc || lc->dontUse() ||
                            (resizer && resizer->dontUse(lc)) ||
                            !lc->isBuffer() || lc->hasSequentials()) {
                            continue;
                        }
                        sta::LibertyPort *in_p = nullptr, *out_p = nullptr;
                        lc->bufferPorts(in_p, out_p);
                        if (!in_p || !out_p) {
                            continue;
                        }
                        const double cin =
                            double(in_p->capacitance(sta::MinMax::max()));
                        if (std::isfinite(cin) && cin > 0.0) {
                            min_legal_cin = std::min(min_legal_cin, cin);
                        }
                    }
                }
                for (auto* lib : block->getDataBase()->getLibs()) {
                    for (auto* m : lib->getMasters()) {
                        if (!m || !m->isCore() ||
                            (row_site && m->getSite() != row_site)) {
                            continue;
                        }
                        if (std::find(runtime.constraints.excluded_masters.begin(),
                                      runtime.constraints.excluded_masters.end(),
                                      m) !=
                            runtime.constraints.excluded_masters.end()) {
                            continue;
                        }
                        auto* lc = network->libertyCell(network->dbToSta(m));
                        if (!lc || lc->dontUse() ||
                            (resizer && resizer->dontUse(lc)) ||
                            !lc->isBuffer() || lc->hasSequentials()) {
                            continue;
                        }
                        sta::LibertyPort *in_p = nullptr, *out_p = nullptr;
                        lc->bufferPorts(in_p, out_p);
                        if (!in_p || !out_p) {
                            continue;
                        }
                        const double cin =
                            double(in_p->capacitance(sta::MinMax::max()));
                        const double dly =
                            double(out_p->intrinsicDelay(sta));
                        if (!std::isfinite(cin) || cin <= 0.0 ||
                            !std::isfinite(dly) || dly <= 0.0) {
                            continue;
                        }
                        if (cin > min_legal_cin * 1.35) {
                            continue;
                        }
                        float cap_lim = 0.0f;
                        bool cap_lim_exists = false;
                        out_p->capacitanceLimit(sta::MinMax::max(), cap_lim,
                                                cap_lim_exists);
                        const double max_cap =
                            (cap_lim_exists && std::isfinite(cap_lim) &&
                             cap_lim > 0.0f)
                                ? double(cap_lim)
                                : std::numeric_limits<double>::infinity();
                        const bool better =
                            !tight_hold_buf ||
                            (dly < tight_buf_delay * (1.0 - 1e-6)) ||
                            (std::abs(dly - tight_buf_delay) <=
                                 tight_buf_delay * 1e-6 &&
                             (cin < tight_buf_cin ||
                              (cin == tight_buf_cin &&
                               m->getName() < tight_hold_buf->getName())));
                        if (better) {
                            tight_hold_buf = m;
                            tight_buf_cin = cin;
                            tight_buf_delay = dly;
                            tight_buf_max_cap = max_cap;
                        }
                    }
                }
                if (tight_hold_buf == pin_hold_buf ||
                    tight_hold_buf == small_hold_buf) {
                    // Still keep tight_hold_buf populated as the fastest legal
                    // buffer for Tier-2b scoring-tradeoff evaluation.
                }
            }

            // Per-scene exact NLDM buffer model & wire-cap cache derived
            // directly via LibertyCell::sceneCell(sc, mm).
            sta->ensureGraph();
            auto* hold_graph = sta->graph();
            const auto& hold_scenes = sta->scenes();
            const size_t num_hold_scenes = hold_scenes.size();
            std::vector<sta::SceneSeq> single_hold_scenes;
            single_hold_scenes.reserve(num_hold_scenes);
            std::vector<double> scene_wire_cap_f_per_m(num_hold_scenes, 1.8e-10);
            auto* hold_est = session.parasiticsEstimator();
            for (size_t si = 0; si < num_hold_scenes; ++si) {
                sta::Scene* sc = hold_scenes[si];
                single_hold_scenes.push_back(sta::SceneSeq{sc});
                if (hold_est && sc) {
                    const double wc = hold_est->wireSignalCapacitance(sc);
                    if (std::isfinite(wc) && wc > 0.0) {
                        scene_wire_cap_f_per_m[si] = wc;
                    }
                }
            }

            auto evalSceneGateDelay =
                [](sta::LibertyCell* base_lc, const char* in_name,
                   const char* out_name, const sta::Scene* sc,
                   const sta::MinMax* mm, float in_slew, float load_cap,
                   double& out_delay, double& out_slew) -> bool {
                if (!base_lc || !in_name || !out_name) {
                    return false;
                }
                sta::LibertyCell* sc_lc =
                    sc ? base_lc->sceneCell(sc, mm) : nullptr;
                if (!sc_lc) {
                    sc_lc = base_lc;
                }
                sta::LibertyPort* in_p = sc_lc->findLibertyPort(in_name);
                sta::LibertyPort* out_p = sc_lc->findLibertyPort(out_name);
                if (!in_p || !out_p) {
                    return false;
                }
                const sta::Pvt* pvt =
                    (sc && sc->sdc()) ? sc->sdc()->operatingConditions(mm)
                                      : nullptr;
                const bool is_min = (mm == sta::MinMax::min());
                double agg_d = is_min ? std::numeric_limits<double>::infinity()
                                      : 0.0;
                double agg_s = is_min ? std::numeric_limits<double>::infinity()
                                      : 0.0;
                int cnt = 0;
                for (auto* arc_set : sc_lc->timingArcSets(in_p, out_p)) {
                    if (!arc_set) {
                        continue;
                    }
                    for (auto* arc : arc_set->arcs()) {
                        auto* model = dynamic_cast<const sta::GateTimingModel*>(
                            arc->model());
                        if (!model) {
                            continue;
                        }
                        float d = 0.0f, s = 0.0f;
                        model->gateDelay(pvt, in_slew, load_cap, d, s);
                        if (std::isfinite(d) && std::isfinite(s) && d > 0.0f &&
                            s >= 0.0f) {
                            if (is_min) {
                                agg_d = std::min(agg_d, double(d));
                                agg_s = std::min(agg_s, double(s));
                            } else {
                                agg_d = std::max(agg_d, double(d));
                                agg_s = std::max(agg_s, double(s));
                            }
                            ++cnt;
                        }
                    }
                }
                if (cnt == 0) {
                    return false;
                }
                out_delay = agg_d;
                out_slew = agg_s;
                return true;
            };

            odb::dbMaster* trade_buf =
                tight_hold_buf ? tight_hold_buf
                               : (small_hold_buf ? small_hold_buf : pin_hold_buf);
            const double trade_buf_cin =
                tight_hold_buf ? tight_buf_cin
                               : (small_hold_buf ? small_buf_cin : pin_buf_cin);
            const double trade_buf_delay_fb =
                tight_hold_buf
                    ? tight_buf_delay
                    : (small_hold_buf ? small_buf_delay : pin_buf_delay);
            const double trade_buf_max_cap =
                tight_hold_buf
                    ? tight_buf_max_cap
                    : (small_hold_buf ? small_buf_max_cap : pin_buf_max_cap);

            constexpr int kNumHoldTiers = 4;
            const std::array<odb::dbMaster*, kNumHoldTiers> tier_bufs{
                pin_hold_buf, mid_hold_buf, small_hold_buf, trade_buf};
            const std::array<double, kNumHoldTiers> tier_cins{
                pin_buf_cin, mid_buf_cin, small_buf_cin, trade_buf_cin};
            const std::array<double, kNumHoldTiers> tier_max_caps{
                std::isfinite(pin_buf_max_cap)
                    ? (0.45 * pin_buf_max_cap)
                    : std::numeric_limits<double>::infinity(),
                std::isfinite(mid_buf_max_cap)
                    ? (0.45 * mid_buf_max_cap)
                    : std::numeric_limits<double>::infinity(),
                std::isfinite(small_buf_max_cap)
                    ? (0.45 * small_buf_max_cap)
                    : std::numeric_limits<double>::infinity(),
                std::isfinite(trade_buf_max_cap)
                    ? (0.45 * trade_buf_max_cap)
                    : std::numeric_limits<double>::infinity()};

            struct TierBufCache {
                sta::LibertyCell* base_lc = nullptr;
                std::string in_name;
                std::string out_name;
                std::vector<double> cin_max;
                std::vector<double> intr_max;
                std::vector<double> intr_min;
            };
            std::array<TierBufCache, kNumHoldTiers> tier_cache;
            const std::array<double, kNumHoldTiers> tier_fb_dlys{
                pin_buf_delay, mid_buf_delay, small_buf_delay,
                trade_buf_delay_fb};
            for (int t = 0; t < kNumHoldTiers; ++t) {
                auto& tc = tier_cache[t];
                tc.cin_max.assign(num_hold_scenes,
                                  std::max(tier_cins[t], 0.0));
                tc.intr_max.assign(num_hold_scenes,
                                   std::max(tier_fb_dlys[t], 1e-12));
                tc.intr_min.assign(num_hold_scenes,
                                   std::max(tier_fb_dlys[t], 1e-12));
                if (!tier_bufs[t]) {
                    continue;
                }
                tc.base_lc =
                    network->libertyCell(network->dbToSta(tier_bufs[t]));
                if (!tc.base_lc) {
                    continue;
                }
                sta::LibertyPort *ip = nullptr, *op = nullptr;
                tc.base_lc->bufferPorts(ip, op);
                if (!ip || !op) {
                    tc.base_lc = nullptr;
                    continue;
                }
                tc.in_name = ip->name();
                tc.out_name = op->name();
                for (size_t si = 0; si < num_hold_scenes; ++si) {
                    const sta::Scene* sc = hold_scenes[si];
                    if (!sc) {
                        continue;
                    }
                    if (auto* sc_lc =
                            tc.base_lc->sceneCell(sc, sta::MinMax::max())) {
                        if (auto* sip =
                                sc_lc->findLibertyPort(tc.in_name.c_str())) {
                            const double c = double(
                                sip->capacitance(sta::MinMax::max()));
                            if (std::isfinite(c) && c > 0.0) {
                                tc.cin_max[si] = c;
                            }
                        }
                    }
                    double d0 = 0.0, s0 = 0.0;
                    if (evalSceneGateDelay(tc.base_lc, tc.in_name.c_str(),
                                           tc.out_name.c_str(), sc,
                                           sta::MinMax::max(), 10e-12f, 1e-15f,
                                           d0, s0)) {
                        tc.intr_max[si] = d0;
                    }
                    if (evalSceneGateDelay(tc.base_lc, tc.in_name.c_str(),
                                           tc.out_name.c_str(), sc,
                                           sta::MinMax::min(), 10e-12f, 1e-15f,
                                           d0, s0)) {
                        tc.intr_min[si] = d0;
                    }
                }
            }

            // Derive design clock scale & per-scene scoring weights (100%
            // PDK-agnostic).
            double ref_clk_period_s = 1.0e-9;
            {
                double min_clk = std::numeric_limits<double>::infinity();
                for (sta::Mode* m : sta->modes()) {
                    if (!m || !m->sdc()) {
                        continue;
                    }
                    for (sta::Clock* clk : m->sdc()->clocks()) {
                        if (!clk || clk->isVirtual()) {
                            continue;
                        }
                        const double p = double(clk->period());
                        if (std::isfinite(p) && p > 0.0) {
                            min_clk = std::min(min_clk, p);
                        }
                    }
                }
                if (std::isfinite(min_clk) && min_clk > 0.0) {
                    ref_clk_period_s = min_clk;
                }
            }
            const double strict_hold_margin_s =
                sta->units()->timeUnit()->userToSta(options.repair.hold.margin);
            constexpr double kHoldTnsSafeTargetS = 0.35e-9;
            std::vector<double> scene_w_hold(num_hold_scenes, 1.0);
            std::vector<double> scene_w_setup(num_hold_scenes, 1.0);
            {
                size_t num_func_scenes = 0;
                for (size_t si = 0; si < num_hold_scenes; ++si) {
                    const std::string sname =
                        hold_scenes[si] ? hold_scenes[si]->name() : "";
                    const bool is_scan =
                        sname.find("scan") != std::string::npos ||
                        sname.find("test") != std::string::npos;
                    if (!is_scan) {
                        ++num_func_scenes;
                    }
                }
                const double wh =
                    1.0 / std::max<size_t>(1, num_hold_scenes);
                const double ws =
                    1.0 / std::max<size_t>(1, num_func_scenes);
                for (size_t si = 0; si < num_hold_scenes; ++si) {
                    const std::string sname =
                        hold_scenes[si] ? hold_scenes[si]->name() : "";
                    const bool is_scan =
                        sname.find("scan") != std::string::npos ||
                        sname.find("test") != std::string::npos;
                    scene_w_hold[si] = wh;
                    scene_w_setup[si] = is_scan ? 0.0 : ws;
                }
            }

            const auto pinCap = [&](odb::dbITerm* it) -> double {
                if (!it) {
                    return 0.0;
                }
                auto* lp = network->libertyPort(network->dbToSta(it));
                if (!lp) {
                    return 0.0;
                }
                const double c = double(lp->capacitance(sta::MinMax::max()));
                return (std::isfinite(c) && c > 0.0) ? c : 0.0;
            };

            const auto netDriverRes = [&](odb::dbNet* net, size_t si,
                                          const sta::MinMax* mm) -> double {
                if (!net) {
                    return 0.0;
                }
                for (auto* it : net->getITerms()) {
                    if (it->getIoType() == odb::dbIoType::OUTPUT) {
                        if (auto* lp =
                                network->libertyPort(network->dbToSta(it))) {
                            auto* sc_lp =
                                hold_scenes[si]
                                    ? lp->scenePort(hold_scenes[si], mm)
                                    : nullptr;
                            const double r =
                                double((sc_lp ? sc_lp : lp)->driveResistance());
                            if (std::isfinite(r) && r > 0.0) {
                                return r;
                            }
                        }
                        break;
                    }
                }
                return 0.0;
            };

            // Exact per-pin, per-scene NLDM loaded buffer delay evaluator:
            // accounts for live pin input slew, actual load + local wire cap,
            // upstream driver cap delta R_drv * max(0, C_buf_in - C_cluster),
            // and downstream slew coupling when buffering upstream comb inputs.
            const auto evalBufImpact = [&](odb::dbITerm* load_it, int tier,
                                           size_t si, const sta::MinMax* mm,
                                           double cluster_cap,
                                           double cluster_hpwl_m,
                                           bool is_upstream_comb) -> double {
                const auto& tc = tier_cache[tier];
                const bool is_min = (mm == sta::MinMax::min());
                const double fb =
                    is_min ? tc.intr_min[si] : tc.intr_max[si];
                if (!tc.base_lc || !load_it) {
                    return fb;
                }
                const sta::Pin* sp = network->dbToSta(load_it);
                float in_slew = 20e-12f;
                if (hold_graph && sp) {
                    if (auto* v = hold_graph->pinLoadVertex(sp)) {
                        const float sl = sta::delayAsFloat(sta->slew(
                            v, sta::RiseFallBoth::riseFall(),
                            single_hold_scenes[si], mm));
                        if (std::isfinite(sl) && sl > 0.0f) {
                            in_slew = sl;
                        }
                    }
                }
                const double local_wire_c =
                    std::max(1.5e-6, cluster_hpwl_m) *
                    scene_wire_cap_f_per_m[si];
                const double c_load =
                    std::max(1e-18, cluster_cap + local_wire_c);
                double d_gate = fb;
                double out_slew = double(in_slew);
                evalSceneGateDelay(tc.base_lc, tc.in_name.c_str(),
                                   tc.out_name.c_str(), hold_scenes[si], mm,
                                   in_slew, float(c_load), d_gate, out_slew);
                if (is_min) {
                    return std::max(1e-12, d_gate);
                }
                double total_d = d_gate;
                const double delta_c = tc.cin_max[si] - cluster_cap;
                if (delta_c > 0.0 && load_it->getNet()) {
                    const double r_drv =
                        netDriverRes(load_it->getNet(), si, sta::MinMax::max());
                    total_d += r_drv * delta_c;
                }
                if (is_upstream_comb && out_slew > double(in_slew)) {
                    total_d += 0.5 * (out_slew - double(in_slew));
                }
                return std::max(1e-12, total_d);
            };

            const auto hasExactZeroDamageHeadroom =
                [&](odb::dbITerm* load_it, int tier, double cluster_cap,
                    double cluster_hpwl_m, bool is_upstream_comb) -> bool {
                if (!load_it || !tier_bufs[tier]) {
                    return false;
                }
                const sta::Pin* sp = network->dbToSta(load_it);
                if (!sp) {
                    return false;
                }
                const double mult = is_upstream_comb ? 1.22 : 1.18;
                const double pad_s = is_upstream_comb ? 12.0e-12 : 10.0e-12;
                for (size_t si = 0; si < num_hold_scenes; ++si) {
                    const double s_slk = double(sta->slack(
                        sp, sta::RiseFallBoth::riseFall(),
                        single_hold_scenes[si], sta::MinMax::max()));
                    if (std::isnan(s_slk)) {
                        return false;
                    }
                    if (!std::isfinite(s_slk)) {
                        continue;
                    }
                    const double d_est = evalBufImpact(
                        load_it, tier, si, sta::MinMax::max(), cluster_cap,
                        cluster_hpwl_m, is_upstream_comb);
                    if (s_slk <= mult * d_est + pad_s) {
                        return false;
                    }
                }
                return true;
            };

            const auto hasPerSceneSetupHeadroom =
                [&](const sta::Pin* pin) -> bool {
                if (!pin) {
                    return false;
                }
                odb::dbITerm* it = nullptr;
                odb::dbBTerm* bt = nullptr;
                odb::dbModITerm* mit = nullptr;
                network->staToDb(pin, it, bt, mit);
                if (it) {
                    return hasExactZeroDamageHeadroom(
                        it, /*tier=*/0, pinCap(it), 0.0, false);
                }
                for (size_t si = 0; si < num_hold_scenes; ++si) {
                    const double s_slk = double(sta->slack(
                        pin, sta::RiseFallBoth::riseFall(),
                        single_hold_scenes[si], sta::MinMax::max()));
                    if (std::isnan(s_slk) ||
                        s_slk <= 1.85 * tier_cache[0].intr_max[si]) {
                        return false;
                    }
                }
                return true;
            };

            // Fast multi-round Setup-safe batch zero-displacement hold engine:
            //   1) Exact per-pin NLDM loaded delay (live slew + load + wire +
            //      upstream ΔC*R_drv) via LibertyCell::sceneCell(sc, mm).
            //   2) Delay-matched narrow-first 4-tier buffer selection so small
            //      and medium violations slide into narrow whitespace gaps.
            //   3) Upstream Short-Branch Isolation: for shared-endpoint FFs
            //      (e.g. DFFE enable/reset merge gates where a long setup path
            //      converges with a short hold path), redirect hold buffers
            //      onto upstream short-branch input pin(s) for 0.000 ps setup
            //      damage to the critical path.
            //   4) Exact sibling cap-delta guard + cluster loaded-delay
            //      re-verification + 96.8% physical utilization ceiling.
            if (!preplace && pin_hold_buf && use_inc_abacus) {
                const double dbu =
                    std::max(1.0, double(block->getDbUnitsPerMicron()));
                const double row_h_um =
                    (!block->getRows().empty() &&
                     block->getRows().begin()->getSite() &&
                     block->getRows().begin()->getSite()->getHeight() > 0)
                        ? double(block->getRows().begin()
                                     ->getSite()
                                     ->getHeight()) /
                              dbu
                        : 2.8;
                const double max_hold_buf_disp_um =
                    std::clamp(12.0 * row_h_um, 20.0, 40.0);
                const double weak_hold_buf_disp_um =
                    std::clamp(8.0 * row_h_um, 15.0, 26.0);
                const size_t base_round_ins_cap = std::clamp<size_t>(
                    std::max<size_t>(1, block->getInsts().size() / 15u), 200u,
                    800u);
                size_t round_ins_cap = base_round_ins_cap;
                size_t plan_start_offset = 0u;
                std::unordered_set<odb::dbITerm*> quarantined_hold_pins;
                double orig_disp_cap_rows = 30.0;
                unsigned round_rollbacks = 0u;
                unsigned total_disp_skipped = 0u;
                const int max_cluster_hpwl = static_cast<int>(25.0 * dbu);
                const std::unordered_set<odb::dbInst*> excl_inst_set(
                    runtime.constraints.excluded_instances.begin(),
                    runtime.constraints.excluded_instances.end());
                unsigned total_batch_bufs = 0;
                unsigned total_mid_bufs = 0;
                unsigned total_small_bufs = 0;
                unsigned total_tight_bufs = 0;
                unsigned total_upstream_isolated = 0;
                unsigned rounds_run = 0;
                auto isClockAnyMode = [&](odb::dbNet* n) {
                    if (!n) {
                        return false;
                    }
                    if (n->getSigType() == odb::dbSigType::CLOCK) {
                        return true;
                    }
                    auto* sn = network->dbToSta(n);
                    for (sta::Mode* m : sta->modes()) {
                        if (sta->isClock(sn, m)) {
                            return true;
                        }
                    }
                    return false;
                };
                for (unsigned round = 0; round < 24u; ++round) {
                    sta->ensureGraph();
                    hold_graph = sta->graph();
                    std::vector<double> cur_hold_wns(num_hold_scenes, 0.0);
                    std::vector<double> cur_hold_tns(num_hold_scenes, 0.0);
                    std::vector<double> cur_setup_wns(num_hold_scenes, 0.0);
                    std::vector<bool> tns_over(num_hold_scenes, false);
                    std::vector<bool> wns_over(num_hold_scenes, false);
                    std::vector<double> ep_target(num_hold_scenes,
                                                  hold_margin_s);
                    bool any_scene_needs_fix = false;
                    for (size_t si = 0; si < num_hold_scenes; ++si) {
                        sta::Scene* sc = hold_scenes[si];
                        if (!sc) {
                            continue;
                        }
                        sta::Slack hw = 0.0f;
                        sta::Slack sw = 0.0f;
                        sta::Vertex* ignored = nullptr;
                        sta->worstSlack(sc, sta::MinMax::min(), hw, ignored);
                        sta->worstSlack(sc, sta::MinMax::max(), sw, ignored);
                        const double ht = double(
                            sta->totalNegativeSlack(sc, sta::MinMax::min()));
                        cur_hold_wns[si] = std::isfinite(double(hw))
                                               ? double(hw)
                                               : 0.0;
                        cur_hold_tns[si] = std::isfinite(ht) ? ht : 0.0;
                        cur_setup_wns[si] =
                            std::isfinite(double(sw))
                                ? std::min(0.0, double(sw))
                                : 0.0;
                        tns_over[si] =
                            (-cur_hold_tns[si]) > kHoldTnsSafeTargetS;
                        wns_over[si] =
                            cur_hold_wns[si] < (hold_margin_s - 1e-13);
                        ep_target[si] =
                            tns_over[si] ? strict_hold_margin_s : hold_margin_s;
                        if (tns_over[si] || wns_over[si]) {
                            any_scene_needs_fix = true;
                        }
                    }
                    if (!any_scene_needs_fix) {
                        break;
                    }

                    const double cur_round_util =
                        computePhysicalRowUtilization(block).util;
                    // minHoldFix(t) is the loaded NLDM min delay of 1 buffer
                    // of tier t (with local wire cap only; actual post-route RC
                    // adds ~15-25% more hold delay). At >=85% density, prefer
                    // narrower tiers up to 1.25x/1.30x so dense designs avoid
                    // inserting wide delay cells that trigger congestion/DRC.
                    const double small_mult =
                        (cur_round_util >= 0.85) ? 1.25 : 1.15;
                    const double mid_mult =
                        (cur_round_util >= 0.85) ? 1.30 : 1.15;

                    // Exact sibling cap-delta guard: ensures replacing a load
                    // pin (or cluster) with a buffer never slows down a tight
                    // sibling on the same driver net.
                    const auto siblingSafeForBuf =
                        [&](odb::dbNet* net,
                            const std::unordered_set<odb::dbITerm*>& skip_set,
                            int tier, double removed_cap) -> bool {
                        if (!net || !tier_bufs[tier]) {
                            return false;
                        }
                        bool any_pos_dc = false;
                        std::vector<double> d_sib_sc(num_hold_scenes, 0.0);
                        for (size_t si = 0; si < num_hold_scenes; ++si) {
                            if (scene_w_setup[si] <= 0.0) {
                                continue;
                            }
                            const double dc =
                                tier_cache[tier].cin_max[si] - removed_cap;
                            if (dc > 0.0) {
                                const double rd = netDriverRes(
                                    net, si, sta::MinMax::max());
                                d_sib_sc[si] = rd * dc;
                                if (d_sib_sc[si] > 0.5e-12) {
                                    any_pos_dc = true;
                                }
                            }
                        }
                        if (!any_pos_dc) {
                            return true;
                        }
                        const auto checkSibPin = [&](const sta::Pin* sp) -> bool {
                            if (!sp) {
                                return true;
                            }
                            for (size_t si = 0; si < num_hold_scenes; ++si) {
                                if (scene_w_setup[si] <= 0.0 ||
                                    d_sib_sc[si] <= 0.5e-12) {
                                    continue;
                                }
                                const double ss = double(sta->slack(
                                    sp, sta::RiseFallBoth::riseFall(),
                                    single_hold_scenes[si], sta::MinMax::max()));
                                if (!std::isfinite(ss)) {
                                    continue;
                                }
                                const double wns_floor =
                                    cur_setup_wns[si] + 10.0e-12;
                                if (ss > 0.0) {
                                    if (ss - d_sib_sc[si] <= 2.0e-12) {
                                        return false;
                                    }
                                } else {
                                    if (d_sib_sc[si] > 1.5e-12 ||
                                        ss - d_sib_sc[si] <= wns_floor) {
                                        return false;
                                    }
                                }
                            }
                            return true;
                        };
                        for (auto* it : net->getITerms()) {
                            if (!it || skip_set.contains(it) ||
                                it->getIoType() == odb::dbIoType::OUTPUT) {
                                continue;
                            }
                            if (!checkSibPin(network->dbToSta(it))) {
                                return false;
                            }
                        }
                        for (auto* bt : net->getBTerms()) {
                            if (!bt ||
                                bt->getIoType() == odb::dbIoType::INPUT) {
                                continue;
                            }
                            if (!checkSibPin(network->dbToSta(bt))) {
                                return false;
                            }
                        }
                        return true;
                    };

                    // Pick the delay-matched narrow-first Zone-1 safe tier for
                    // a single pin using exact NLDM loaded delay.
                    const auto pickZone1Tier =
                        [&](odb::dbITerm* load_it, double worst_h_viol,
                            bool is_upstream_comb) -> int {
                        const double pcap = pinCap(load_it);
                        std::array<bool, kNumHoldTiers> fit{false, false, false,
                                                            false};
                        for (int t = 0; t < kNumHoldTiers; ++t) {
                            if (tier_bufs[t] &&
                                hasExactZeroDamageHeadroom(load_it, t, pcap,
                                                           0.0,
                                                           is_upstream_comb)) {
                                fit[t] = true;
                            }
                        }
                        auto minHoldFix = [&](int t) -> double {
                            double m = std::numeric_limits<double>::infinity();
                            for (size_t si = 0; si < num_hold_scenes; ++si) {
                                m = std::min(
                                    m, evalBufImpact(load_it, t, si,
                                                     sta::MinMax::min(), pcap,
                                                     0.0, is_upstream_comb));
                            }
                            return m;
                        };
                        if (fit[2] && worst_h_viol > 0.0) {
                            const double md = minHoldFix(2);
                            if (std::isfinite(md) &&
                                worst_h_viol <= small_mult * md) {
                                return 2;
                            }
                        }
                        if (fit[1] && worst_h_viol > 0.0) {
                            const double md = minHoldFix(1);
                            if (std::isfinite(md) &&
                                worst_h_viol <= mid_mult * md) {
                                return 1;
                            }
                        }
                        for (int t = 0; t < kNumHoldTiers; ++t) {
                            if (fit[t]) {
                                return t;
                            }
                        }
                        return -1;
                    };

                    // Upstream Short-Branch Isolation (Branch Cut):
                    // Walk 1..3 hops upstream through single-output comb merge
                    // gates (e.g. DFFE enable/reset MUXes) to isolate
                    // hold-violating short inputs that have ample Setup
                    // headroom across all scenes -> fixes Hold with 0.000 ps
                    // Setup damage to the long critical path.
                    std::function<bool(
                        odb::dbITerm*, const std::vector<bool>&, double,
                        unsigned, unsigned, std::unordered_set<odb::dbInst*>&,
                        std::vector<std::pair<odb::dbITerm*, int>>&)>
                        tryFindSafeUpstreamCut =
                            [&](odb::dbITerm* cur_load,
                                const std::vector<bool>& ep_needs_sc,
                                double worst_h_viol, unsigned depth,
                                unsigned max_cut,
                                std::unordered_set<odb::dbInst*>& visited_g,
                                std::vector<std::pair<odb::dbITerm*, int>>&
                                    out_cut) -> bool {
                        if (depth > 3u || out_cut.size() >= max_cut ||
                            !cur_load || !cur_load->getNet()) {
                            return false;
                        }
                        odb::dbNet* net = cur_load->getNet();
                        if (net->isDoNotTouch() || net->isSpecial() ||
                            net->getSigType() != odb::dbSigType::SIGNAL ||
                            isClockAnyMode(net)) {
                            return false;
                        }
                        odb::dbITerm* drv_it = nullptr;
                        unsigned drv_cnt = 0;
                        unsigned load_cnt = 0;
                        for (auto* it : net->getITerms()) {
                            if (it->getIoType() == odb::dbIoType::OUTPUT) {
                                drv_it = it;
                                ++drv_cnt;
                            } else if (it->getIoType() ==
                                       odb::dbIoType::INPUT) {
                                ++load_cnt;
                            }
                        }
                        for (auto* bt : net->getBTerms()) {
                            if (bt->getIoType() == odb::dbIoType::OUTPUT) {
                                ++load_cnt;
                            } else if (bt->getIoType() ==
                                       odb::dbIoType::INPUT) {
                                return false;
                            }
                        }
                        if (drv_cnt != 1u || !drv_it || !drv_it->getInst() ||
                            load_cnt > 4u) {
                            return false;
                        }
                        odb::dbInst* drv_inst = drv_it->getInst();
                        if (drv_inst->isFixed() || drv_inst->isDoNotTouch() ||
                            excl_inst_set.contains(drv_inst) ||
                            !visited_g.insert(drv_inst).second) {
                            return false;
                        }
                        auto* m = drv_inst->getMaster();
                        if (!m || !m->isCore()) {
                            return false;
                        }
                        auto* lc = network->libertyCell(network->dbToSta(m));
                        if (!lc || lc->hasSequentials() || lc->isMacro() ||
                            lc->isPad()) {
                            return false;
                        }
                        unsigned inst_out_cnt = 0;
                        std::vector<odb::dbITerm*> viol_inputs;
                        for (auto* in_it : drv_inst->getITerms()) {
                            if (in_it->getIoType() == odb::dbIoType::OUTPUT) {
                                ++inst_out_cnt;
                                continue;
                            }
                            if (in_it->getIoType() != odb::dbIoType::INPUT ||
                                !in_it->getNet() ||
                                in_it->getModNet() != nullptr) {
                                continue;
                            }
                            const sta::Pin* isp = network->dbToSta(in_it);
                            if (!isp) {
                                continue;
                            }
                            bool in_viol = false;
                            for (size_t si = 0; si < num_hold_scenes; ++si) {
                                if (!ep_needs_sc[si]) {
                                    continue;
                                }
                                const double ih = double(sta->slack(
                                    isp, sta::RiseFallBoth::riseFall(),
                                    single_hold_scenes[si], sta::MinMax::min()));
                                if (std::isfinite(ih) &&
                                    ih < ep_target[si] + 2.0e-12) {
                                    in_viol = true;
                                    break;
                                }
                            }
                            if (in_viol) {
                                viol_inputs.push_back(in_it);
                            }
                        }
                        if (inst_out_cnt != 1u || viol_inputs.empty() ||
                            viol_inputs.size() > max_cut) {
                            return false;
                        }
                        for (odb::dbITerm* in_it : viol_inputs) {
                            odb::dbNet* in_net = in_it->getNet();
                            if (!in_net || in_net->isDoNotTouch() ||
                                in_net->isSpecial() ||
                                in_net->getSigType() !=
                                    odb::dbSigType::SIGNAL ||
                                isClockAnyMode(in_net)) {
                                return false;
                            }
                            const int t = pickZone1Tier(
                                in_it, worst_h_viol, /*is_upstream_comb=*/true);
                            if (t >= 0) {
                                std::unordered_set<odb::dbITerm*> sk{in_it};
                                int chosen_t = -1;
                                for (int ct = t; ct < kNumHoldTiers; ++ct) {
                                    if (!tier_bufs[ct]) {
                                        continue;
                                    }
                                    if (ct != t &&
                                        !hasExactZeroDamageHeadroom(
                                            in_it, ct, pinCap(in_it), 0.0,
                                            true)) {
                                        continue;
                                    }
                                    if (siblingSafeForBuf(in_net, sk, ct,
                                                          pinCap(in_it))) {
                                        chosen_t = ct;
                                        break;
                                    }
                                }
                                if (chosen_t >= 0) {
                                    out_cut.emplace_back(in_it, chosen_t);
                                    if (out_cut.size() > max_cut) {
                                        return false;
                                    }
                                    continue;
                                }
                            }
                            if (depth < 3u) {
                                if (!tryFindSafeUpstreamCut(
                                        in_it, ep_needs_sc, worst_h_viol,
                                        depth + 1u, max_cut, visited_g,
                                        out_cut)) {
                                    return false;
                                }
                            } else {
                                return false;
                            }
                        }
                        return !out_cut.empty() && out_cut.size() <= max_cut;
                    };

                    std::array<
                        std::unordered_map<odb::dbNet*,
                                           std::vector<odb::dbITerm*>>,
                        kNumHoldTiers>
                        net_groups_by_tier;
                    std::vector<std::pair<odb::dbITerm*, int>> upstream_plans;
                    std::vector<double> ep_h(num_hold_scenes, 0.0);
                    std::vector<bool> ep_needs_sc(num_hold_scenes, false);
                    std::unordered_set<odb::dbITerm*> seen_pins;

                    for (sta::Vertex* ep : sta->endpoints()) {
                        if (!ep || !ep->pin()) {
                            continue;
                        }
                        bool needs_ep = false;
                        double worst_h_viol = 0.0;
                        for (size_t si = 0; si < num_hold_scenes; ++si) {
                            const double hs = double(sta->slack(
                                ep->pin(), sta::RiseFallBoth::riseFall(),
                                single_hold_scenes[si], sta::MinMax::min()));
                            ep_h[si] = hs;
                            ep_needs_sc[si] =
                                (std::isfinite(hs) && hs < ep_target[si]);
                            if (ep_needs_sc[si]) {
                                needs_ep = true;
                                worst_h_viol = std::max(
                                    worst_h_viol, ep_target[si] - hs);
                            }
                        }
                        if (!needs_ep) {
                            continue;
                        }
                        odb::dbITerm* iterm = nullptr;
                        odb::dbBTerm* bterm = nullptr;
                        odb::dbModITerm* moditerm = nullptr;
                        network->staToDb(ep->pin(), iterm, bterm, moditerm);
                        if (!iterm || !iterm->getNet() || !iterm->getInst() ||
                            iterm->getIoType() != odb::dbIoType::INPUT ||
                            iterm->getModNet() != nullptr) {
                            continue;
                        }
                        auto* net = iterm->getNet();
                        if (net->isDoNotTouch() || net->isSpecial() ||
                            net->getSigType() != odb::dbSigType::SIGNAL ||
                            isClockAnyMode(net)) {
                            continue;
                        }
                        if (!seen_pins.insert(iterm).second) {
                            continue;
                        }
                        // Zone 1 at endpoint D (zero setup damage across all
                        // scenes using exact NLDM loaded delay). Keeping safe
                        // endpoints here preserves multi-load clustering and
                        // avoids splitting shared nets on dense designs.
                        const int tier = pickZone1Tier(
                            iterm, worst_h_viol, /*is_upstream_comb=*/false);
                        if (tier >= 0) {
                            net_groups_by_tier[tier][net].push_back(iterm);
                            continue;
                        }
                        // Endpoint D is genuinely setup-tight: try Upstream
                        // Short-Branch Isolation for 0.000 ps Setup damage on
                        // the long path converging at this FF. On ultra-dense
                        // chips (>=90% util), limit to 1-for-1 cuts so area
                        // never expands into routing congestion.
                        {
                            const unsigned up_max_cut =
                                (cur_round_util >= 0.90) ? 1u : 3u;
                            std::unordered_set<odb::dbInst*> visited_g;
                            std::vector<std::pair<odb::dbITerm*, int>> cut;
                            if (tryFindSafeUpstreamCut(iterm, ep_needs_sc,
                                                       worst_h_viol, 1u,
                                                       up_max_cut, visited_g,
                                                       cut)) {
                                for (const auto& [up_it, up_t] : cut) {
                                    if (seen_pins.insert(up_it).second) {
                                        upstream_plans.emplace_back(up_it,
                                                                    up_t);
                                    }
                                }
                                ++total_upstream_isolated;
                                continue;
                            }
                        }
                        // Do not sacrifice Setup WNS for Hold via speculative
                        // tradeoff insertion.
                    }

                    struct PlannedCluster {
                        odb::dbNet* net = nullptr;
                        odb::dbMaster* master = nullptr;
                        int tier = 0;
                        std::vector<odb::dbITerm*> loads;
                        int x = 0;
                        int y = 0;
                    };
                    std::vector<PlannedCluster> plans;
                    plans.reserve(seen_pins.size());
                    // 1) Enqueue upstream short-branch isolated plans (1-load
                    //    placed right next to the combinational merge gate).
                    std::sort(upstream_plans.begin(), upstream_plans.end(),
                              [](const auto& a, const auto& b) {
                                  return a.first->getInst()->getId() <
                                         b.first->getInst()->getId();
                              });
                    for (const auto& [up_it, up_t] : upstream_plans) {
                        int ux = 0, uy = 0;
                        up_it->getInst()->getLocation(ux, uy);
                        plans.push_back({up_it->getNet(), tier_bufs[up_t], up_t,
                                         {up_it}, ux, uy});
                    }
                    // 2) Cluster Zone-1 endpoint pins while re-verifying exact
                    //    loaded setup delay & sibling cap inside every cluster!
                    for (int tier = 0; tier < kNumHoldTiers; ++tier) {
                        auto& net_groups = net_groups_by_tier[tier];
                        if (net_groups.empty() || !tier_bufs[tier]) {
                            continue;
                        }
                        const double tier_max_cap = tier_max_caps[tier];
                        std::vector<odb::dbNet*> ordered_nets;
                        ordered_nets.reserve(net_groups.size());
                        for (const auto& [n, _] : net_groups) {
                            ordered_nets.push_back(n);
                        }
                        std::sort(ordered_nets.begin(), ordered_nets.end(),
                                  [](odb::dbNet* a, odb::dbNet* b) {
                                      return a->getId() < b->getId();
                                  });
                        for (odb::dbNet* net : ordered_nets) {
                            auto& loads = net_groups[net];
                            std::sort(loads.begin(), loads.end(),
                                      [](odb::dbITerm* a, odb::dbITerm* b) {
                                          int ax = 0, ay = 0, bx = 0, by = 0;
                                          a->getInst()->getLocation(ax, ay);
                                          b->getInst()->getLocation(bx, by);
                                          if (ax != bx) {
                                              return ax < bx;
                                          }
                                          if (ay != by) {
                                              return ay < by;
                                          }
                                          return a->getInst()->getId() <
                                                 b->getInst()->getId();
                                      });
                            std::vector<bool> used(loads.size(), false);
                            for (size_t i = 0; i < loads.size(); ++i) {
                                if (used[i]) {
                                    continue;
                                }
                                used[i] = true;
                                int lx = 0, ly = 0;
                                loads[i]->getInst()->getLocation(lx, ly);
                                int min_x = lx, max_x = lx, min_y = ly,
                                    max_y = ly;
                                double c_cap = pinCap(loads[i]);
                                std::vector<odb::dbITerm*> cluster{loads[i]};
                                for (size_t j = i + 1;
                                     j < loads.size() && cluster.size() < 8u;
                                     ++j) {
                                    if (used[j]) {
                                        continue;
                                    }
                                    int jx = 0, jy = 0;
                                    loads[j]->getInst()->getLocation(jx, jy);
                                    const int n_min_x = std::min(min_x, jx);
                                    const int n_max_x = std::max(max_x, jx);
                                    const int n_min_y = std::min(min_y, jy);
                                    const int n_max_y = std::max(max_y, jy);
                                    const int n_hpwl =
                                        (n_max_x - n_min_x) +
                                        (n_max_y - n_min_y);
                                    const double j_cap = pinCap(loads[j]);
                                    const double n_cap = c_cap + j_cap;
                                    if (n_hpwl > max_cluster_hpwl ||
                                        n_cap > tier_max_cap) {
                                        continue;
                                    }
                                    const double n_hpwl_m =
                                        (double(n_hpwl) / dbu) * 1e-6;
                                    bool cluster_safe =
                                        hasExactZeroDamageHeadroom(
                                            loads[j], tier, n_cap, n_hpwl_m,
                                            false);
                                    if (cluster_safe) {
                                        for (auto* cl : cluster) {
                                            if (!hasExactZeroDamageHeadroom(
                                                    cl, tier, n_cap, n_hpwl_m,
                                                    false)) {
                                                cluster_safe = false;
                                                break;
                                            }
                                        }
                                    }
                                    if (!cluster_safe) {
                                        continue;
                                    }
                                    used[j] = true;
                                    min_x = n_min_x;
                                    max_x = n_max_x;
                                    min_y = n_min_y;
                                    max_y = n_max_y;
                                    c_cap = n_cap;
                                    cluster.push_back(loads[j]);
                                }
                                std::unordered_set<odb::dbITerm*> cl_set(
                                    cluster.begin(), cluster.end());
                                int eff_tier = tier;
                                odb::dbMaster* eff_master = tier_bufs[tier];
                                if (!siblingSafeForBuf(net, cl_set, tier,
                                                       c_cap)) {
                                    bool demoted = false;
                                    const double cl_hpwl_m =
                                        (double((max_x - min_x) +
                                                (max_y - min_y)) /
                                         dbu) *
                                        1e-6;
                                    for (int dt = tier + 1; dt < kNumHoldTiers;
                                         ++dt) {
                                        if (!tier_bufs[dt] ||
                                            c_cap > tier_max_caps[dt]) {
                                            continue;
                                        }
                                        if (!siblingSafeForBuf(net, cl_set, dt,
                                                               c_cap)) {
                                            continue;
                                        }
                                        bool dt_ok = true;
                                        for (auto* cl : cluster) {
                                            if (!hasExactZeroDamageHeadroom(
                                                    cl, dt, c_cap, cl_hpwl_m,
                                                    false)) {
                                                dt_ok = false;
                                                break;
                                            }
                                        }
                                        if (dt_ok) {
                                            eff_tier = dt;
                                            eff_master = tier_bufs[dt];
                                            demoted = true;
                                            break;
                                        }
                                    }
                                    if (!demoted) {
                                        continue;
                                    }
                                }
                                int64_t sx = 0, sy = 0;
                                for (auto* cl : cluster) {
                                    int cx = 0, cy = 0;
                                    cl->getInst()->getLocation(cx, cy);
                                    sx += cx;
                                    sy += cy;
                                }
                                const int n_cl =
                                    static_cast<int>(cluster.size());
                                plans.push_back(
                                    {net, eff_master, eff_tier,
                                     std::move(cluster),
                                     static_cast<int>(sx / n_cl),
                                     static_cast<int>(sy / n_cl)});
                            }
                        }
                    }

                    if (plans.empty()) {
                        break;
                    }
                    const PhysicalUtilization round_phys =
                        computePhysicalRowUtilization(block);
                    double batch_free_area = std::max(
                        0.0, 0.968 * round_phys.placeable_area_dbu2 -
                                 round_phys.movable_area_dbu2);
                    if (batch_free_area <= 0.0) {
                        spdlog::info(
                            "hold: batch zero-disp pre-pass reached physical "
                            "utilization ceiling ({:.1f}% >= 96.8%); stopping",
                            100.0 * round_phys.util);
                        break;
                    }
                    double setup_wns_pre =
                        std::numeric_limits<double>::infinity();
                    for (size_t si = 0; si < num_hold_scenes; ++si) {
                        if (scene_w_setup[si] > 0.0 && hold_scenes[si]) {
                            sta::Slack sw = 0.0f;
                            sta::Vertex* ign = nullptr;
                            sta->worstSlack(hold_scenes[si], sta::MinMax::max(),
                                            sw, ign);
                            if (std::isfinite(double(sw))) {
                                setup_wns_pre =
                                    std::min(setup_wns_pre, double(sw));
                            }
                        }
                    }
                    if (!std::isfinite(setup_wns_pre)) {
                        setup_wns_pre =
                            double(sta->worstSlack(sta::MinMax::max()));
                    }
                    sta->checkSlewsPreamble();
                    sta->checkCapacitancesPreamble(sta->scenes());
                    const unsigned slew_pre = sta->maxSlewViolationCount();
                    const unsigned cap_pre =
                        sta->maxCapacitanceViolationCount();

                    snapshot_before_pass();
                    EcoTransaction round_tx(block);
                    hold_abacus.beginTx();
                    unsigned round_ins = 0;
                    unsigned r_mid = 0, r_small = 0, r_tight = 0;
                    std::vector<odb::dbITerm*> round_touched_pins;
                    const size_t n_plans = plans.size();
                    const size_t start_off =
                        (n_plans > 0u) ? (plan_start_offset % n_plans) : 0u;
                    for (size_t pi = 0; pi < n_plans; ++pi) {
                        const auto& pl = plans[(start_off + pi) % n_plans];
                        if (round_ins >= round_ins_cap) {
                            break;
                        }
                        bool any_quarantined = false;
                        for (auto* it : pl.loads) {
                            if (quarantined_hold_pins.contains(it)) {
                                any_quarantined = true;
                                break;
                            }
                        }
                        if (any_quarantined) {
                            continue;
                        }
                        const double buf_area =
                            double(pl.master->getWidth()) *
                            double(pl.master->getHeight());
                        if (buf_area > batch_free_area) {
                            continue;
                        }
                        // Pre-check local placement distance so dense hotspots
                        // never teleport weak hold buffers across the chip and
                        // trigger max_slew / setup detours.
                        const auto disp_est =
                            hold_abacus.estimateInsertDisplacement(
                                pl.x, pl.y,
                                static_cast<int>(pl.master->getWidth()), dbu);
                        const double tier_disp_lim =
                            (pl.tier >= 2) ? weak_hold_buf_disp_um
                                           : max_hold_buf_disp_um;
                        const double snap_disp_um =
                            (std::abs(disp_est.snapped_x_dbu - pl.x) +
                             std::abs(disp_est.snapped_y_dbu - pl.y)) /
                            dbu;
                        if (!disp_est.feasible ||
                            snap_disp_um > tier_disp_lim ||
                            disp_est.orig_disp_delta_um >
                                orig_disp_cap_rows * row_h_um) {
                            ++total_disp_skipped;
                            continue;
                        }
                        BufferInsertionOptions bopt;
                        bopt.location = BufferLocation{pl.x, pl.y};
                        bopt.buffer_name_prefix = "hold_b";
                        bopt.net_name_prefix = "hold_b_net";
                        bool ok = false;
                        if (pl.loads.size() == 1u) {
                            ok = static_cast<bool>(
                                OpenDbBufferInserter::insertBufferBeforeLoad(
                                    pl.loads.front(), pl.master, bopt));
                        } else {
                            std::vector<odb::dbObject*> obj_loads;
                            obj_loads.reserve(pl.loads.size());
                            for (auto* it : pl.loads) {
                                obj_loads.push_back(it);
                            }
                            ok = static_cast<bool>(
                                OpenDbBufferInserter::insertBufferBeforeLoads(
                                    pl.net, obj_loads, pl.master, bopt));
                        }
                        if (ok) {
                            batch_free_area =
                                std::max(0.0, batch_free_area - buf_area);
                            ++round_ins;
                            for (auto* it : pl.loads) {
                                round_touched_pins.push_back(it);
                            }
                            if (pl.tier == 1) {
                                ++r_mid;
                            } else if (pl.tier == 2) {
                                ++r_small;
                            } else if (pl.tier == 3) {
                                ++r_tight;
                            }
                        }
                    }
                    if (round_ins == 0u) {
                        round_tx.commit();
                        hold_abacus.commitTx();
                        break;
                    }
                    session.reconnectSupplies();
                    bool abacus_reinit = false;
                    const bool round_inc_ok =
                        hold_place_and_refresh(&round_tx, &abacus_reinit);

                    double setup_wns_post =
                        std::numeric_limits<double>::infinity();
                    for (size_t si = 0; si < num_hold_scenes; ++si) {
                        if (scene_w_setup[si] > 0.0 && hold_scenes[si]) {
                            sta::Slack sw = 0.0f;
                            sta::Vertex* ign = nullptr;
                            sta->worstSlack(hold_scenes[si], sta::MinMax::max(),
                                            sw, ign);
                            if (std::isfinite(double(sw))) {
                                setup_wns_post =
                                    std::min(setup_wns_post, double(sw));
                            }
                        }
                    }
                    if (!std::isfinite(setup_wns_post)) {
                        setup_wns_post =
                            double(sta->worstSlack(sta::MinMax::max()));
                    }
                    sta->checkSlewsPreamble();
                    sta->checkCapacitancesPreamble(sta->scenes());
                    const unsigned slew_post = sta->maxSlewViolationCount();
                    const unsigned cap_post =
                        sta->maxCapacitanceViolationCount();
                    const double setup_guard =
                        std::max(35e-12, 0.02 * ref_clk_period_s);
                    const bool setup_damaged =
                        std::isfinite(setup_wns_pre) &&
                        std::isfinite(setup_wns_post) &&
                        (setup_wns_post < setup_wns_pre - setup_guard);
                    const bool drv_exploded =
                        (slew_post >
                         slew_pre + std::max<unsigned>(35u, slew_pre / 5u)) ||
                        (cap_post >
                         cap_pre + std::max<unsigned>(10u, cap_pre / 5u));
                    if ((setup_damaged || drv_exploded) && round_inc_ok) {
                        spdlog::warn(
                            "hold: batch pre-pass round {} (+{} bufs) degraded "
                            "setup/DRV (WNS {:.4f}->{:.4f}ns, slew {}->{}, cap "
                            "{}->{}); rolling back round",
                            round + 1, round_ins, setup_wns_pre * 1e9,
                            setup_wns_post * 1e9, slew_pre, slew_post, cap_pre,
                            cap_post);
                        // Keep incremental GR live across undoEco (identical to
                        // ConeOpt rollback) so seeded GR guides are never wiped
                        // and only rolled-back nets are incrementally refreshed.
                        round_tx.rollback();
                        if (!abacus_reinit) {
                            hold_abacus.rollbackTx();
                        } else {
                            use_inc_abacus = hold_abacus.init(
                                block, hold_protected_insts, hold_pad);
                        }
                        session.refresh();
                        if (gr_mode) {
                            session.markGrClean();
                        }
                        ++round_rollbacks;
                        if (round_ins <= 64u) {
                            // Quarantine this small failing slice so a single
                            // setup-sensitive pin cannot stall the remaining
                            // thousands of clean hold endpoints.
                            for (auto* it : round_touched_pins) {
                                quarantined_hold_pins.insert(it);
                            }
                            round_ins_cap =
                                std::min<size_t>(400u, base_round_ins_cap);
                        } else {
                            // Halve batch cap and rotate start offset so the
                            // next trial skips past the failing leading slice.
                            plan_start_offset += round_ins;
                            round_ins_cap =
                                std::max<size_t>(48u, round_ins_cap / 2u);
                        }
                        orig_disp_cap_rows =
                            std::max(8.0, orig_disp_cap_rows * 0.75);
                        if (round_rollbacks >= 8u || !use_inc_abacus) {
                            break;
                        }
                        continue;
                    }
                    round_tx.commit();
                    if (!abacus_reinit && round_inc_ok) {
                        hold_abacus.commitTx();
                    }
                    plan_start_offset = 0u;
                    total_batch_bufs += round_ins;
                    total_mid_bufs += r_mid;
                    total_small_bufs += r_small;
                    total_tight_bufs += r_tight;
                    ++rounds_run;
                    if (!use_inc_abacus) {
                        break;
                    }
                }
                if (total_batch_bufs > 0u || total_disp_skipped > 0u) {
                    const unsigned total_t0_bufs =
                        total_batch_bufs - total_mid_bufs - total_small_bufs -
                        total_tight_bufs;
                    spdlog::info(
                        "hold: batch zero-disp pre-pass inserted +{} buffers "
                        "({}={} + {}={} + {}={} + {}={} [upstream_isolated={}, "
                        "disp_skipped={}]) "
                        "in {} round(s); hold WNS={:.3f}ns TNS={:.3f}ns "
                        "setup WNS={:.4f}ns TNS={:.2f}ns",
                        total_batch_bufs, pin_hold_buf->getName(),
                        total_t0_bufs,
                        mid_hold_buf ? mid_hold_buf->getName() : "none",
                        total_mid_bufs,
                        small_hold_buf ? small_hold_buf->getName() : "none",
                        total_small_bufs,
                        trade_buf ? trade_buf->getName() : "none",
                        total_tight_bufs, total_upstream_isolated,
                        total_disp_skipped, rounds_run,
                        double(sta->worstSlack(sta::MinMax::min())) * 1e9,
                        double(sta->totalNegativeSlack(sta::MinMax::min())) *
                            1e9,
                        double(sta->worstSlack(sta::MinMax::max())) * 1e9,
                        double(sta->totalNegativeSlack(sta::MinMax::max())) *
                            1e9);
                }
            }

            runOrdHold(
                session, options.repair.hold,
                [&]() { (void)hold_place_and_refresh(nullptr, nullptr); },
                snapshot_before_pass);

            // Pin-isolated hold cleanup for multi-mode / scan endpoints (e.g.,
            // scan SI pins sharing a functional setup-critical QN driver) that
            // OpenROAD repair_timing -hold skipped to protect sibling setup
            // paths: insert minimum-Cin delay buffers strictly before each
            // remaining hold-violating load pin with positive setup slack.
            if (!preplace && pin_hold_buf) {
                {
                    unsigned total_pin_bufs = 0;
                    for (unsigned round = 0; round < 4u; ++round) {
                        sta->ensureGraph();
                        hold_graph = sta->graph();
                        std::vector<odb::dbITerm*> target_pins;
                        std::unordered_set<odb::dbITerm*> seen_pins;
                        for (sta::Vertex* ep : sta->endpoints()) {
                            if (!ep || !ep->pin()) {
                                continue;
                            }
                            const double h_slk = double(sta->slack(
                                ep->pin(), sta::RiseFallBoth::riseFall(),
                                sta->scenes(), sta::MinMax::min()));
                            if (!std::isfinite(h_slk) ||
                                h_slk >= hold_margin_s) {
                                continue;
                            }
                            if (!hasPerSceneSetupHeadroom(ep->pin())) {
                                continue;
                            }
                            odb::dbITerm* iterm = nullptr;
                            odb::dbBTerm* bterm = nullptr;
                            odb::dbModITerm* moditerm = nullptr;
                            network->staToDb(ep->pin(), iterm, bterm, moditerm);
                            if (!iterm || !iterm->getNet() ||
                                !iterm->getInst() ||
                                iterm->getIoType() != odb::dbIoType::INPUT) {
                                continue;
                            }
                            auto* net = iterm->getNet();
                            if (net->isDoNotTouch() || net->isSpecial() ||
                                net->getSigType().isSupply() ||
                                sta->isClock(network->dbToSta(net),
                                             sta->cmdMode())) {
                                continue;
                            }
                            if (seen_pins.insert(iterm).second) {
                                target_pins.push_back(iterm);
                            }
                        }
                        if (target_pins.empty()) {
                            break;
                        }
                        const PhysicalUtilization pin_phys =
                            computePhysicalRowUtilization(block);
                        double pin_free_area = std::max(
                            0.0, 0.970 * pin_phys.placeable_area_dbu2 -
                                     pin_phys.movable_area_dbu2);
                        if (pin_free_area <= 0.0) {
                            break;
                        }
                        const double pin_buf_area =
                            double(pin_hold_buf->getWidth()) *
                            double(pin_hold_buf->getHeight());
                        snapshot_before_pass();
                        unsigned round_ins = 0;
                        for (auto* load_it : target_pins) {
                            if (pin_buf_area > pin_free_area) {
                                break;
                            }
                            int lx = 0, ly = 0;
                            load_it->getInst()->getLocation(lx, ly);
                            BufferInsertionOptions bopt;
                            bopt.location = BufferLocation{lx, ly};
                            bopt.buffer_name_prefix = "hold_pin";
                            bopt.net_name_prefix = "hold_pin_net";
                            auto ins =
                                OpenDbBufferInserter::insertBufferBeforeLoad(
                                    load_it, pin_hold_buf, bopt);
                            if (ins) {
                                pin_free_area =
                                    std::max(0.0, pin_free_area - pin_buf_area);
                                ++round_ins;
                            }
                        }
                        if (round_ins == 0u) {
                            break;
                        }
                        total_pin_bufs += round_ins;
                        session.reconnectSupplies();
                        (void)hold_place_and_refresh(nullptr, nullptr);
                    }
                    if (total_pin_bufs > 0u) {
                        spdlog::info(
                            "hold: pin-isolated cleanup inserted +{} {} "
                            "buffers on setup-safe hold endpoints",
                            total_pin_bufs, pin_hold_buf->getName());
                    }
                }
            }
            if (!preplace && session.hasSeededGlobalRouting()) {
                (void)runZeroDispSameFootprintPolish(
                    session, hold_margin_s,
                    runtime.constraints.excluded_instances);
            }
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
            // Mid-placement flow on an unlegalized coarse-GP layout (no
            // legalization or check_placement so cells keep GP coordinates and
            // newly inserted tree buffers stay at spatial cluster centroids):
            //   1. Spatial HFN tree rebuild + utilization-gated DRV repair
            //      (skipped when physical row utilization >= 85% to preserve
            //      CTS headroom) + utilization-capped sensitivity sizing, so
            //      resyn diagnostics see clean gate delays without bloating
            //      already-dense floorplans.
            //   2. Diagnostic-gated ABC critical-cone resynthesis.
            //   3. If resyn commits, strip stale buffers and re-run the same
            //      utilization-gated HFN + DRV + sizing pass for Phase-2 GP.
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
            constexpr double kMidplaceOrdDesignMaxUtil = 0.85;
            auto runMidplacePass = [&]() {
                buildMidplaceSpatialHfnTrees();
                refresh();
                const double pre_ord_util =
                    computePhysicalRowUtilization(block).util;
                if (pre_ord_util < kMidplaceOrdDesignMaxUtil) {
                    spdlog::info(
                        "midplace: running repair_design "
                        "(phys_util={:.1f}% < {:.1f}% cap)",
                        pre_ord_util * 100.0, kMidplaceOrdDesignMaxUtil * 100.0);
                    runOrdDesign(session, options.repair.ord, refresh,
                                 kMidplaceOrdDesignMaxUtil);
                } else {
                    spdlog::info(
                        "midplace: skipping repair_design at high physical "
                        "utilization ({:.1f}% >= {:.1f}%) to preserve CTS headroom",
                        pre_ord_util * 100.0, kMidplaceOrdDesignMaxUtil * 100.0);
                }
                const double cur_util =
                    computePhysicalRowUtilization(block).util;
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
            const double final_util = computePhysicalRowUtilization(block).util;
            if (residual_drv > 0 && final_util < kMidplaceOrdDesignMaxUtil) {
                runOrdDesign(session, options.repair.ord, refresh,
                             kMidplaceOrdDesignMaxUtil);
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
