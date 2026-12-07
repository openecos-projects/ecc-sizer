// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "design_session.h"
#include "repair/config.h"

#include <string>

namespace ecc {

enum class LegacyEccMode {
    PreflightNoop,
    Preplace,
    PreplaceGain,
    RemoveBuffers,
    Midplace,
    Resyn,
    HoldOnly,
    LegalizeOnly,
    PostCtsSetup,
    SetupPolish
};

struct LegacyEccOptions {
    LegacyEccMode mode = LegacyEccMode::PostCtsSetup;
    DesignInputs inputs;
    RepairConfig repair;
    unsigned dp_padding = 1;
    std::string output_prefix;
    std::string top_module;
    std::string verilog_file;
    std::string output_dir = ".";
    bool explicit_outputs = false;
};

// Returns true when argv invokes the legacy ECC CLI (`-env` / `-f`).
bool isLegacyEccInvocation(int argc, char** argv);

// Parse `Sizer -env <env_file> -f <cmd_file>` (plus optional `-profile [file]`).
// When both files open cleanly and specify no design inputs (e.g.
// `Sizer -env /dev/null -f /dev/null`), returns mode == LegacyEccMode::PreflightNoop.
LegacyEccOptions parseLegacyEccArgs(int argc, char** argv,
                                    unsigned default_sta_threads);

// Parse explicit env/cmd files directly.
LegacyEccOptions parseLegacyEccFiles(const std::string& env_path,
                                     const std::string& cmd_path,
                                     unsigned default_sta_threads);

} // namespace ecc
