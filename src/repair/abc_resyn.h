// SPDX-FileCopyrightText: 2026 ICT, CAS
// SPDX-License-Identifier: Apache-2.0
#pragma once

#include "repair/config.h"

#include <string>

namespace odb {
class dbBlock;
}
namespace sta {
class dbSta;
class LibertyCell;
}
namespace rsz {
class Resizer;
}
namespace utl {
class Logger;
}

namespace ecc {

struct ResynDiagnostics {
    unsigned analyzed_paths = 0;
    unsigned violating_endpoints = 0;
    float wns = 0.0f;
    float tns = 0.0f;
    double avg_stages = 0.0;
    double d_fo4 = 0.0;
    double clock_period = 0.0;
    double lvt_ratio = 0.0;
    double wire_delay_ratio = 0.0;
    double complex_gate_ratio = 0.0;
    double complex_delay_ratio = 0.0;
    double depth_clock_ratio = 0.0;
    bool triggered = false;
    std::string reason;
};

struct ResynResult {
    ResynDiagnostics diagnostics;
    bool attempted = false;
    bool committed = false;
    bool cec_passed = false;
    unsigned cut_endpoints = 0;
    unsigned cut_instances_before = 0;
    unsigned cut_instances_after = 0;
    unsigned placed_new_instances = 0;
    double abc_delay_before_ps = 0.0;
    double abc_delay_after_ps = 0.0;
    int abc_levels_before = 0;
    int abc_levels_after = 0;
    double util_before = 0.0;
    double util_after = 0.0;
    double elapsed_seconds = 0.0;
    std::string message;
};

// PDK-agnostic Liberty classifiers used by both diagnostics and ABC mapping.
// Returns the number of signal input pins on *cell* (excluding power/ground).
unsigned countSignalInputPins(const sta::LibertyCell* cell);

// Computes the worst-case CMOS series transistor stack depth (PMOS or NMOS) of a
// single-output combinational cell from its Liberty FuncExpr. Returns 0 if
// unavailable or non-combinational.
unsigned cmosSeriesStackDepth(const sta::LibertyCell* cell);

// Returns true for high-stack complex combinational gates (>= 5 inputs, or
// 4 inputs with >= 3 series transistors / multi-stage non-inverting structure).
// Fast 2-stack 4-input gates (e.g. AOI22 / OAI22) return false.
bool isHighStackComplexCell(const sta::LibertyCell* cell);

// Returns true for complex gates counted by critical-path diagnostics
// (high-stack >= 4-input gates or 3-input positive-unate multi-stage gates).
bool isDiagnosticComplexCell(const sta::LibertyCell* cell);

class AbcResynRepairer {
  public:
    static ResynDiagnostics diagnose(odb::dbBlock* block, sta::dbSta* sta,
                                     const ResynSettings& options);

    static ResynResult run(odb::dbBlock* block, sta::dbSta* sta,
                           rsz::Resizer* resizer, utl::Logger* logger,
                           const ResynSettings& options);
};

} // namespace ecc
