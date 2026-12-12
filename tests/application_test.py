#!/usr/bin/env python3
"""Exercise the real CLI, OpenROAD loader, stage composition and ODB output."""
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import unittest

BINARY = Path(sys.argv.pop(1)).resolve()
ROOT = Path(__file__).resolve().parents[1]
TECH = ROOT / "thirdparty/OpenROAD/test/Nangate45/Nangate45.lef"
LIB = ROOT / "thirdparty/OpenROAD/test/Nangate45/Nangate45_typ.lib"
MIN_LIB = ROOT / "thirdparty/OpenROAD/test/Nangate45/Nangate45_fast.lib"
SDC = ROOT / "tests/data/fanout_repair_sta.sdc"


class ApplicationTest(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(prefix="sizer [input] ")
        self.addCleanup(self.temp.cleanup)
        self.work = Path(self.temp.name)
        self.script = self.work / "design {input}.tcl"
        self.script.write_text(f"""
read_lef {{{TECH}}}
read_liberty {{{LIB}}}
read_verilog {{{ROOT / 'tests/data/fanout_repair_sta.v'}}}
link_design top
add_global_connection -net VDD -inst_pattern .* -pin_pattern VDD -power
add_global_connection -net VSS -inst_pattern .* -pin_pattern VSS -ground
global_connect
initialize_floorplan -die_area {{0 0 100 100}} -core_area {{5 5 95 95}} \\
    -site FreePDK45_38x28_10R_NP_162NW_34O
set x 10000
foreach inst [[ord::get_db_block] getInsts] {{
    $inst setLocation $x 10000
    $inst setPlacementStatus PLACED
    incr x 2000
}}
set y 10000
foreach term [[ord::get_db_block] getBTerms] {{
    set pin [odb::dbBPin_create $term]
    odb::dbBox_create $pin [[ord::get_db_tech] findLayer metal2] 10000 $y 10100 [expr {{$y + 100}}]
    $pin setPlacementStatus PLACED
    incr y 2000
}}
read_sdc {{{SDC}}}
set_wire_rc -signal -layer metal2
set_wire_rc -clock -layer metal2
set_max_fanout 4 [current_design]
""")

    def run_sizer(self, *args, ok=True):
        result = subprocess.run(
            [str(BINARY), *map(str, args)], cwd=self.work,
            env=dict(os.environ, QT_QPA_PLATFORM="offscreen"),
            capture_output=True, text=True, timeout=180,
        )
        output = result.stdout + result.stderr
        if ok:
            self.assertEqual(result.returncode, 0, output)
        else:
            self.assertNotEqual(result.returncode, 0, output)
        return output

    def test_help_and_invalid_arguments(self):
        self.assertIn("--flow", self.run_sizer("--help"))
        for args in (("--threads",), ("--wat",),
                     (self.script, "--flow", "unknown"),
                     (self.script, "--legalizer", "missing"),
                     (self.script, "--set", "unknown.option=true"),
                     (self.script, "--flow", "drv,"),
                     (self.script, "--set", "common.max_fanout=1"),
                     ("--def", "missing.def")):
            self.run_sizer(*args, ok=False)

    def test_checked_tcl_failure_stops_before_output(self):
        self.script.write_text('error "deliberate input failure"\n')
        output = self.run_sizer(self.script, "--threads", "1", ok=False)
        self.assertIn("deliberate input failure", output)
        self.assertFalse(list(self.work.glob("*.odb")))

    def test_invalid_flow_is_rejected_before_loading_design(self):
        self.script.write_text('error "input must not execute"\n')
        for flow in ("drv,preplace", "preplace,setup", "path,preplace-gain",
                     "preplace-gain,drv", "preplace,preplace"):
            with self.subTest(flow=flow):
                output = self.run_sizer(self.script, "--flow", flow, ok=False)
                self.assertIn("independent flow", output)
                self.assertNotIn("input must not execute", output)
        for flow in ("preplace", "preplace-gain", "vg", "gobi", "pbbi"):
            for rc in (("--spef", "missing.spef"), ("--global-routing",)):
                with self.subTest(flow=flow, rc=rc):
                    output = self.run_sizer(self.script, "--flow", flow, *rc,
                                            ok=False)
                    self.assertIn("zero wire RC" if flow.startswith("preplace")
                                  else "placement RC", output)
                    self.assertNotIn("input must not execute", output)
        for args in (("--flow", "path", "--spef", "missing.spef"),
                     ("--flow", "path", "--global-routing",
                      "--set", "buffer.path.incremental_parasitics=true")):
            with self.subTest(args=args):
                output = self.run_sizer(self.script, *args, ok=False)
                self.assertIn("placement RC", output)
                self.assertNotIn("input must not execute", output)
        self.assertFalse(list(self.work.glob("*.odb")))

    def test_drv_setup_default_and_odb_round_trip(self):
        prefix = self.work / "drv setup result"
        log = self.work / "sizer.log"
        output = self.run_sizer(self.script, "--threads", "1", "--output", prefix,
                                "--log", log)
        self.assertLess(output.index("Starting drv"), output.index("Starting setup"))
        self.assertIn("setup finished", log.read_text())
        for suffix in (".def", ".v", ".odb"):
            self.assertTrue(Path(str(prefix) + suffix).is_file())
        next_prefix = self.work / "roundtrip"
        output = self.run_sizer("--odb", str(prefix) + ".odb", "--lib", LIB,
                                "--sdc", SDC, "--flow", "vg,path,power",
                                "--threads", "1", "--output", next_prefix)
        self.assertIn("Placement RC from LEF", output)
        self.assertLess(output.index("Starting vg"), output.index("Starting path"))
        self.assertLess(output.index("Starting path"), output.index("Starting power"))
        self.assertTrue(Path(str(next_prefix) + ".odb").is_file())
        self.run_sizer("--odb", str(prefix) + ".odb", "--lib", LIB, "--sdc", SDC,
                       "--output", prefix, ok=False)

    def test_composed_goals_with_explicit_actions_and_limits(self):
        output = self.run_sizer(
            self.script, "--flow", "path,drv,setup", "--threads", "1",
            "--set", "common.actions=resize",
            "--set", "drv.max_inserted_buffers=0",
            "--set", "setup.max_inserted_buffers=unlimited",
            "--set", "buffer.max_inserted_buffers=2",
            "--output", self.work / "composed")
        self.assertLess(output.index("Starting path"), output.index("Starting drv"))
        self.assertLess(output.index("Starting drv"), output.index("Starting setup"))
        self.assertTrue((self.work / "composed.odb").is_file())

    def test_pbbi_stage_composition_and_disabled_buffer_action(self):
        output = self.run_sizer(
            self.script, "--flow", "pbbi,setup", "--threads", "1",
            "--set", "buffer.pbbi.max_paths=4", "--set", "buffer.pbbi.max_frontier=unlimited",
            "--output", self.work / "pbbi")
        self.assertIn("PBBI planning:", output)
        self.assertLess(output.index("Starting pbbi"), output.index("Starting setup"))
        self.assertTrue((self.work / "pbbi.odb").is_file())
        output = self.run_sizer(
            self.script, "--flow", "pbbi", "--threads", "1",
            "--set", "common.actions=resize", "--output", self.work / "disabled")
        self.assertIn("no buffer insertion allowed", output)
        self.assertNotIn("PBBI planning:", output)

    def test_tcl_dont_use_reaches_sizer_buffer_candidates(self):
        # Keep input BUF instances; only future insertion/replacement is forbidden.
        self.script.write_text(self.script.read_text().replace(
            "fanout_repair_sta.v", "gate_repair_sta.v") + """
create_clock -name clk -period 0.5 [get_ports clk]
set_input_delay 0 -clock clk [get_ports {in enable}]
set_output_delay 0.49 -clock clk [get_ports out0]
""")
        common = ("--flow", "path", "--threads", "1", "--log-level", "debug",
                  "--set", "buffer.path.max_area_growth=1",
                  "--set", "buffer.path.max_trials=3")
        allowed = self.run_sizer(self.script, *common, "--output", self.work / "allowed")
        self.assertIn("Path commit:", allowed)
        self.script.write_text(self.script.read_text() + "\nset_dont_use {*BUF*}\n")
        blocked = self.run_sizer(self.script, *common, "--output", self.work / "blocked")
        self.assertNotIn("Path commit:", blocked)
        self.assertIn("buffers=0", blocked)
        self.script.write_text(self.script.read_text() + "unset_dont_use {*BUF*}\n")
        restored = self.run_sizer(self.script, *common, "--output", self.work / "restored")
        self.assertIn("Path commit:", restored)

    def test_path_trial_logging_respects_level_and_reports_measured_gains(self):
        self.script.write_text(self.script.read_text().replace(
            "fanout_repair_sta.v", "gate_repair_sta.v") + """
create_clock -name clk -period 0.5 [get_ports clk]
set_input_delay 0 -clock clk [get_ports {in enable}]
set_output_delay 0.49 -clock clk [get_ports out0]
""")
        for level in ("debug", "info", "off"):
            with self.subTest(level=level):
                log = self.work / f"{level}.log"
                output = self.run_sizer(
                    self.script, "--flow", "path", "--threads", "1",
                    "--log-level", level, "--log", log,
                    "--set", "buffer.path.max_area_growth=1", "--set", "buffer.path.max_trials=3",
                    "--output", self.work / level)
                if level == "debug":
                    self.assertIn("accepted=true", output)
                    self.assertIn("accepted=false", output)
                    self.assertRegex(output, r"accepted=false[^\n]*reasons=\[[^\]]+\]")
                    self.assertIn("global gain WNS=+", output)
                    self.assertRegex(output, r"global gain WNS=[+-]\d+\.\d+ns TNS=[+-]\d+\.\d+ns")
                    self.assertIn("objective gain WNS=", log.read_text())
                else:
                    self.assertNotIn("Path trial", output)
                    self.assertNotIn("Path trial", log.read_text())
                if level != "off":
                    self.assertEqual(output.count("Path search started:"), 1)
                    self.assertEqual(output.count("Path search finished:"), 1)
                    self.assertIn("Path commit:", output)
                    self.assertLess(output.index("Path search started:"),
                                    output.index("Path commit:"))
                    self.assertLess(output.index("Path commit:"),
                                    output.index("Path search finished:"))
                else:
                    self.assertNotIn("Path search", output)
                    self.assertNotIn("Path commit:", output)
                if level == "debug":
                    self.assertIn("Path candidates: wave=", output)
                else:
                    self.assertNotIn("Path candidates:", output)
                self.assertNotIn("Path progress:", output)

    def test_fanout_and_def_input(self):
        prefix = self.work / "fanout"
        output = self.run_sizer(self.script, "--threads", "1", "--flow", "fanout",
                                "--output", prefix)
        self.assertIn("Fanout repair inserted", output)
        output = self.run_sizer("--def", str(prefix) + ".def", "--lef", TECH,
                                "--lib", LIB, "--sdc", SDC, "--threads", "1",
                                "--flow", "ord,legalize", "--log-level", "warn",
                                "--output", self.work / "direct")
        self.assertNotIn("Starting ord", output)

    def test_hold_and_unplaced_preplacement(self):
        output = self.run_sizer(self.script, "--flow", "hold", "--threads", "1",
                                "--output", self.work / "hold")
        self.assertIn("hold finished", output)
        # Preplacement must work without rows/locations or a wire RC model.
        self.script.write_text(f"""
read_lef {{{TECH}}}
read_liberty {{{LIB}}}
read_verilog {{{ROOT / 'tests/data/fanout_repair_sta.v'}}}
link_design top
read_sdc {{{SDC}}}
""")
        for stage in ("preplace", "preplace-gain"):
            output = self.run_sizer(self.script, "--flow", stage, "--threads", "1",
                                    "--output", self.work / stage)
            self.assertIn(f"{stage} finished", output)
            self.assertTrue((self.work / f"{stage}.odb").is_file())

    def test_spef_and_global_routing_hold(self):
        spef = self.work / "input parasitics.spef"
        with self.script.open("a") as script:
            script.write(f"estimate_parasitics -placement -spef_file {{{spef}}}\n")
        self.run_sizer(self.script, "--flow", "hold", "--threads", "1",
                       "--output", self.work / "seed")
        original = spef.read_bytes()
        # Reload the seed design directly, without overwriting the SPEF input.
        output = self.run_sizer("--odb", self.work / "seed.odb", "--lib", LIB,
                                "--sdc", SDC, "--spef", spef, "--flow", "hold",
                                "--threads", "1", "--output", self.work / "postroute")
        self.assertIn("hold finished", output)
        self.assertEqual(spef.read_bytes(), original)
        extracted_script = self.work / "extracted.tcl"
        extracted_script.write_text(f"""
read_liberty {{{LIB}}}
read_db {{{self.work / 'seed.odb'}}}
read_sdc {{{SDC}}}
read_spef {{{spef}}}
""")
        output = self.run_sizer(extracted_script, "--flow", "hold", "--threads", "1",
                                "--output", self.work / "script-spef")
        self.assertIn("hold finished", output)
        output = self.run_sizer(extracted_script, "--flow", "drv,setup,power",
                                "--threads", "1", "--output", self.work / "drv-setup-spef")
        self.assertIn("setup finished", output)
        self.assertIn("power finished", output)
        self.assertEqual(spef.read_bytes(), original)
        self.assertIn("placement RC", self.run_sizer(extracted_script, "--flow", "path", ok=False))
        self.assertIn("zero wire RC", self.run_sizer(extracted_script, "--flow", "preplace", ok=False))
        with self.script.open("a") as script:
            script.write("make_tracks\nset_routing_layers -signal metal2-metal6 -clock metal2-metal6\n")
        output = self.run_sizer(self.script, "--global-routing", "--gr-adjustment", "0.5",
                                "--flow", "path,drv,setup,power,hold",
                                "--threads", "1", "--output", self.work / "routed")
        self.assertIn("path finished", output)
        self.assertIn("hold finished", output)

    def test_power_uses_loaded_design_and_abacus(self):
        with self.script.open("a") as script:
            script.write("set_input_delay 0 -clock clk [get_ports in]\n"
                         "set_output_delay 1 -clock clk [get_ports out*]\n")
        output = self.run_sizer(self.script, "--flow", "drv,setup,power", "--legalizer", "abacus", "--threads", "1",
                                "--output", self.work / "drv-setup-power")
        self.assertIn("power finished", output)
        self.assertTrue((self.work / "drv-setup-power.odb").is_file())

    def test_legacy_ecc_preflight_probe(self):
        self.run_sizer("-env", "/dev/null", "-f", "/dev/null")
        self.run_sizer("-env", "/dev/null", ok=False)
        self.run_sizer("-env", str(self.work / "missing.env"), "-f", "/dev/null", ok=False)

    def test_ord_design_ord_setup_and_route_layer_cli_options(self):
        with self.script.open("a") as script:
            script.write("make_tracks\n")
        output = self.run_sizer(
            self.script, "--flow", "ord-design,ord-setup",
            "--min-route-layer", "metal2", "--max-route-layer", "metal6",
            "--dp-padding", "1", "--legalizer", "abacus",
            "--set", "ord.slew_margin=10", "--set", "ord.cap_margin=10",
            "--set", "ord.setup_margin=0", "--threads", "1",
            "--output", self.work / "ord-flow")
        self.assertLess(output.index("Starting ord-design"),
                        output.index("Starting ord-setup"))
        self.assertIn("ord-design finished", output)
        self.assertIn("ord-setup finished", output)
        self.assertTrue((self.work / "ord-flow.odb").is_file())
        self.run_sizer(self.script, "--dp-padding", "-1", ok=False)

    def test_legacy_ecc_env_cmd_modes(self):
        # Verify sentinel file required by upstream ECC runtime probe.
        self.assertTrue((ROOT / "src" / "sizer_os.tcl").is_file())

        seed_prefix = self.work / "seed"
        self.run_sizer(self.script, "--threads", "1", "--flow", "legalize",
                       "--output", seed_prefix)

        env_file = self.work / "design.env_file"
        env_file.write_text(
            f"# base env\n"
            f"-num_vt 1\n"
            f"-lef {TECH}\n"
            f"-lib {LIB}\n"
            f"-tclFile {ROOT / 'src' / 'sizer_os.tcl'}\n"
        )

        # 1. -legalize_only with explicit .def.gz / .v.gz outputs (no .odb).
        leg_cmd = self.work / "legalize.cmd_file"
        leg_cmd.write_text(
            f"-useOpenSTA\n"
            f"-use_gr_rc 0\n"
            f"-top top\n"
            f"-def seed.def\n"
            f"-v seed.v\n"
            f"-sdc {SDC}\n"
            f"-outputPath .\n"
            f"-def_out_path leg_out.def.gz\n"
            f"-verilog_out_path leg_out.v.gz\n"
            f"-dp_padding 1\n"
            f"-legalize_only\n"
        )
        output = self.run_sizer("-env", "design.env_file", "-f", "legalize.cmd_file")
        self.assertIn("legalize finished", output)
        self.assertTrue((self.work / "leg_out.def.gz").is_file())
        self.assertTrue((self.work / "leg_out.v.gz").is_file())
        self.assertFalse((self.work / "top.size.odb").exists())

        # 2. Dual-corner -hold_only with -minlib, -hold_margin, and placement wire RC.
        hold_env = self.work / "hold.env_file"
        hold_env.write_text(
            f"-num_vt 1\n"
            f"-lef {TECH}\n"
            f"-lib {LIB}\n"
            f"-minlib {MIN_LIB}\n"
            f"-tclFile {ROOT / 'src' / 'sizer_os.tcl'}\n"
        )
        hold_cmd = self.work / "hold.cmd_file"
        hold_cmd.write_text(
            f"-useOpenSTA\n"
            f"-use_gr_rc 0\n"
            f"-top top\n"
            f"-def seed.def\n"
            f"-v seed.v\n"
            f"-sdc {SDC}\n"
            f"-outputPath .\n"
            f"-def_out_path hold_out.def.gz\n"
            f"-verilog_out_path hold_out.v.gz\n"
            f"-hold_margin 0.04\n"
            f"-dp_padding 1\n"
            f"-placement_wire_rc_corner min\n"
            f"-placement_wire_resistance_ohm_per_um 0.5\n"
            f"-placement_wire_capacitance_pf_per_um 0.0002\n"
            f"-hold_only\n"
        )
        output = self.run_sizer("-env", "hold.env_file", "-f", "hold.cmd_file")
        self.assertIn("hold finished", output)
        self.assertIn("dual_corner_slack", output)
        self.assertTrue(
            "hold: incremental Abacus legalized" in output
            or "hold: pass made 0 netlist/placement edits; skipping legalization" in output,
            output,
        )
        self.assertNotIn("  BUF_X1\n", output)
        self.assertTrue((self.work / "hold_out.def.gz").is_file())
        self.assertTrue((self.work / "hold_out.v.gz").is_file())

        # 3. -preplace mode.
        preplace_cmd = self.work / "preplace.cmd_file"
        preplace_cmd.write_text(
            f"-useOpenSTA\n"
            f"-use_gr_rc 0\n"
            f"-preplace\n"
            f"-top top\n"
            f"-def seed.def\n"
            f"-v seed.v\n"
            f"-sdc {SDC}\n"
            f"-outputPath .\n"
            f"-def_out_path preplace_out.def.gz\n"
            f"-verilog_out_path preplace_out.v.gz\n"
        )
        output = self.run_sizer("-env", "design.env_file", "-f", "preplace.cmd_file")
        self.assertIn("preplace finished", output)
        self.assertTrue((self.work / "preplace_out.def.gz").is_file())
        self.assertTrue((self.work / "preplace_out.v.gz").is_file())

        # 4. Default ECC Post-CTS setup flow (fwd-slew, ord-design, cone-opt, legalize).
        setup_cmd = self.work / "setup.cmd_file"
        setup_cmd.write_text(
            f"-useOpenSTA\n"
            f"-use_gr_rc 0\n"
            f"-top top\n"
            f"-def seed.def\n"
            f"-v seed.v\n"
            f"-sdc {SDC}\n"
            f"-outputPath .\n"
            f"-def_out_path setup_out.def.gz\n"
            f"-verilog_out_path setup_out.v.gz\n"
            f"-min_route_layer metal2\n"
            f"-max_route_layer metal6\n"
            f"-dp_padding 1\n"
        )
        output = self.run_sizer("-env", "design.env_file", "-f", "setup.cmd_file")
        self.assertLess(output.index("Starting fwd-slew"),
                        output.index("Starting ord-design"))
        self.assertLess(output.index("Starting ord-design"),
                        output.index("Starting cone-opt"))
        self.assertLess(output.index("Starting cone-opt"),
                        output.index("Starting legalize"))
        self.assertIn("ConeOpt summary:", output)
        self.assertTrue((self.work / "setup_out.def.gz").is_file())
        self.assertTrue((self.work / "setup_out.v.gz").is_file())

    def test_sens_setup_and_sens_power_stages(self):
        output = self.run_sizer(
            self.script, "--flow", "sens-setup,sens-power", "--threads", "1",
            "--output", self.work / "sens-flow")
        self.assertLess(output.index("Starting sens-setup"),
                        output.index("Starting sens-power"))
        self.assertIn("sens-setup finished", output)
        self.assertIn("sens-power finished", output)
        self.assertTrue((self.work / "sens-flow.odb").is_file())

    def test_gr_rc_full_pipeline_and_ord_repairs_no_nested_guard(self):
        with self.script.open("a") as script:
            script.write("make_tracks\nset_routing_layers -signal metal2-metal6 -clock metal2-metal6\n")
        output = self.run_sizer(
            self.script, "--global-routing", "--gr-adjustment", "0.5",
            "--legalizer", "abacus", "--dp-padding", "1",
            "--flow", "sens-setup,sens-power,ord-design,ord-setup,path,legalize",
            "--set", "tolerances.check_hold=false",
            "--set", "tolerances.check_drv=false",
            "--set", "buffer.path.placement=final",
            "--set", "buffer.path.verification=final",
            "--set", "buffer.path.rollback_on_final_placement=false",
            "--set", "buffer.path.use_dap=true",
            "--threads", "1", "--output", self.work / "gr-pipeline")
        for stage in ("sens-setup", "sens-power", "ord-design", "ord-setup",
                      "path", "legalize"):
            self.assertIn(f"{stage} finished", output)
        self.assertNotIn("RSZ-0074", output)
        self.assertNotIn("GRT-0703", output)
        self.assertNotIn("GRT-0267", output)
        self.assertTrue((self.work / "gr-pipeline.odb").is_file())

    def test_remove_propagated_clock_sdc_shim(self):
        seed_prefix = self.work / "shim_seed"
        self.run_sizer(self.script, "--threads", "1", "--flow", "legalize",
                       "--output", seed_prefix)
        pre_sdc = self.work / "pre_cts.sdc"
        pre_sdc.write_text(
            f"source {{{SDC}}}\n"
            f"remove_propagated_clock [all_clocks]\n"
        )
        post_sdc = self.work / "post_cts.sdc"
        post_sdc.write_text(
            f"source {{{pre_sdc}}}\n"
            f"set_propagated_clock [all_clocks]\n"
        )
        output = self.run_sizer(
            "--def", str(seed_prefix) + ".def", "--lef", TECH,
            "--lib", LIB, "--sdc", post_sdc, "--flow", "legalize",
            "--threads", "1", "--output", self.work / "shim_out")
        self.assertIn("legalize finished", output)
        self.assertTrue((self.work / "shim_out.odb").is_file())


    def test_remove_buffers_and_midplace_spatial_hfn(self):
        # Reject invalid stage compositions and non-placement RC for midplace.
        for args in (
            (self.script, "--flow", "drv,remove-buffers"),
            (self.script, "--flow", "midplace,setup"),
            (self.script, "--flow", "midplace", "--global-routing"),
        ):
            with self.subTest(args=args):
                self.run_sizer(*args, ok=False)

        # Build a 40-sink 2D-placed design with a blind 4-stage serial buffer
        # chain on a high-fanout net, plus deliberately overlapping cells to
        # verify midplace operates on unlegalized GP coordinates.
        n_sinks = 40
        v_lines = [
            "module hfn_top (input clk, input d, output [" + str(n_sinks - 1) + ":0] q);",
            "  wire r0, b0, b1, b2, b3;",
            "  DFF_X1 src (.D(d), .CK(clk), .Q(r0));",
            "  BUF_X1 sbuf0 (.A(r0), .Z(b0));",
            "  BUF_X1 sbuf1 (.A(b0), .Z(b1));",
            "  BUF_X1 sbuf2 (.A(b1), .Z(b2));",
            "  BUF_X1 sbuf3 (.A(b2), .Z(b3));",
        ]
        for i in range(n_sinks):
            v_lines.append(f"  DFF_X1 dst_{i} (.D(b3), .CK(clk), .Q(q[{i}]));")
        v_lines.append("endmodule")
        hfn_v = self.work / "hfn_top.v"
        hfn_v.write_text("\n".join(v_lines) + "\n")

        hfn_sdc = self.work / "hfn_top.sdc"
        hfn_sdc.write_text(
            "create_clock -name clk -period 2.0 [get_ports clk]\n"
            "set_input_delay 0.1 -clock clk [get_ports d]\n"
            "set_output_delay 0.1 -clock clk [get_ports q*]\n"
        )

        # Seed DEF via TCL with overlapping coordinates (non-legalized GP).
        seed_tcl = self.work / "hfn_seed.tcl"
        place_cmds = [
            "set b [ord::get_db_block]",
            "[$b findInst src] setLocation 10000 10000",
            "[$b findInst src] setPlacementStatus PLACED",
        ]
        for j in range(4):
            place_cmds.append(f"[$b findInst sbuf{j}] setLocation 10000 10000")
            place_cmds.append(f"[$b findInst sbuf{j}] setPlacementStatus PLACED")
        for i in range(n_sinks):
            gx = 15000 + (i % 8) * 10000
            gy = 15000 + (i // 8) * 15000
            # Deliberately overlap pairs on identical coordinates.
            if i % 2 == 1:
                gx -= 10000
            place_cmds.append(f"[$b findInst dst_{i}] setLocation {gx} {gy}")
            place_cmds.append(f"[$b findInst dst_{i}] setPlacementStatus PLACED")
        seed_tcl.write_text(
            f"read_lef {{{TECH}}}\n"
            f"read_liberty {{{LIB}}}\n"
            f"read_verilog {{{hfn_v}}}\n"
            f"link_design hfn_top\n"
            f"add_global_connection -net VDD -inst_pattern .* -pin_pattern VDD -power\n"
            f"add_global_connection -net VSS -inst_pattern .* -pin_pattern VSS -ground\n"
            f"global_connect\n"
            f"initialize_floorplan -die_area {{0 0 100 100}} -core_area {{5 5 95 95}} "
            f"-site FreePDK45_38x28_10R_NP_162NW_34O\n"
            f"make_tracks\n"
            f"place_pins -hor_layers metal3 -ver_layers metal2\n"
            + "\n".join(place_cmds) + "\n"
            f"read_sdc {{{hfn_sdc}}}\n"
        )

        # Step 1: strip blind synthesis buffers with --flow remove-buffers.
        clean_prefix = self.work / "hfn_clean"
        out_rm = self.run_sizer(
            seed_tcl, "--flow", "remove-buffers", "--threads", "1",
            "--output", clean_prefix,
        )
        self.assertIn("remove-buffers finished", out_rm)
        clean_v = (self.work / "hfn_clean.v").read_text()
        self.assertNotIn("sbuf0", clean_v)
        self.assertNotIn("sbuf3", clean_v)

        # Step 2: run --flow midplace directly on unlegalized DEF with placement RC.
        mid_prefix = self.work / "hfn_mid"
        out_mid = self.run_sizer(
            "--def", str(clean_prefix) + ".def",
            "--lef", TECH, "--lib", LIB, "--sdc", hfn_sdc,
            "--min-route-layer", "metal2", "--max-route-layer", "metal6",
            "--flow", "midplace", "--threads", "1",
            "--output", mid_prefix,
        )
        self.assertIn("Placement RC from LEF layer metal2", out_mid)
        self.assertIn("midplace-hfn: rebuilt 1 high-fanout nets", out_mid)
        self.assertIn("midplace finished", out_mid)
        self.assertIn("slew=0 cap=0 fanout=0", out_mid)
        mid_def = (self.work / "hfn_mid.def").read_text()
        self.assertIn("midhfn", mid_def)
        self.assertTrue((self.work / "hfn_mid.odb").is_file())

    def test_resyn_stage_and_midplace_resyn_integration(self):
        # Build a deep chain of 4-input high-stack gates (NAND4_X1 / AOI211_X1)
        # between flip-flops with a tight clock so setup violates and ABC
        # resynthesis restructures & passes in-memory CEC.
        resyn_v = self.work / "resyn_top.v"
        lines = [
            "module resyn_top(input clk, input [7:0] a, output y);",
            "  wire [7:0] q;",
            "  wire d_out;",
        ]
        for i in range(8):
            lines.append(f"  DFF_X1 src_{i} (.CK(clk), .D(a[{i}]), .Q(q[{i}]));")
        # 10-level intentionally deep chain of 4-input complex gates
        lines.append("  wire n0, n1, n2, n3, n4, n5, n6, n7, n8, n9;")
        lines.append("  NAND4_X1 g0 (.A1(q[0]), .A2(q[1]), .A3(q[2]), .A4(q[3]), .ZN(n0));")
        lines.append("  AOI211_X1 g1 (.A(n0), .B(q[4]), .C1(q[5]), .C2(q[6]), .ZN(n1));")
        lines.append("  NAND4_X1 g2 (.A1(n1), .A2(q[0]), .A3(q[2]), .A4(q[7]), .ZN(n2));")
        lines.append("  AOI211_X1 g3 (.A(n2), .B(q[1]), .C1(q[3]), .C2(q[4]), .ZN(n3));")
        lines.append("  NAND4_X1 g4 (.A1(n3), .A2(q[5]), .A3(q[6]), .A4(q[7]), .ZN(n4));")
        lines.append("  AOI211_X1 g5 (.A(n4), .B(q[0]), .C1(q[1]), .C2(q[2]), .ZN(n5));")
        lines.append("  NAND4_X1 g6 (.A1(n5), .A2(q[3]), .A3(q[4]), .A4(q[5]), .ZN(n6));")
        lines.append("  AOI211_X1 g7 (.A(n6), .B(q[6]), .C1(q[7]), .C2(q[0]), .ZN(n7));")
        lines.append("  NAND4_X1 g8 (.A1(n7), .A2(q[1]), .A3(q[2]), .A4(q[3]), .ZN(n8));")
        lines.append("  AOI211_X1 g9 (.A(n8), .B(q[4]), .C1(q[5]), .C2(q[6]), .ZN(d_out));")
        lines.append("  DFF_X1 dst (.CK(clk), .D(d_out), .Q(y));")
        lines.append("endmodule")
        resyn_v.write_text("\n".join(lines) + "\n")

        resyn_sdc = self.work / "resyn_top.sdc"
        resyn_sdc.write_text(
            "create_clock -name clk -period 0.25 [get_ports clk]\n"
            "set_input_delay 0.02 -clock clk [get_ports a*]\n"
            "set_output_delay 0.02 -clock clk [get_ports y]\n"
        )

        resyn_tcl = self.work / "resyn_seed.tcl"
        resyn_tcl.write_text(
            f"read_lef {{{TECH}}}\n"
            f"read_liberty {{{LIB}}}\n"
            f"read_verilog {{{resyn_v}}}\n"
            f"link_design resyn_top\n"
            f"add_global_connection -net VDD -inst_pattern .* -pin_pattern VDD -power\n"
            f"add_global_connection -net VSS -inst_pattern .* -pin_pattern VSS -ground\n"
            f"global_connect\n"
            f"initialize_floorplan -die_area {{0 0 80 80}} -core_area {{5 5 75 75}} "
            f"-site FreePDK45_38x28_10R_NP_162NW_34O\n"
            f"set x 10000\n"
            f"foreach inst [[ord::get_db_block] getInsts] {{\n"
            f"  $inst setLocation $x 10000\n"
            f"  $inst setPlacementStatus PLACED\n"
            f"  incr x 2500\n"
            f"}}\n"
            f"read_sdc {{{resyn_sdc}}}\n"
        )

        # 1. Standalone --flow resyn,legalize must commit and pass CEC.
        out_resyn = self.run_sizer(
            resyn_tcl, "--flow", "resyn,legalize", "--threads", "1",
            "--output", self.work / "resyn_out",
        )
        self.assertIn("resyn-diag:", out_resyn)
        self.assertIn("resyn: committed", out_resyn)
        self.assertIn("cec=pass", out_resyn)
        self.assertIn("resyn finished", out_resyn)
        self.assertIn("legalize finished", out_resyn)
        self.assertTrue((self.work / "resyn_out.odb").is_file())
        out_v = (self.work / "resyn_out.v").read_text()
        self.assertNotIn("NAND4_X1", out_v)
        self.assertNotIn("AOI211_X1", out_v)

        # 1b. Non-degenerate cone triggers multi-point Pareto area-delay sweep.
        pareto_v = self.work / "resyn_pareto.v"
        plines = [
            "module resyn_pareto(input clk, input [7:0] a, output y);",
            "  wire [7:0] q;",
            "  wire x1, x2, x3, x4, x5, x6, x7, d_out;",
        ]
        for i in range(8):
            plines.append(f"  DFF_X1 src_{i} (.CK(clk), .D(a[{i}]), .Q(q[{i}]));")
        plines.append("  XOR2_X1 u1 (.A(q[0]), .B(q[1]), .Z(x1));")
        plines.append("  XOR2_X1 u2 (.A(x1), .B(q[2]), .Z(x2));")
        plines.append("  XOR2_X1 u3 (.A(x2), .B(q[3]), .Z(x3));")
        plines.append("  XOR2_X1 u4 (.A(x3), .B(q[4]), .Z(x4));")
        plines.append("  XOR2_X1 u5 (.A(x4), .B(q[5]), .Z(x5));")
        plines.append("  XOR2_X1 u6 (.A(x5), .B(q[6]), .Z(x6));")
        plines.append("  XOR2_X1 u7 (.A(x6), .B(q[7]), .Z(d_out));")
        plines.append("  DFF_X1 dst (.CK(clk), .D(d_out), .Q(y));")
        plines.append("endmodule")
        pareto_v.write_text("\n".join(plines) + "\n")
        pareto_tcl = self.work / "resyn_pareto.tcl"
        pareto_tcl.write_text(
            f"read_lef {{{TECH}}}\n"
            f"read_liberty {{{LIB}}}\n"
            f"read_verilog {{{pareto_v}}}\n"
            f"link_design resyn_pareto\n"
            f"add_global_connection -net VDD -inst_pattern .* -pin_pattern VDD -power\n"
            f"add_global_connection -net VSS -inst_pattern .* -pin_pattern VSS -ground\n"
            f"global_connect\n"
            f"initialize_floorplan -die_area {{0 0 80 80}} -core_area {{5 5 75 75}} "
            f"-site FreePDK45_38x28_10R_NP_162NW_34O\n"
            f"set x 10000\n"
            f"foreach inst [[ord::get_db_block] getInsts] {{\n"
            f"  $inst setLocation $x 10000\n"
            f"  $inst setPlacementStatus PLACED\n"
            f"  incr x 2500\n"
            f"}}\n"
            f"read_sdc {{{resyn_sdc}}}\n"
        )
        out_pareto = self.run_sizer(
            pareto_tcl, "--flow", "resyn", "--set", "resyn.force=true",
            "--set", "resyn.area_delay_weight=1.5",
            "--set", "resyn.max_util_delta=0.10",
            "--threads", "1", "--output", self.work / "pareto_out",
        )
        self.assertIn("resyn-pareto:", out_pareto)
        self.assertIn("min-delay(", out_pareto)
        self.assertIn("bal-6%(", out_pareto)
        self.assertIn("bal-12%(", out_pareto)
        self.assertIn("bal-22%(", out_pareto)
        self.assertIn("resyn: committed", out_pareto)
        self.assertIn("cec=pass", out_pareto)

        # 2. --flow midplace with resyn.enable=false must skip resyn.
        out_no = self.run_sizer(
            resyn_tcl, "--flow", "midplace", "--set", "resyn.enable=false",
            "--threads", "1", "--output", self.work / "mid_no_resyn",
        )
        self.assertNotIn("resyn: committed", out_no)
        self.assertIn("midplace finished", out_no)

        # 3. --flow midplace with default auto-trigger must detect complex gates and commit.
        out_auto = self.run_sizer(
            resyn_tcl, "--flow", "midplace", "--threads", "1",
            "--output", self.work / "mid_auto_resyn",
        )
        self.assertIn("resyn-diag:", out_auto)
        self.assertIn("-> TRIGGER", out_auto)
        self.assertIn("resyn: committed", out_auto)
        self.assertIn("cec=pass", out_auto)
        self.assertIn("midplace finished", out_auto)

    def test_legalize_skips_full_relegalize_when_cone_opt_adapts_right_pad_to_zero(self):
        dense_tcl = self.work / "dense_pad_zero.tcl"
        # Tight 2-row core so utilization (~85%+) exceeds the 90% padded budget
        # for dp_padding=1 and forces IncrementalAbacus to adapt right_pad 1 -> 0.
        dense_tcl.write_text(
            f"read_lef {{{TECH}}}\n"
            f"read_liberty {{{LIB}}}\n"
            f"read_verilog {{{ROOT / 'tests/data/fanout_repair_sta.v'}}}\n"
            f"link_design top\n"
            f"add_global_connection -net VDD -inst_pattern .* -pin_pattern VDD -power\n"
            f"add_global_connection -net VSS -inst_pattern .* -pin_pattern VSS -ground\n"
            f"global_connect\n"
            f"initialize_floorplan -die_area {{0 0 8.5 8.5}} -core_area {{2 2 6.6 6.2}} "
            f"-site FreePDK45_38x28_10R_NP_162NW_34O\n"
            f"foreach inst [[ord::get_db_block] getInsts] {{\n"
            f"  $inst setLocation 2000 2000\n"
            f"  $inst setPlacementStatus PLACED\n"
            f"}}\n"
            f"read_sdc {{{SDC}}}\n"
        )
        output = self.run_sizer(
            dense_tcl, "--legalizer", "abacus", "--dp-padding", "1",
            "--flow", "cone-opt,legalize", "--threads", "1",
            "--output", self.work / "adapted_pad_zero",
        )
        self.assertIn("dense layout adapted right_pad 1 -> 0 sites", output)
        self.assertIn("adapted right_pad=0 < requested dp_padding=1", output)
        self.assertIn("passed check_placement; skipping full re-legalization", output)
        self.assertNotIn("running full legalizer", output)
        self.assertIn("legalize finished", output)

        # Feeding that already-legal dense right_pad=0 DEF into a Hold-only run
        # with --dp-padding 1 must skip startup re-legalization and preserve
        # cell locations rather than scrambling the dense layout.
        hold_out = self.run_sizer(
            "--def", self.work / "adapted_pad_zero.def",
            "--lef", TECH,
            "--lib", LIB,
            "--sdc", SDC,
            "--legalizer", "abacus", "--dp-padding", "1",
            "--flow", "hold", "--threads", "1",
            "--output", self.work / "adapted_pad_zero_hold",
        )
        self.assertIn("Input placement passed check_placement; skipping startup re-legalization", hold_out)
        self.assertIn("hold finished", hold_out)

    def test_placement_rc_prefers_metal2_and_loads_ecc_gr_guide(self):
        # Build a clean Tcl seed without explicit set_wire_rc so initializePlacementRC
        # exercises LEF layer selection directly.
        no_rc_tcl = self.work / "no_wire_rc.tcl"
        no_rc_tcl.write_text(
            f"read_lef {{{TECH}}}\n"
            f"read_liberty {{{LIB}}}\n"
            f"read_verilog {{{ROOT / 'tests/data/fanout_repair_sta.v'}}}\n"
            f"link_design top\n"
            f"add_global_connection -net VDD -inst_pattern .* -pin_pattern VDD -power\n"
            f"add_global_connection -net VSS -inst_pattern .* -pin_pattern VSS -ground\n"
            f"global_connect\n"
            f"initialize_floorplan -die_area {{0 0 100 100}} -core_area {{5 5 95 95}} "
            f"-site FreePDK45_38x28_10R_NP_162NW_34O\n"
            f"make_tracks\n"
            f"place_pins -hor_layers metal3 -ver_layers metal2\n"
            f"set x 10000\n"
            f"foreach inst [[ord::get_db_block] getInsts] {{\n"
            f"  $inst setLocation $x 10000\n"
            f"  $inst setPlacementStatus PLACED\n"
            f"  incr x 2000\n"
            f"}}\n"
            f"detailed_placement\n"
            f"read_sdc {{{SDC}}}\n"
        )
        # 1. Default placement RC without --min-route-layer must prefer level>=2 (metal2)
        #    over metal1, and honor explicit --min-route-layer when supplied.
        out_default = self.run_sizer(
            no_rc_tcl, "--flow", "drv", "--threads", "1",
            "--output", self.work / "rc_m2_default",
        )
        self.assertIn("Placement RC from LEF layer metal2", out_default)

        out_m3 = self.run_sizer(
            no_rc_tcl, "--min-route-layer", "metal3", "--flow", "drv", "--threads", "1",
            "--output", self.work / "rc_m3_explicit",
        )
        self.assertIn("Placement RC from LEF layer metal3", out_m3)

        # 2. --gr-guide loads external 3D GR guide parasitics directly into OpenSTA
        #    without invoking OpenROAD global_route.
        guide = self.work / "ecc_gr.guide"
        guide.write_text(
            "guide net_name\n"
            "pin grid_x grid_y real_x real_y layer energy name\n"
            "wire grid1_x grid1_y grid2_x grid2_y real1_x real1_y real2_x real2_y layer\n"
            "via grid_x grid_y real_x real_y layer1 layer2\n"
            "guide high_fanout\n"
            "pin 1 1 10.0 10.0 metal2 driven driver:Z\n"
            "pin 10 1 120.0 10.0 metal3 load load0:A\n"
            "wire 1 1 5 1 10.0 10.0 60.0 10.0 metal2\n"
            "via 5 1 60.0 10.0 metal2 metal3\n"
            "wire 5 1 10 1 60.0 10.0 120.0 10.0 metal3\n"
        )
        out_guide = self.run_sizer(
            no_rc_tcl, "--gr-guide", guide, "--min-route-layer", "metal2",
            "--max-route-layer", "metal4", "--flow", "drv,setup", "--threads", "1",
            "--output", self.work / "gr_guide_out",
        )
        self.assertIn("Loaded ECC GR guide parasitics on 1 nets (2 wires, 1 vias)", out_guide)
        self.assertIn("EST-0200", out_guide)
        self.assertIn("drv finished", out_guide)
        self.assertIn("setup finished", out_guide)

        # 3. --gr-guide combined with --global-routing seeds FastRoute's
        #    congestion grid from the external GR guide and enables incremental
        #    FastRoute updates for modified nets.
        out_seeded = self.run_sizer(
            no_rc_tcl, "--gr-guide", guide, "--global-routing",
            "--min-route-layer", "metal2", "--max-route-layer", "metal4",
            "--flow", "drv,setup", "--threads", "1",
            "--output", self.work / "gr_guide_seeded_out",
        )
        self.assertIn("Loaded ECC GR guide parasitics on 1 nets (2 wires, 1 vias)", out_seeded)
        self.assertIn("Seeded FastRoute congestion grid from ECC GR on 1 nets", out_seeded)
        self.assertIn("incremental GR enabled", out_seeded)
        self.assertIn("drv finished", out_seeded)
        self.assertIn("setup finished", out_seeded)

    def test_midplace_hfn_buffer_tree_preserves_connectivity(self):
        # Build a high-fanout net with 260 normal sinks plus a cascade-HFN
        # priority sink (driving 30 loads) to exercise multi-level spatial
        # buffering and mixed priority/normal branch polarity invariance.
        hfn_v = self.work / "hfn_inv_top.v"
        lines = [
            "module hfn_inv_top(input clk, input d, output [259:0] q, output [29:0] qp);",
            "  wire root_sig, prio_sig;",
            "  DFF_X1 src (.CK(clk), .D(d), .Q(root_sig));",
            "  INV_X1 prio_drv (.A(root_sig), .ZN(prio_sig));",
        ]
        for i in range(260):
            lines.append(f"  DFF_X1 dst_{i} (.CK(clk), .D(root_sig), .Q(q[{i}]));")
        for i in range(30):
            lines.append(f"  DFF_X1 pdst_{i} (.CK(clk), .D(prio_sig), .Q(qp[{i}]));")
        lines.append("endmodule")
        hfn_v.write_text("\n".join(lines) + "\n")

        hfn_sdc = self.work / "hfn_inv_top.sdc"
        hfn_sdc.write_text(
            "create_clock -name clk -period 2.0 [get_ports clk]\n"
            "set_input_delay 0.05 -clock clk [get_ports d]\n"
            "set_output_delay 0.05 -clock clk [get_ports q*]\n"
        )

        hfn_tcl = self.work / "hfn_inv_seed.tcl"
        hfn_tcl.write_text(
            f"read_lef {{{TECH}}}\n"
            f"read_liberty {{{LIB}}}\n"
            f"read_verilog {{{hfn_v}}}\n"
            f"link_design hfn_inv_top\n"
            f"add_global_connection -net VDD -inst_pattern .* -pin_pattern VDD -power\n"
            f"add_global_connection -net VSS -inst_pattern .* -pin_pattern VSS -ground\n"
            f"global_connect\n"
            f"initialize_floorplan -die_area {{0 0 120 120}} -core_area {{5 5 115 115}} "
            f"-site FreePDK45_38x28_10R_NP_162NW_34O\n"
            f"set idx 0\n"
            f"foreach inst [[ord::get_db_block] getInsts] {{\n"
            f"  set row [expr {{$idx / 20}}]\n"
            f"  set col [expr {{$idx % 20}}]\n"
            f"  $inst setLocation [expr {{10000 + $col * 4500}}] [expr {{10000 + $row * 4200}}]\n"
            f"  $inst setPlacementStatus PLACED\n"
            f"  incr idx\n"
            f"}}\n"
            f"read_sdc {{{hfn_sdc}}}\n"
        )

        out = self.run_sizer(
            hfn_tcl, "--flow", "midplace", "--set", "resyn.enable=false",
            "--threads", "1", "--output", self.work / "hfn_inv_out",
        )
        self.assertIn("midplace-hfn: rebuilt", out)
        m = re.search(r"midplace-hfn: rebuilt \d+ high-fanout nets with (\d+) buffers", out)
        self.assertIsNotNone(m, f"unexpected midplace-hfn log line:\n{out}")
        self.assertGreater(int(m.group(1)), 0, f"expected buffers in midplace-hfn:\n{out}")

        # Verify exact even inversion parity from root_sig to every dst_i and prio_drv
        # in the emitted post-midplace Verilog netlist.
        verilog = (self.work / "hfn_inv_out.v").read_text()
        net_driver = {}
        sink_net = {}
        inst_re = re.compile(r"\b(\w+)\s+(\S+)\s*\(([^;]+)\);")
        pin_re = re.compile(r"\.(\w+)\(\s*([^\s\)]+)\s*\)")
        for cell_type, inst_name, body in inst_re.findall(verilog):
            pins = dict(pin_re.findall(body))
            if cell_type.startswith("INV_") and "A" in pins and "ZN" in pins:
                net_driver[pins["ZN"]] = (pins["A"], 1)
            elif cell_type.startswith(("BUF_", "CLKBUF_")) and "A" in pins and "Z" in pins:
                net_driver[pins["Z"]] = (pins["A"], 0)
            if inst_name.startswith("dst_") and "D" in pins:
                sink_net[inst_name] = pins["D"]
            elif inst_name == "prio_drv" and "A" in pins:
                sink_net[inst_name] = pins["A"]

        self.assertEqual(len(sink_net), 261)
        for name, cur_net in sink_net.items():
            parity = 0
            hops = 0
            while cur_net != "root_sig":
                self.assertIn(cur_net, net_driver, f"broken net chain for {name} at {cur_net}")
                cur_net, inv = net_driver[cur_net]
                parity ^= inv
                hops += 1
                self.assertLess(hops, 32)
            self.assertEqual(parity, 0, f"odd inversion parity on sink {name}")


if __name__ == "__main__":
    unittest.main()
