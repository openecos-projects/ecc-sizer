// SPDX-FileCopyrightText: 2026 ICT, CAS
// SPDX-License-Identifier: Apache-2.0

#include "repair/area_recovery.h"
#include "repair/local_cone_evaluator.h"
#include "repair/repeater_tree_opt.h"
#include "repair/sensitivity.h"
#include "repair/cone_opt.h"
#include "repair/setup_ops.h"
#include "repair/setup.h"
#include "actions/incremental_abacus.h"
#include "actions/netlist.h"
#include "actions/placement.h"
#include "algorithms/van_ginneken.h"
#include "design_analysis.h"

#include "db_sta/dbNetwork.hh"
#include "db_sta/dbReadVerilog.hh"
#include "db_sta/dbSta.hh"
#include "est/EstimateParasitics.h"
#include "gtest/gtest.h"
#include "odb/db.h"
#include "odb/geom.h"
#include "power/Power.hh"
#include "sta/Graph.hh"
#include "sta/Liberty.hh"
#include "sta/Mode.hh"
#include "sta/PowerClass.hh"
#include "sta/Sdc.hh"
#include "sta/Search.hh"
#include "sta/VerilogReader.hh"
#include "tst/IntegratedFixture.h"

#include <filesystem>
#include <fstream>
#include <string>

namespace {

class SensitivitySizerTest : public tst::IntegratedFixture {
  protected:
    ecc::RepairRuntime runtime_;

    SensitivitySizerTest()
        : tst::IntegratedFixture(tst::IntegratedFixture::Technology::kNangate45,
                                 "_main/src/est/test/") {}

    void readInlineVerilog(const std::string& name, const std::string& verilog) {
        const auto path =
            std::filesystem::temp_directory_path() / ("ecc_sens_" + name + ".v");
        {
            std::ofstream out(path);
            ASSERT_TRUE(out.good());
            out << verilog;
        }
        ord::dbVerilogNetwork verilog_network(sta_.get());
        sta::VerilogReader verilog_reader(&verilog_network);
        verilog_reader.read(path.c_str());
        std::error_code ec;
        std::filesystem::remove(path, ec);

        ord::dbLinkDesign("top", &verilog_network, db_.get(), &logger_, true);
        sta_->postReadDb(db_.get());

        block_ = db_->getChip()->getBlock();
        ASSERT_NE(block_, nullptr);
        block_->setDefUnits(lib_->getTech()->getLefUnits());
        addLegalRows();
        sta_->postReadDef(block_);
        for (sta::Scene* scene : sta_->scenes()) {
            ep_.setHWireSignalRC(scene, 1.0e6, 1.0e-10);
            ep_.setVWireSignalRC(scene, 1.0e6, 1.0e-10);
        }
        initStaDefaultSdc();
        refreshTiming();
        ASSERT_TRUE(sta_->search()->arrivalsValid());
    }

    void readDataDesign(const char* file_name) {
        ord::dbVerilogNetwork verilog_network(sta_.get());
        sta::VerilogReader verilog_reader(&verilog_network);
        const std::string path =
            std::string(ECC_SIZER_TEST_DATA_DIR) + "/" + file_name;
        verilog_reader.read(path.c_str());

        ord::dbLinkDesign("top", &verilog_network, db_.get(), &logger_, true);
        sta_->postReadDb(db_.get());

        block_ = db_->getChip()->getBlock();
        ASSERT_NE(block_, nullptr);
        block_->setDefUnits(lib_->getTech()->getLefUnits());
        addLegalRows();
        sta_->postReadDef(block_);
        for (sta::Scene* scene : sta_->scenes()) {
            ep_.setHWireSignalRC(scene, 1.0e6, 1.0e-10);
            ep_.setVWireSignalRC(scene, 1.0e6, 1.0e-10);
        }
        initStaDefaultSdc();
        refreshTiming();
        ASSERT_TRUE(sta_->search()->arrivalsValid());
    }

    void readVtPowerDesign() {
        for (const auto* suffix : {"H", "L"}) {
            readLiberty(std::string(ECC_SIZER_TEST_DATA_DIR) + "/repair_vt_" +
                        suffix + ".lib");
        }
        ASSERT_TRUE(updateLib(lib_, std::string(ECC_SIZER_TEST_DATA_DIR) +
                                        "/repair_vt.lef"));
        readDataDesign("repair_power.v");
        int y = 1000;
        for (auto* term : block_->getBTerms()) {
            auto* pin = odb::dbBPin::create(term);
            odb::dbBox::create(pin, block_->getTech()->findLayer("metal2"), 20000, y,
                               20100, y + 100);
            pin->setPlacementStatus(odb::dbPlacementStatus::PLACED);
            y += 1000;
        }
        refreshTiming();
    }

    void addLegalRows() {
        auto* site = lib_->findMaster("BUF_X1")->getSite();
        ASSERT_NE(site, nullptr);
        const int w = site->getWidth();
        const int h = site->getHeight();
        block_->setDieArea(odb::Rect(0, 0, 200 * w, 20 * h));
        block_->setCoreArea(odb::Rect(0, 0, 200 * w, 20 * h));
        for (int i = 0; i < 20; ++i) {
            const auto name = "sens_row_" + std::to_string(i);
            odb::dbRow::create(block_, name.c_str(), site, 0, i * h,
                               i % 2 ? odb::dbOrientType::MX : odb::dbOrientType::R0,
                               odb::dbRowDir::HORIZONTAL, 200, w);
        }
        unsigned idx = 0;
        for (auto* inst : block_->getInsts()) {
            const int row = static_cast<int>(idx / 3);
            const int col = static_cast<int>(idx % 3);
            inst->setOrient(row % 2 ? odb::dbOrientType::MX : odb::dbOrientType::R0);
            inst->setLocation(col * 50 * w, row * h);
            inst->setPlacementStatus(odb::dbPlacementStatus::PLACED);
            ++idx;
        }
        ecc::legalizeRepairPlacement(block_, &dp_);
    }

    void setPortMaxOutputDelay(const char* port_name, float delay_sec) {
        auto* bterm = block_->findBTerm(port_name);
        ASSERT_NE(bterm, nullptr) << port_name;
        auto* sdc = sta_->cmdMode()->sdc();
        sta_->setOutputDelay(db_network_->dbToSta(bterm),
                             sta::RiseFallBoth::riseFall(), sdc->findClock("clk"),
                             sta::RiseFall::rise(), nullptr, false, false,
                             sta::MinMaxAll::max(), false, delay_sec, sdc);
    }

    // Dial an exact target slack (e.g. -0.06e-9f) on an output port and return
    // the applied max output delay in seconds.
    float dialPortSlack(const char* port_name, float target_slack_sec) {
        auto* bterm = block_->findBTerm(port_name);
        EXPECT_NE(bterm, nullptr) << port_name;
        if (!bterm) {
            return 0.0f;
        }
        const float current = float(sta_->slack(db_network_->dbToSta(bterm),
                                                sta::RiseFallBoth::riseFall(),
                                                sta_->scenes(), sta::MinMax::max()));
        EXPECT_TRUE(std::isfinite(current));
        const float needed_delay = std::max(0.0f, current - target_slack_sec);
        setPortMaxOutputDelay(port_name, needed_delay);
        return needed_delay;
    }

    void refreshTiming() {
        ep_.estimateParasitics(est::ParasiticsSrc::kPlacement);
        sta_->updateTiming(true);
    }
};

// (a) FwdFixSlew repairs slew/cap violations via in-place sizing (and/or
// slack-rich side-load downsize) WITHOUT inserting any buffers, and defers
// legalization to ONE final prepare() call.
TEST_F(SensitivitySizerTest, FwdFixSlewFixesSlewAndCapWithoutInsertingBuffers) {
    readDataDesign("gate_repair_sta.v");
    // Oversize loads and constrain max_cap/max_slew on driver so both cap and
    // slew violations appear on the driven net.
    for (unsigned i = 0; i < 10; ++i) {
        auto* load = block_->findInst(("load" + std::to_string(i)).c_str());
        ASSERT_NE(load, nullptr);
        ASSERT_TRUE(load->swapMaster(lib_->findMaster("BUF_X4")));
    }
    auto* driver = block_->findInst("driver");
    ASSERT_NE(driver, nullptr);
    auto* driver_cell = db_network_->libertyCell(driver);
    auto* load_cell = db_network_->libertyCell(block_->findInst("load0"));
    driver_cell->findLibertyPort("ZN")->setCapacitanceLimit(
        6.0f * load_cell->findLibertyPort("A")->capacitance(), sta::MinMax::max());
    driver_cell->findLibertyPort("ZN")->setSlewLimit(0.045e-9f, sta::MinMax::max());
    ecc::legalizeRepairPlacement(block_, &dp_);
    refreshTiming();

    const size_t initial_insts = block_->getInsts().size();
    const size_t initial_nets = block_->getNets().size();
    const unsigned initial_drv =
        sta_->maxSlewViolationCount() + sta_->maxCapacitanceViolationCount();
    ASSERT_GT(initial_drv, 0u);

    unsigned prepare_calls = 0;
    runtime_.prepare = [&]() {
        ++prepare_calls;
        ecc::legalizeRepairPlacement(block_, &dp_);
    };

    ecc::SensitivitySetupOptions options;
    options.run_fwd_fix_slew = true;
    options.fwd_slew_max_passes = 3;
    options.max_passes = 0; // Isolate Phase A (FwdFixSlew).
    options.final_legalize = true;

    const auto result = ecc::SensitivitySetupRepairer::run(
        block_, sta_.get(), [&]() { refreshTiming(); }, options, runtime_);

    ASSERT_TRUE(result.ok) << result.message;
    EXPECT_GT(result.fwd_slew_resized, 0u);
    // Strict NO buffer insertion guarantee.
    EXPECT_EQ(block_->getInsts().size(), initial_insts);
    EXPECT_EQ(block_->getNets().size(), initial_nets);
    // Violations strictly reduced.
    const unsigned final_drv =
        result.after.total_slew_violations + result.after.total_cap_violations;
    EXPECT_LT(final_drv, initial_drv);
    EXPECT_LT(result.after.severity, result.before.severity);
    // NO per-trial legalization: prepare() runs exactly once at the end.
    EXPECT_EQ(prepare_calls, 1u);
    EXPECT_TRUE(result.final_legalized);
    EXPECT_TRUE(odb::dbDatabase::ecoStackEmpty(block_));
    EXPECT_NO_THROW(dp_.checkPlacement(false));
    db_network_->checkAxioms();
}

// (b) 2-stage sensitivity ranking (delta_d_cur - delta_d_prev) prevents
// reckless X1 -> X32/X16 jumps that crush a weak upstream driver, while
// improving Setup WNS and TNS.
TEST_F(SensitivitySizerTest,
       TwoStageSensitivityPreventsUpstreamCrushingJumpAndImprovesTiming) {
    const std::string verilog = R"(
module top(
    input clk,
    input in,
    output out0,
    output out1,
    output out2,
    output out3,
    output out4,
    output out5
);
  wire n1, n2;
  BUF_X1 upstream (.A(in), .Z(n1));
  BUF_X1 mid (.A(n1), .Z(n2));
  BUF_X2 load0 (.A(n2), .Z(out0));
  BUF_X2 load1 (.A(n2), .Z(out1));
  BUF_X2 load2 (.A(n2), .Z(out2));
  BUF_X2 load3 (.A(n2), .Z(out3));
  BUF_X2 load4 (.A(n2), .Z(out4));
  BUF_X2 load5 (.A(n2), .Z(out5));
endmodule
)";
    readInlineVerilog("two_stage_sens", verilog);

    // Lock upstream as FIRM so mid's input capacitance directly loads a fixed
    // weak BUF_X1, exposing upstream delay crushing on oversized jumps.
    auto* upstream = block_->findInst("upstream");
    auto* mid = block_->findInst("mid");
    ASSERT_NE(upstream, nullptr);
    ASSERT_NE(mid, nullptr);
    upstream->setPlacementStatus(odb::dbPlacementStatus::FIRM);
    for (unsigned i = 0; i < 6; ++i) {
        auto* load = block_->findInst(("load" + std::to_string(i)).c_str());
        ASSERT_NE(load, nullptr);
        load->setPlacementStatus(odb::dbPlacementStatus::FIRM);
    }

    for (unsigned i = 0; i < 6; ++i) {
        dialPortSlack(("out" + std::to_string(i)).c_str(), -0.05e-9f);
    }
    refreshTiming();

    unsigned prepare_calls = 0;
    runtime_.prepare = [&]() {
        ++prepare_calls;
        ecc::legalizeRepairPlacement(block_, &dp_);
    };

    ecc::SensitivitySetupOptions options;
    options.run_fwd_fix_slew = false;
    options.max_passes = 6;
    options.batch_size = 8;
    options.max_drive_step = 0; // Test pure 2-stage upstream delay penalty!
    options.common.tolerances.check_hold = false;
    options.common.tolerances.check_drv = false;
    options.final_legalize = true;

    const auto result = ecc::SensitivitySetupRepairer::run(
        block_, sta_.get(), [&]() { refreshTiming(); }, options, runtime_);

    ASSERT_TRUE(result.ok) << result.message;
    EXPECT_LT(result.before.setup_wns, 0.0f);
    EXPECT_GT(result.accepted_batches, 0u);
    EXPECT_GT(result.after.setup_wns, result.before.setup_wns);
    EXPECT_GT(result.after.setup_tns, result.before.setup_tns);
    // Must resize mid from BUF_X1 to a balanced drive (e.g. BUF_X2/BUF_X4),
    // NEVER jumping to BUF_X16 or BUF_X32 which would crush upstream BUF_X1.
    const std::string chosen = mid->getMaster()->getName();
    EXPECT_NE(chosen, "BUF_X1");
    EXPECT_NE(chosen, "BUF_X16");
    EXPECT_NE(chosen, "BUF_X32");
    // Final legalization runs once unconditionally.
    EXPECT_EQ(prepare_calls, 1u);
    EXPECT_TRUE(result.final_legalized);
    EXPECT_TRUE(odb::dbDatabase::ecoStackEmpty(block_));
    db_network_->checkAxioms();
}

// Verify upgraded SetupRepairer also applies 2-stage upstream input-cap delay
// penalty and supports placement_final (deferred single final legalization).
TEST_F(SensitivitySizerTest, SetupRepairerTwoStagePenaltyAndPlacementFinal) {
    const std::string verilog = R"(
module top(
    input clk,
    input in,
    output out0,
    output out1,
    output out2,
    output out3,
    output out4,
    output out5
);
  wire n1, n2;
  BUF_X1 upstream (.A(in), .Z(n1));
  BUF_X1 mid (.A(n1), .Z(n2));
  BUF_X2 load0 (.A(n2), .Z(out0));
  BUF_X2 load1 (.A(n2), .Z(out1));
  BUF_X2 load2 (.A(n2), .Z(out2));
  BUF_X2 load3 (.A(n2), .Z(out3));
  BUF_X2 load4 (.A(n2), .Z(out4));
  BUF_X2 load5 (.A(n2), .Z(out5));
endmodule
)";
    readInlineVerilog("setup_two_stage", verilog);

    block_->findInst("upstream")->setPlacementStatus(odb::dbPlacementStatus::FIRM);
    for (unsigned i = 0; i < 6; ++i) {
        block_->findInst(("load" + std::to_string(i)).c_str())
            ->setPlacementStatus(odb::dbPlacementStatus::FIRM);
        dialPortSlack(("out" + std::to_string(i)).c_str(), -0.05e-9f);
    }
    refreshTiming();

    unsigned prepare_calls = 0;
    runtime_.prepare = [&]() {
        ++prepare_calls;
        ecc::legalizeRepairPlacement(block_, &dp_);
    };

    ecc::SetupRepairOptions options;
    options.max_area_growth.reset();
    options.common.actions.buffer = false;
    options.common.tolerances.check_hold = false;
    options.common.tolerances.check_drv = false;
    ecc::SetupRepairExecutionPolicy policy;
    policy.placement_final = true;

    const auto result = ecc::SetupRepairer::run(
        block_, sta_.get(), [&]() { refreshTiming(); }, options, runtime_, policy);

    ASSERT_TRUE(result.ok) << result.message;
    EXPECT_GT(result.accepted_batches, 0u);
    EXPECT_GT(result.after.setup_wns, result.before.setup_wns);
    EXPECT_GT(result.after.setup_tns, result.before.setup_tns);
    const std::string chosen = block_->findInst("mid")->getMaster()->getName();
    EXPECT_NE(chosen, "BUF_X16");
    EXPECT_NE(chosen, "BUF_X32");
    // placement_final skips per-trial legalization and runs prepare() once at end.
    EXPECT_EQ(prepare_calls, 1u);
    EXPECT_TRUE(odb::dbDatabase::ecoStackEmpty(block_));
    db_network_->checkAxioms();
}

// Verify SensitivitySetupRepairer supports sequential FF resizing when enabled
// (including FFs with unconnected QN pins) and unlocks area growth by default.
TEST_F(SensitivitySizerTest, SensitivitySetupResizesSequentialFlipFlop) {
    // Use heavy fanout load (~53 fF) so DFF_X2 is genuinely faster than DFF_X1
    // in Nangate45 (DFF_X2 has slightly larger intrinsic delay at light load).
    const std::string verilog = R"(
module top(
    input clk,
    input in,
    output out0,
    output out1,
    output out2,
    output out3,
    output out4,
    output out5,
    output out6,
    output out7
);
  wire q_net;
  DFF_X1 ff (.D(in), .CK(clk), .Q(q_net));
  BUF_X8 load0 (.A(q_net), .Z(out0));
  BUF_X8 load1 (.A(q_net), .Z(out1));
  BUF_X8 load2 (.A(q_net), .Z(out2));
  BUF_X8 load3 (.A(q_net), .Z(out3));
  BUF_X8 load4 (.A(q_net), .Z(out4));
  BUF_X8 load5 (.A(q_net), .Z(out5));
  BUF_X8 load6 (.A(q_net), .Z(out6));
  BUF_X8 load7 (.A(q_net), .Z(out7));
endmodule
)";
    readInlineVerilog("seq_ff_resize", verilog);

    for (unsigned i = 0; i < 8; ++i) {
        block_->findInst(("load" + std::to_string(i)).c_str())
            ->setPlacementStatus(odb::dbPlacementStatus::FIRM);
        dialPortSlack(("out" + std::to_string(i)).c_str(), -0.04e-9f);
    }
    refreshTiming();

    ecc::SensitivitySetupOptions options;
    options.run_fwd_fix_slew = false;
    options.common.allow_sequential_resize = true;
    options.common.actions.load_downsize = false;
    options.common.tolerances.check_hold = false;
    options.common.tolerances.check_drv = false;
    options.final_legalize = false;

    const auto result = ecc::SensitivitySetupRepairer::run(
        block_, sta_.get(), [&]() { refreshTiming(); }, options, runtime_);

    ASSERT_TRUE(result.ok) << result.message;
    EXPECT_GT(result.accepted_batches, 0u);
    EXPECT_GT(result.after.setup_wns, result.before.setup_wns);
    EXPECT_EQ(block_->findInst("ff")->getMaster()->getName(), "DFF_X2");
    EXPECT_TRUE(odb::dbDatabase::ecoStackEmpty(block_));
    db_network_->checkAxioms();
}

// (c) SensitivityPowerRepairer reduces leakage over positive-slack comb + FF
// instances while strictly enforcing ZERO Setup WNS/TNS regression.
TEST_F(SensitivitySizerTest,
       SensitivityPowerReducesLeakageWithStrictlyZeroSetupRegression) {
    const std::string verilog = R"(
module top(
    input clk,
    input in_crit,
    input in_nc,
    output out_crit,
    output out_nc,
    output out_ff
);
  wire c1, nc1, q_nc;
  BUF_X1 crit0 (.A(in_crit), .Z(c1));
  BUF_X1 crit1 (.A(c1), .Z(out_crit));
  BUF_X16 nc0 (.A(in_nc), .Z(nc1));
  BUF_X16 nc1_inst (.A(nc1), .Z(out_nc));
  DFF_X2 ff_nc (.D(in_nc), .CK(clk), .Q(q_nc));
  BUF_X4 ff_load (.A(q_nc), .Z(out_ff));
endmodule
)";
    readInlineVerilog("power_zero_reg", verilog);

    // Critical path has negative setup slack; non-critical comb & FF paths have
    // ample positive slack.
    dialPortSlack("out_crit", -0.08e-9f);
    setPortMaxOutputDelay("out_nc", 0.0f);
    setPortMaxOutputDelay("out_ff", 0.0f);
    refreshTiming();

    ecc::SensitivityPowerOptions options;
    options.common.allow_sequential_resize = true;
    options.common.tolerances.check_hold = false;
    options.final_legalize = true;
    runtime_.prepare = [&]() { ecc::legalizeRepairPlacement(block_, &dp_); };

    const auto result = ecc::SensitivityPowerRepairer::run(
        block_, sta_.get(), [&]() { refreshTiming(); }, options, runtime_);

    ASSERT_TRUE(result.ok) << result.message;
    EXPECT_LT(result.before.design.setup_wns, 0.0f);
    EXPECT_GT(result.accepted_batches, 0u);
    EXPECT_GT(result.downsized_cells, 0u);
    EXPECT_LT(result.after.leakage, result.before.leakage);
    EXPECT_LE(result.after.design.area, result.before.design.area);
    // Strict ZERO Setup WNS and TNS regression.
    EXPECT_GE(result.after.design.setup_wns, result.before.design.setup_wns);
    EXPECT_GE(result.after.design.setup_tns, result.before.design.setup_tns);
    // Non-critical oversized instances were reclaimed; critical path untouched.
    EXPECT_NE(block_->findInst("nc0")->getMaster()->getName(), "BUF_X16");
    EXPECT_EQ(block_->findInst("crit0")->getMaster()->getName(), "BUF_X1");
    EXPECT_EQ(block_->findInst("crit1")->getMaster()->getName(), "BUF_X1");
    EXPECT_TRUE(odb::dbDatabase::ecoStackEmpty(block_));
    EXPECT_NO_THROW(dp_.checkPlacement(false));
    db_network_->checkAxioms();
}

// Verify SensitivityPowerRepairer performs higher-VT swaps via VtGroups and
// strictly rolls back any batch that degrades Setup WNS/TNS.
TEST_F(SensitivitySizerTest,
       SensitivityPowerVtSwapAndRollbackOnSetupRegression) {
    readVtPowerDesign();
    // out0 is critical (negative slack); out1/out2 have positive slack.
    const float orig_out0_delay = dialPortSlack("out0", -0.05e-9f);
    setPortMaxOutputDelay("out1", 0.0f);
    setPortMaxOutputDelay("out2", 0.0f);
    refreshTiming();

    // First verify rollback when a candidate batch degrades Setup WNS/TNS.
    {
        auto* side = block_->findInst("side");
        auto* orig_side_master = side->getMaster();
        auto* side2 = block_->findInst("side2");
        auto* orig_side2_master = side2->getMaster();
        const float init_wns = float(sta_->worstSlack(sta::MinMax::max()));

        ecc::SensitivityPowerOptions options;
        options.common.vt_suffixes = {"_H", "_L"};
        options.batch_size = 2;
        options.max_passes = 1;
        options.max_trials = 4;
        options.final_legalize = false;

        // Inject synthetic Setup WNS degradation whenever any side cell swaps.
        const auto refresh_degrading = [&]() {
            const bool swapped = side->getMaster() != orig_side_master ||
                                 side2->getMaster() != orig_side2_master;
            setPortMaxOutputDelay(
                "out0", swapped ? orig_out0_delay + 0.10e-9f : orig_out0_delay);
            refreshTiming();
        };

        const auto rejected = ecc::SensitivityPowerRepairer::run(
            block_, sta_.get(), refresh_degrading, options, runtime_);
        ASSERT_TRUE(rejected.ok) << rejected.message;
        EXPECT_EQ(rejected.accepted_batches, 0u);
        EXPECT_GT(rejected.rejected_batches, 0u);
        EXPECT_EQ(side->getMaster(), orig_side_master);
        EXPECT_EQ(side2->getMaster(), orig_side2_master);
        EXPECT_NEAR(rejected.after.design.setup_wns, init_wns, 1e-12f);
        EXPECT_TRUE(odb::dbDatabase::ecoStackEmpty(block_));
    }

    // Now run normal VT recovery: side and side2 swap VTBUF_L -> VTBUF_H with
    // zero Setup regression and strictly lower leakage.
    {
        ecc::SensitivityPowerOptions options;
        options.common.vt_suffixes = {"_H", "_L"};
        options.final_legalize = false;

        const auto result = ecc::SensitivityPowerRepairer::run(
            block_, sta_.get(), [&]() { refreshTiming(); }, options, runtime_);
        ASSERT_TRUE(result.ok) << result.message;
        EXPECT_GT(result.vt_swaps, 0u);
        EXPECT_LT(result.after.leakage, result.before.leakage);
        EXPECT_GE(result.after.design.setup_wns, result.before.design.setup_wns);
        EXPECT_GE(result.after.design.setup_tns, result.before.design.setup_tns);
        EXPECT_EQ(block_->findInst("side")->getMaster()->getName(), "VTBUF_H");
        EXPECT_EQ(block_->findInst("side2")->getMaster()->getName(), "VTBUF_H");
        EXPECT_TRUE(odb::dbDatabase::ecoStackEmpty(block_));
        db_network_->checkAxioms();
    }
}

// Verify SensitivitySetupRepairer upgrades critical HVT -> LVT at zero area
// cost and bounds per-pass rejected backoff trials cleanly.
TEST_F(SensitivitySizerTest, SensitivitySetupVtUpgradeAndBoundedBackoff) {
    readVtPowerDesign();
    const float orig_out0_delay = dialPortSlack("out0", -0.05e-9f);
    setPortMaxOutputDelay("out1", 0.0f);
    setPortMaxOutputDelay("out2", 0.0f);
    refreshTiming();

    auto* driver = block_->findInst("driver");
    ASSERT_NE(driver, nullptr);
    ASSERT_EQ(driver->getMaster()->getName(), "VTBUF_H");

    // 1. Bounded backoff: if every trial degrades timing, rejections must be
    // capped by max_rejections_per_pass without resetting wave width.
    {
        auto* orig_master = driver->getMaster();
        ecc::SensitivitySetupOptions options;
        options.run_fwd_fix_slew = false;
        options.common.vt_suffixes = {"_H", "_L"};
        options.common.actions.load_downsize = false;
        options.max_passes = 3;
        options.batch_size = 8;
        options.max_rejections_per_pass = 4;
        options.max_trials = 50;
        options.final_legalize = false;

        const auto always_worse_refresh = [&]() {
            const bool swapped = driver->getMaster() != orig_master;
            setPortMaxOutputDelay(
                "out0", swapped ? orig_out0_delay + 0.20e-9f : orig_out0_delay);
            refreshTiming();
        };

        const auto res = ecc::SensitivitySetupRepairer::run(
            block_, sta_.get(), always_worse_refresh, options, runtime_);
        ASSERT_TRUE(res.ok) << res.message;
        EXPECT_EQ(res.accepted_batches, 0u);
        EXPECT_LE(res.rejected_batches, options.max_rejections_per_pass);
        EXPECT_EQ(driver->getMaster(), orig_master);
        EXPECT_TRUE(odb::dbDatabase::ecoStackEmpty(block_));
    }

    // 2. Normal timing refresh: driver upgrades VTBUF_H -> VTBUF_L with zero
    // area growth and positive Setup WNS improvement.
    {
        ecc::SensitivitySetupOptions options;
        options.run_fwd_fix_slew = false;
        options.common.vt_suffixes = {"_H", "_L"};
        options.common.actions.load_downsize = false;
        options.final_legalize = false;

        const auto res = ecc::SensitivitySetupRepairer::run(
            block_, sta_.get(), [&]() { refreshTiming(); }, options, runtime_);
        ASSERT_TRUE(res.ok) << res.message;
        EXPECT_GT(res.accepted_batches, 0u);
        EXPECT_GT(res.vt_swaps, 0u);
        EXPECT_GT(res.after.setup_wns, res.before.setup_wns);
        EXPECT_DOUBLE_EQ(res.after.area, res.before.area);
        EXPECT_EQ(driver->getMaster()->getName(), "VTBUF_L");
        EXPECT_TRUE(odb::dbDatabase::ecoStackEmpty(block_));
        db_network_->checkAxioms();
    }
}

// Verify Tier 1 pure zero-area VT wave runs independently of max_drive_upsizes
// (zero area growth, zero displacement).
TEST_F(SensitivitySizerTest, SensitivitySetupPureVtWaveFirstIgnoresDriveCap) {
    readVtPowerDesign();
    dialPortSlack("out0", -0.05e-9f);
    setPortMaxOutputDelay("out1", 0.0f);
    setPortMaxOutputDelay("out2", 0.0f);
    refreshTiming();

    auto* driver = block_->findInst("driver");
    ASSERT_NE(driver, nullptr);
    ASSERT_EQ(driver->getMaster()->getName(), "VTBUF_H");

    ecc::SensitivitySetupOptions options;
    options.run_fwd_fix_slew = false;
    options.run_zero_area_vt = true;
    options.max_drive_upsizes = 0; // Block area-growing drive upsizes completely.
    options.common.vt_suffixes = {"_H", "_L"};
    options.common.actions.load_downsize = false;
    options.final_legalize = false;

    const auto res = ecc::SensitivitySetupRepairer::run(
        block_, sta_.get(), [&]() { refreshTiming(); }, options, runtime_);
    ASSERT_TRUE(res.ok) << res.message;
    EXPECT_GT(res.accepted_batches, 0u);
    EXPECT_GT(res.vt_swaps, 0u);
    EXPECT_GT(res.after.setup_wns, res.before.setup_wns);
    EXPECT_DOUBLE_EQ(res.after.area, res.before.area);
    EXPECT_EQ(driver->getMaster()->getName(), "VTBUF_L");
    EXPECT_TRUE(odb::dbDatabase::ecoStackEmpty(block_));
    db_network_->checkAxioms();
}

// Verify bisection backoff does NOT prematurely abort when top-ranked prefix
// candidates reject: it splits, skips poisonous candidates, and commits the
// remaining good candidates.
TEST_F(SensitivitySizerTest,
       SensitivitySetupNonAbortingBisectionSkipsPoisonousPrefix) {
    const std::string verilog = R"(
module top(
    input clk,
    input in0, input in1, input in2, input in3, input in4, input in5,
    output out0, output out1, output out2, output out3, output out4, output out5
);
  wire n0, n1, n2, n3, n4, n5;
  wire u0, u1, u2, u3, u4, u5;
  BUF_X1 b0 (.A(in0), .Z(n0));
  BUF_X1 b1 (.A(in1), .Z(n1));
  BUF_X1 b2 (.A(in2), .Z(n2));
  BUF_X1 b3 (.A(in3), .Z(n3));
  BUF_X1 b4 (.A(in4), .Z(n4));
  BUF_X1 b5 (.A(in5), .Z(n5));
  BUF_X8 l0a (.A(n0), .Z(out0));
  BUF_X8 l0b (.A(n0), .Z(u0));
  BUF_X8 l1a (.A(n1), .Z(out1));
  BUF_X8 l1b (.A(n1), .Z(u1));
  BUF_X8 l2a (.A(n2), .Z(out2));
  BUF_X8 l2b (.A(n2), .Z(u2));
  BUF_X8 l3a (.A(n3), .Z(out3));
  BUF_X8 l3b (.A(n3), .Z(u3));
  BUF_X8 l4a (.A(n4), .Z(out4));
  BUF_X8 l4b (.A(n4), .Z(u4));
  BUF_X8 l5a (.A(n5), .Z(out5));
  BUF_X8 l5b (.A(n5), .Z(u5));
endmodule
)";
    readInlineVerilog("bisection_backoff", verilog);

    for (const char* name :
         {"l0a", "l0b", "l1a", "l1b", "l2a", "l2b", "l3a", "l3b", "l4a", "l4b",
          "l5a", "l5b"}) {
        block_->findInst(name)->setPlacementStatus(odb::dbPlacementStatus::FIRM);
    }
    // Make b0/b1 slightly more critical so they sort to the top of plans[0..1].
    const float d0 = dialPortSlack("out0", -0.060e-9f);
    dialPortSlack("out1", -0.058e-9f);
    dialPortSlack("out2", -0.050e-9f);
    dialPortSlack("out3", -0.050e-9f);
    dialPortSlack("out4", -0.050e-9f);
    dialPortSlack("out5", -0.050e-9f);
    refreshTiming();

    auto* b0 = block_->findInst("b0");
    auto* b1 = block_->findInst("b1");
    auto* orig_buf = lib_->findMaster("BUF_X1");

    // Any batch touching b0 or b1 injects a WNS regression, poisoning plans[0..1].
    const auto poison_prefix_refresh = [&]() {
        const bool poisoned =
            b0->getMaster() != orig_buf || b1->getMaster() != orig_buf;
        setPortMaxOutputDelay("out0", poisoned ? d0 + 0.15e-9f : d0);
        refreshTiming();
    };

    ecc::SensitivitySetupOptions options;
    options.run_fwd_fix_slew = false;
    options.run_zero_area_vt = false;
    options.batch_size = 6;
    options.max_passes = 6;
    options.max_rejections_per_pass = 4;
    options.common.actions.load_downsize = false;
    options.common.tolerances.check_hold = false;
    options.common.tolerances.check_drv = false;
    options.final_legalize = false;

    const auto res = ecc::SensitivitySetupRepairer::run(
        block_, sta_.get(), poison_prefix_refresh, options, runtime_);
    ASSERT_TRUE(res.ok) << res.message;
    // Must NOT abort 0/N: bisection isolates and commits b2..b5!
    EXPECT_GT(res.accepted_batches, 0u);
    EXPECT_GE(res.resized_cells, 4u);
    EXPECT_GT(res.after.setup_tns, res.before.setup_tns);
    EXPECT_EQ(b0->getMaster(), orig_buf);
    EXPECT_EQ(b1->getMaster(), orig_buf);
    for (const char* good : {"b2", "b3", "b4", "b5"}) {
        EXPECT_NE(block_->findInst(good)->getMaster(), orig_buf) << good;
    }
    EXPECT_TRUE(odb::dbDatabase::ecoStackEmpty(block_));
    db_network_->checkAxioms();
}

// Verify Tier-1 VT trial cap (vt_max_trials) is independent of Tier-2 Drive's
// max_trials budget, so Tier-1 rejections can never starve Tier-2 Drive sizing.
TEST_F(SensitivitySizerTest, SensitivitySetupTier1VtDoesNotStarveTier2Drive) {
    for (const auto* suffix : {"H", "L"}) {
        readLiberty(std::string(ECC_SIZER_TEST_DATA_DIR) + "/repair_vt_" +
                    suffix + ".lib");
    }
    ASSERT_TRUE(updateLib(lib_, std::string(ECC_SIZER_TEST_DATA_DIR) +
                                    "/repair_vt.lef"));
    const std::string verilog = R"(
module top(
    input clk,
    input in_vt,
    input in_drv,
    output out_vt,
    output out_drv0,
    output out_drv1
);
  wire n_drv;
  VTBUF_H vt_gate (.A(in_vt), .Z(out_vt));
  BUF_X1 drv_gate (.A(in_drv), .Z(n_drv));
  BUF_X8 ld0 (.A(n_drv), .Z(out_drv0));
  BUF_X8 ld1 (.A(n_drv), .Z(out_drv1));
endmodule
)";
    readInlineVerilog("tier1_no_starve", verilog);
    block_->findInst("ld0")->setPlacementStatus(odb::dbPlacementStatus::FIRM);
    block_->findInst("ld1")->setPlacementStatus(odb::dbPlacementStatus::FIRM);
    const float d_vt = dialPortSlack("out_vt", -0.05e-9f);
    dialPortSlack("out_drv0", -0.05e-9f);
    dialPortSlack("out_drv1", -0.05e-9f);
    refreshTiming();

    auto* vt_gate = block_->findInst("vt_gate");
    auto* drv_gate = block_->findInst("drv_gate");
    auto* orig_vt = vt_gate->getMaster();
    auto* orig_drv = drv_gate->getMaster();

    // Poison vt_gate so Tier-1 VT exhausts its own vt_max_trials=1 budget,
    // while Tier-2 Drive still gets its full max_trials budget and upsizes drv_gate.
    const auto poison_vt_refresh = [&]() {
        const bool vt_swapped = vt_gate->getMaster() != orig_vt;
        setPortMaxOutputDelay("out_vt", vt_swapped ? d_vt + 0.20e-9f : d_vt);
        refreshTiming();
    };

    ecc::SensitivitySetupOptions options;
    options.run_fwd_fix_slew = false;
    options.run_zero_area_vt = true;
    options.vt_max_trials = 1;
    options.max_trials = 16;
    options.common.vt_suffixes = {"_H", "_L"};
    options.common.actions.load_downsize = false;
    options.common.tolerances.check_hold = false;
    options.common.tolerances.check_drv = false;
    options.final_legalize = false;

    const auto res = ecc::SensitivitySetupRepairer::run(
        block_, sta_.get(), poison_vt_refresh, options, runtime_);
    ASSERT_TRUE(res.ok) << res.message;
    EXPECT_GT(res.accepted_batches, 0u);
    EXPECT_GT(res.after.setup_tns, res.before.setup_tns);
    EXPECT_EQ(vt_gate->getMaster(), orig_vt);
    EXPECT_NE(drv_gate->getMaster(), orig_drv);
    EXPECT_TRUE(odb::dbDatabase::ecoStackEmpty(block_));
    db_network_->checkAxioms();
}

// Verify full-cone Tier-1 VT upgrades all negative-slack HVT cells (even when
// explicit vt_suffixes is set alongside multi-VT Liberty ordering) AND Tier-2A
// upsizes parallel critical FFs (DFF_X1 -> DFF_X2) in the same run.
TEST_F(SensitivitySizerTest, SensitivitySetupFullConeVtAndParallelFfUpsize) {
    for (const auto* suffix : {"H", "L"}) {
        readLiberty(std::string(ECC_SIZER_TEST_DATA_DIR) + "/repair_vt_" +
                    suffix + ".lib");
    }
    ASSERT_TRUE(updateLib(lib_, std::string(ECC_SIZER_TEST_DATA_DIR) +
                                    "/repair_vt.lef"));
    const std::string verilog = R"(
module top(
    input clk,
    input in0, input in1, input in2, input in3,
    output out_vt0, output out_vt1, output out_vt2,
    output out_ff0, output out_ff1, output out_ff2, output out_ff3,
    output out_ff4, output out_ff5, output out_ff6, output out_ff7
);
  wire q_net;
  VTBUF_H v0 (.A(in0), .Z(out_vt0));
  VTBUF_H v1 (.A(in1), .Z(out_vt1));
  VTBUF_H v2 (.A(in2), .Z(out_vt2));
  DFF_X1 ff (.D(in3), .CK(clk), .Q(q_net));
  BUF_X8 ld0 (.A(q_net), .Z(out_ff0));
  BUF_X8 ld1 (.A(q_net), .Z(out_ff1));
  BUF_X8 ld2 (.A(q_net), .Z(out_ff2));
  BUF_X8 ld3 (.A(q_net), .Z(out_ff3));
  BUF_X8 ld4 (.A(q_net), .Z(out_ff4));
  BUF_X8 ld5 (.A(q_net), .Z(out_ff5));
  BUF_X8 ld6 (.A(q_net), .Z(out_ff6));
  BUF_X8 ld7 (.A(q_net), .Z(out_ff7));
endmodule
)";
    readInlineVerilog("full_cone_vt_ff", verilog);

    for (unsigned i = 0; i < 8; ++i) {
        block_->findInst(("ld" + std::to_string(i)).c_str())
            ->setPlacementStatus(odb::dbPlacementStatus::FIRM);
        dialPortSlack(("out_ff" + std::to_string(i)).c_str(), -0.06e-9f);
    }
    dialPortSlack("out_vt0", -0.05e-9f);
    dialPortSlack("out_vt1", -0.04e-9f);
    dialPortSlack("out_vt2", -0.03e-9f);
    refreshTiming();

    ecc::SensitivitySetupOptions options;
    options.run_fwd_fix_slew = false;
    options.run_zero_area_vt = true;
    options.common.vt_suffixes = {"_H", "_L"};
    options.common.allow_sequential_resize = true;
    options.common.actions.load_downsize = false;
    options.common.tolerances.check_hold = false;
    options.common.tolerances.check_drv = false;
    options.final_legalize = false;

    const auto res = ecc::SensitivitySetupRepairer::run(
        block_, sta_.get(), [&]() { refreshTiming(); }, options, runtime_);
    ASSERT_TRUE(res.ok) << res.message;
    EXPECT_GT(res.accepted_batches, 0u);
    EXPECT_GT(res.after.setup_wns, res.before.setup_wns);
    EXPECT_GT(res.after.setup_tns, res.before.setup_tns);
    // All 3 HVT cells upgraded in Tier-1 VT, AND DFF_X1 upsized to DFF_X2 in Tier-2A.
    EXPECT_EQ(block_->findInst("v0")->getMaster()->getName(), "VTBUF_L");
    EXPECT_EQ(block_->findInst("v1")->getMaster()->getName(), "VTBUF_L");
    EXPECT_EQ(block_->findInst("v2")->getMaster()->getName(), "VTBUF_L");
    EXPECT_EQ(block_->findInst("ff")->getMaster()->getName(), "DFF_X2");
    EXPECT_TRUE(odb::dbDatabase::ecoStackEmpty(block_));
    db_network_->checkAxioms();
}

// Verify ConeOptRepairer seamlessly falls back to buffering when an hourglass
// throat driver is locked against resizing, and runs post-legalize recovery.
TEST_F(SensitivitySizerTest,
       ConeOptFallsBackToBufferingWhenDriverLocked) {
    const std::string verilog = R"(
module top(
    input clk,
    input in,
    output out0,
    output out1,
    output out2,
    output out3,
    output out4,
    output out5
);
  wire n_throat;
  BUF_X1 throat (.A(in), .Z(n_throat));
  BUF_X8 crit0 (.A(n_throat), .Z(out0));
  BUF_X8 crit1 (.A(n_throat), .Z(out1));
  BUF_X8 side2 (.A(n_throat), .Z(out2));
  BUF_X8 side3 (.A(n_throat), .Z(out3));
  BUF_X8 side4 (.A(n_throat), .Z(out4));
  BUF_X8 side5 (.A(n_throat), .Z(out5));
endmodule
)";
    readInlineVerilog("cone_opt_throat_buffer", verilog);

    auto* throat = block_->findInst("throat");
    ASSERT_NE(throat, nullptr);
    // Lock throat + loads against resizing so pure sizing cannot fix n_throat;
    // ConeOptRepairer must fall back to side-load isolation / buffer insertion!
    throat->setPlacementStatus(odb::dbPlacementStatus::FIRM);
    for (const char* name : {"crit0", "crit1", "side2", "side3", "side4", "side5"}) {
        block_->findInst(name)->setPlacementStatus(odb::dbPlacementStatus::FIRM);
    }
    dialPortSlack("out0", -0.08e-9f);
    dialPortSlack("out1", -0.08e-9f);
    dialPortSlack("out2", +0.20e-9f);
    dialPortSlack("out3", +0.20e-9f);
    dialPortSlack("out4", +0.20e-9f);
    dialPortSlack("out5", +0.20e-9f);
    refreshTiming();

    ecc::ConeOptRuntime cone_rt;
    cone_rt.constraints = runtime_.constraints;
    cone_rt.prepare = [&]() { ecc::legalizeRepairPlacement(block_, &dp_); };
    cone_rt.place_new_instance = [](odb::dbInst* inst) {
        if (inst) {
            inst->setPlacementStatus(odb::dbPlacementStatus::PLACED);
        }
    };

    ecc::ConeOptOptions options;
    options.common.tolerances.check_hold = false;
    options.common.tolerances.check_drv = false;
    options.final_legalize = true;

    const auto res = ecc::ConeOptRepairer::run(
        block_, sta_.get(), [&]() { refreshTiming(); }, &resizer_, options,
        cone_rt);
    ASSERT_TRUE(res.ok) << res.message;
    EXPECT_GT(res.inserted_buffers, 0u);
    EXPECT_GT(res.after.setup_wns, res.before.setup_wns);
    EXPECT_GT(res.after.setup_tns, res.before.setup_tns);
    EXPECT_TRUE(odb::dbDatabase::ecoStackEmpty(block_));
    EXPECT_NO_THROW(dp_.checkPlacement(false));
    db_network_->checkAxioms();
}

// Verify TnsBandPass stalled-window endpoint skipping jumps past a locked WNS
// cone and harvests remaining secondary TNS cones via VT + Resize + Downsize.
TEST_F(SensitivitySizerTest, ConeOptTnsEndpointSkipHarvestsSecondaryConesPastLockedWns) {
    for (const auto* suffix : {"H", "L"}) {
        readLiberty(std::string(ECC_SIZER_TEST_DATA_DIR) + "/repair_vt_" +
                    suffix + ".lib");
    }
    ASSERT_TRUE(updateLib(lib_, std::string(ECC_SIZER_TEST_DATA_DIR) +
                                    "/repair_vt.lef"));
    const std::string verilog = R"(
module top(
    input clk,
    input a,
    input b,
    output out_locked,
    output out_fix0,
    output out_fix1
);
  wire n_lock, n_sec;
  BUF_X1 locked_drv (.A(a), .Z(n_lock));
  BUF_X8 locked_ld (.A(n_lock), .Z(out_locked));

  VTBUF_H sec_vt (.A(b), .Z(n_sec));
  BUF_X1 sec_drv0 (.A(n_sec), .Z(out_fix0));
  BUF_X1 sec_drv1 (.A(n_sec), .Z(out_fix1));
endmodule
)";
    readInlineVerilog("cone_opt_endpoint_skip", verilog);

    // Lock the -120ps WNS cone completely (net + instances do_not_touch) so WNS
    // is strictly unfixable, while secondary -40ps cones are fixable!
    block_->findInst("locked_drv")->setDoNotTouch(true);
    block_->findInst("locked_ld")->setDoNotTouch(true);
    block_->findNet("n_lock")->setDoNotTouch(true);

    dialPortSlack("out_locked", -0.12e-9f);
    dialPortSlack("out_fix0", -0.04e-9f);
    dialPortSlack("out_fix1", -0.04e-9f);
    refreshTiming();

    ecc::ConeOptRuntime cone_rt;
    cone_rt.constraints = runtime_.constraints;
    cone_rt.prepare = [&]() { ecc::legalizeRepairPlacement(block_, &dp_); };

    ecc::ConeOptOptions options;
    options.common.vt_suffixes = {"_H", "_L"};
    options.common.tolerances.check_hold = false;
    options.common.tolerances.check_drv = false;
    options.run_zero_disp_prepass = false;
    options.run_wide_band = false; // Isolate TnsBandPass endpoint skipping directly.
    options.run_tns_band = true;
    options.run_wns_focus = false;
    options.run_post_legalize_polish = false;

    const auto res = ecc::ConeOptRepairer::run(
        block_, sta_.get(), [&]() { refreshTiming(); }, &resizer_, options,
        cone_rt);
    ASSERT_TRUE(res.ok) << res.message;
    EXPECT_GT(res.skipped_endpoints_peak, 0u);
    EXPECT_GT(res.tns_band_commits, 0u);
    EXPECT_GT(res.after.setup_tns, res.before.setup_tns);
    EXPECT_TRUE(odb::dbDatabase::ecoStackEmpty(block_));
    db_network_->checkAxioms();
}

// Verify ConeOptRepairer collapses a redundant 4-stage serial daisy-chain buffer
// tree via Unbuffer / SuperNet TreeRebuffer and recovers large WNS jump.
TEST_F(SensitivitySizerTest,
       ConeOptCollapsesRedundantSerialBufferDaisyChain) {
    const std::string verilog = R"(
module top(
    input clk,
    input in_sig,
    output out_crit,
    output out_side0,
    output out_side1
);
  wire n0, n1, n2, n3, n4;
  BUF_X8 src_drv (.A(in_sig), .Z(n0));
  BUF_X4 b1 (.A(n0), .Z(n1));
  BUF_X4 b2 (.A(n1), .Z(n2));
  BUF_X4 b3 (.A(n2), .Z(n3));
  BUF_X4 b4 (.A(n3), .Z(n4));
  BUF_X2 crit_sink (.A(n4), .Z(out_crit));
  BUF_X2 side_sink0 (.A(n4), .Z(out_side0));
  BUF_X2 side_sink1 (.A(n4), .Z(out_side1));
endmodule
)";
    readInlineVerilog("cone_opt_daisy_unbuf", verilog);
    block_->findInst("src_drv")->setPlacementStatus(odb::dbPlacementStatus::FIRM);
    block_->findInst("crit_sink")->setPlacementStatus(odb::dbPlacementStatus::FIRM);
    block_->findInst("side_sink0")->setPlacementStatus(odb::dbPlacementStatus::FIRM);
    block_->findInst("side_sink1")->setPlacementStatus(odb::dbPlacementStatus::FIRM);

    dialPortSlack("out_crit", -0.18e-9f);
    dialPortSlack("out_side0", +0.25e-9f);
    dialPortSlack("out_side1", +0.25e-9f);
    refreshTiming();

    ecc::ConeOptRuntime cone_rt;
    cone_rt.constraints = runtime_.constraints;
    cone_rt.prepare = [&]() { ecc::legalizeRepairPlacement(block_, &dp_); };
    cone_rt.place_new_instance = [](odb::dbInst* inst) {
        if (inst) {
            inst->setPlacementStatus(odb::dbPlacementStatus::PLACED);
        }
    };

    ecc::ConeOptOptions options;
    options.common.tolerances.check_hold = false;
    options.common.tolerances.check_drv = false;
    options.final_legalize = true;

    const auto res = ecc::ConeOptRepairer::run(
        block_, sta_.get(), [&]() { refreshTiming(); }, &resizer_, options,
        cone_rt);
    ASSERT_TRUE(res.ok) << res.message;
    EXPECT_GT(res.unbuffered_nets + res.tree_rebuffers, 0u);
    EXPECT_LT(res.net_buffer_delta, 0);
    EXPECT_GT(res.after.setup_wns, res.before.setup_wns + 0.08e-9f);
    EXPECT_TRUE(odb::dbDatabase::ecoStackEmpty(block_));
    EXPECT_NO_THROW(dp_.checkPlacement(false));
    db_network_->checkAxioms();
}

// Verify 64-bit truth-table symmetry prover (1-pin NAND2 + 2-pin AOI22) and
// local boolean restructuring (double-inverter bypass + associative late push).
TEST_F(SensitivitySizerTest,
       ConeOptTruthTableSymmetryAndLocalLogicRestructuring) {
    const std::string verilog = R"(
module top(
    input clk,
    input late_in,
    input early_a,
    input early_b,
    output out_y
);
  wire n_late, n_mid, n_inv1, n_inv2;
  BUF_X4 d_late (.A(late_in), .Z(n_late));
  AND2_X2 g1 (.A1(n_late), .A2(early_a), .ZN(n_mid));
  AND2_X2 g2 (.A1(n_mid), .A2(early_b), .ZN(n_inv1));
  INV_X2 i1 (.A(n_inv1), .ZN(n_inv2));
  INV_X2 i2 (.A(n_inv2), .ZN(out_y));
endmodule
)";
    readInlineVerilog("cone_opt_logic_restruct", verilog);

    // Check PinSymmetryCache on Nangate45 NAND2_X1 (1-pin) & AOI22_X1 (2-pin group):
    ecc::setup_ops::PinSymmetryCache sym_cache;
    auto* nand_m = lib_->findMaster("NAND2_X1");
    auto* aoi22_m = lib_->findMaster("AOI22_X1");
    ASSERT_NE(nand_m, nullptr);
    ASSERT_NE(aoi22_m, nullptr);
    const auto& nand_syms =
        sym_cache.symmetries(db_network_->libertyCell(db_network_->dbToSta(nand_m)));
    const auto& aoi22_syms =
        sym_cache.symmetries(db_network_->libertyCell(db_network_->dbToSta(aoi22_m)));
    EXPECT_FALSE(nand_syms.empty());
    bool has_group2_sym = false;
    for (const auto& sp : aoi22_syms) {
        if (sp.count == 2) {
            has_group2_sym = true;
        }
    }
    EXPECT_TRUE(has_group2_sym);

    // Delay late_in relative to early_a/early_b and lock sizes so restructuring fires!
    auto* sdc = sta_->cmdMode()->sdc();
    auto* clk = sdc->findClock("clk");
    ASSERT_NE(clk, nullptr);
    sta_->setInputDelay(db_network_->dbToSta(block_->findBTerm("late_in")),
                        sta::RiseFallBoth::riseFall(), clk,
                        sta::RiseFall::rise(), nullptr, false, false,
                        sta::MinMaxAll::all(), true, 0.35e-9f, sdc);
    block_->findInst("d_late")->setPlacementStatus(odb::dbPlacementStatus::FIRM);
    dialPortSlack("out_y", -0.10e-9f);
    refreshTiming();

    ecc::ConeOptRuntime cone_rt;
    cone_rt.constraints = runtime_.constraints;
    cone_rt.prepare = [&]() { ecc::legalizeRepairPlacement(block_, &dp_); };
    cone_rt.place_new_instance = [](odb::dbInst* inst) {
        if (inst) {
            inst->setPlacementStatus(odb::dbPlacementStatus::PLACED);
        }
    };

    ecc::ConeOptOptions options;
    options.common.tolerances.check_hold = false;
    options.common.tolerances.check_drv = false;
    options.final_legalize = true;

    const auto res = ecc::ConeOptRepairer::run(
        block_, sta_.get(), [&]() { refreshTiming(); }, &resizer_, options,
        cone_rt);
    ASSERT_TRUE(res.ok) << res.message;
    EXPECT_GT(res.logic_restructures, 0u);
    EXPECT_GT(res.after.setup_wns, res.before.setup_wns + 0.04e-9f);
    EXPECT_TRUE(odb::dbDatabase::ecoStackEmpty(block_));
    db_network_->checkAxioms();
}

// Verify EcoTransaction rollback leaves netlist & STA slacks 100% identical
// across PinSwap, Unbuffer, and CloneGate mutations.
TEST_F(SensitivitySizerTest, ConeOptTopologicalOperatorsEcoRollbackCleanliness) {
    const std::string verilog = R"(
module top(
    input clk,
    input a,
    input b,
    output y0,
    output y1
);
  wire n_nand, n_buf;
  NAND2_X2 u_nand (.A1(a), .A2(b), .ZN(n_nand));
  BUF_X2 u_buf (.A(n_nand), .Z(n_buf));
  BUF_X4 l0 (.A(n_buf), .Z(y0));
  BUF_X4 l1 (.A(n_buf), .Z(y1));
endmodule
)";
    readInlineVerilog("cone_opt_eco_rollback", verilog);
    dialPortSlack("y0", -0.05e-9f);
    dialPortSlack("y1", -0.05e-9f);
    refreshTiming();

    const size_t orig_insts = block_->getInsts().size();
    const size_t orig_nets = block_->getNets().size();
    const float orig_wns = float(sta_->worstSlack(sta::MinMax::max()));

    // 1. Rollback PinSwap + CloneGate:
    {
        ecc::EcoTransaction tx(block_);
        auto* u_nand = block_->findInst("u_nand");
        ecc::setup_ops::PinSwapPlan psp;
        psp.inst = u_nand;
        psp.count = 1;
        psp.pin_pairs[0] = {u_nand->findITerm("A1"), u_nand->findITerm("A2")};
        ASSERT_TRUE(ecc::setup_ops::applyPinSwap(sta_.get(), psp));

        auto* u_buf = block_->findInst("u_buf");
        ecc::setup_ops::UnbufferPlan ubp;
        ubp.buffer_inst = u_buf;
        ubp.survivor_net = block_->findNet("n_nand");
        ubp.removed_net = block_->findNet("n_buf");
        ASSERT_TRUE(ecc::setup_ops::applyUnbuffer(sta_.get(), ubp));

        ecc::setup_ops::CloneGatePlan cgp;
        cgp.orig_inst = u_nand;
        cgp.orig_net = block_->findNet("n_nand");
        cgp.orig_master = u_nand->getMaster();
        cgp.clone_master = u_nand->getMaster();
        cgp.clone_loc = {2000, 2000};
        cgp.moved_loads = {block_->findInst("l1")->findITerm("A")};
        ASSERT_NE(ecc::setup_ops::applyCloneGate(sta_.get(), cgp, "u_clone",
                                               "n_clone"),
                  nullptr);
        refreshTiming();
        tx.rollback();
    }
    refreshTiming();
    EXPECT_EQ(block_->getInsts().size(), orig_insts);
    EXPECT_EQ(block_->getNets().size(), orig_nets);
    EXPECT_NEAR(float(sta_->worstSlack(sta::MinMax::max())), orig_wns, 1e-13f);
    EXPECT_TRUE(odb::dbDatabase::ecoStackEmpty(block_));
    db_network_->checkAxioms();
}

// Verify IncrementalAbacus handles fixed obstacles splitting rows into subrows,
// resizeCell (zero-disp fast path & cluster collapse), insertCell, moveCell,
// removeCell, and nested rollback paired with EcoTransaction (including OpenDB
// dbInst::destroy + undoEco pointer rebinding!), passing Opendp checkPlacement.
TEST_F(SensitivitySizerTest, IncrementalAbacusLifecycleAndNestedEcoRollback) {
    const std::string verilog = R"(
module top(
    input clk,
    input a,
    output y0,
    output y1,
    output y2,
    output y3
);
  wire n0, n1, n2;
  BUF_X1 u0 (.A(a), .Z(n0));
  BUF_X1 u1 (.A(n0), .Z(n1));
  BUF_X1 u2 (.A(n1), .Z(n2));
  BUF_X1 u3 (.A(n2), .Z(y0));
  BUF_X1 u_fix (.A(a), .Z(y1));
  BUF_X1 u4 (.A(n0), .Z(y2));
  BUF_X1 u5 (.A(n1), .Z(y3));
endmodule
)";
    readInlineVerilog("inc_abacus", verilog);

    auto* site = lib_->findMaster("BUF_X1")->getSite();
    const int sw = static_cast<int>(site->getWidth());
    const int sh = static_cast<int>(site->getHeight());

    auto* u0 = block_->findInst("u0");
    auto* u1 = block_->findInst("u1");
    auto* u2 = block_->findInst("u2");
    auto* u3 = block_->findInst("u3");
    auto* u_fix = block_->findInst("u_fix");
    auto* u4 = block_->findInst("u4");
    auto* u5 = block_->findInst("u5");
    ASSERT_NE(u0, nullptr);
    ASSERT_NE(u_fix, nullptr);

    // Pack u0, u1, u2 tightly at row 0 sites [0..), put a FIXED obstacle u_fix
    // right next to them splitting row 0 into two subrows, and u3/u4/u5 nearby.
    const int w1 = static_cast<int>(u0->getMaster()->getWidth());
    u0->setOrient(odb::dbOrientType::R0);
    u0->setLocation(0, 0);
    u0->setPlacementStatus(odb::dbPlacementStatus::PLACED);
    u1->setOrient(odb::dbOrientType::R0);
    u1->setLocation(w1, 0);
    u1->setPlacementStatus(odb::dbPlacementStatus::PLACED);
    u2->setOrient(odb::dbOrientType::R0);
    u2->setLocation(2 * w1, 0);
    u2->setPlacementStatus(odb::dbPlacementStatus::PLACED);
    u_fix->setOrient(odb::dbOrientType::R0);
    u_fix->setLocation(4 * w1, 0);
    u_fix->setPlacementStatus(odb::dbPlacementStatus::FIRM);
    u3->setOrient(odb::dbOrientType::R0);
    u3->setLocation(10 * w1, 0);
    u3->setPlacementStatus(odb::dbPlacementStatus::PLACED);
    u4->setOrient(odb::dbOrientType::MX);
    u4->setLocation(0, sh);
    u4->setPlacementStatus(odb::dbPlacementStatus::PLACED);
    u5->setOrient(odb::dbOrientType::MX);
    u5->setLocation(w1, sh);
    u5->setPlacementStatus(odb::dbPlacementStatus::PLACED);
    EXPECT_NO_THROW(dp_.checkPlacement(false));

    ecc::IncrementalAbacus ab;
    ASSERT_TRUE(ab.init(block_));
    EXPECT_TRUE(ab.active());
    EXPECT_TRUE(ab.verifyLegal());
    // Row 0 split by u_fix -> at least 21 subrows total across 20 rows.
    EXPECT_GE(ab.numSubrows(), 21);

    auto* buf_x8 = lib_->findMaster("BUF_X8");
    auto* buf_x2 = lib_->findMaster("BUF_X2");
    ASSERT_NE(buf_x8, nullptr);
    ASSERT_NE(buf_x2, nullptr);

    // 1. Committed resize causing cluster collapse + row hop (u0, u1, u2 packed
    //    between x=0 and fixed u_fix at 4*w1; upsizing u1 to BUF_X8 exceeds
    //    subrow 0 capacity and must cleanly hop to row 1!).
    {
        ecc::EcoTransaction tx(block_);
        ab.beginTx();
        ASSERT_TRUE(u1->swapMaster(buf_x8));
        ASSERT_TRUE(ab.resizeCell(u1, static_cast<int>(buf_x8->getWidth())));
        // Also test zero-disp upsize on u3 (plenty of right whitespace):
        int u3x0 = 0, u3y0 = 0;
        u3->getLocation(u3x0, u3y0);
        ASSERT_TRUE(u3->swapMaster(buf_x2));
        ASSERT_TRUE(ab.resizeCell(u3, static_cast<int>(buf_x2->getWidth())));
        std::vector<odb::dbInst*> moved;
        ab.applyPendingToDb(&moved);
        EXPECT_GT(moved.size(), 0u);
        int u3x1 = 0, u3y1 = 0;
        u3->getLocation(u3x1, u3y1);
        EXPECT_EQ(u3x0, u3x1);
        EXPECT_EQ(u3y0, u3y1);
        EXPECT_TRUE(ab.verifyLegal());
        EXPECT_NO_THROW(dp_.checkPlacement(false));
        ab.commitTx();
        tx.commit();
    }

    // 2. Nested transaction with insertCell + removeCell (dbInst::destroy) +
    //    moveCell, followed by rollback (tests OpenDB undoEco pointer rebind!).
    int u0x_before = 0, u0y_before = 0;
    int u2x_before = 0, u2y_before = 0;
    u0->getLocation(u0x_before, u0y_before);
    u2->getLocation(u2x_before, u2y_before);
    const size_t n_before = block_->getInsts().size();
    {
        ecc::EcoTransaction tx(block_);
        ab.beginTx();

        // Destroy u2 (unbuffer-like deletion) and create 2 new buffers:
        ASSERT_TRUE(ab.removeCell(u2));
        odb::dbInst::destroy(u2);

        auto* nb1 = odb::dbInst::create(block_, buf_x2, "ab_nb1");
        auto* nb2 = odb::dbInst::create(block_, buf_x2, "ab_nb2");
        ASSERT_NE(nb1, nullptr);
        ASSERT_NE(nb2, nullptr);
        ASSERT_TRUE(ab.insertCell(nb1, 0, 0));
        ASSERT_TRUE(ab.insertCell(nb2, sw, 0));
        ASSERT_TRUE(ab.moveCell(u0, 2 * sw, sh));
        ab.applyPendingToDb();
        EXPECT_TRUE(ab.verifyLegal());
        EXPECT_NO_THROW(dp_.checkPlacement(false));

        // Roll back OpenDB ECO first, then IncrementalAbacus:
        tx.rollback();
        ab.rollbackTx();
    }
    EXPECT_EQ(block_->getInsts().size(), n_before);
    EXPECT_TRUE(ab.verifyLegal());
    EXPECT_NO_THROW(dp_.checkPlacement(false));

    auto* u2_restored = block_->findInst("u2");
    ASSERT_NE(u2_restored, nullptr);
    int u0x_after = 0, u0y_after = 0;
    int u2x_after = 0, u2y_after = 0;
    u0->getLocation(u0x_after, u0y_after);
    u2_restored->getLocation(u2x_after, u2y_after);
    EXPECT_EQ(u0x_after, u0x_before);
    EXPECT_EQ(u0y_after, u0y_before);
    EXPECT_EQ(u2x_after, u2x_before);
    EXPECT_EQ(u2y_after, u2y_before);

    // 3. Subsequent resize on the restored `u2_restored` pointer MUST work
    //    seamlessly via IncrementalAbacus::flushPendingRebinds()!
    {
        ecc::EcoTransaction tx(block_);
        ab.beginTx();
        ASSERT_TRUE(u2_restored->swapMaster(buf_x2));
        ASSERT_TRUE(
            ab.resizeCell(u2_restored, static_cast<int>(buf_x2->getWidth())));
        ab.applyPendingToDb();
        EXPECT_TRUE(ab.verifyLegal());
        EXPECT_NO_THROW(dp_.checkPlacement(false));
        ab.commitTx();
        tx.commit();
    }
    EXPECT_TRUE(odb::dbDatabase::ecoStackEmpty(block_));
}

// Verify AreaRecoveryRepairer shrinks positive-slack oversized gates, trims
// timing-wasteful overdriven gates, deletes redundant positive-slack buffers,
// releases subrow utilization in IncrementalAbacus, and never regresses WNS/DRV.
TEST_F(SensitivitySizerTest,
       AreaRecoveryDownsizesOverdriveAndDeletesRedundantBuffer) {
    const std::string verilog = R"(
module top(
    input clk,
    input a,
    input b,
    output y_crit,
    output y_slack,
    output y_od
);
  wire c0, c1, s0, s1, o0, o1;
  // Critical negative-slack path (must NOT regress):
  BUF_X2 u_c0 (.A(a), .Z(c0));
  BUF_X2 u_c1 (.A(c0), .Z(c1));
  BUF_X4 u_c2 (.A(c1), .Z(y_crit));

  // Slack-rich path with oversized NAND2_X4 + redundant BUF_X4:
  NAND2_X4 u_s0 (.A1(a), .A2(b), .ZN(s0));
  BUF_X4 u_s_buf (.A(s0), .Z(s1));
  INV_X1 u_s_end (.A(s1), .ZN(y_slack));

  // Negative-slack path with massively overdriven BUF_X32 driving tiny INV_X1
  // after a weak BUF_X1 (shrinking BUF_X32 speeds up u_o0 AND saves area!):
  BUF_X1 u_o0 (.A(b), .Z(o0));
  BUF_X32 u_o_big (.A(o0), .Z(o1));
  INV_X1 u_o_end (.A(o1), .ZN(y_od));
endmodule
)";
    readInlineVerilog("area_recovery", verilog);
    dialPortSlack("y_crit", -0.05e-9f);
    dialPortSlack("y_od", -0.04e-9f);
    dialPortSlack("y_slack", 0.50e-9f);
    refreshTiming();

    ecc::IncrementalAbacus ab;
    ASSERT_TRUE(ab.init(block_));
    const double util_before = ab.averageSubrowUtilization();
    const size_t insts_before = block_->getInsts().size();
    const float wns_before = float(sta_->worstSlack(sta::MinMax::max()));

    ecc::AreaRecoveryOptions opts;
    opts.slack_floor = 45e-12f;
    opts.drv_cushion = 0.80f;
    ecc::AreaRecoveryRuntime rt;
    rt.base = runtime_;
    rt.abacus = &ab;
    rt.refresh = [&](bool) { refreshTiming(); };

    const auto res =
        ecc::AreaRecoveryRepairer::run(block_, sta_.get(), opts, rt);
    ASSERT_TRUE(res.ok) << res.message;
    EXPECT_LT(res.area_after, res.area_before);
    EXPECT_LT(ab.averageSubrowUtilization(), util_before);
    EXPECT_GT(res.area_resized, 0u);
    EXPECT_GT(res.overdrive_resized, 0u);
    EXPECT_GT(res.deleted_buffers, 0u);
    EXPECT_LT(block_->getInsts().size(), insts_before);
    EXPECT_GE(float(sta_->worstSlack(sta::MinMax::max())), wns_before - 1e-12f);
    EXPECT_TRUE(ab.verifyLegal());
    EXPECT_NO_THROW(dp_.checkPlacement(false));
    EXPECT_TRUE(odb::dbDatabase::ecoStackEmpty(block_));
    db_network_->checkAxioms();

    int tx = 0, ty = 0;
    auto* any_inst = *block_->getInsts().begin();
    any_inst->getLocation(tx, ty);
    const double d = ab.localDensityAt(tx, ty, 2000, 2);
    EXPECT_GE(d, 0.0);
    EXPECT_LE(d, 1.0);
    int out_x = 0, out_y = 0;
    EXPECT_TRUE(ab.findLowDensityTarget(tx, ty, 600, 4000, 0.85, out_x, out_y));
}

// Verify C-dominated CloneGate (fo=4 saturated AOI22_X4 with 4 inputs) and
// primary-output BTerm SplitLoad (where VgRebuffer skips BTerm nets) both
// improve setup WNS cleanly while preserving placement legality & Eco axioms.
TEST_F(SensitivitySizerTest, ConeOptCloneGateAndBTermSplitLoad) {
    const std::string verilog = R"(
module top(
    input clk,
    input a1, input a2, input b1, input b2, input d_in,
    output port_tap,
    output y0, output y1, output y2, output y3,
    output z0, output z1, output z2
);
  wire n_aoi, n_bterm;
  AOI22_X4 u_aoi (.A1(a1), .A2(a2), .B1(b1), .B2(b2), .ZN(n_aoi));
  BUF_X16 l0 (.A(n_aoi), .Z(y0));
  BUF_X16 l1 (.A(n_aoi), .Z(y1));
  BUF_X16 l2 (.A(n_aoi), .Z(y2));
  BUF_X16 l3 (.A(n_aoi), .Z(y3));

  // Primary-output BTerm net driven by a locked DFF_X1 alongside 3 internal loads:
  DFF_X1 u_ff (.D(d_in), .CK(clk), .Q(port_tap));
  BUF_X16 m0 (.A(port_tap), .Z(z0));
  BUF_X16 m1 (.A(port_tap), .Z(z1));
  BUF_X16 m2 (.A(port_tap), .Z(z2));
endmodule
)";
    readInlineVerilog("cone_opt_clone_bterm_split", verilog);
    // Spread loads spatially inside core, legalize onto rows, then lock FIRM:
    block_->findInst("l2")->setLocation(22000, 22000);
    block_->findInst("l3")->setLocation(26000, 22000);
    block_->findInst("m1")->setLocation(22000, 14000);
    block_->findInst("m2")->setLocation(26000, 14000);
    ecc::legalizeRepairPlacement(block_, &dp_);
    for (const char* fixed_ld : {"l0", "l1", "l2", "l3", "u_ff", "m0", "m1", "m2"}) {
        block_->findInst(fixed_ld)->setPlacementStatus(
            odb::dbPlacementStatus::FIRM);
    }

    dialPortSlack("y0", -0.08e-9f);
    dialPortSlack("y1", -0.08e-9f);
    dialPortSlack("y2", -0.02e-9f);
    dialPortSlack("y3", -0.02e-9f);
    dialPortSlack("port_tap", 0.30e-9f);
    dialPortSlack("z0", -0.08e-9f);
    dialPortSlack("z1", 0.25e-9f);
    dialPortSlack("z2", 0.25e-9f);
    refreshTiming();

    ecc::ConeOptRuntime cone_rt;
    cone_rt.constraints = runtime_.constraints;
    cone_rt.prepare = [&]() { ecc::legalizeRepairPlacement(block_, &dp_); };
    cone_rt.place_new_instance = [](odb::dbInst* inst) {
        if (inst) {
            inst->setPlacementStatus(odb::dbPlacementStatus::PLACED);
        }
    };

    ecc::ConeOptOptions options;
    options.common.tolerances.check_hold = false;
    options.common.tolerances.check_drv = false;
    options.final_legalize = true;

    const auto res = ecc::ConeOptRepairer::run(
        block_, sta_.get(), [&]() { refreshTiming(); }, &resizer_, options,
        cone_rt);
    ASSERT_TRUE(res.ok) << res.message;
    EXPECT_GT(res.after.setup_wns, res.before.setup_wns + 0.02e-9f);
    EXPECT_GT(res.after.setup_tns, res.before.setup_tns);
    EXPECT_GT(res.cloned_gates + res.inserted_buffers, 0u);
    EXPECT_NO_THROW(dp_.checkPlacement(false));
    EXPECT_TRUE(odb::dbDatabase::ecoStackEmpty(block_));
    db_network_->checkAxioms();
}

// Verify Operator 2:
//   (1) Unbuffer + Driver Co-Upsize on a short-step redundant buffer next to a
//       critical sibling (where unbuffering without co-upsizing would hurt the
//       sibling, and 1/d_ub previously inflated wire RC).
//   (2) Multi-tap 4-stage serial daisy-chain StarFlatten + root DFF co-upsize.
TEST_F(SensitivitySizerTest, ConeOptUnbufferCoUpsizeAndStarFlatten) {
    const std::string verilog = R"(
module top(
    input clk,
    input a1, input a2, input d_in,
    output y_sib, output y_out0, output y_out1,
    output z1, output z2, output z3, output z4
);
  wire n_in, n_red;
  NAND2_X1 u_nand (.A1(a1), .A2(a2), .ZN(n_in));
  BUF_X2 u_sib (.A(n_in), .Z(y_sib));
  BUF_X1 u_red_buf (.A(n_in), .Z(n_red));
  BUF_X2 u_l0 (.A(n_red), .Z(y_out0));
  BUF_X2 u_l1 (.A(n_red), .Z(y_out1));

  wire c0, c1, c2, c3, c4;
  DFF_X1 u_ff (.D(d_in), .CK(clk), .Q(c0));
  BUF_X4 b1 (.A(c0), .Z(c1));
  BUF_X8 s1 (.A(c1), .Z(z1));
  BUF_X4 b2 (.A(c1), .Z(c2));
  BUF_X8 s2 (.A(c2), .Z(z2));
  BUF_X4 b3 (.A(c2), .Z(c3));
  BUF_X8 s3 (.A(c3), .Z(z3));
  BUF_X4 b4 (.A(c3), .Z(c4));
  BUF_X8 s4 (.A(c4), .Z(z4));
endmodule
)";
    readInlineVerilog("cone_opt_unbuf_starflatten", verilog);
    block_->findInst("u_nand")->setLocation(10000, 10000);
    block_->findInst("u_red_buf")->setLocation(11600, 10000);
    block_->findInst("u_sib")->setLocation(13000, 10000);
    block_->findInst("u_l0")->setLocation(15000, 10000);
    block_->findInst("u_l1")->setLocation(15000, 12800);

    block_->findInst("u_ff")->setLocation(10000, 20000);
    block_->findInst("b1")->setLocation(14000, 20000);
    block_->findInst("s1")->setLocation(15000, 22800);
    block_->findInst("b2")->setLocation(18000, 20000);
    block_->findInst("s2")->setLocation(19000, 22800);
    block_->findInst("b3")->setLocation(22000, 20000);
    block_->findInst("s3")->setLocation(23000, 22800);
    block_->findInst("b4")->setLocation(26000, 20000);
    block_->findInst("s4")->setLocation(27000, 22800);
    ecc::legalizeRepairPlacement(block_, &dp_);
    for (const char* fixed_ld :
         {"u_sib", "u_l0", "u_l1", "s1", "s2", "s3", "s4"}) {
        block_->findInst(fixed_ld)->setPlacementStatus(
            odb::dbPlacementStatus::FIRM);
    }

    dialPortSlack("y_sib", -0.075e-9f);
    dialPortSlack("y_out0", -0.090e-9f);
    dialPortSlack("y_out1", -0.090e-9f);
    dialPortSlack("z1", 0.05e-9f);
    dialPortSlack("z2", -0.03e-9f);
    dialPortSlack("z3", -0.09e-9f);
    dialPortSlack("z4", -0.15e-9f);
    refreshTiming();

    ecc::ConeOptRuntime cone_rt;
    cone_rt.constraints = runtime_.constraints;
    cone_rt.prepare = [&]() { ecc::legalizeRepairPlacement(block_, &dp_); };
    cone_rt.place_new_instance = [](odb::dbInst* inst) {
        if (inst) {
            inst->setPlacementStatus(odb::dbPlacementStatus::PLACED);
        }
    };

    ecc::ConeOptOptions options;
    options.common.tolerances.check_hold = false;
    options.common.tolerances.check_drv = false;
    options.final_legalize = true;

    const auto res = ecc::ConeOptRepairer::run(
        block_, sta_.get(), [&]() { refreshTiming(); }, &resizer_, options,
        cone_rt);
    ASSERT_TRUE(res.ok) << res.message;
    EXPECT_GT(res.after.setup_wns, res.before.setup_wns + 0.04e-9f);
    EXPECT_GT(res.after.setup_tns, res.before.setup_tns);
    EXPECT_GT(res.tree_rebuffers, 0u);
    EXPECT_GT(res.unbuffered_nets + res.area_recovery_deleted_bufs, 0u);
    EXPECT_EQ(block_->findInst("u_red_buf"), nullptr);
    EXPECT_NE(std::string(block_->findInst("u_nand")->getMaster()->getName()),
              "NAND2_X1");
    EXPECT_NO_THROW(dp_.checkPlacement(false));
    EXPECT_TRUE(odb::dbDatabase::ecoStackEmpty(block_));
    db_network_->checkAxioms();
}

// Verify LocalConeEvaluator:
//   (1) Speculative buffer insertion + sizing inside TrialScope updates local
//       Steiner RC & live STA, then rolls back losslessly with zero dirty nets
//       marked and exact pre-trial WNS/TNS restored.
//   (2) tuneNeighborhood jointly upsizes a critical driver and downsizes a
//       slack-rich heavy sibling inside TrialScope, then commits cleanly.
TEST_F(SensitivitySizerTest, LocalConeEvaluatorRollbackAndNeighborhoodTuning) {
    const std::string verilog = R"(
module top(
    input clk,
    input a1, input a2,
    output y_crit,
    output y_easy0,
    output y_easy1
);
  wire n_drv;
  NAND2_X1 u_drv (.A1(a1), .A2(a2), .ZN(n_drv));
  BUF_X2 u_crit (.A(n_drv), .Z(y_crit));
  BUF_X16 u_easy0 (.A(n_drv), .Z(y_easy0));
  BUF_X16 u_easy1 (.A(n_drv), .Z(y_easy1));
endmodule
)";
    readInlineVerilog("local_cone_eval", verilog);
    block_->findInst("u_drv")->setLocation(10000, 10000);
    block_->findInst("u_crit")->setLocation(16000, 10000);
    block_->findInst("u_easy0")->setLocation(16000, 12800);
    block_->findInst("u_easy1")->setLocation(16000, 15600);
    ecc::legalizeRepairPlacement(block_, &dp_);
    block_->findInst("u_crit")->setPlacementStatus(
        odb::dbPlacementStatus::FIRM);

    dialPortSlack("y_crit", -0.09e-9f);
    dialPortSlack("y_easy0", 0.40e-9f);
    dialPortSlack("y_easy1", 0.40e-9f);
    refreshTiming();

    ecc::RepairCommonOptions common;
    common.allow_sequential_resize = true;
    ecc::detail::DesignAnalysis analysis(block_, sta_.get(), common,
                                         runtime_.constraints);
    ecc::detail::CellCandidates cells(analysis, sta_.get(), common);
    ecc::IncrementalAbacus abacus;
    ASSERT_TRUE(abacus.init(block_));

    bool paused_state = false;
    unsigned pause_calls = 0;
    unsigned unpause_calls = 0;
    unsigned dirty_commit_calls = 0;
    std::vector<odb::dbNet*> last_dirty_nets;

    ecc::LocalConeEvaluator evaluator(
        block_, sta_.get(), &analysis, &cells, &abacus, &ep_, &common,
        [&]() { refreshTiming(); },
        [&](bool p) {
            paused_state = p;
            if (p) {
                ++pause_calls;
            } else {
                ++unpause_calls;
            }
        },
        [&](const std::vector<odb::dbNet*>& nets, bool /*created*/) {
            ++dirty_commit_calls;
            last_dirty_nets = nets;
        });

    ASSERT_TRUE(evaluator.canUseLocalSteinerRc());
    auto* u_drv = block_->findInst("u_drv");
    auto* u_crit = block_->findInst("u_crit");
    auto* u_easy0 = block_->findInst("u_easy0");
    auto* u_easy1 = block_->findInst("u_easy1");
    auto* n_drv = block_->findNet("n_drv");
    auto* crit_iterm = u_crit->findITerm("A");
    ASSERT_NE(u_drv, nullptr);
    ASSERT_NE(n_drv, nullptr);
    ASSERT_NE(crit_iterm, nullptr);

    const float pre_wns = float(sta_->worstSlack(sta::MinMax::max()));
    const float pre_tns = float(sta_->totalNegativeSlack(sta::MinMax::max()));
    auto* orig_drv_master = u_drv->getMaster();

    // 1. Speculative buffer insertion + rollback must restore exact state.
    {
        ecc::LocalConeEvaluator::TrialScope trial(evaluator, {n_drv});
        EXPECT_TRUE(paused_state);
        ecc::BufferInsertionOptions bopt;
        bopt.location = ecc::BufferLocation{13000, 10000};
        bopt.buffer_name_prefix = "spec_buf";
        bopt.net_name_prefix = "spec_net";
        auto ins = ecc::OpenDbBufferInserter::insertBufferBeforeLoads(
            n_drv, {crit_iterm}, lib_->findMaster("BUF_X4"), bopt);
        ASSERT_TRUE(ins.ok());
        trial.trackCreatedInst(ins.buffer);
        trial.trackCreatedNet(ins.output_net);
        ASSERT_TRUE(abacus.insertCell(ins.buffer, 13000, 10000));
        trial.refreshLocal();
        const auto m_trial = trial.measure({crit_iterm}, {});
        EXPECT_TRUE(std::isfinite(m_trial.cone_worst_slack));
        trial.rollback();
    }
    EXPECT_FALSE(paused_state);
    EXPECT_EQ(pause_calls, 1u);
    EXPECT_EQ(unpause_calls, 1u);
    EXPECT_EQ(dirty_commit_calls, 0u);
    EXPECT_EQ(u_drv->getMaster(), orig_drv_master);
    EXPECT_EQ(block_->findNet("spec_net_0"), nullptr);
    EXPECT_NEAR(float(sta_->worstSlack(sta::MinMax::max())), pre_wns, 1e-13f);
    EXPECT_NEAR(float(sta_->totalNegativeSlack(sta::MinMax::max())), pre_tns,
                1e-13f);
    EXPECT_TRUE(abacus.verifyLegal());
    EXPECT_TRUE(odb::dbDatabase::ecoStackEmpty(block_));

    // 1b. tuneNeighborhood followed by rollback must also undo EVERY master
    //     swap and EVERY Abacus cell displacement pixel-identically!
    {
        int drv_x0 = 0, drv_y0 = 0, e0_x0 = 0, e0_y0 = 0;
        u_drv->getLocation(drv_x0, drv_y0);
        u_easy0->getLocation(e0_x0, e0_y0);
        auto* orig_e0_master = u_easy0->getMaster();
        {
            ecc::LocalConeEvaluator::TrialScope trial(evaluator, {n_drv});
            ecc::LocalTuneOptions topts;
            topts.check_hold = false;
            topts.allow_downsize = true;
            topts.max_rounds = 2;
            const auto tstats = trial.tuneNeighborhood(
                {u_drv, u_easy0, u_easy1}, {crit_iterm}, {}, topts);
            EXPECT_GT(tstats.upsizes + tstats.downsizes, 0u);
            trial.rollback();
        }
        int drv_x1 = 0, drv_y1 = 0, e0_x1 = 0, e0_y1 = 0;
        u_drv->getLocation(drv_x1, drv_y1);
        u_easy0->getLocation(e0_x1, e0_y1);
        EXPECT_EQ(u_drv->getMaster(), orig_drv_master);
        EXPECT_EQ(u_easy0->getMaster(), orig_e0_master);
        EXPECT_EQ(drv_x1, drv_x0);
        EXPECT_EQ(drv_y1, drv_y0);
        EXPECT_EQ(e0_x1, e0_x0);
        EXPECT_EQ(e0_y1, e0_y0);
        EXPECT_TRUE(abacus.verifyLegal());
        EXPECT_NO_THROW(dp_.checkPlacement(false));
        EXPECT_NEAR(float(sta_->worstSlack(sta::MinMax::max())), pre_wns, 1e-13f);
    }

    // 2. Neighborhood coordinate tuning + commit must improve critical slack,
    //    upsize u_drv, downsize heavy slack-rich siblings, and mark dirty nets.
    {
        ecc::LocalConeEvaluator::TrialScope trial(evaluator, {n_drv});
        const auto before_m = trial.measure({crit_iterm}, {});
        ecc::LocalTuneOptions topts;
        topts.check_hold = false;
        topts.allow_downsize = true;
        topts.max_rounds = 4;
        const auto tstats = trial.tuneNeighborhood(
            {u_drv, u_easy0, u_easy1}, {crit_iterm}, {}, topts);
        const auto after_m = trial.measure({crit_iterm}, {});
        EXPECT_GT(tstats.upsizes + tstats.downsizes, 0u);
        EXPECT_GT(after_m.cone_worst_slack, before_m.cone_worst_slack + 0.01e-9f);
        EXPECT_GT(after_m.global_wns, before_m.global_wns + 0.01e-9f);
        auto dirty = trial.commit();
        EXPECT_FALSE(dirty.empty());
    }
    EXPECT_FALSE(paused_state);
    EXPECT_EQ(dirty_commit_calls, 1u);
    EXPECT_FALSE(last_dirty_nets.empty());
    EXPECT_NE(u_drv->getMaster(), orig_drv_master);
    EXPECT_LT(u_easy0->getMaster()->getWidth() + u_easy1->getMaster()->getWidth(),
              2u * lib_->findMaster("BUF_X16")->getWidth());
    EXPECT_TRUE(abacus.verifyLegal());
    EXPECT_NO_THROW(dp_.checkPlacement(false));
    EXPECT_TRUE(odb::dbDatabase::ecoStackEmpty(block_));
    db_network_->checkAxioms();
}

// Verify RepeaterTreeOpt:
//   (1) Atomically dissolves a 5-stage mixed BUF/INV serial daisy-chain feeding
//       12 mixed-polarity leaves and collapses it into a balanced shallow
//       polarity-exact tree (INV->INV / BUF->BUF / parallel 1-stage).
//   (2) Atomically dissolves a redundant even-parity INV -> {INV_a, INV_b}
//       chain with root co-upsize.
//   (3) Preserves exact boolean polarity on every leaf, placement legality,
//       and OpenDB/OpenSTA axioms.
TEST_F(SensitivitySizerTest, RepeaterTreeOptFlattensMultiStageBufInvChain) {
    const std::string verilog = R"(
module top(
    input clk,
    input d_chain,
    input a1, input a2,
    output p0, output p1, output p2, output p3, output p4, output p5,
    output p6, output p7, output p8, output p9, output q0, output q1,
    output e0, output e1
);
  // Tree 1: 5-stage mixed BUF/INV serial chain with 10 positive + 2 inverted leaves.
  wire c0, c1, c2, c3, c4, c5;
  DFF_X1 u_ff (.D(d_chain), .CK(clk), .Q(c0));
  BUF_X4 rb1 (.A(c0), .Z(c1));
  BUF_X4 s0 (.A(c1), .Z(p0));
  BUF_X4 s1 (.A(c1), .Z(p1));
  INV_X4 ri2 (.A(c1), .ZN(c2));
  BUF_X4 s_inv0 (.A(c2), .Z(q0));
  BUF_X4 s_inv1 (.A(c2), .Z(q1));
  INV_X4 ri3 (.A(c2), .ZN(c3));
  BUF_X4 s2 (.A(c3), .Z(p2));
  BUF_X4 s3 (.A(c3), .Z(p3));
  BUF_X4 rb4 (.A(c3), .Z(c4));
  BUF_X4 s4 (.A(c4), .Z(p4));
  BUF_X4 s5 (.A(c4), .Z(p5));
  BUF_X4 s6 (.A(c4), .Z(p6));
  BUF_X4 rb5 (.A(c4), .Z(c5));
  BUF_X4 s7 (.A(c5), .Z(p7));
  BUF_X4 s8 (.A(c5), .Z(p8));
  BUF_X4 s9 (.A(c5), .Z(p9));

  // Tree 2: Redundant even-parity INV -> {INV_a, INV_b} tree.
  wire m0, m1, m2a, m2b;
  NAND2_X1 u_nand (.A1(a1), .A2(a2), .ZN(m0));
  INV_X2 ei0 (.A(m0), .ZN(m1));
  INV_X2 ei1a (.A(m1), .ZN(m2a));
  INV_X2 ei1b (.A(m1), .ZN(m2b));
  BUF_X2 el0 (.A(m2a), .Z(e0));
  BUF_X2 el1 (.A(m2b), .Z(e1));
endmodule
)";
    readInlineVerilog("repeater_tree_opt", verilog);
    block_->findInst("u_ff")->setLocation(8000, 10000);
    block_->findInst("rb1")->setLocation(12000, 10000);
    block_->findInst("ri2")->setLocation(16000, 10000);
    block_->findInst("ri3")->setLocation(20000, 10000);
    block_->findInst("rb4")->setLocation(24000, 10000);
    block_->findInst("rb5")->setLocation(28000, 10000);
    block_->findInst("s0")->setLocation(12000, 12800);
    block_->findInst("s1")->setLocation(14000, 12800);
    block_->findInst("s_inv0")->setLocation(16000, 12800);
    block_->findInst("s_inv1")->setLocation(18000, 12800);
    block_->findInst("s2")->setLocation(20000, 12800);
    block_->findInst("s3")->setLocation(22000, 12800);
    block_->findInst("s4")->setLocation(24000, 12800);
    block_->findInst("s5")->setLocation(26000, 12800);
    block_->findInst("s6")->setLocation(28000, 12800);
    block_->findInst("s7")->setLocation(30000, 12800);
    block_->findInst("s8")->setLocation(32000, 12800);
    block_->findInst("s9")->setLocation(34000, 12800);

    block_->findInst("u_nand")->setLocation(8000, 20000);
    block_->findInst("ei0")->setLocation(10000, 20000);
    block_->findInst("ei1a")->setLocation(12000, 20000);
    block_->findInst("ei1b")->setLocation(12000, 22800);
    block_->findInst("el0")->setLocation(14000, 20000);
    block_->findInst("el1")->setLocation(14000, 22800);
    ecc::legalizeRepairPlacement(block_, &dp_);

    for (const char* fixed_ld :
         {"s0", "s1", "s2", "s3", "s4", "s5", "s6", "s7", "s8", "s9",
          "s_inv0", "s_inv1", "el0", "el1"}) {
        block_->findInst(fixed_ld)->setPlacementStatus(
            odb::dbPlacementStatus::FIRM);
    }

    dialPortSlack("p0", 0.05e-9f);
    dialPortSlack("p1", 0.05e-9f);
    dialPortSlack("q0", -0.04e-9f);
    dialPortSlack("q1", -0.04e-9f);
    dialPortSlack("p2", -0.05e-9f);
    dialPortSlack("p3", -0.05e-9f);
    dialPortSlack("p4", -0.09e-9f);
    dialPortSlack("p5", -0.09e-9f);
    dialPortSlack("p6", -0.09e-9f);
    dialPortSlack("p7", -0.16e-9f);
    dialPortSlack("p8", -0.16e-9f);
    dialPortSlack("p9", -0.16e-9f);
    dialPortSlack("e0", -0.10e-9f);
    dialPortSlack("e1", -0.10e-9f);
    refreshTiming();

    ecc::RepairCommonOptions common;
    common.allow_sequential_resize = true;
    common.max_fanout = 6; // Force multi-level tree on Tree 1's 12 leaves!
    ecc::detail::DesignAnalysis analysis(block_, sta_.get(), common,
                                         runtime_.constraints);
    ecc::detail::CellCandidates cells(analysis, sta_.get(), common);
    ecc::IncrementalAbacus abacus;
    ASSERT_TRUE(abacus.init(block_));

    ecc::LocalConeEvaluator evaluator(
        block_, sta_.get(), &analysis, &cells, &abacus, &ep_, &common,
        [&]() { refreshTiming(); });

    // Check extraction of Tree 1 (including mixed BUF/INV parity!).
    auto tree1 = ecc::RepeaterTreeOpt::extractTree(
        block_->findNet("c5"), sta_.get(), analysis, runtime_.constraints);
    ASSERT_TRUE(tree1.has_value());
    EXPECT_EQ(tree1->root_net, block_->findNet("c0"));
    EXPECT_EQ(tree1->internal_repeaters.size(), 5u);
    EXPECT_EQ(tree1->inv_count, 2u);
    EXPECT_EQ(tree1->leaves.size(), 12u);
    unsigned inv_leaf_cnt = 0;
    for (const auto& lf : tree1->leaves) {
        if (lf.inverted) {
            ++inv_leaf_cnt;
        }
    }
    EXPECT_EQ(inv_leaf_cnt, 2u);

    const float pre_wns = float(sta_->worstSlack(sta::MinMax::max()));
    const float pre_tns = float(sta_->totalNegativeSlack(sta::MinMax::max()));

    ecc::RepeaterTreeOptOptions rt_opts;
    rt_opts.max_fanout_per_repeater = 6u;
    rt_opts.check_hold = false;
    rt_opts.check_drv = false;
    const auto rt_res = ecc::RepeaterTreeOpt::run(
        evaluator, runtime_.constraints, [&]() { refreshTiming(); }, {},
        rt_opts);

    const float post_wns = float(sta_->worstSlack(sta::MinMax::max()));
    const float post_tns = float(sta_->totalNegativeSlack(sta::MinMax::max()));

    EXPECT_EQ(rt_res.trees_committed, 2u);
    EXPECT_GT(post_wns, pre_wns + 0.045e-9f);
    EXPECT_GT(post_tns, pre_tns + 0.20e-9f);
    // All 5 old serial repeaters dissolved and Tree 2's 3 inverters dissolved!
    EXPECT_EQ(block_->findInst("rb5"), nullptr);
    EXPECT_EQ(block_->findInst("ei0"), nullptr);
    EXPECT_EQ(block_->findInst("ei1a"), nullptr);
    EXPECT_EQ(block_->findInst("ei1b"), nullptr);
    // Re-extract Tree 1 and verify exact parity is preserved for all 12 leaves!
    auto post_tree1 = ecc::RepeaterTreeOpt::extractTree(
        block_->findNet("c0"), sta_.get(), analysis, runtime_.constraints);
    ASSERT_TRUE(post_tree1.has_value());
    EXPECT_EQ(post_tree1->leaves.size(), 12u);
    EXPECT_LT(post_tree1->max_depth, 5u);
    for (const auto& lf : post_tree1->leaves) {
        const std::string iname = lf.iterm->getInst()->getName();
        const bool expected_inv = (iname == "s_inv0" || iname == "s_inv1");
        EXPECT_EQ(lf.inverted, expected_inv) << iname;
    }

    EXPECT_TRUE(abacus.verifyLegal());
    EXPECT_NO_THROW(dp_.checkPlacement(false));
    EXPECT_TRUE(odb::dbDatabase::ecoStackEmpty(block_));
    db_network_->checkAxioms();
}

// Verify exact O(N) In-Place Polarity-Consistent BUF -> INV Tree Replacement DP:
//   - Converts a 2-level BUF -> {BUF_a, BUF_b} tree into INV -> {INV_a, INV_b}
//     in place with ZERO new nets, strict area reduction, strict WNS/TNS gain,
//     and exact per-leaf boolean polarity invariance.
TEST_F(SensitivitySizerTest, RepeaterTreeOptInPlaceBufToInvTreeDp) {
    const std::string verilog = R"(
module top(
    input clk,
    input d_in,
    output y0, output y1, output y2, output y3, output y4, output y5
);
  wire n0, n1, n2a, n2b;
  DFF_X1 u_ff (.D(d_in), .CK(clk), .Q(n0));
  BUF_X4 b_root (.A(n0), .Z(n1));
  BUF_X4 b_a (.A(n1), .Z(n2a));
  BUF_X4 b_b (.A(n1), .Z(n2b));
  BUF_X4 s0 (.A(n2a), .Z(y0));
  BUF_X4 s1 (.A(n2a), .Z(y1));
  BUF_X4 s2 (.A(n2a), .Z(y2));
  BUF_X4 s3 (.A(n2b), .Z(y3));
  BUF_X4 s4 (.A(n2b), .Z(y4));
  BUF_X4 s5 (.A(n2b), .Z(y5));
endmodule
)";
    readInlineVerilog("inplace_buf_to_inv_dp", verilog);
    block_->findInst("u_ff")->setLocation(8000, 10000);
    block_->findInst("b_root")->setLocation(14000, 10000);
    block_->findInst("b_a")->setLocation(20000, 10000);
    block_->findInst("b_b")->setLocation(20000, 15600);
    block_->findInst("s0")->setLocation(26000, 10000);
    block_->findInst("s1")->setLocation(28000, 10000);
    block_->findInst("s2")->setLocation(30000, 10000);
    block_->findInst("s3")->setLocation(26000, 15600);
    block_->findInst("s4")->setLocation(28000, 15600);
    block_->findInst("s5")->setLocation(30000, 15600);
    ecc::legalizeRepairPlacement(block_, &dp_);
    for (const char* fixed_ld : {"s0", "s1", "s2", "s3", "s4", "s5"}) {
        block_->findInst(fixed_ld)->setPlacementStatus(
            odb::dbPlacementStatus::FIRM);
    }
    for (const char* p : {"y0", "y1", "y2", "y3", "y4", "y5"}) {
        dialPortSlack(p, -0.09e-9f);
    }
    refreshTiming();

    ecc::RepairCommonOptions common;
    common.allow_sequential_resize = true;
    ecc::detail::DesignAnalysis analysis(block_, sta_.get(), common,
                                         runtime_.constraints);
    ecc::detail::CellCandidates cells(analysis, sta_.get(), common);
    ecc::IncrementalAbacus abacus;
    ASSERT_TRUE(abacus.init(block_));

    ecc::LocalConeEvaluator evaluator(
        block_, sta_.get(), &analysis, &cells, &abacus, &ep_, &common,
        [&]() { refreshTiming(); });

    const size_t pre_nets = block_->getNets().size();
    const float pre_wns = float(sta_->worstSlack(sta::MinMax::max()));
    const float pre_tns = float(sta_->totalNegativeSlack(sta::MinMax::max()));

    // Isolate InPlacePolaritySwap alone.
    ecc::RepeaterTreeOptOptions opts;
    opts.enable_dissolve = false;
    opts.enable_inplace_polarity_swap = true;
    opts.enable_parallel_single = false;
    opts.enable_balanced_inv_tree = false;
    opts.enable_balanced_buf_tree = false;
    opts.enable_dual_polarity_vg = false;
    opts.enable_hierarchical_super_sink_dp = false;
    opts.enable_critical_branch_bypass = false;
    opts.check_hold = false;
    opts.check_drv = false;

    const auto rt_res = ecc::RepeaterTreeOpt::run(
        evaluator, runtime_.constraints, [&]() { refreshTiming(); }, {}, opts);

    const float post_wns = float(sta_->worstSlack(sta::MinMax::max()));
    const float post_tns = float(sta_->totalNegativeSlack(sta::MinMax::max()));

    EXPECT_EQ(rt_res.trees_committed, 1u);
    EXPECT_EQ(rt_res.inplace_polarity_wins, 1u);
    EXPECT_EQ(rt_res.net_repeater_delta, 0);
    EXPECT_EQ(block_->getNets().size(), pre_nets);
    EXPECT_GT(post_wns, pre_wns + 0.01e-9f);
    EXPECT_GT(post_tns, pre_tns + 0.06e-9f);

    auto post_tree = ecc::RepeaterTreeOpt::extractTree(
        block_->findNet("n0"), sta_.get(), analysis, runtime_.constraints);
    ASSERT_TRUE(post_tree.has_value());
    EXPECT_EQ(post_tree->leaves.size(), 6u);
    EXPECT_EQ(post_tree->inv_count, 3u);
    for (const auto& lf : post_tree->leaves) {
        EXPECT_FALSE(lf.inverted);
    }

    EXPECT_TRUE(abacus.verifyLegal());
    EXPECT_NO_THROW(dp_.checkPlacement(false));
    EXPECT_TRUE(odb::dbDatabase::ecoStackEmpty(block_));
    db_network_->checkAxioms();
}

// Verify Joint (Driver Resize x Timing-Driven Multi-Topology Dual-Polarity VG-DP):
// A weak NAND2_X1 root drives a critical sink + 5 slack-rich heavy BUF_X16 sinks
// through a suboptimal 2-stage buffer chain. DualPolarityVgDp should jointly
// upsize the root driver and isolate the non-critical heavy loads from the
// critical sink, yielding strong WNS/TNS gain with exact polarity and legality.
TEST_F(SensitivitySizerTest, DualPolarityVgJointDriverResizeAndTimingDrivenTopo) {
    const std::string verilog = R"(
module top(
    input clk,
    input a1, input a2,
    output y_crit,
    output y_nc0, output y_nc1, output y_nc2, output y_nc3, output y_nc4
);
  wire n0, n1, n2;
  NAND2_X1 u_nand (.A1(a1), .A2(a2), .ZN(n0));
  BUF_X2 b1 (.A(n0), .Z(n1));
  BUF_X2 b2 (.A(n1), .Z(n2));
  BUF_X16 s_nc0 (.A(n2), .Z(y_nc0));
  BUF_X16 s_nc1 (.A(n2), .Z(y_nc1));
  BUF_X16 s_nc2 (.A(n2), .Z(y_nc2));
  BUF_X16 s_nc3 (.A(n2), .Z(y_nc3));
  BUF_X16 s_nc4 (.A(n2), .Z(y_nc4));
  BUF_X4 s_crit (.A(n2), .Z(y_crit));
endmodule
)";
    readInlineVerilog("joint_driver_vg_dp", verilog);
    block_->findInst("u_nand")->setLocation(8000, 10000);
    block_->findInst("b1")->setLocation(12000, 10000);
    block_->findInst("b2")->setLocation(16000, 10000);
    block_->findInst("s_nc0")->setLocation(14000, 18000);
    block_->findInst("s_nc1")->setLocation(18000, 18000);
    block_->findInst("s_nc2")->setLocation(22000, 18000);
    block_->findInst("s_nc3")->setLocation(26000, 18000);
    block_->findInst("s_nc4")->setLocation(30000, 18000);
    block_->findInst("s_crit")->setLocation(24000, 10000);
    ecc::legalizeRepairPlacement(block_, &dp_);
    for (const char* fixed_ld :
         {"s_nc0", "s_nc1", "s_nc2", "s_nc3", "s_nc4", "s_crit"}) {
        block_->findInst(fixed_ld)->setPlacementStatus(
            odb::dbPlacementStatus::FIRM);
    }
    dialPortSlack("y_crit", -0.15e-9f);
    for (const char* p : {"y_nc0", "y_nc1", "y_nc2", "y_nc3", "y_nc4"}) {
        dialPortSlack(p, 0.25e-9f);
    }
    refreshTiming();

    ecc::RepairCommonOptions common;
    ecc::detail::DesignAnalysis analysis(block_, sta_.get(), common,
                                         runtime_.constraints);
    ecc::detail::CellCandidates cells(analysis, sta_.get(), common);
    ecc::IncrementalAbacus abacus;
    ASSERT_TRUE(abacus.init(block_));
    ecc::LocalConeEvaluator evaluator(
        block_, sta_.get(), &analysis, &cells, &abacus, &ep_, &common,
        [&]() { refreshTiming(); });

    auto* orig_root_m = block_->findInst("u_nand")->getMaster();
    const float pre_wns = float(sta_->worstSlack(sta::MinMax::max()));

    ecc::RepeaterTreeOptOptions opts;
    opts.enable_dissolve = false;
    opts.enable_inplace_polarity_swap = false;
    opts.enable_parallel_single = false;
    opts.enable_balanced_inv_tree = false;
    opts.enable_balanced_buf_tree = false;
    opts.enable_dual_polarity_vg = true;
    opts.enable_hierarchical_super_sink_dp = false;
    opts.enable_critical_branch_bypass = false;
    opts.check_hold = false;
    opts.check_drv = false;

    const auto rt_res = ecc::RepeaterTreeOpt::run(
        evaluator, runtime_.constraints, [&]() { refreshTiming(); }, {}, opts);

    const float post_wns = float(sta_->worstSlack(sta::MinMax::max()));
    EXPECT_EQ(rt_res.trees_committed, 1u);
    EXPECT_EQ(rt_res.dual_pol_vg_wins, 1u);
    EXPECT_GT(post_wns, pre_wns + 0.04e-9f);
    // Root driver should have been jointly upsized from NAND2_X1!
    EXPECT_NE(block_->findInst("u_nand")->getMaster(), orig_root_m);

    auto post_tree = ecc::RepeaterTreeOpt::extractTree(
        block_->findNet("n0"), sta_.get(), analysis, runtime_.constraints);
    ASSERT_TRUE(post_tree.has_value());
    EXPECT_EQ(post_tree->leaves.size(), 6u);
    for (const auto& lf : post_tree->leaves) {
        EXPECT_FALSE(lf.inverted);
    }
    EXPECT_TRUE(abacus.verifyLegal());
    EXPECT_NO_THROW(dp_.checkPlacement(false));
    EXPECT_TRUE(odb::dbDatabase::ecoStackEmpty(block_));
    db_network_->checkAxioms();
}

// Verify Hierarchical Super-Sink Clustering -> Unified Joint Dual-Polarity VG-DP
// on a large-fanout (48 leaves > 36) mixed-polarity 4-stage serial daisy-chain.
TEST_F(SensitivitySizerTest, RepeaterTreeOptHierarchicalSuperSinkDpLargeFanout) {
    std::string verilog = "module top(\n  input clk, input d_in";
    for (int i = 0; i < 48; ++i) {
        verilog += ", output y" + std::to_string(i);
    }
    verilog += "\n);\n";
    verilog += "  wire n0, n1, n2, n3, n4;\n";
    verilog += "  DFF_X1 u_ff (.D(d_in), .CK(clk), .Q(n0));\n";
    verilog += "  BUF_X4 r1 (.A(n0), .Z(n1));\n";
    verilog += "  INV_X4 r2 (.A(n1), .ZN(n2));\n";
    verilog += "  INV_X4 r3 (.A(n2), .ZN(n3));\n";
    verilog += "  BUF_X4 r4 (.A(n3), .Z(n4));\n";
    // 10 positive leaves on n1, 8 inverted leaves on n2, 14 positive on n3,
    // 16 positive (critical) on n4 -> 48 leaves total!
    for (int i = 0; i < 48; ++i) {
        const char* src = (i < 10) ? "n1" : (i < 18 ? "n2" : (i < 32 ? "n3" : "n4"));
        verilog += "  BUF_X2 s" + std::to_string(i) + " (.A(" + src + "), .Z(y" +
                   std::to_string(i) + "));\n";
    }
    verilog += "endmodule\n";

    readInlineVerilog("super_sink_dp_48", verilog);
    block_->findInst("u_ff")->setLocation(6000, 10000);
    block_->findInst("r1")->setLocation(10000, 10000);
    block_->findInst("r2")->setLocation(14000, 10000);
    block_->findInst("r3")->setLocation(18000, 10000);
    block_->findInst("r4")->setLocation(22000, 10000);
    for (int i = 0; i < 48; ++i) {
        auto* inst = block_->findInst(("s" + std::to_string(i)).c_str());
        inst->setLocation(8000 + (i % 12) * 3000, 14000 + (i / 12) * 5600);
    }
    ecc::legalizeRepairPlacement(block_, &dp_);
    for (int i = 0; i < 48; ++i) {
        block_->findInst(("s" + std::to_string(i)).c_str())
            ->setPlacementStatus(odb::dbPlacementStatus::FIRM);
        const float slk = (i >= 44) ? -0.18e-9f : (i >= 32 ? -0.10e-9f : 0.04e-9f);
        dialPortSlack(("y" + std::to_string(i)).c_str(), slk);
    }
    refreshTiming();

    ecc::RepairCommonOptions common;
    common.allow_sequential_resize = true;
    common.max_fanout = 12;
    ecc::detail::DesignAnalysis analysis(block_, sta_.get(), common,
                                         runtime_.constraints);
    ecc::detail::CellCandidates cells(analysis, sta_.get(), common);
    ecc::IncrementalAbacus abacus;
    ASSERT_TRUE(abacus.init(block_));
    ecc::LocalConeEvaluator evaluator(
        block_, sta_.get(), &analysis, &cells, &abacus, &ep_, &common,
        [&]() { refreshTiming(); });

    const float pre_wns = float(sta_->worstSlack(sta::MinMax::max()));
    const float pre_tns = float(sta_->totalNegativeSlack(sta::MinMax::max()));

    ecc::RepeaterTreeOptOptions opts;
    opts.max_fanout_per_repeater = 12u;
    opts.max_net_buffer_growth_per_tree = 8;
    opts.enable_dissolve = false;
    opts.enable_inplace_polarity_swap = false;
    opts.enable_parallel_single = false;
    opts.enable_balanced_inv_tree = false;
    opts.enable_balanced_buf_tree = false;
    opts.enable_dual_polarity_vg = false;
    opts.enable_hierarchical_super_sink_dp = true;
    opts.enable_critical_branch_bypass = false;
    opts.check_hold = false;
    opts.check_drv = false;

    const auto rt_res = ecc::RepeaterTreeOpt::run(
        evaluator, runtime_.constraints, [&]() { refreshTiming(); }, {}, opts);

    const float post_wns = float(sta_->worstSlack(sta::MinMax::max()));
    const float post_tns = float(sta_->totalNegativeSlack(sta::MinMax::max()));

    EXPECT_EQ(rt_res.trees_committed, 1u);
    EXPECT_EQ(rt_res.super_sink_dp_wins, 1u);
    EXPECT_GT(post_wns, pre_wns + 0.05e-9f);
    EXPECT_GT(post_tns, pre_tns + 0.65e-9f);

    auto post_tree = ecc::RepeaterTreeOpt::extractTree(
        block_->findNet("n0"), sta_.get(), analysis, runtime_.constraints);
    ASSERT_TRUE(post_tree.has_value());
    EXPECT_EQ(post_tree->leaves.size(), 48u);
    EXPECT_LT(post_tree->max_depth, 4u);
    unsigned inv_cnt = 0;
    for (const auto& lf : post_tree->leaves) {
        const std::string nm = lf.iterm->getInst()->getName();
        const int idx = std::stoi(nm.substr(1));
        const bool exp_inv = (idx >= 10 && idx < 18);
        EXPECT_EQ(lf.inverted, exp_inv) << nm;
        if (lf.inverted) {
            ++inv_cnt;
        }
    }
    EXPECT_EQ(inv_cnt, 8u);
    EXPECT_TRUE(abacus.verifyLegal());
    EXPECT_NO_THROW(dp_.checkPlacement(false));
    EXPECT_TRUE(odb::dbDatabase::ecoStackEmpty(block_));
    db_network_->checkAxioms();
}

// Verify InPlacePolaritySwap direct-leaf re-tap unlock on a multi-tap serial
// chain: b_root drives 2 direct leaves (d0, d1) PLUS b_child (4 leaves s0..s3).
// Re-tapping d0/d1 onto root net n0 unlocks in-place b_root/b_child BUF->INV
// conversion with ZERO new nets, exact polarity on all 6 leaves, and WNS gain.
TEST_F(SensitivitySizerTest, RepeaterTreeOptInPlaceMultiTapRetapBufToInv) {
    const std::string verilog = R"(
module top(
    input clk,
    input d_in,
    output yd0, output yd1,
    output y0, output y1, output y2, output y3
);
  wire n0, n1, n2;
  DFF_X2 u_ff (.D(d_in), .CK(clk), .Q(n0));
  BUF_X4 b_root (.A(n0), .Z(n1));
  BUF_X1 d0 (.A(n1), .Z(yd0));
  BUF_X1 d1 (.A(n1), .Z(yd1));
  BUF_X4 b_child (.A(n1), .Z(n2));
  BUF_X4 s0 (.A(n2), .Z(y0));
  BUF_X4 s1 (.A(n2), .Z(y1));
  BUF_X4 s2 (.A(n2), .Z(y2));
  BUF_X4 s3 (.A(n2), .Z(y3));
endmodule
)";
    readInlineVerilog("inplace_multitap_retap", verilog);
    block_->findInst("u_ff")->setLocation(8000, 10000);
    block_->findInst("b_root")->setLocation(12000, 10000);
    block_->findInst("d0")->setLocation(10000, 12800);
    block_->findInst("d1")->setLocation(12000, 12800);
    block_->findInst("b_child")->setLocation(18000, 10000);
    block_->findInst("s0")->setLocation(22000, 10000);
    block_->findInst("s1")->setLocation(24000, 10000);
    block_->findInst("s2")->setLocation(22000, 12800);
    block_->findInst("s3")->setLocation(24000, 12800);
    ecc::legalizeRepairPlacement(block_, &dp_);
    for (const char* fixed_ld : {"d0", "d1", "s0", "s1", "s2", "s3"}) {
        block_->findInst(fixed_ld)->setPlacementStatus(
            odb::dbPlacementStatus::FIRM);
    }
    dialPortSlack("yd0", 0.10e-9f);
    dialPortSlack("yd1", 0.10e-9f);
    for (const char* p : {"y0", "y1", "y2", "y3"}) {
        dialPortSlack(p, -0.09e-9f);
    }
    refreshTiming();

    ecc::RepairCommonOptions common;
    common.allow_sequential_resize = true;
    ecc::detail::DesignAnalysis analysis(block_, sta_.get(), common,
                                         runtime_.constraints);
    ecc::detail::CellCandidates cells(analysis, sta_.get(), common);
    ecc::IncrementalAbacus abacus;
    ASSERT_TRUE(abacus.init(block_));
    ecc::LocalConeEvaluator evaluator(
        block_, sta_.get(), &analysis, &cells, &abacus, &ep_, &common,
        [&]() { refreshTiming(); });

    const size_t pre_nets = block_->getNets().size();
    const float pre_wns = float(sta_->worstSlack(sta::MinMax::max()));

    ecc::RepeaterTreeOptOptions opts;
    opts.enable_dissolve = false;
    opts.enable_inplace_polarity_swap = true;
    opts.enable_parallel_single = false;
    opts.enable_balanced_inv_tree = false;
    opts.enable_balanced_buf_tree = false;
    opts.enable_dual_polarity_vg = false;
    opts.enable_hierarchical_super_sink_dp = false;
    opts.enable_critical_branch_bypass = false;
    opts.check_hold = false;
    opts.check_drv = false;

    const auto rt_res = ecc::RepeaterTreeOpt::run(
        evaluator, runtime_.constraints, [&]() { refreshTiming(); }, {}, opts);

    const float post_wns = float(sta_->worstSlack(sta::MinMax::max()));
    EXPECT_EQ(rt_res.trees_committed, 1u);
    EXPECT_EQ(rt_res.inplace_polarity_wins, 1u);
    EXPECT_EQ(rt_res.net_repeater_delta, 0);
    EXPECT_EQ(block_->getNets().size(), pre_nets);
    EXPECT_GT(post_wns, pre_wns + 0.01e-9f);

    // d0 and d1 should be re-tapped to root net n0, and both repeaters should
    // now be inverters with exact polarity on all 6 leaves!
    EXPECT_EQ(block_->findInst("d0")->findITerm("A")->getNet(),
              block_->findNet("n0"));
    EXPECT_EQ(block_->findInst("d1")->findITerm("A")->getNet(),
              block_->findNet("n0"));
    auto post_tree = ecc::RepeaterTreeOpt::extractTree(
        block_->findNet("n0"), sta_.get(), analysis, runtime_.constraints);
    ASSERT_TRUE(post_tree.has_value());
    EXPECT_EQ(post_tree->leaves.size(), 6u);
    EXPECT_EQ(post_tree->inv_count, 2u);
    for (const auto& lf : post_tree->leaves) {
        EXPECT_FALSE(lf.inverted);
    }
    EXPECT_TRUE(abacus.verifyLegal());
    EXPECT_NO_THROW(dp_.checkPlacement(false));
    EXPECT_TRUE(odb::dbDatabase::ecoStackEmpty(block_));
    db_network_->checkAxioms();
}

// Verify CriticalBranchBypass on a deep 4-stage serial repeater chain (40 leaves,
// 36 non-critical + 4 critical buried at depth 4): detaches ONLY the 4 buried
// critical leaves onto a fast-track bypass tapped from root_net, leaving all
// existing repeaters and 36 non-critical leaves untouched, with huge WNS gain.
TEST_F(SensitivitySizerTest, RepeaterTreeOptCriticalBranchBypassCutsDeepGiantChain) {
    std::string verilog = "module top(\n  input clk, input d_in";
    for (int i = 0; i < 40; ++i) {
        verilog += ", output y" + std::to_string(i);
    }
    verilog += "\n);\n";
    verilog += "  wire n0, n1, n2, n3, n4;\n";
    verilog += "  DFF_X2 u_ff (.D(d_in), .CK(clk), .Q(n0));\n";
    verilog += "  BUF_X4 r1 (.A(n0), .Z(n1));\n";
    verilog += "  BUF_X4 r2 (.A(n1), .Z(n2));\n";
    verilog += "  BUF_X4 r3 (.A(n2), .Z(n3));\n";
    verilog += "  BUF_X4 r4 (.A(n3), .Z(n4));\n";
    // 12 non-critical leaves on each of n1, n2, n3 (36 total) + 4 critical on n4!
    for (int i = 0; i < 40; ++i) {
        const char* src = (i < 12) ? "n1" : (i < 24 ? "n2" : (i < 36 ? "n3" : "n4"));
        verilog += "  BUF_X2 s" + std::to_string(i) + " (.A(" + src + "), .Z(y" +
                   std::to_string(i) + "));\n";
    }
    verilog += "endmodule\n";

    readInlineVerilog("critical_branch_bypass_40", verilog);
    block_->findInst("u_ff")->setLocation(6000, 10000);
    block_->findInst("r1")->setLocation(12000, 10000);
    block_->findInst("r2")->setLocation(18000, 10000);
    block_->findInst("r3")->setLocation(24000, 10000);
    block_->findInst("r4")->setLocation(30000, 10000);
    for (int i = 0; i < 40; ++i) {
        auto* inst = block_->findInst(("s" + std::to_string(i)).c_str());
        inst->setLocation(10000 + (i % 10) * 3000, 14000 + (i / 10) * 5600);
    }
    ecc::legalizeRepairPlacement(block_, &dp_);
    for (int i = 0; i < 40; ++i) {
        block_->findInst(("s" + std::to_string(i)).c_str())
            ->setPlacementStatus(odb::dbPlacementStatus::FIRM);
        const float slk = (i >= 36) ? -0.22e-9f : 0.15e-9f;
        dialPortSlack(("y" + std::to_string(i)).c_str(), slk);
    }
    refreshTiming();

    ecc::RepairCommonOptions common;
    common.allow_sequential_resize = true;
    common.max_fanout = 16;
    ecc::detail::DesignAnalysis analysis(block_, sta_.get(), common,
                                         runtime_.constraints);
    ecc::detail::CellCandidates cells(analysis, sta_.get(), common);
    ecc::IncrementalAbacus abacus;
    ASSERT_TRUE(abacus.init(block_));
    ecc::LocalConeEvaluator evaluator(
        block_, sta_.get(), &analysis, &cells, &abacus, &ep_, &common,
        [&]() { refreshTiming(); });

    const float pre_wns = float(sta_->worstSlack(sta::MinMax::max()));

    ecc::RepeaterTreeOptOptions opts;
    opts.max_fanout_per_repeater = 16u;
    opts.enable_dissolve = false;
    opts.enable_inplace_polarity_swap = false;
    opts.enable_parallel_single = false;
    opts.enable_balanced_inv_tree = false;
    opts.enable_balanced_buf_tree = false;
    opts.enable_dual_polarity_vg = false;
    opts.enable_hierarchical_super_sink_dp = false;
    opts.enable_critical_branch_bypass = true;
    opts.check_hold = false;
    opts.check_drv = false;

    const auto rt_res = ecc::RepeaterTreeOpt::run(
        evaluator, runtime_.constraints, [&]() { refreshTiming(); }, {}, opts);

    const float post_wns = float(sta_->worstSlack(sta::MinMax::max()));
    EXPECT_EQ(rt_res.trees_committed, 1u);
    EXPECT_EQ(rt_res.critical_bypass_wins, 1u);
    EXPECT_EQ(rt_res.removed_repeaters, 0u);
    EXPECT_GT(post_wns, pre_wns + 0.08e-9f);

    // All 4 original repeaters and all 36 non-critical leaves remain untouched!
    for (const char* rn : {"r1", "r2", "r3", "r4"}) {
        EXPECT_NE(block_->findInst(rn), nullptr);
    }
    for (int i = 0; i < 36; ++i) {
        const char* exp_net = (i < 12) ? "n1" : (i < 24 ? "n2" : "n3");
        EXPECT_EQ(block_->findInst(("s" + std::to_string(i)).c_str())
                      ->findITerm("A")
                      ->getNet(),
                  block_->findNet(exp_net));
    }
    // Critical leaves s36..s39 must now be bypassed off n4 with exact polarity!
    for (int i = 36; i < 40; ++i) {
        EXPECT_NE(block_->findInst(("s" + std::to_string(i)).c_str())
                      ->findITerm("A")
                      ->getNet(),
                  block_->findNet("n4"));
    }
    auto post_tree = ecc::RepeaterTreeOpt::extractTree(
        block_->findNet("n0"), sta_.get(), analysis, runtime_.constraints);
    ASSERT_TRUE(post_tree.has_value());
    EXPECT_EQ(post_tree->leaves.size(), 40u);
    for (const auto& lf : post_tree->leaves) {
        EXPECT_FALSE(lf.inverted);
    }
    EXPECT_TRUE(abacus.verifyLegal());
    EXPECT_NO_THROW(dp_.checkPlacement(false));
    EXPECT_TRUE(odb::dbDatabase::ecoStackEmpty(block_));
    db_network_->checkAxioms();
}

// Verify EcoTransaction::preserveNetPinOrder restores exact dbNet ITerm
// linked-list order on rollback after OpenDB disconnect/connect mutations
// (preventing FastRoute/FLUTE pin-order tie-breaking drift on rejected trials).
TEST_F(SensitivitySizerTest, EcoTransactionPreservesNetPinOrderOnRollback) {
    const std::string verilog = R"(
module top(input clk, input d_in, output y0, output y1, output y2, output y3);
  wire n0;
  DFF_X2 u_ff (.D(d_in), .CK(clk), .Q(n0));
  BUF_X2 s0 (.A(n0), .Z(y0));
  BUF_X2 s1 (.A(n0), .Z(y1));
  BUF_X2 s2 (.A(n0), .Z(y2));
  BUF_X2 s3 (.A(n0), .Z(y3));
endmodule
)";
    readInlineVerilog("eco_pin_order_rollback", verilog);
    auto* n0 = block_->findNet("n0");
    ASSERT_NE(n0, nullptr);

    std::vector<odb::dbITerm*> before;
    for (auto* it : n0->getITerms()) {
        before.push_back(it);
    }
    ASSERT_EQ(before.size(), 5u);

    {
        ecc::EcoTransaction tx(block_);
        tx.preserveNetPinOrder(n0);
        // Disconnect and reconnect loads onto a temporary net, mimicking
        // buffer insertion / pin-rewire trials that get rolled back.
        auto* tmp_net = odb::dbNet::create(block_, "tmp_rollback_net");
        for (const char* nm : {"s0", "s1", "s2"}) {
            auto* pin = block_->findInst(nm)->findITerm("A");
            pin->disconnect();
            pin->connect(tmp_net);
        }
        tx.rollback();
    }

    std::vector<odb::dbITerm*> after;
    for (auto* it : n0->getITerms()) {
        after.push_back(it);
    }
    EXPECT_EQ(after, before);
    EXPECT_EQ(block_->findNet("tmp_rollback_net"), nullptr);
    EXPECT_TRUE(odb::dbDatabase::ecoStackEmpty(block_));
    db_network_->checkAxioms();
}

// Verify DesignAnalysis::techScale() calibrates all process/design physical
// anchors directly from Liberty, LEF/row geometry, and SDC clocks without
// process-specific clamps or hardcoded ps/fF/Ohm constants.
TEST_F(SensitivitySizerTest, TechDesignScaleCalibratesFromLibertyAndSdc) {
    const std::string verilog = R"(
module top(input clk, input d_in, output y0, output y1);
  wire n0, n1;
  DFF_X2 u_ff (.D(d_in), .CK(clk), .Q(n0));
  BUF_X4 u_b0 (.A(n0), .Z(n1));
  BUF_X2 u_s0 (.A(n1), .Z(y0));
  INV_X2 u_s1 (.A(n1), .ZN(y1));
endmodule
)";
    readInlineVerilog("tech_scale_calibration", verilog);
    refreshTiming();

    ecc::RepairCommonOptions common;
    ecc::detail::DesignAnalysis analysis(block_, sta_.get(), common,
                                         runtime_.constraints);
    const ecc::TechDesignScale& sc = analysis.techScale();

    EXPECT_GT(sc.d_fo4, 0.0f);
    EXPECT_TRUE(std::isfinite(sc.d_fo4));
    EXPECT_GT(sc.slew_typ, 0.0f);
    EXPECT_TRUE(std::isfinite(sc.slew_typ));
    EXPECT_GT(sc.c_typ, 0.0f);
    EXPECT_GT(sc.c_buf_typ, 0.0f);
    EXPECT_GT(sc.r_typ, 0.0f);
    EXPECT_GT(sc.max_cap_typ, sc.c_typ);
    EXPECT_GT(sc.dbu_per_micron, 0);
    EXPECT_GT(sc.row_h_dbu, 0);
    EXPECT_GT(sc.a_typ_dbu2, 0.0);
    EXPECT_GT(sc.l_typ_w, 0.0);
    EXPECT_GT(sc.clk_period, 0.0f);
    EXPECT_GT(sc.noiseFloor(), 0.0f);
    EXPECT_LT(sc.noiseFloor(), sc.d_fo4);

    const double wr = ep_.wireSignalResistance(sta_->cmdScene());
    const double wc = ep_.wireSignalCapacitance(sta_->cmdScene());
    if (wr > 0.0 && wc > 0.0) {
        EXPECT_GT(sc.bakogluOptSpacingDbu(wr, wc), 0.0);
        const int step = sc.wireStepDbu(wr, wc, 0.45);
        EXPECT_GE(step, 8 * sc.row_h_dbu);
        EXPECT_LE(step, 120 * sc.row_h_dbu);
    }
    const unsigned fo_cap = sc.repeaterFanoutCap(20u);
    EXPECT_GE(fo_cap, 4u);
    EXPECT_LE(fo_cap, 18u);
}

// Verify TechDesignScale helper formulas scale strictly across 7nm-like vs
// 180nm-like process anchors, and verify VanGinneken::solveDualPolarity is
// scale-invariant under uniform 0.25x and 4.0x time-axis scaling when using
// auto-derived thresholds (proving zero hidden ps hardcodes remain).
TEST_F(SensitivitySizerTest, TechDesignScaleAndDualPolarityVgScaleAcrossNodes) {
    // 1. TechDesignScale cross-node proportionality (7nm-like vs 180nm-like).
    ecc::TechDesignScale n7;
    n7.d_fo4 = 8.0e-12f;
    n7.slew_typ = 10.0e-12f;
    n7.c_typ = 0.8e-15f;
    n7.c_buf_typ = 1.2e-15f;
    n7.r_typ = 120.0f;
    n7.max_cap_typ = 40.0e-15f;
    n7.dbu_per_micron = 1000;
    n7.row_h_dbu = 240;
    n7.clk_period = 0.5e-9f;

    ecc::TechDesignScale n180;
    n180.d_fo4 = 180.0e-12f;
    n180.slew_typ = 220.0e-12f;
    n180.c_typ = 12.0e-15f;
    n180.c_buf_typ = 18.0e-15f;
    n180.r_typ = 480.0f;
    n180.max_cap_typ = 600.0e-15f;
    n180.dbu_per_micron = 1000;
    n180.row_h_dbu = 5000;
    n180.clk_period = 10.0e-9f;

    EXPECT_NEAR(n7.noiseFloor(), n7.d_fo4 / 60.0f, 1e-15f);
    EXPECT_NEAR(n180.noiseFloor(), n180.d_fo4 / 60.0f, 1e-14f);
    EXPECT_LT(n7.noiseFloor() * 15.0f, n180.noiseFloor());
    EXPECT_LT(n7.bakogluOptSpacingDbu(2.0e7, 2.0e-10) * 20.0,
              n180.bakogluOptSpacingDbu(3.0e5, 2.0e-10));
    EXPECT_LT(n7.wireStepDbu(2.0e7, 2.0e-10, 0.18) * 10,
              n180.wireStepDbu(3.0e5, 2.0e-10, 0.18));
    EXPECT_EQ(n7.snapRadiusDbu(8.0), 8 * 240);
    EXPECT_EQ(n180.snapRadiusDbu(8.0), 8 * 5000);
    n7.max_cap_typ = 60.0e-15f;
    EXPECT_EQ(n7.repeaterFanoutCap(24u), 9u); // floor(0.12 * 60 / 0.8) = 9
    ecc::TechDesignScale tight_cap = n7;
    tight_cap.max_cap_typ = 32.0e-15f;
    EXPECT_EQ(tight_cap.repeaterFanoutCap(24u), 4u); // floor(0.12 * 32 / 0.8) = 4

    // 2. VanGinneken::solveDualPolarity exact scale invariance under alpha-scaled
    //    time/resistance axis (alpha = 0.25 -> 7nm-like, 1.0 -> 45nm, 4.0 -> 180nm).
    auto runScaledVg = [&](double alpha) {
        ecc::DualPolarityVgInput in;
        in.root_net = reinterpret_cast<odb::dbNet*>(uintptr_t(0x1));
        in.root_x = 0;
        in.root_y = 0;
        in.driver_res = float(280.0 * alpha);
        in.driver_intrinsic = float(25.0e-12 * alpha);
        in.driver_max_cap = 250.0e-15f;
        in.wire_res_per_meter = 2.0e6 * alpha;
        in.wire_cap_per_meter = 2.0e-10;
        in.dbu_per_micron = 1000;
        in.ref_row_height_dbu = 1400;
        in.max_buffers = 8u;
        in.max_depth = 3u;
        in.max_fanout = 16u;
        in.max_frontier = 40u;
        // Leave stage_cost_sec, max_wire_step_dbu, min_exposed_cap_margin,
        // ref_fo4_delay, and ref_input_cap at auto-derived sentinels!
        in.try_timing_driven_topologies = true;

        ecc::DualPolarityRepeater inv_m;
        inv_m.master = reinterpret_cast<odb::dbMaster*>(0x101);
        inv_m.is_inverter = true;
        inv_m.input_cap = 6.0e-15f;
        inv_m.drive_res = float(140.0 * alpha);
        inv_m.intrinsic_delay = float(14.0e-12 * alpha);
        inv_m.max_cap = 200.0e-15f;
        inv_m.area = 2.0;

        ecc::DualPolarityRepeater buf_m;
        buf_m.master = reinterpret_cast<odb::dbMaster*>(0x102);
        buf_m.is_inverter = false;
        buf_m.input_cap = 8.0e-15f;
        buf_m.drive_res = float(120.0 * alpha);
        buf_m.intrinsic_delay = float(26.0e-12 * alpha);
        buf_m.max_cap = 260.0e-15f;
        buf_m.area = 3.0;
        in.repeaters = {inv_m, buf_m};

        // 2 far critical sinks + 4 nearby high-capacitance slack-rich sinks.
        for (int i = 0; i < 2; ++i) {
            ecc::DualPolarityLoad s;
            s.term = reinterpret_cast<odb::dbObject*>(uintptr_t(0x200 + i));
            s.x = 180000 + i * 10000;
            s.y = i * 4000;
            s.capacitance = 5.0e-15f;
            s.required_slack = float(0.0 * alpha);
            s.inverted = false;
            in.loads.push_back(s);
        }
        for (int i = 0; i < 4; ++i) {
            ecc::DualPolarityLoad s;
            s.term = reinterpret_cast<odb::dbObject*>(uintptr_t(0x300 + i));
            s.x = 12000 + i * 3000;
            s.y = 20000 + i * 5000;
            s.capacitance = 25.0e-15f;
            s.required_slack = float(160.0e-12 * alpha);
            s.inverted = false;
            in.loads.push_back(s);
        }
        return ecc::VanGinneken::solveDualPolarity(in);
    };

    const auto r_base = runScaledVg(1.0);
    const auto r_fast = runScaledVg(0.25);
    const auto r_slow = runScaledVg(4.0);

    ASSERT_TRUE(r_base.valid);
    ASSERT_TRUE(r_fast.valid);
    ASSERT_TRUE(r_slow.valid);
    EXPECT_GT(r_base.repeater_count, 0u);
    EXPECT_EQ(r_fast.repeater_count, r_base.repeater_count);
    EXPECT_EQ(r_slow.repeater_count, r_base.repeater_count);
    EXPECT_EQ(r_fast.plan.nodes.size(), r_base.plan.nodes.size());
    EXPECT_EQ(r_slow.plan.nodes.size(), r_base.plan.nodes.size());
    EXPECT_NEAR(r_fast.root_slack / 0.25, r_base.root_slack,
                std::abs(r_base.root_slack) * 1e-4 + 1e-15);
    EXPECT_NEAR(r_slow.root_slack / 4.0, r_base.root_slack,
                std::abs(r_base.root_slack) * 1e-4 + 1e-15);
}

// Regression test for multi-pass sizer runs (e.g. Sizer -> TDP -> Sizer) where
// clone/fusion/repeater-swap names from pass 1 already exist in the block:
// applyCloneGate and applyLogicRestructure must uniquify colliding names so
// sta::Sta::makeInstance never receives nullptr and crashes with SIGSEGV.
TEST_F(SensitivitySizerTest, MultiPassUniqueNamesPreventCloneAndFusionCollisions) {
    const std::string verilog = R"(
module top(
    input clk,
    input a,
    input b,
    output y0,
    output y1,
    output y2
);
  wire n_nand, n_inv_in, n_inv_out, co_cnet_55_0;
  NAND2_X1 u_nand (.A1(a), .A2(b), .ZN(n_nand));
  BUF_X1 l0 (.A(n_nand), .Z(y0));
  BUF_X1 l1 (.A(n_nand), .Z(y1));
  // Pre-existing pass-1 clone instance & net with exact colliding names:
  BUF_X1 co_clone_55_0 (.A(a), .Z(co_cnet_55_0));
  // Pre-existing pass-1 fusion instance with exact colliding name:
  BUF_X1 co_fuse_7_0 (.A(co_cnet_55_0), .Z(n_inv_in));
  // Combinational gate + inverter pair for GateInvFusion:
  NAND2_X1 g1 (.A1(a), .A2(b), .ZN(n_inv_out));
  INV_X1 g_inv (.A(n_inv_out), .ZN(y2));
endmodule
)";
    readInlineVerilog("multipass_unique_names", verilog);

    auto* u_nand = block_->findInst("u_nand");
    auto* l1 = block_->findInst("l1");
    auto* g1 = block_->findInst("g1");
    auto* g_inv = block_->findInst("g_inv");
    auto* and2_master = lib_->findMaster("AND2_X1");
    ASSERT_NE(u_nand, nullptr);
    ASSERT_NE(l1, nullptr);
    ASSERT_NE(g1, nullptr);
    ASSERT_NE(g_inv, nullptr);
    ASSERT_NE(and2_master, nullptr);

    u_nand->setLocation(1000, 1000);
    block_->findInst("l0")->setLocation(4000, 1000);
    l1->setLocation(8000, 1000);
    block_->findInst("co_clone_55_0")->setLocation(1000, 3000);
    block_->findInst("co_fuse_7_0")->setLocation(4000, 3000);
    g1->setLocation(1000, 5000);
    g_inv->setLocation(3000, 5000);
    refreshTiming();

    // Helper checks directly.
    EXPECT_EQ(ecc::makeUniqueInstName(block_, "co_clone_55_0"), "co_clone_55_0_1");
    EXPECT_EQ(ecc::makeUniqueInstName(block_, "fresh_inst"), "fresh_inst");
    EXPECT_EQ(ecc::makeUniqueNetName(block_, "co_cnet_55_0"), "co_cnet_55_0_1");
    EXPECT_EQ(ecc::makeUniqueNetName(block_, "fresh_net"), "fresh_net");

    // 1. applyCloneGate with colliding clone_name & net_name must succeed and
    //    uniquify both without dereferencing nullptr inside Sta::makeInstance.
    {
        ecc::EcoTransaction tx(block_);
        ecc::setup_ops::CloneGatePlan cgp;
        cgp.orig_inst = u_nand;
        cgp.orig_net = block_->findNet("n_nand");
        cgp.orig_master = u_nand->getMaster();
        cgp.clone_master = u_nand->getMaster();
        cgp.clone_loc = {5000, 1000};
        cgp.moved_loads = {l1->findITerm("A")};
        odb::dbInst* c1 = ecc::setup_ops::applyCloneGate(
            sta_.get(), cgp, "co_clone_55_0", "co_cnet_55_0");
        ASSERT_NE(c1, nullptr);
        EXPECT_NE(c1->getName(), "co_clone_55_0");
        EXPECT_NE(block_->findInst("co_clone_55_0"), c1);
        refreshTiming();
        db_network_->checkAxioms();

        // Applying a second clone with the same colliding base name must also
        // produce a distinct unique instance name.
        cgp.orig_net = block_->findNet("n_nand");
        cgp.moved_loads = {block_->findInst("l0")->findITerm("A")};
        odb::dbInst* c2 = ecc::setup_ops::applyCloneGate(
            sta_.get(), cgp, "co_clone_55_0", "co_cnet_55_0");
        ASSERT_NE(c2, nullptr);
        EXPECT_NE(c2->getName(), c1->getName());
        refreshTiming();
        db_network_->checkAxioms();
        tx.rollback();
    }

    // 2. applyLogicRestructure (GateInvFusion) with colliding new_inst_name
    //    must succeed and uniquify instead of crashing in Sta::makeInstance.
    {
        ecc::EcoTransaction tx(block_);
        ecc::setup_ops::LogicRestructurePlan rp;
        rp.kind = ecc::setup_ops::RestructureKind::GateInvFusion;
        rp.g1_inst = g1;
        rp.inv_inst = g_inv;
        rp.mid_net = block_->findNet("n_inv_out");
        rp.out_net = block_->findNet("y2");
        rp.fused_master = and2_master;
        rp.fused_out_mterm = "ZN";
        rp.fused_inputs = {{"A1", block_->findNet("a")},
                           {"A2", block_->findNet("b")}};
        odb::dbInst* created = nullptr;
        ASSERT_TRUE(ecc::setup_ops::applyLogicRestructure(
            sta_.get(), rp, "co_fuse_7_0", created));
        EXPECT_NE(block_->findInst("co_fuse_7_0_1"), nullptr);
        refreshTiming();
        db_network_->checkAxioms();
        tx.rollback();
    }
    refreshTiming();
    EXPECT_TRUE(odb::dbDatabase::ecoStackEmpty(block_));
}

TEST_F(SensitivitySizerTest,
       PhysicalControlLoopSlewPricingAndDensityTraversal) {
    const std::string verilog = R"(
module top(
    input clk,
    input d_in,
    output y0, output y1, output y2, output y3
);
  wire n0;
  DFF_X1 u_ff (.D(d_in), .CK(clk), .Q(n0));
  BUF_X4 s0 (.A(n0), .Z(y0));
  BUF_X4 s1 (.A(n0), .Z(y1));
  BUF_X4 s2 (.A(n0), .Z(y2));
  BUF_X4 s3 (.A(n0), .Z(y3));
endmodule
)";
    readInlineVerilog("phys_ctrl_loop", verilog);
    block_->findInst("u_ff")->setLocation(2000, 2000);
    block_->findInst("s0")->setLocation(45000, 2000);
    block_->findInst("s1")->setLocation(46000, 2000);
    block_->findInst("s2")->setLocation(47000, 4000);
    block_->findInst("s3")->setLocation(48000, 4000);
    refreshTiming();

    ecc::RepairCommonOptions common;
    ecc::detail::DesignAnalysis analysis(block_, sta_.get(), common,
                                         runtime_.constraints);
    const auto& scale = analysis.techScale();

    // 1. TechDesignScale physical anchors & dimensionless helpers.
    EXPECT_GT(scale.d_fo4, 0.0f);
    EXPECT_GT(scale.c_wire_base, 0.0f);
    EXPECT_FLOAT_EQ(scale.slewLinearCeil(), 5.0f * scale.d_fo4);
    EXPECT_GT(scale.minBufferLoadCap(scale.c_buf_typ), scale.c_buf_typ);
    const auto [roi_start, roi_floor] = scale.syntheticRoiBounds(0.25, 0.06);
    EXPECT_GT(roi_start, roi_floor);
    EXPECT_GT(roi_floor, 0.0);
    EXPECT_GT(scale.utilizationScaledGain(0.95),
              scale.utilizationScaledGain(0.65));
    EXPECT_EQ(ecc::TechDesignScale::targetTreeDepth(0u, 6u), 3u);
    EXPECT_LT(ecc::TechDesignScale::depthBandFactor(6u),
              ecc::TechDesignScale::depthBandFactor(3u));

    // 2. IncrementalAbacus quantile & dual-state site query.
    ecc::IncrementalAbacus abacus;
    ASSERT_TRUE(abacus.init(block_));
    EXPECT_GE(abacus.quantileSubrowUtilization(0.95), 0.0);
    const auto ok_site = abacus.queryBufferSite(
        20000, 2000, lib_->findMaster("BUF_X2")->getWidth(),
        scale.snapRadiusDbu(8.0), 0.92);
    EXPECT_TRUE(ok_site.wire_pass_ok);
    EXPECT_TRUE(ok_site.place_buf_ok);

    // 3. Dual-polarity VG DP:
    //    (a) Credits 1-hop downstream buffered_slew_bonus once (never twice),
    //    (b) Traverses dense hotspot region (x > 25000 blocked by resolve_buffer_site)
    //        using wire_pass_ok and inserts repeater in the sparse upstream zone!
    ecc::DualPolarityVgInput dp_in;
    dp_in.root_net = block_->findNet("n0");
    dp_in.driver_inst = block_->findInst("u_ff");
    dp_in.root_x = 2000;
    dp_in.root_y = 2000;
    dp_in.driver_res = 2500.0f;
    dp_in.driver_intrinsic = scale.d_fo4;
    dp_in.ref_fo4_delay = scale.d_fo4;
    dp_in.ref_input_cap = scale.c_typ;
    dp_in.ref_row_height_dbu = scale.row_h_dbu;
    dp_in.wire_res_per_meter = 2.0e6;
    dp_in.wire_cap_per_meter = 2.0e-10;
    dp_in.dbu_per_micron = scale.dbu_per_micron;
    dp_in.max_buffers = 6u;
    dp_in.max_depth = 3u;
    dp_in.max_fanout = 8u;
    dp_in.resolve_buffer_site = [](int x, int y, int& ox, int& oy) -> bool {
        ox = x;
        oy = y;
        // Simulate dense hotspot for x > 24000; allow sparse zone x <= 24000.
        return x <= 24000;
    };

    auto* buf_m = lib_->findMaster("BUF_X4");
    ASSERT_NE(buf_m, nullptr);
    ecc::DualPolarityRepeater rep;
    rep.master = buf_m;
    rep.input_cap = scale.c_buf_typ;
    rep.intrinsic_delay = 0.55f * scale.d_fo4;
    rep.drive_res = 0.35f * scale.r_typ;
    rep.area = ecc::detail::area(buf_m);
    rep.is_inverter = false;
    dp_in.repeaters.push_back(rep);

    for (const char* sname : {"s0", "s1", "s2", "s3"}) {
        auto* s_inst = block_->findInst(sname);
        int lx = 0, ly = 0;
        s_inst->getLocation(lx, ly);
        ecc::DualPolarityLoad ld;
        ld.term = s_inst->findITerm("A");
        ld.x = lx;
        ld.y = ly;
        ld.capacitance = 3.0f * scale.c_typ;
        ld.required_slack = -4.0f * scale.d_fo4;
        ld.required_rise = -4.0f * scale.d_fo4;
        ld.required_fall = -4.0f * scale.d_fo4;
        ld.buffered_slew_bonus_rise = 2.0f * scale.d_fo4;
        ld.buffered_slew_bonus_fall = 2.0f * scale.d_fo4;
        dp_in.loads.push_back(ld);
    }

    const auto dp_res = ecc::VanGinneken::solveDualPolarity(dp_in, &ep_);
    ASSERT_TRUE(dp_res.valid);
    EXPECT_GE(dp_res.repeater_count, 1u);
    for (const auto& bn : dp_res.plan.nodes) {
        EXPECT_LE(bn.location.x, 24000);
    }
}

TEST_F(SensitivitySizerTest,
       ArchInvariantsNestedAbacus2dParetoAndPathWindowDp) {
    const std::string verilog = R"(
module top(
    input clk,
    input d_in,
    output y0, output y1, output y2, output y3
);
  wire n0, n1, n2, n3, n4, n5;
  DFF_X1 u_ff (.D(d_in), .CK(clk), .Q(n0));
  BUF_X1 g0 (.A(n0), .Z(n1));
  BUF_X1 g1 (.A(n1), .Z(n2));
  BUF_X1 g2 (.A(n2), .Z(n3));
  BUF_X1 g3 (.A(n3), .Z(n4));
  BUF_X1 g4 (.A(n4), .Z(n5));
  BUF_X4 s0 (.A(n5), .Z(y0));
  BUF_X4 s1 (.A(n5), .Z(y1));
  BUF_X4 s2 (.A(n5), .Z(y2));
  BUF_X4 s3 (.A(n5), .Z(y3));
endmodule
)";
    readInlineVerilog("arch_invariants", verilog);
    auto* g0 = block_->findInst("g0");
    auto* g1 = block_->findInst("g1");
    auto* g2 = block_->findInst("g2");
    auto* g3 = block_->findInst("g3");
    auto* g4 = block_->findInst("g4");
    ASSERT_NE(g0, nullptr);
    ASSERT_NE(g4, nullptr);
    const int w1 = g0->getMaster()->getWidth();
    block_->findInst("u_ff")->setLocation(2000, 2000);
    // Pack g0 and g1 adjacent so widening g0 MUST displace g1!
    g0->setLocation(6000, 2000);
    g1->setLocation(6000 + w1, 2000);
    g2->setLocation(12000, 2000);
    g3->setLocation(18000, 2000);
    g4->setLocation(24000, 2000);
    block_->findInst("s0")->setLocation(50000, 2000);
    block_->findInst("s1")->setLocation(52000, 2000);
    block_->findInst("s2")->setLocation(50000, 4000);
    block_->findInst("s3")->setLocation(52000, 4000);
    refreshTiming();

    // 1. IncrementalAbacus nested rollbackTx() must preserve parent pending_cells_.
    {
        ecc::IncrementalAbacus abacus;
        ASSERT_TRUE(abacus.init(block_));
        auto* wide_m = lib_->findMaster("BUF_X8");
        ASSERT_NE(wide_m, nullptr);
        const int wide_w = static_cast<int>(wide_m->getWidth());
        ASSERT_GT(wide_w, w1);

        ecc::EcoTransaction outer_tx(block_);
        abacus.beginTx();
        ASSERT_TRUE(abacus.resizeCell(g0, wide_w)); // Displaces adjacent g1!

        abacus.beginTx();
        ASSERT_TRUE(abacus.resizeCell(g2, wide_w));
        abacus.rollbackTx(); // Must NOT wipe g1 from pending_cells_!

        std::vector<odb::dbInst*> moved;
        abacus.applyPendingToDb(&moved);
        EXPECT_TRUE(abacus.verifyLegal());
        EXPECT_NE(std::find(moved.begin(), moved.end(), g1), moved.end());

        abacus.rollbackTx();
        outer_tx.rollback();
    }

    // 2. FrozenConeBoundary no-op exactness (orig_delay - d_live == 0).
    ecc::RepairCommonOptions common;
    ecc::detail::DesignAnalysis analysis(block_, sta_.get(), common,
                                         runtime_.constraints);
    const auto& scale = analysis.techScale();
    ecc::detail::CellCandidates cells(analysis, sta_.get(), common);
    {
        ecc::LocalConeEvaluator local_eval(
            block_, sta_.get(), &analysis, &cells, nullptr, &ep_, &common,
            [&]() { refreshTiming(); }, {}, {});
        std::vector<odb::dbITerm*> watched;
        std::vector<odb::dbNet*> orig_nets = {block_->findNet("n5")};
        for (auto* it : block_->findNet("n5")->getITerms()) {
            if (it->getIoType() == odb::dbIoType::INPUT) {
                watched.push_back(it);
            }
        }
        auto bnd = local_eval.snapshotConeBoundary(
            watched, {}, {block_->findNet("n4")}, /*ensure_requireds=*/true,
            g4);
        ASSERT_FALSE(bnd.pins.empty());
        const auto m0 = local_eval.measureFrozenCone(bnd, orig_nets);
        const auto m1 = local_eval.measureFrozenCone(bnd, orig_nets);
        EXPECT_NEAR(m0.cone_worst_slack, m1.cone_worst_slack, 1e-18f);
    }

    // 3. 5-stage Path-Window Joint Sizing DP (Scheme B) solves weak 5-gate chain.
    {
        ecc::DesignMetrics dm;
        const auto states = analysis.analyze(dm, /*all_nets=*/true);
        std::unordered_map<odb::dbNet*, const ecc::detail::NetState*> net_map;
        std::unordered_map<odb::dbInst*, const ecc::detail::NetState*> drv_map;
        for (const auto& st : states) {
            net_map[st.net] = &st;
            if (st.driver) {
                drv_map[st.driver->getInst()] = &st;
            }
        }
        const auto* st5 = net_map[block_->findNet("n5")];
        ASSERT_NE(st5, nullptr);
        const auto moves = ecc::setup_ops::probeChainResizeMoves(
            analysis, cells, sta_.get(), *st5, net_map, drv_map, {}, common,
            /*zero_displacement_only=*/false, -ecc::detail::kInf);
        EXPECT_FALSE(moves.empty());
        if (!moves.empty()) {
            EXPECT_GE(moves.front().plan.replacements.size(), 2u);
            EXPECT_GT(moves.front().active_slack_gain, 0.15 * double(scale.d_fo4));
        }
    }

    // 4. Dual-polarity VG 2D (req_r, req_f) Pareto preservation with asymmetric RF.
    {
        ecc::DualPolarityVgInput dp_in;
        dp_in.root_net = block_->findNet("n5");
        dp_in.driver_inst = g4;
        dp_in.root_x = 24000;
        dp_in.root_y = 2000;
        dp_in.driver_res = 2500.0f;
        dp_in.driver_intrinsic = scale.d_fo4;
        dp_in.ref_fo4_delay = scale.d_fo4;
        dp_in.ref_input_cap = scale.c_typ;
        dp_in.ref_row_height_dbu = scale.row_h_dbu;
        dp_in.wire_res_per_meter = 2.0e6;
        dp_in.wire_cap_per_meter = 2.0e-10;
        dp_in.dbu_per_micron = scale.dbu_per_micron;
        dp_in.max_buffers = 8u;
        dp_in.max_depth = 4u;
        dp_in.max_fanout = 8u;
        if (auto* inv_m = lib_->findMaster("INV_X4")) {
            ecc::DualPolarityRepeater ir;
            ir.master = inv_m;
            ir.input_cap = 0.8f * scale.c_buf_typ;
            ir.intrinsic_delay = 0.30f * scale.d_fo4;
            ir.intrinsic_rise = 0.38f * scale.d_fo4;
            ir.intrinsic_fall = 0.22f * scale.d_fo4;
            ir.drive_res = 0.30f * scale.r_typ;
            ir.drive_res_rise = 0.40f * scale.r_typ;
            ir.drive_res_fall = 0.22f * scale.r_typ;
            ir.area = ecc::detail::area(inv_m);
            ir.is_inverter = true;
            dp_in.repeaters.push_back(ir);
        }
        if (auto* buf_m = lib_->findMaster("BUF_X4")) {
            ecc::DualPolarityRepeater br;
            br.master = buf_m;
            br.input_cap = scale.c_buf_typ;
            br.intrinsic_delay = 0.55f * scale.d_fo4;
            br.drive_res = 0.35f * scale.r_typ;
            br.area = ecc::detail::area(buf_m);
            br.is_inverter = false;
            dp_in.repeaters.push_back(br);
        }
        for (const char* sname : {"s0", "s1", "s2", "s3"}) {
            auto* s_inst = block_->findInst(sname);
            int lx = 0, ly = 0;
            s_inst->getLocation(lx, ly);
            ecc::DualPolarityLoad ld;
            ld.term = s_inst->findITerm("A");
            ld.x = lx;
            ld.y = ly;
            ld.capacitance = 3.0f * scale.c_typ;
            ld.required_slack = -5.0f * scale.d_fo4;
            ld.required_rise = -5.0f * scale.d_fo4;
            ld.required_fall = -2.0f * scale.d_fo4; // Strongly asymmetric R/F!
            dp_in.loads.push_back(ld);
        }
        const auto dp_res = ecc::VanGinneken::solveDualPolarity(dp_in, &ep_);
        ASSERT_TRUE(dp_res.valid);
        EXPECT_GE(dp_res.repeater_count, 1u);
    }
}

} // namespace
