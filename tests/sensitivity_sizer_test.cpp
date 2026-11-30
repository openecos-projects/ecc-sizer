// SPDX-FileCopyrightText: 2026 ICT, CAS
// SPDX-License-Identifier: Apache-2.0

#include "repair/sensitivity.h"
#include "repair/setup.h"
#include "actions/netlist.h"
#include "actions/placement.h"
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

} // namespace
