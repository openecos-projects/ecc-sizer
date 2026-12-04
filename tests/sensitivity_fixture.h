// SPDX-FileCopyrightText: 2026 ICT, CAS
// SPDX-License-Identifier: Apache-2.0

#pragma once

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

} // namespace
