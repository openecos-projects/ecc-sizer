// SPDX-License-Identifier: Apache-2.0
#include "sensitivity_fixture.h"
#include "candidate_tree_audit.h"
#include "repair/hold_price.h"
#include <cstdlib>
#include <functional>
#include <iomanip>
#include <iostream>
#include <map>
#include <sstream>
#include <unistd.h>

namespace {
namespace ops = ecc::setup_ops;
using ecc::detail::CellCandidates;
using ecc::detail::DesignAnalysis;
using ecc::detail::NetState;

struct Proposal {
    std::string op, net, key;
    double predicted_ps;
    std::function<bool()> apply;
    std::function<bool(double&)> apply_tree{};
};

class CandidateProbeTest : public SensitivitySizerTest {
  protected:
    std::vector<Proposal> proposals;
    ecc::RepairCommonOptions common;
    std::string watched;
    static constexpr double ps = 1e12;
    static constexpr double no_prediction = std::numeric_limits<double>::quiet_NaN();

    void input(const std::string& kind) {
        common.allow_sequential_resize = true;
        common.max_fanout = 16;
        std::string body;
        int loads = 4;
        bool late = false;
        if (kind == "fan" || kind == "wire" || kind == "longwire" || kind == "pin") {
            loads = kind == "fan" ? 12 : 4;
            body = "AOI22_X4 root(.A1(a),.A2(b),.B1(c),.B2(d),.ZN(n));";
            late = true;
        } else if (kind == "chain") {
            body = "DFF_X1 launch(.D(a),.CK(clk),.Q(q));"
                   "BUF_X1 g0(.A(q),.Z(u)); BUF_X1 g1(.A(u),.Z(v)); BUF_X1 "
                   "g2(.A(v),.Z(n));";
        } else if (kind == "tree" || kind == "large_tree") {
            loads = kind == "tree" ? 12 : 48;
            body = "DFF_X1 launch(.D(a),.CK(clk),.Q(q)); BUF_X4 r0(.A(q),.Z(u));"
                   "INV_X4 r1(.A(u),.ZN(v)); INV_X4 r2(.A(v),.ZN(w)); BUF_X4 "
                   "r3(.A(w),.Z(n));";
        } else if (kind == "logic") {
            body = "BUF_X4 latebuf(.A(a),.Z(q)); AND2_X2 root(.A1(q),.A2(b),.ZN(u));"
                   "AND2_X2 g0(.A1(u),.A2(c),.ZN(v)); INV_X2 g1(.A(v),.ZN(w)); INV_X2 "
                   "g2(.A(w),.ZN(n));";
            late = true;
        } else if (kind == "polarity") {
            loads = 6;
            body = "DFF_X1 launch(.D(a),.CK(clk),.Q(q)); BUF_X4 r0(.A(q),.Z(u)); "
                   "BUF_X4 r1(.A(u),.Z(v)); BUF_X4 r2(.A(u),.Z(n));";
        } else if (kind == "capture" || kind == "capture_x1") {
            body = "BUF_X1 weak(.A(a),.Z(u)); DFF_X2 cap(.D(u),.CK(clk),.Q(n),.QN(w)); "
                   "BUF_X1 spare(.A(w),.Z(open_q));";
            if (kind == "capture_x1")
                body.replace(body.find("DFF_X2"), 6, "DFF_X1");
            late = true;
        } else if (kind == "vt") {
            for (const char* vt : {"H", "L"})
                readLiberty(std::string(ECC_SIZER_TEST_DATA_DIR) + "/repair_vt_" + vt +
                            ".lib");
            ASSERT_TRUE(updateLib(lib_, std::string(ECC_SIZER_TEST_DATA_DIR) +
                                            "/repair_vt.lef"));
            common.vt_suffixes = {"_H", "_L"};
            body = "VTBUF_H root(.A(a),.Z(n));";
        } else {
            FAIL() << "unknown fixture " << kind;
        }
        std::ostringstream v;
        v << "module top(input clk,input a,input b,input c,input d";
        for (int i = 0; i < loads; ++i)
            v << ",output y" << i;
        v << "); wire n,q,u,v,w,open_q;" << body;
        for (int i = 0; i < loads; ++i) {
            const char* net = "n";
            if (kind == "tree" || kind == "large_tree")
                net = i < loads / 4       ? "u"
                      : i < loads / 2     ? "v"
                      : i < 3 * loads / 4 ? "w"
                                          : "n";
            if (kind == "polarity")
                net = i < 3 ? "v" : "n";
            v << "BUF_X" << (kind == "polarity" || i == 0 ? 4 : 16) << " s" << i
              << "(.A(" << net << "),.Z(y" << i << "));";
        }
        v << "endmodule";
        readInlineVerilog("audit_" + kind + "_" + std::to_string(getpid()), v.str());
        // Space instances on legal sites. Every candidate uses the same legalizer.
        auto* site = lib_->findMaster("BUF_X1")->getSite();
        int i = 0;
        for (auto* inst : block_->getInsts()) {
            inst->setLocation((5 + (i % 6) * 29) * site->getWidth(),
                              (1 + i / 6) * site->getHeight());
            ++i;
        }
        if (kind == "longwire") {
            const int w = site->getWidth(), h = site->getHeight();
            block_->setDieArea(odb::Rect(0, 0, 5000 * w, 20 * h));
            block_->setCoreArea(odb::Rect(0, 0, 5000 * w, 20 * h));
            for (int j = 0; j < 20; ++j)
                odb::dbRow::create(
                    block_, ("long_" + std::to_string(j)).c_str(), site, 200 * w, j * h,
                    j % 2 ? odb::dbOrientType::MX : odb::dbOrientType::R0,
                    odb::dbRowDir::HORIZONTAL, 4800, w);
            for (int j = 0; j < loads; ++j)
                block_->findInst(("s" + std::to_string(j)).c_str())
                    ->setLocation((3400 + 50 * j) * w, (j + 3) * h);
            for (auto* sc : sta_->scenes()) {
                ep_.setHWireSignalRC(sc, 8e6, 4e-10);
                ep_.setVWireSignalRC(sc, 8e6, 4e-10);
            }
        }
        if (kind == "wire" || kind == "fan") {
            block_->findInst("root")->setLocation(4 * site->getWidth(),
                                                  site->getHeight());
            for (int j = 0; j < loads; ++j)
                block_->findInst(("s" + std::to_string(j)).c_str())
                    ->setLocation((j == 0 ? 12 : 145 + (j % 3) * 15) * site->getWidth(),
                                  (2 + j) * site->getHeight());
        }
        // Use placed I/O pins so port wire deltas are included in post-edit RC.
        int pi = 0;
        for (auto* port : block_->getBTerms()) {
            auto* pin = odb::dbBPin::create(port);
            int px = port->getIoType() == odb::dbIoType::OUTPUT
                         ? block_->getCoreArea().xMax() - 100
                         : 0;
            int py = 200 + pi++ * 140;
            odb::dbBox::create(pin, block_->getTech()->findLayer("metal2"), px, py,
                               px + 100, py + 100);
            pin->setPlacementStatus(odb::dbPlacementStatus::PLACED);
        }
        ecc::legalizeRepairPlacement(block_, &dp_);
        for (int j = 0; j < loads; ++j) {
            // Fixed loads for tree extraction. Other fixtures allow side-load moves.
            if (kind == "tree" || kind == "large_tree" || kind == "polarity")
                block_->findInst(("s" + std::to_string(j)).c_str())
                    ->setPlacementStatus(odb::dbPlacementStatus::FIRM);
        }
        if (late) {
            auto* sdc = sta_->cmdMode()->sdc();
            sta_->setInputDelay(
                db_network_->dbToSta(block_->findBTerm(kind == "pin" ? "c" : "a")),
                sta::RiseFallBoth::riseFall(), sdc->findClock("clk"),
                sta::RiseFall::rise(), nullptr, false, false, sta::MinMaxAll::all(),
                true, kind.starts_with("capture") ? 0.78e-9f : 0.35e-9f, sdc);
        }
        refreshTiming();
        watched = (kind == "tree" || kind == "large_tree")
                      ? "y" + std::to_string(loads - 1)
                      : "y0";
        for (int j = 0; j < loads; ++j) {
            std::string port = "y" + std::to_string(j);
            dialPortSlack(port.c_str(), port == watched ? -0.25e-9f : 0.18e-9f);
        }
        refreshTiming();
    }

    std::array<double, 9> measure() {
        auto mx = sta::MinMax::max();
        auto mn = sta::MinMax::min();
        sta_->checkSlewsPreamble();
        sta_->checkCapacitancesPreamble(sta_->scenes());
        sta_->checkFanoutPreamble();
        double area = 0;
        for (auto* inst : block_->getInsts())
            area +=
                double(inst->getMaster()->getWidth()) * inst->getMaster()->getHeight();
        area /= std::pow(block_->getDbUnitsPerMicron(), 2);
        return {
            ps * sta_->slack(db_network_->dbToSta(block_->findBTerm(watched.c_str())),
                             sta::RiseFallBoth::riseFall(), sta_->scenes(), mx),
            ps * sta_->worstSlack(mx),
            ps * sta_->totalNegativeSlack(mx),
            ps * sta_->worstSlack(mn),
            ps * sta_->totalNegativeSlack(mn),
            double(sta_->maxSlewViolationCount()),
            double(sta_->maxCapacitanceViolationCount()),
            double(sta_->fanoutViolationCount(mx, sta_->modes())),
            area};
    }

    void collect() {
        DesignAnalysis analysis(block_, sta_.get(), common, runtime_.constraints);
        CellCandidates cells(analysis, sta_.get(), common);
        ecc::DesignMetrics dm;
        auto states = analysis.analyze(dm, true);
        std::unordered_map<odb::dbNet*, const NetState*> nets;
        std::unordered_map<odb::dbInst*, const NetState*> drivers;
        for (auto& st : states) {
            nets[st.net] = &st;
            if (st.driver)
                drivers[st.driver->getInst()] = &st;
        }
        ecc::detail::LoadDownsizePlanner planner(analysis, sta_.get(), states, common);
        ops::LogicTruthCache truth;
        ops::PinSymmetryCache sym;
        auto active = [](odb::dbObject*, float s) { return s; };
        auto* sta = sta_.get();
        const float floor = -ecc::detail::kInf;
        for (auto& st : states) {
            if (!st.driver)
                continue;
            const auto net = st.net->getName();
            auto add = [&](std::string op, auto moves, auto apply) {
                for (auto& m : moves)
                    proposals.push_back(
                        {op, net, m.action_key, m.active_slack_gain * ps,
                         [plan = m.plan, apply]() { return apply(plan); }});
            };
            auto buffers = [](const ecc::BufferTreePlan& p) {
                return ecc::applyBufferTree(p).insertions.size() == p.nodes.size();
            };
            add("PinSwap",
                ops::probePinSwapMoves(analysis, sym, sta, st, nets, drivers),
                [sta](auto& p) { return ops::applyPinSwap(sta, p); });
            add("CompoundPair",
                ops::probeCompoundPairMoves(analysis, cells, sta, st, nets, drivers,
                                            common, false, false),
                ops::applyCompoundPair);
            add("ChainResize",
                ops::probeChainResizeMoves(analysis, cells, sta, st, nets, drivers,
                                           active, common, false, floor),
                ops::applyChainResize);
            add("Unbuffer",
                ops::probeUnbufferMoves(analysis, cells, sta, st, nets, active, common,
                                        floor, true),
                [sta](auto& p) { return ops::applyUnbuffer(sta, p); });
            add("TreeRebuffer",
                ops::probeTreeRebufferMoves(analysis, cells, sta, st, nets, drivers,
                                            active, common, floor, false, false, true),
                [sta](auto& p) {
                    return ops::applyTreeRebuffer(sta, p, {}).insertions.size() ==
                           p.new_tree.nodes.size();
                });
            add("CloneGate",
                ops::probeCloneGateMoves(analysis, cells, sta, st, nets, drivers,
                                         active, common, floor),
                [sta](auto& p) {
                    return ops::applyCloneGate(sta, p, "audit_clone", "audit_net") !=
                           nullptr;
                });
            add("LogicRestructure",
                ops::probeLogicRestructureMoves(analysis, cells, truth, sta, st, nets,
                                                drivers, active, common, false, floor),
                [sta](auto& p) {
                    odb::dbInst* created = nullptr;
                    return ops::applyLogicRestructure(sta, p, "audit_logic", created);
                });
            add("GateMove",
                ops::probeGateMoveMoves(analysis, sta, st, nets, drivers, active,
                                        floor),
                [](auto& p) { return ops::applyGateMove(p, {}); });
            add("InverterPair",
                ops::probeInverterPairMoves(analysis, sta, st, drivers, active, common,
                                            floor),
                buffers);
            add("SplitLoad",
                ops::probeSplitLoadMoves(analysis, sta, st, active, common, floor),
                buffers);
            for (auto& m :
                 ops::probeVgRebufferMoves(analysis, cells, sta, &resizer_, st, nets,
                                           drivers, active, common, floor, 10)) {
                proposals.push_back(
                    {m.has_driver_resize ? "JointDapBuffer" : "GrBuffer", net,
                     m.action_key, m.active_slack_gain * ps,
                     [p = m.plan, buffers] { return buffers(p); }});
            }
            for (auto& m : ecc::detail::probeDriverSizingMoves(
                     analysis, cells, &planner, sta, st, nets, drivers, common, 0.0, 8,
                     false, false)) {
                const char* op = m.kind == ecc::detail::SizingOpKind::ZeroAreaVt
                                     ? "ZeroAreaVt"
                                 : m.kind == ecc::detail::SizingOpKind::SideLoadDownsize
                                     ? "SideLoadDownsize"
                                     : "DriverResize";
                proposals.push_back({op, net,
                                     m.inst->getName() + "=" + m.master->getName(),
                                     m.active_slack_gain * ps, [m] {
                                         if (!ecc::replaceCell({m.inst, m.master}))
                                             return false;
                                         for (auto [i, master] : m.companion_swaps)
                                             if (!ecc::replaceCell({i, master}))
                                                 return false;
                                         return true;
                                     }});
            }
        }
        std::vector<std::pair<sta::Vertex*, float>> ends;
        for (auto* ep : sta->endpoints()) {
            auto s = sta->slack(ep, sta::RiseFallBoth::riseFall(), sta->scenes(),
                                sta::MinMax::max());
            if (s < 0)
                ends.emplace_back(ep, s);
        }
        for (auto& m : ops::probeEndpointFFMoves(analysis, cells, sta, ends, nets,
                                                 common, 0, floor, false))
            proposals.push_back({"EndpointFF", m.data_net->getName(), m.action_key,
                                 m.active_slack_gain * ps,
                                 [m] { return ecc::replaceCell({m.inst, m.master}); }});
    }

    void oracle(const std::string& scenario) {
        if (scenario == "chain") {
            // Enumerate the entire Nangate BUF ladder at each of the three named
            // stages.
            std::vector<odb::dbMaster*> masters;
            for (auto* m : lib_->getMasters())
                if (m->getName().starts_with("BUF_X"))
                    masters.push_back(m);
            std::sort(masters.begin(), masters.end(),
                      [](auto* a, auto* b) { return a->getName() < b->getName(); });
            for (auto* a : masters)
                for (auto* b : masters)
                    for (auto* c : masters) {
                        const auto key =
                            a->getName() + "," + b->getName() + "," + c->getName();
                        proposals.push_back(
                            {"OracleChain", "n", key, no_prediction, [=, this] {
                                 return ecc::replaceCell({block_->findInst("g0"), a}) &&
                                        ecc::replaceCell({block_->findInst("g1"), b}) &&
                                        ecc::replaceCell({block_->findInst("g2"), c});
                             }});
                    }
        }
        if (scenario == "wire") {
            auto* net = block_->findNet("n");
            auto* site = lib_->findMaster("BUF_X1")->getSite();
            proposals.push_back(
                {"OracleBuffer", "n", "keep", no_prediction, [] { return true; }});
            // All 15 nonempty subsets, three trial sites plus the actual root site, all
            // BUF/CLKBUF sizes, no driver swap.
            std::vector<odb::dbMaster*> masters;
            for (auto* master : lib_->getMasters())
                if (master->getName().starts_with("BUF_X") ||
                    master->getName().starts_with("CLKBUF_X"))
                    masters.push_back(master);
            for (int mask = 1; mask < 16; mask++)
                for (int x : {-1, 25, 85, 145})
                    for (auto* master : masters) {
                        ecc::BufferTreePlan p;
                        p.net = net;
                        ecc::BufferTreeNode node;
                        node.master = master;
                        node.location = {x * site->getWidth(), 9 * site->getHeight()};
                        if (x < 0)
                            block_->findInst("root")->getLocation(node.location.x,
                                                                  node.location.y);
                        for (int j = 0; j < 4; j++)
                            if (mask & (1 << j))
                                node.loads.push_back(
                                    block_->findInst(("s" + std::to_string(j)).c_str())
                                        ->findITerm("A"));
                        p.nodes.push_back(node);
                        proposals.push_back(
                            {"OracleBuffer", "n",
                             std::to_string(mask) + "," + std::to_string(x) + "," +
                                 master->getName(),
                             no_prediction, [p] {
                                 return ecc::applyBufferTree(p).insertions.size() == 1;
                             }});
                    }
        }
    }
    // Force exactly one ECO from a fresh fixture, then evaluate the legalized design.
    void commitAndRefresh(Proposal& proposal) {
        ecc::EcoTransaction tx(block_);
        double frozen_ps = no_prediction;
        ASSERT_TRUE(proposal.apply_tree ? proposal.apply_tree(frozen_ps)
                                        : proposal.apply());
        tx.commit();
        if (std::isfinite(frozen_ps))
            proposal.predicted_ps = frozen_ps;
        ecc::legalizeRepairPlacement(block_, &dp_);
        refreshTiming();
        dp_.checkPlacement(false);
        db_network_->checkAxioms();
    }
};

TEST_F(CandidateProbeTest, IndependentPlacementSta) {
    auto env = [](const char* key) {
        const char* s = std::getenv(key);
        return std::string(s ? s : "");
    };
    const auto kind = env("ECC_AUDIT_FIXTURE");
    const auto which = env("ECC_AUDIT_PICK");
    if (kind.empty())
        GTEST_SKIP() << "Run scripts/audit_operator_candidates.py to select a fixture";
    ASSERT_NO_FATAL_FAILURE(input(kind == "tree_portfolio"       ? "tree"
                                  : kind == "large_portfolio"    ? "large_tree"
                                  : kind == "polarity_portfolio" ? "polarity"
                                                                 : kind));
    auto baseline = measure();
    ASSERT_LT(baseline[0], -200);
    if (!kind.ends_with("_portfolio")) {
        collect();
        oracle(kind);
    } else {
        for (auto& c : ecc::audit::treeCandidates(block_, sta_.get(), &ep_, common,
                                                  runtime_.constraints)) {
            proposals.push_back(
                {"RT/" + c.name, "q", c.key, no_prediction, {}, c.apply});
        }
    }
    // Stable ordering across independent fixture instances, even if an operator uses a
    // hash table.
    std::stable_sort(proposals.begin(), proposals.end(), [](auto& a, auto& b) {
        return std::tie(a.op, a.net, a.key) < std::tie(b.op, b.net, b.key);
    });
    std::cout << std::setprecision(12);
    for (size_t i = 0; i < proposals.size(); ++i) {
        auto& p = proposals[i];
        if (which == "list") {
            std::cout << "AUDIT_PLAN\t" << i << '\t' << p.op << '\t' << p.net << '\t'
                      << p.key << '\t' << p.predicted_ps << '\n';
            continue;
        }
        if (which != std::to_string(i))
            continue;
        ASSERT_NO_FATAL_FAILURE(commitAndRefresh(p));
        auto after = measure();
        std::cout << "AUDIT_MEASURE\t" << i << '\t' << p.op << '\t' << p.net << '\t'
                  << p.key << '\t' << p.predicted_ps;
        for (auto s : baseline)
            std::cout << '\t' << s;
        for (auto s : after)
            std::cout << '\t' << s;
        std::cout << '\n';
        return;
    }
    ASSERT_EQ(which, "list");
}

// Each process evaluates exactly one candidate from a fresh copy of the input.
TEST_F(CandidateProbeTest, IndependentTreeRoiPolicy) {
    const char* fixture = std::getenv("ECC_ROI_TREE");
    if (!fixture)
        GTEST_SKIP() << "Run scripts/audit_tree_roi.py";
    ASSERT_NO_FATAL_FAILURE(input(fixture));
    auto* sta = sta_.get();
    auto* sdc = sta->cmdMode()->sdc();
    std::vector<sta::Pin*> ports;
    for (auto* port : block_->getBTerms())
        if (port->getIoType() == odb::dbIoType::OUTPUT)
            ports.push_back(db_network_->dbToSta(port));
    ASSERT_FALSE(ports.empty());
    auto setMin = [&](sta::Pin* pin, float value) {
        sta->setOutputDelay(pin, sta::RiseFallBoth::riseFall(), sdc->findClock("clk"),
                            sta::RiseFall::rise(), nullptr, false, false,
                            sta::MinMaxAll::min(), false, value, sdc);
    };
    auto holdSlacks = [&] {
        std::vector<float> slacks;
        for (auto* pin : ports)
            slacks.push_back(sta->slack(pin, sta::RiseFallBoth::riseFall(),
                                        sta->scenes(), sta::MinMax::min()));
        return slacks;
    };
    // Place each observed output at the requested initial hold slack.
    for (auto* pin : ports)
        setMin(pin, 0);
    refreshTiming();
    const auto at_zero = holdSlacks();
    const char* profile = std::getenv("ECC_ROI_PROFILE");
    const char* index = std::getenv("ECC_ROI_INDEX");
    ASSERT_NE(profile, nullptr);
    ASSERT_NE(index, nullptr);
    const std::string mode(profile);
    ASSERT_TRUE(mode == "ample" || mode == "tight" || mode == "one_tight");
    std::vector<double> reserves;
    const auto* critical_port = db_network_->dbToSta(block_->findBTerm(watched.c_str()));
    for (size_t i = 0; i < ports.size(); ++i) {
        const bool tight = mode == "tight" ||
                           (mode == "one_tight" && ports[i] == critical_port);
        reserves.push_back(tight ? 1.0 : (mode == "one_tight" ? 600.0 : 60.0));
        setMin(ports[i], reserves.back() / ps - at_zero[i]);
    }
    refreshTiming();
    auto hold_before = holdSlacks();
    for (size_t i = 0; i < ports.size(); ++i)
        ASSERT_NEAR(hold_before[i] * ps, reserves[i], 0.1);
    DesignAnalysis analysis(block_, sta, common, runtime_.constraints);
    const auto& scale = analysis.techScale();
    auto netlistCost = [&] {
        double cost = 0;
        for (auto* inst : block_->getInsts()) {
            auto* master = inst->getMaster();
            cost += 0.25 * ecc::detail::area(master) / scale.a_typ_dbu2 +
                    0.06 * DesignAnalysis::cellLeakage(db_network_->libertyCell(
                               db_network_->dbToSta(master))) / scale.l_typ_w;
        }
        return cost;
    };
    double frozen_hold = 0;
    auto candidates = ecc::audit::treeCandidates(block_, sta, &ep_, common,
                                                  runtime_.constraints, &frozen_hold);
    const int pick = std::stoi(index);
    if (pick < 0) {
        std::cout << "TREE_COUNT " << candidates.size() << '\n';
        return;
    }
    ASSERT_LT(static_cast<size_t>(pick), candidates.size());
    const auto before = measure();
    const double original_cost = netlistCost();
    auto& candidate = candidates.at(pick);
    double frozen_setup = 0;
    ecc::EcoTransaction tx(block_);
    ASSERT_TRUE(candidate.apply(frozen_setup));
    const double denominator = ecc::detail::costDenominator(netlistCost() - original_cost);
    tx.commit();
    ecc::legalizeRepairPlacement(block_, &dp_);
    refreshTiming();
    dp_.checkPlacement(false);
    db_network_->checkAxioms();
    auto after = measure();
    double actual_hold = ecc::detail::vgHoldPrice(hold_before, holdSlacks(), scale.d_fo4) * ps;
    std::cout << std::setprecision(12) << "TREE_ROI\t" << candidate.key << '\t'
              << denominator << '\t' << frozen_setup << '\t' << frozen_hold << '\t'
              << after[1] - before[1] << '\t' << actual_hold;
    for (int i : {2,3,4,5,6,7,8})
        std::cout << '\t' << after[i] - before[i];
    std::cout << '\n';
}

// These reference cuts come from independent enumeration, not from probe scores.
// Fixture-specific numerical tolerances are 0.1 ps and 0.001 um^2.
struct ReferenceCut {
    const char* name;
    const char* fixture;
    const char* op;
    const char* key;
    double wns, tns, hold, area;
};
class CandidateReferenceTest : public CandidateProbeTest,
                               public ::testing::WithParamInterface<ReferenceCut> {};

TEST_P(CandidateReferenceTest, CommittedReference) {
    const auto& e = GetParam();
    ASSERT_NO_FATAL_FAILURE(input(e.fixture));
    oracle(e.fixture);
    auto p = std::find_if(proposals.begin(), proposals.end(), [&](const auto& v) {
        return v.op == e.op && v.net == "n" && v.key == e.key;
    });
    ASSERT_NE(p, proposals.end()) << e.key;
    const auto before = measure();
    ASSERT_NO_FATAL_FAILURE(commitAndRefresh(*p));
    const auto after = measure();
    EXPECT_NEAR(after[1] - before[1], e.wns, 0.1);
    EXPECT_NEAR(after[2] - before[2], e.tns, 0.1);
    EXPECT_NEAR(after[3] - before[3], e.hold, 0.1);
    EXPECT_NEAR(after[4] - before[4], 0.0, 0.1);
    for (size_t i = 5; i < 8; ++i)
        EXPECT_EQ(after[i], before[i]);
    EXPECT_NEAR(after[8] - before[8], e.area, 0.001);
}

INSTANTIATE_TEST_SUITE_P(
    Nangate45, CandidateReferenceTest,
    ::testing::Values(ReferenceCut{"ChainMaxWns", "chain", "OracleChain",
                                   "BUF_X4,BUF_X8,BUF_X16", 100.823, 100.823, 0.0,
                                   9.576},
                      ReferenceCut{"ChainAreaLimited", "chain", "OracleChain",
                                   "BUF_X2,BUF_X4,BUF_X16", 99.432, 99.432, 0.0, 7.182},
                      ReferenceCut{"BufferMaxWns", "wire", "OracleBuffer",
                                   "14,-1,CLKBUF_X1", 55.587, -42.792, -25.546, 0.798},
                      ReferenceCut{"BufferGuarded", "wire", "OracleBuffer",
                                   "15,-1,BUF_X8", 19.096, 19.096, 5.995, 3.458}),
    [](const ::testing::TestParamInfo<ReferenceCut>& p) { return p.param.name; });

// Use the highest predicted candidate on the target net. Better future solutions
// pass without having to reproduce the old master names, score, or search order.
class ProductionCandidateTest : public CandidateProbeTest {};
// Compare the two decoded plans, including full re-estimation after legal placement,
// at two real min-delay constraints. Reuse only baseline nets/pins across trials.
TEST_F(ProductionCandidateTest, VgPairTradesHoldHeadroomForSetup) {
    ASSERT_NO_FATAL_FAILURE(input("wire"));
    auto* sta = sta_.get();
    auto* sdc = sta->cmdMode()->sdc();
    auto* root = block_->findNet("n");
    for (bool tight : {false, true}) {
        if (tight) {
            for (int i = 0; i < 4; ++i) {
                auto* pin = db_network_->dbToSta(
                    block_->findBTerm(("y" + std::to_string(i)).c_str()));
                sta->setOutputDelay(pin, sta::RiseFallBoth::riseFall(),
                                    sdc->findClock("clk"), sta::RiseFall::rise(),
                                    nullptr, false, false, sta::MinMaxAll::min(), false,
                                    -55e-12f, sdc);
            }
            refreshTiming();
        }
        DesignAnalysis analysis(block_, sta, common, runtime_.constraints);
        CellCandidates cells(analysis, sta, common);
        ecc::DesignMetrics dm;
        auto states = analysis.analyze(dm, true);
        std::unordered_map<odb::dbNet*, const NetState*> nets;
        std::unordered_map<odb::dbInst*, const NetState*> drivers;
        for (const auto& st : states) {
            nets[st.net] = &st;
            if (st.driver)
                drivers[st.driver->getInst()] = &st;
        }
        ASSERT_TRUE(nets.contains(root));
        const auto plans = ops::probeVgRebufferMoves(
            analysis, cells, sta, &resizer_, *nets.at(root), nets, drivers,
            [](odb::dbObject*, float s) { return s; }, common, -ecc::detail::kInf, 10,
            nullptr, true);
        ASSERT_EQ(plans.size(), 2u);
        ASSERT_FALSE(plans[1].has_driver_resize);
        ASSERT_EQ(plans[1].buffer_count, 1u);
        auto hold = [&] {
            std::vector<float> slacks;
            for (int i = 0; i < 4; ++i)
                slacks.push_back(sta->slack(db_network_->dbToSta(block_->findBTerm(
                                                ("y" + std::to_string(i)).c_str())),
                                            sta::RiseFallBoth::riseFall(),
                                            sta->scenes(), sta::MinMax::min()));
            return slacks;
        };
        auto before = measure();
        auto original = hold();
        ecc::LocalConeEvaluator local(block_, sta, &analysis, &cells, nullptr, &ep_,
                                      &common);
        std::vector<odb::dbITerm*> sinks;
        for (auto* it : root->getITerms())
            if (it->getIoType() == odb::dbIoType::INPUT)
                sinks.push_back(it);
        double roi[2], frozen_roi[2];
        for (unsigned i = 0; i < 2; ++i) {
            auto boundary = local.snapshotConeBoundary(sinks, {});
            auto local_before = local.measureFrozenCone(boundary, {root}, true);
            ASSERT_EQ(local_before.hold_at_boundary.size(), sinks.size());
            ecc::EcoTransaction tx(block_);
            auto edit = ecc::applyBufferTree(plans[i].plan);
            ASSERT_EQ(edit.insertions.size(), plans[i].buffer_count);
            ecc::legalizeRepairPlacement(block_, &dp_);
            refreshTiming();
            auto after = measure();
            const auto& scale = analysis.techScale();
            const double cost =
                ecc::detail::vgHoldPrice(original, hold(), scale.d_fo4) * ps;
            const double norm_cost = 0.25 * plans[i].added_area / scale.a_typ_dbu2 +
                                     0.06 * plans[i].added_leakage / scale.l_typ_w;
            roi[i] = ecc::detail::vgNetRoi(after[1] - before[1], cost, norm_cost, 1.0);
            const auto local_after = local.measureFrozenCone(boundary, {root}, true);
            auto frozen_cost = ecc::detail::vgHoldPrice(local_before.hold_at_boundary,
                                                        local_after.hold_at_boundary,
                                                        scale.d_fo4) * ps;
            auto frozen_gain = (local_after.cone_worst_slack -
                                local_before.cone_worst_slack) * ps;
            frozen_roi[i] = ecc::detail::vgNetRoi(frozen_gain, frozen_cost, norm_cost, 1.0);
            std::cout << "VG_CHECK tight=" << tight << " index=" << i
                      << " before_hold=" << before[3] << " after_hold=" << after[3]
                      << " probe=" << plans[i].active_slack_gain * ps
                      << " frozen_gain=" << frozen_gain << " frozen_cost=" << frozen_cost
                      << " frozen_roi=" << frozen_roi[i]
                      << " setup=" << after[1] - before[1] << " cost=" << cost
                      << " roi=" << roi[i] << '\n';
            EXPECT_GT(after[1] - before[1], 18.9);
            tx.rollback();
            refreshTiming();
            EXPECT_NEAR(measure()[1], before[1], 0.1);
            EXPECT_NEAR(measure()[3], before[3], 0.1);
        }
        EXPECT_GT(roi[tight], roi[!tight]);
        EXPECT_GT(frozen_roi[tight], frozen_roi[!tight]);
    }
}

TEST_F(ProductionCandidateTest, ChainResizeUnderAreaBudget) {
    ASSERT_NO_FATAL_FAILURE(input("chain"));
    collect();
    Proposal* best = nullptr;
    for (auto& p : proposals)
        if (p.op == "ChainResize" && p.net == "n" &&
            (!best || p.predicted_ps > best->predicted_ps))
            best = &p;
    ASSERT_NE(best, nullptr);
    const auto before = measure();
    ASSERT_NO_FATAL_FAILURE(commitAndRefresh(*best));
    const auto after = measure();
    EXPECT_GE(after[1] - before[1], 99.432 - 0.1);
    EXPECT_LE(after[8] - before[8], 7.182 + 0.001);
    for (size_t i = 2; i < 5; ++i)
        EXPECT_GE(after[i] - before[i], -0.1);
    for (size_t i = 5; i < 8; ++i)
        EXPECT_LE(after[i], before[i]);
}

TEST_F(ProductionCandidateTest, SplitLoadIsolatesSideLoads) {
    ASSERT_NO_FATAL_FAILURE(input("wire"));
    collect();
    Proposal* best = nullptr;
    for (auto& p : proposals)
        if (p.op == "SplitLoad" && p.net == "n" &&
            (!best || p.predicted_ps > best->predicted_ps))
            best = &p;
    ASSERT_NE(best, nullptr);
    const auto before = measure();
    ASSERT_NO_FATAL_FAILURE(commitAndRefresh(*best));
    const auto after = measure();
    EXPECT_GE(after[1] - before[1], 54.483 - 0.1);
    EXPECT_GE(after[2] - before[2], 54.483 - 0.1);
    for (size_t i = 5; i < 8; ++i)
        EXPECT_LE(after[i], before[i]);
    // Bound the observed hold trade-off while allowing a better future solution.
    EXPECT_GE(after[3] - before[3], -25.065 - 0.1);
    EXPECT_GE(after[4] - before[4], -0.1);
}
} // namespace
