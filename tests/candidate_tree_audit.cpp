// SPDX-License-Identifier: Apache-2.0
// White-box adapter to the internal tree builders. Only the standalone audit
// executable compiles this TU. Link its definitions instead of the archive member.
#include "repair/repeater_tree_opt.cpp"
#include "candidate_tree_audit.h"
#include "repair/hold_price.h"

namespace ecc::audit {
namespace {
struct TreeContext {
    RepairCommonOptions common;
    detail::DesignAnalysis analysis;
    detail::CellCandidates cells;
    LocalConeEvaluator evaluator;
    TreeContext(odb::dbBlock* b, sta::dbSta* s, est::EstimateParasitics* ep,
                RepairCommonOptions opts, const DesignConstraints& guards)
        : common(std::move(opts)), analysis(b, s, common, guards),
          cells(analysis, s, common),
          evaluator(b, s, &analysis, &cells, nullptr, ep, &common) {}
};
} // namespace
std::vector<TreeCandidate> treeCandidates(odb::dbBlock* b, sta::dbSta* sta,
                                          est::EstimateParasitics* ep,
                                          RepairCommonOptions common,
                                          DesignConstraints guards, double* frozen_hold_price_ps) {
    auto ctx = std::make_shared<TreeContext>(b, sta, ep, common, guards);
    auto tr = RepeaterTreeOpt::extractTree(b->findNet("q"), sta, ctx->analysis, guards);
    if (!tr)
        throw std::runtime_error("audit could not extract fixture tree");
    auto lib = buildRepeaterLibrary(ctx->analysis, sta);
    auto scale = ctx->analysis.techScale();
    const float band = 1.08f * scale.d_fo4;
    const unsigned fo = 16;
    double wc = ep->wireSignalCapacitance(sta->cmdScene()),
           wr = ep->wireSignalResistance(sta->cmdScene());
    std::vector<CandidateTopology> plans;
    auto one = [&](auto c) {
        if (c)
            plans.push_back(std::move(*c));
    };
    auto many = [&](auto cs) {
        for (auto& c : cs)
            plans.push_back(std::move(c));
    };
    auto& t = *tr;
    many(buildCriticalBranchBypass(t, lib, sta, fo, wc, scale, nullptr));
    one(buildDissolveDirect(t, lib, fo, fo, wc, scale, nullptr));
    one(buildInPlacePolaritySwap(t, lib, sta, fo, scale));
    one(buildParallelSingleStage(t, lib, fo, fo, band, wc, scale, nullptr));
    one(buildBalancedTree(t, lib, true, fo, fo, band, wc, scale, nullptr));
    one(buildBalancedTree(t, lib, false, fo, fo, band, wc, scale, nullptr));
    one(buildDualPolarityVg(t, lib, ctx->evaluator, fo, fo, wr, wc, scale, true));
    many(buildHierarchicalSuperSinkDp(t, lib, ctx->evaluator, fo, fo, wr, wc, scale,
                                      true));
    std::vector<TreeCandidate> result;
    for (auto& c : plans) {
        auto name = std::string(topologyName(c.kind));
        auto key = name + "#" + std::to_string(result.size()) +
                   "#nodes=" + std::to_string(c.plan.nodes.size());
        result.push_back(
            {name, key, [ctx, t, c, lib, frozen_hold_price_ps](double& frozen_ps) mutable {
                 auto& e = ctx->evaluator;
                 std::vector<odb::dbITerm*> pins;
                 for (auto& leaf : t.leaves)
                     pins.push_back(leaf.iterm);
                 std::vector<odb::dbNet*> nets = t.internal_nets;
                 nets.push_back(t.root_net);
                 std::vector<odb::dbNet*> inputs;
                 if (t.root_inst)
                     for (auto* p : t.root_inst->getITerms())
                         if (p->getIoType() == odb::dbIoType::INPUT && p->getNet())
                             inputs.push_back(p->getNet());
                 auto bound =
                     e.snapshotConeBoundary(pins, {}, inputs, true, t.root_inst);
                 auto before = e.measureFrozenCone(bound, nets, frozen_hold_price_ps != nullptr);
                 LocalConeEvaluator::TrialScope trial(e, nets);
                 std::vector<odb::dbInst*> reps;
                 bool ok;
                 // Keep detached objects live while reading the frozen boundary,
                 // as in production trials. Destroy them only on explicit commit.
                 if (c.kind == TopologyKind::CriticalBranchBypass)
                     ok = applyCriticalBypassInScope(t, c.bypass_tap_net,
                                                     c.bypass_leaves, c.plan, nullptr,
                                                     trial, e, {}, reps);
                 else if (c.kind == TopologyKind::InPlacePolaritySwap)
                     ok = applyInPlacePolaritySwapInScope(t, c.inplace_swaps,
                                                          c.inplace_retaps, nullptr,
                                                          trial, e, {}, reps, false);
                 else
                     ok = applyCandidateInScope(t, c.plan, nullptr, {}, trial, e, {},
                                                reps, false);
                 if (!ok)
                     return false;
                 trial.refreshLocal({}, false);
                 if (analyticSizeRepeaterTree(t, reps, trial, e, lib, true))
                     trial.refreshLocal({}, false);
                 auto after = trial.measureFrozen(bound, {}, frozen_hold_price_ps != nullptr);
                 frozen_ps = (after.cone_worst_slack - before.cone_worst_slack) * 1e12;
                 if (frozen_hold_price_ps)
                     *frozen_hold_price_ps = detail::vgHoldPrice(
                         before.hold_at_boundary, after.hold_at_boundary,
                         ctx->analysis.techScale().d_fo4) * 1e12;
                 if (c.kind == TopologyKind::InPlacePolaritySwap) {
                     auto* n = e.sta()->getDbNetwork();
                     for (auto* old : t.internal_repeaters)
                         if (std::find(reps.begin(), reps.end(), old) == reps.end())
                             e.sta()->deleteInstance(n->dbToSta(old));
                 } else if (c.kind != TopologyKind::CriticalBranchBypass)
                     finalizeDestroyedTreeObjects(t, e);
                 trial.commit();
                 return true;
             }});
    }
    return result;
}
} // namespace ecc::audit
