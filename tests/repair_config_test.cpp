// SPDX-FileCopyrightText: 2026 ICT, CAS
// SPDX-License-Identifier: Apache-2.0
#include "repair/config.h"

#include <filesystem>
#include <fstream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <unistd.h>
#include "gtest/gtest.h"

namespace {
std::string serialized(const ecc::RepairConfig& config)
{
  std::ostringstream out;
  config.write(out);
  return out.str();
}
TEST(RepairConfig, PathSectionAndValidation) {
  ecc::RepairConfig config;
  std::istringstream input("[buffer.path]\nplacement=final\nverification=final\n");
  config.read(input);
  EXPECT_FALSE(config.buffer.path.max_trials);
  EXPECT_EQ(config.buffer.path.gain_scope, ecc::PathGainScope::Global);
  EXPECT_DOUBLE_EQ(config.buffer.path.min_relative_improvement, 0);
  EXPECT_EQ(config.buffer.path.placement, ecc::PathPlacement::Final);
  EXPECT_EQ(config.buffer.path.verification, ecc::PathVerification::Final);
  EXPECT_THROW(config.set("buffer.path.min_improvement_ns", "1e100"), std::invalid_argument);
}

TEST(RepairConfig, PathUnlimitedBudgetsPreserveZeroAreaConstraint)
{
  ecc::RepairConfig config;
  config.set("buffer.path.max_trials", "unlimited");
  config.set("buffer.path.max_area_growth", "unlimited");
  EXPECT_NE(serialized(config).find("buffer.path.max_trials=unlimited\n"),
            std::string::npos);
  EXPECT_NE(serialized(config).find("buffer.path.max_area_growth=unlimited\n"),
            std::string::npos);
  EXPECT_THROW(config.set("buffer.path.max_area_growth", "-0.5"),
               std::invalid_argument);
  EXPECT_NO_THROW(config.set("buffer.path.max_area_growth", "0"));
  for (const auto* key : {"buffer.path.max_trials", "buffer.path.max_refreshes",
                          "buffer.path.search_patience", "buffer.path.max_area_growth",
                          "setup.max_trials", "setup.max_area_growth"}) {
    config.set(key, "unlimited");
    EXPECT_NE(serialized(config).find(std::string(key) + "=unlimited\n"), std::string::npos);
    config.set(key, "0");
    EXPECT_NE(serialized(config).find(std::string(key) + "=0\n"), std::string::npos);
  }
  EXPECT_THROW(config.set("buffer.path.max_area_growth", "-1"), std::invalid_argument);
  config.set("buffer.path.min_relative_improvement", "0.001");
  EXPECT_NE(serialized(config).find("buffer.path.min_relative_improvement="),
            std::string::npos);
  for(const auto* value : {"-0.1", "1.1", "nan", "inf"})
    EXPECT_THROW(config.set("buffer.path.min_relative_improvement", value),
                 std::invalid_argument);
}

TEST(RepairConfig, PathPlacementModeRoundTripsAndRejectsUnknownModes)
{
  ecc::RepairConfig config;
  EXPECT_EQ(config.pathOptions().placement, ecc::PathPlacement::Trial);
  config.set("buffer.path.placement", "final");
  EXPECT_EQ(config.pathOptions().placement, ecc::PathPlacement::Final);
  EXPECT_NE(serialized(config).find("buffer.path.placement=final\n"), std::string::npos);
  EXPECT_THROW(config.set("buffer.path.placement", "off"), std::invalid_argument);
}

TEST(RepairConfig, PathGainScopesRoundTrip)
{
  for(const auto* scope : {"global", "current_global", "endpoints"}) {
    ecc::RepairConfig config;
    config.set("buffer.path.gain_scope", scope);
    EXPECT_NE(serialized(config).find(std::string("buffer.path.gain_scope=") + scope + "\n"),
              std::string::npos);
  }
  ecc::RepairConfig config;
  EXPECT_THROW(config.set("buffer.path.gain_scope", "unknown"), std::invalid_argument);
}

TEST(RepairConfig, PathSearchPatienceIsOptionalAndRoundTrips)
{
  ecc::RepairConfig config;
  EXPECT_EQ(config.pathOptions().search_patience, 32u);
  EXPECT_DOUBLE_EQ(config.pathOptions().progress_fraction, .05);
  config.set("buffer.path.search_patience", "unlimited");
  EXPECT_FALSE(config.pathOptions().search_patience);
  config.set("buffer.path.search_patience", "32");
  EXPECT_EQ(config.pathOptions().search_patience, 32u);
  EXPECT_NE(serialized(config).find("buffer.path.search_patience=32\n"), std::string::npos);
  for(const auto* value : {"-1", "1.5", "nan", "2147483648"})
    EXPECT_THROW(config.set("buffer.path.search_patience", value), std::invalid_argument);
  config.set("buffer.path.search_patience", "0");
  EXPECT_EQ(config.pathOptions().search_patience, 0u);
  config.set("buffer.path.progress_fraction", "0.01");
  EXPECT_DOUBLE_EQ(config.pathOptions().progress_fraction, .01);
  EXPECT_NE(serialized(config).find("buffer.path.progress_fraction=0.01\n"),
            std::string::npos);
  for (const auto* value : {"-0.1", "1.1", "nan", "inf"}) {
    EXPECT_THROW(config.set("buffer.path.progress_fraction", value),
                 std::invalid_argument);
  }
  config.set("buffer.path.min_improvement_ns", "0");
  EXPECT_FLOAT_EQ(config.pathOptions().min_improvement, 0);
}

TEST(RepairConfig, PbbiConfigurationRoundTripsAndSharesInsertionBudget)
{
  ecc::RepairConfig config;
  config.set("buffer.pbbi.max_paths", "8");
  config.set("buffer.pbbi.max_frontier", "unlimited");
  config.set("buffer.max_inserted_buffers", "0");
  EXPECT_EQ(config.pbbiOptions().max_paths, 8u);
  EXPECT_FALSE(config.pbbiOptions().max_frontier);
  EXPECT_EQ(config.pbbiOptions().max_buffers, 0u);
  EXPECT_NE(serialized(config).find("buffer.pbbi.max_frontier=unlimited\n"), std::string::npos);
  EXPECT_THROW(config.set("buffer.pbbi.max_paths", "0"), std::invalid_argument);
  EXPECT_THROW(config.set("buffer.pbbi.max_frontier", "3"), std::invalid_argument);
}

TEST(RepairConfig, PathVerificationModeRoundTrips)
{
  ecc::RepairConfig config;
  EXPECT_EQ(config.pathOptions().verification, ecc::PathVerification::Trial);
  config.set("buffer.path.verification", "final");
  EXPECT_EQ(config.pathOptions().verification, ecc::PathVerification::Final);
  EXPECT_NE(serialized(config).find("buffer.path.verification=final\n"), std::string::npos);
  EXPECT_THROW(config.set("buffer.path.verification", "off"), std::invalid_argument);
}

TEST(RepairConfig, PathFeedbackControlsRoundTripWithoutChangingAcceptance)
{
  ecc::RepairConfig config;
  const auto before = config.pathOptions();
  for(const auto* key : {"buffer.path.failure_cache", "buffer.path.calibrate",
                         "buffer.path.diversify"}) {
    config.set(key, "false");
    EXPECT_NE(serialized(config).find(std::string(key) + "=false\n"), std::string::npos);
    EXPECT_THROW(config.set(key, "invalid"), std::invalid_argument);
  }
  const auto options = config.pathOptions();
  EXPECT_FALSE(options.failure_cache);
  EXPECT_FALSE(options.calibrate);
  EXPECT_FALSE(options.diversify);
  EXPECT_FALSE(options.adaptive_search);
  EXPECT_FALSE(options.endpoint_coverage);
  EXPECT_FALSE(options.group_schedule);
  EXPECT_TRUE(options.timing_precheck);
  for(const auto* key : {"buffer.path.adaptive_search", "buffer.path.timing_precheck",
                         "buffer.path.endpoint_coverage", "buffer.path.group_schedule"}) {
    config.set(key, "true");
    EXPECT_NE(serialized(config).find(std::string(key) + "=true\n"), std::string::npos);
    config.set(key, "false");
    EXPECT_NE(serialized(config).find(std::string(key) + "=false\n"), std::string::npos);
    EXPECT_THROW(config.set(key, "invalid"), std::invalid_argument);
  }
  EXPECT_EQ(options.min_improvement, before.min_improvement);
  EXPECT_EQ(options.min_relative_improvement, before.min_relative_improvement);
  config.set("buffer.path.incremental_analysis", "true");
  EXPECT_TRUE(config.pathOptions().incremental_analysis);
  EXPECT_NE(serialized(config).find("buffer.path.incremental_analysis=true\n"), std::string::npos);
  EXPECT_THROW(config.set("buffer.path.incremental_analysis", "invalid"), std::invalid_argument);
  config.set("buffer.path.reuse_rejections", "true");
  EXPECT_TRUE(config.pathOptions().reuse_rejections);
  EXPECT_NE(serialized(config).find("buffer.path.reuse_rejections=true\n"), std::string::npos);
  EXPECT_THROW(config.set("buffer.path.reuse_rejections", "invalid"), std::invalid_argument);
  config.set("buffer.path.incremental_parasitics", "true");
  EXPECT_TRUE(config.pathOptions().incremental_parasitics);
  EXPECT_NE(serialized(config).find("buffer.path.incremental_parasitics=true\n"), std::string::npos);
  EXPECT_THROW(config.set("buffer.path.incremental_parasitics", "invalid"), std::invalid_argument);
}

TEST(RepairConfig, SharesCommonConstraintsAndRuntimeHooks)
{
  ecc::RepairConfig config;
  config.set("common.max_fanout", "12");
  config.set("common.actions", "buffer,load_downsize");
  config.set("setup.max_trials", "3");
  config.set("setup.skip_duplicate_trials", "false");
  config.set("setup.defer_rollback_refresh", "false");
  config.set("buffer.path.max_paths", "5");
  config.set("buffer.path.max_candidates", "3");
  config.set("buffer.path.max_trials", "4");
  config.set("buffer.path.batch_size", "3");
  config.set("buffer.path.fanout_repair", "false");
  config.set("buffer.path.recovery", "false");
  config.set("buffer.path.tree_candidates", "false");
  config.set("buffer.path.gain_scope", "global");
  EXPECT_THROW(config.set("buffer.path.gain_scope", "unknown"), std::invalid_argument);
  config.set("buffer.path.max_refreshes", "16");
  config.set("buffer.path.max_area_growth", "0.1");
  config.set("common.actions", "buffer");
  config.set("common.load_downsize_slack_margin_ns", "0.01");
  config.set("drv.max_load_downsizes_per_pass", "3");
  config.set("common.vt_suffixes", "_R,_L,_SL");
  config.set("power.objective", "total");
  config.set("power.slack_margin_ns", "0.02");
  config.set("buffer.vg.backend", "cuda");
  config.set("buffer.vg.cuda_max_memory_mb", "256");
  config.set("buffer.vg.max_group_loads", "4");
  config.set("buffer.vg.min_gain", "0.25");
  config.set("buffer.vg.require_drv_non_regression", "false");
  config.set("buffer.max_inserted_buffers", "9");
  config.set("buffer.gobi.max_nets", "3");
  auto power = config.powerOptions();
  EXPECT_EQ(power.objective, ecc::PowerObjective::Total);
  EXPECT_FLOAT_EQ(power.slack_margin, 2e-11f);
  EXPECT_EQ(power.common.vt_suffixes.size(), 3);
  config.drv.max_passes = 2;
  auto setup = config.setupOptions();
  const auto path = config.pathOptions();
  EXPECT_EQ(setup.common.max_fanout, 12);
  EXPECT_FALSE(path.fanout_repair);
  EXPECT_FALSE(path.recovery);
  EXPECT_FALSE(path.tree_candidates);
  EXPECT_EQ(path.gain_scope, ecc::PathGainScope::Global);
  EXPECT_FALSE(setup.common.actions.resize);
  EXPECT_FALSE(setup.common.actions.load_downsize);
  EXPECT_FLOAT_EQ(setup.common.load_downsize_slack_margin, 1e-11f);
  EXPECT_EQ(config.drv.max_load_downsizes_per_pass, 3);
  EXPECT_EQ(setup.max_trials, 3);
  EXPECT_FALSE(setup.skip_duplicate_trials);
  EXPECT_FALSE(setup.defer_rollback_refresh);
  EXPECT_EQ(path.max_paths, 5u);
  EXPECT_EQ(path.max_candidates, 3u);
  EXPECT_EQ(path.max_trials, 4u);
  EXPECT_EQ(path.batch_size, 3u);
  EXPECT_EQ(path.max_refreshes, 16u);
  EXPECT_EQ(path.max_inserted_buffers, 9u);
  ASSERT_TRUE(path.max_area_growth);
  EXPECT_DOUBLE_EQ(*path.max_area_growth, 0.1);
  EXPECT_EQ(setup.max_passes, ecc::SetupRepairSettings{}.max_passes);
  EXPECT_EQ(config.vgOptions().max_buffers, 9u);
  EXPECT_EQ(config.buffer.vg.backend, ecc::VgBackend::Cuda);
  EXPECT_EQ(config.buffer.vg.cuda_max_memory_mb, 256u);
  EXPECT_EQ(config.buffer.vg.max_group_loads, 4u);
  EXPECT_FLOAT_EQ(config.buffer.vg.min_gain, 0.25f);
  EXPECT_FALSE(config.buffer.vg.require_drv_non_regression);
  EXPECT_EQ(config.buffer.max_inserted_buffers, 9u);
  EXPECT_EQ(config.buffer.gobi.max_nets, 3u);
}
TEST(RepairConfig, SectionsUnitsAndRoundTrip)
{
  ecc::RepairConfig config;
  std::istringstream input(
      "# comment\n[setup]\nmax_passes = 3\nmin_improvement_ns = 0.002\n"
      "[runtime]\nsta_threads = 2\n[common]\nmargin=0.15 # margin\n"
      "vt_suffixes=_R,_L,_SL\n[power]\nobjective=total\n");
  config.read(input);
  EXPECT_EQ(config.setup.max_passes, 3);
  EXPECT_FLOAT_EQ(config.setup.min_improvement, 2e-12f);
  EXPECT_EQ(config.sta_threads, 2);
  config.set("buffer.max_inserted_buffers", "3");
  config.set("buffer.vg.max_group_loads", "2");
  EXPECT_EQ(config.power.objective, ecc::PowerObjective::Total);
  EXPECT_EQ(config.common.vt_suffixes.size(), 3);
  EXPECT_TRUE(config.common.tolerances.check_hold);
  EXPECT_TRUE(config.common.tolerances.check_drv);
  EXPECT_FALSE(config.common.allow_sequential_resize);
  config.set("tolerances.check_hold", "false");
  config.set("tolerances.check_drv", "false");
  config.set("common.allow_sequential_resize", "true");
  EXPECT_FALSE(config.common.tolerances.check_hold);
  EXPECT_FALSE(config.common.tolerances.check_drv);
  EXPECT_TRUE(config.common.allow_sequential_resize);
  auto text = serialized(config);
  ecc::RepairConfig restored;
  std::istringstream saved(text);
  restored.read(saved);
  EXPECT_EQ(serialized(restored), text);
}
TEST(RepairConfig, RejectsMalformedValuesAtomically)
{
  ecc::RepairConfig config;
  const auto original = serialized(config);
  const std::pair<const char*, const char*> invalid[]
      = {{"common.vt_suffixes", ""},
         {"common.vt_suffixes", "_R"},
         {"common.vt_suffixes", "_R,_R"},
         {"common.vt_suffixes", "L,SL"},
         {"common.vt_suffixes", "_R,_L,"},
         {"power.objective", "area"},
         {"power.batch_size", "0"},
         {"power.slack_margin_ns", "nan"},
         {"power.min_relative_improvement", "1"},
         {"power.min_absolute_improvement_w", "-1"},
         {"setup.max_trials", "-1"},
         {"setup.max_passes", "1.5"},
         {"setup.max_trials", "2147483648"},
         {"setup.max_passes", "2junk"},
         {"setup.max_area_growth", "nan"},
         {"setup.max_area_growth", "inf"},
         {"common.margin", "1"},
         {"common.max_fanout", "1"},
         {"common.actions.resize", "yes"},
         {"common.actions.load_downsize", "yes"},
         {"common.load_downsize_slack_margin_ns", "-1"},
         {"common.load_downsize_slack_margin_ns", "nan"},
         {"drv.max_load_downsizes_per_pass", "-1"},
         {"setup.batch_backoff", "0"},
         {"setup.batch_backoff", "1"},
         {"buffer.vg.max_group_loads", "1"},
         {"buffer.vg.backend", "opencl"},
         {"buffer.vg.cuda_max_memory_mb", "0"},
         {"buffer.vg.min_gain", "-1"},
         {"buffer.vg.require_drv_non_regression", "maybe"},
         {"setup.batch_size", "0"},
         {"common.recovered_slew_fraction", "0"},
         {"common.overload_group_fraction", "1"},
         {"setup.min_improvement_ns", "-1"},
         {"runtime.sta_threads", "0"},
         {"tolerances.tns_relative", "1"},
         {"setup.typo", "3"}};
  for (const auto& [key, value] : invalid) {
    EXPECT_THROW(config.set(key, value), std::exception) << key;
    EXPECT_EQ(serialized(config), original);
  }
  std::istringstream bad("setup.max_trials=1\nsetup.batch_size=0\n");
  try {
    config.read(bad, "bad.ini");
    FAIL();
  } catch (const std::exception& error) {
    EXPECT_NE(std::string(error.what()).find("bad.ini:2:"), std::string::npos);
  }
  EXPECT_EQ(serialized(config), original);
}
TEST(RepairConfig, ZeroBudgetsAreValidButApiNaNIsNot)
{
  ecc::RepairConfig config;
  for (const auto* key : {"drv.max_passes",
                          "drv.max_inserted_buffers",
                          "setup.max_passes",
                          "setup.max_trials",
                          "setup.max_inserted_buffers",
                          "setup.max_area_growth"})
    EXPECT_NO_THROW(config.set(key, "0"));
  auto options = config.setupOptions();
  options.common.tolerances.wns_absolute
      = std::numeric_limits<float>::quiet_NaN();
  EXPECT_THROW(options.validate(), std::invalid_argument);
}

}  // namespace

TEST(RepairConfig, VgSetupScopeRoundTripsAndRejectsUnknownScope) {
  ecc::RepairConfig c;
  EXPECT_EQ(c.buffer.vg.scope,ecc::VgScope::Drv);
  c.set("buffer.vg.scope","setup");
  std::ostringstream out;c.write(out);std::istringstream in(out.str());
  ecc::RepairConfig restored;restored.read(in);
  EXPECT_EQ(restored.buffer.vg.scope,ecc::VgScope::Setup);
  EXPECT_THROW(c.set("buffer.vg.scope","invalid"),std::invalid_argument);
}

TEST(BufferPlanBudget, NeverTruncatesATreeAndSkipsOversizedPlans)
{
    EXPECT_EQ(ecc::selectWholeBufferPlans(std::vector<std::size_t>{65, 40, 30, 24, 1}, 64),
              (std::vector<std::size_t>{1, 3}));
}
TEST(BufferPlanBudget, AbsentLimitIsUnlimitedAndEmptyPlansAreIgnored)
{
    EXPECT_EQ(ecc::selectWholeBufferPlans(std::vector<std::size_t>{0, 100, 5, 0, 10}, std::nullopt),
              (std::vector<std::size_t>{1, 2, 4}));
    EXPECT_TRUE(ecc::selectWholeBufferPlans(std::vector<std::size_t>{}, std::nullopt).empty());
    EXPECT_TRUE(ecc::selectWholeBufferPlans(std::vector<std::size_t>{0, 65}, 64).empty());
}
TEST(BufferPlanBudget, FitsExactlyAndPreservesNetOrder)
{
    EXPECT_EQ(ecc::selectWholeBufferPlans(std::vector<std::size_t>{32, 32, 1}, 64),
              (std::vector<std::size_t>{0, 1}));
}

TEST(RepairConfig, OptionalInsertionLimitsRoundTripAcrossEveryAlgorithm) {
  ecc::RepairConfig config;
  EXPECT_FALSE(config.drv.max_inserted_buffers);
  EXPECT_FALSE(config.setup.max_inserted_buffers);
  EXPECT_FALSE(config.buffer.max_inserted_buffers);
  for (const auto* key : {"drv.max_inserted_buffers", "setup.max_inserted_buffers",
                          "buffer.max_inserted_buffers"}) {
    for (const auto* value : {"0", "3", "unlimited"}) {
      config.set(key, value);
      std::ostringstream output;
      config.write(output);
      EXPECT_NE(output.str().find(std::string(key) + "=" + value + "\n"), std::string::npos);
      ecc::RepairConfig restored;
      std::istringstream input(output.str());
      restored.read(input);
      std::ostringstream again;
      restored.write(again);
      EXPECT_EQ(output.str(), again.str());
    }
    for (const auto* value : {"-1", "none", "1.5", "4294967296"})
      EXPECT_THROW(config.set(key, value), std::invalid_argument);
  }
}

TEST(RepairConfig, ActionsAreIndependentOfInsertionLimits) {
  ecc::RepairConfig config;
  config.set("common.actions", "resize,load_downsize");
  config.set("setup.max_inserted_buffers", "unlimited");
  EXPECT_FALSE(config.setupOptions().common.actions.buffer);
  EXPECT_TRUE(config.setupOptions().common.actions.resize);
  config.set("common.actions", "buffer");
  EXPECT_TRUE(config.pathOptions().common.actions.buffer);
  EXPECT_FALSE(config.pathOptions().common.actions.resize);
  EXPECT_FALSE(config.pathOptions().common.actions.load_downsize);
  config.set("setup.max_inserted_buffers", "0");
  EXPECT_TRUE(config.setupOptions().common.actions.buffer);
  EXPECT_EQ(config.setupOptions().max_inserted_buffers, 0u);
  config.set("common.actions", "none");
  EXPECT_EQ(config.common.actions, (ecc::RepairActions{false, false, false}));
  for (const auto* value : {"resize,resize", "buffer,", "", "bogus", "buffer,,resize"})
    EXPECT_THROW(config.set("common.actions", value), std::invalid_argument);
}

TEST(BufferPlanBudget, ZeroAllowsNoInsertionAndExhaustionCannotUnderflow) {
  EXPECT_EQ(ecc::remainingBufferBudget(std::nullopt, 100),
            std::numeric_limits<unsigned>::max());
  EXPECT_EQ(ecc::remainingBufferBudget(0, 0), 0u);
  EXPECT_EQ(ecc::remainingBufferBudget(3, 2), 1u);
  EXPECT_EQ(ecc::remainingBufferBudget(3, 4), 0u);
  const std::vector<std::size_t> counts{0, 1, 2};
  EXPECT_TRUE(ecc::selectWholeBufferPlans(counts, 0).empty());
}

TEST(RepairConfig, CommonPolicyPropagatesWithoutCouplingStageSettings) {
  ecc::RepairConfig config;
  config.set("common.max_fanout", "7");
  config.set("common.actions", "resize");
  config.set("drv.max_passes", "2");
  config.set("setup.max_passes", "5");
  const auto text = serialized(config);
  const auto drv = config.drvOptions();
  const auto setup = config.setupOptions();
  const auto path = config.pathOptions();
  const auto power = config.powerOptions();
  const auto vg = config.vgOptions();
  const auto gobi = config.gobiOptions();
  for (const auto *common : {&drv.common, &setup.common, &path.common, &power.common,
                             &vg.common, &gobi.common}) {
    EXPECT_EQ(common->max_fanout, 7u);
    EXPECT_EQ(common->actions, (ecc::RepairActions{true, false, false}));
  }
  EXPECT_EQ(drv.max_passes, 2u);
  EXPECT_EQ(setup.max_passes, 5u);
  auto trial = config.setupOptions();
  trial.common.actions.buffer = true;
  trial.max_passes = 1;
  EXPECT_EQ(serialized(config), text);
  config.set("common.max_fanout", "9");
  EXPECT_EQ(config.drvOptions().common.max_fanout, 9u);
  EXPECT_EQ(config.setupOptions().common.max_fanout, 9u);
  EXPECT_EQ(config.setupOptions().max_passes, 5u);
}

TEST(RepairConfig, BufferStrategiesShareInsertionLimit) {
  ecc::RepairConfig config;
  config.set("buffer.max_inserted_buffers", "0");
  EXPECT_EQ(config.pathOptions().max_inserted_buffers, 0u);
  EXPECT_EQ(config.vgOptions().max_buffers, 0u);
  EXPECT_EQ(config.gobiOptions().max_buffers, 0u);
  config.set("buffer.max_inserted_buffers", "unlimited");
  EXPECT_FALSE(config.pathOptions().max_inserted_buffers);
  EXPECT_FALSE(config.vgOptions().max_buffers);
  EXPECT_FALSE(config.gobiOptions().max_buffers);
}

TEST(RepairConfig, OrdFlowHoldAndDapKeysRoundTripAndValidate) {
  ecc::RepairConfig config;
  EXPECT_DOUBLE_EQ(config.ord.slew_margin, 10.0);
  EXPECT_DOUBLE_EQ(config.ord.cap_margin, 10.0);
  EXPECT_DOUBLE_EQ(config.ord.setup_margin, 0.0);
  EXPECT_DOUBLE_EQ(config.hold.margin, 0.0);
  EXPECT_DOUBLE_EQ(config.buffer.path.dap_area_weight, 1.0);
  EXPECT_TRUE(config.buffer.path.rollback_on_final_placement);
  EXPECT_FALSE(config.buffer.path.use_dap);

  std::istringstream input(
      "[ord]\nslew_margin = 12.5\ncap_margin = 8.0\nsetup_margin = 0.05\n"
      "[hold]\nmargin = 0.04\n"
      "[buffer.path]\nuse_dap = true\ndap_area_weight = 2.5\n"
      "rollback_on_final_placement = false\n");
  config.read(input);
  EXPECT_DOUBLE_EQ(config.ord.slew_margin, 12.5);
  EXPECT_DOUBLE_EQ(config.ord.cap_margin, 8.0);
  EXPECT_DOUBLE_EQ(config.ord.setup_margin, 0.05);
  EXPECT_DOUBLE_EQ(config.hold.margin, 0.04);
  EXPECT_TRUE(config.pathOptions().use_dap);
  EXPECT_DOUBLE_EQ(config.pathOptions().dap_area_weight, 2.5);
  EXPECT_FALSE(config.pathOptions().rollback_on_final_placement);

  const auto text = serialized(config);
  EXPECT_NE(text.find("ord.slew_margin=12.5\n"), std::string::npos);
  EXPECT_NE(text.find("ord.cap_margin=8\n"), std::string::npos);
  EXPECT_NE(text.find("ord.setup_margin=0.05"), std::string::npos);
  EXPECT_NE(text.find("hold.margin=0.04"), std::string::npos);
  EXPECT_NE(text.find("buffer.path.use_dap=true\n"), std::string::npos);
  EXPECT_NE(text.find("buffer.path.dap_area_weight=2.5\n"), std::string::npos);
  EXPECT_NE(text.find("buffer.path.rollback_on_final_placement=false\n"),
            std::string::npos);

  ecc::RepairConfig restored;
  std::istringstream saved(text);
  restored.read(saved);
  EXPECT_DOUBLE_EQ(restored.ord.setup_margin, 0.05);
  EXPECT_DOUBLE_EQ(restored.hold.margin, 0.04);
  EXPECT_EQ(serialized(restored), text);

  const std::pair<const char*, const char*> invalid[] = {
      {"ord.slew_margin", "-1"},
      {"ord.slew_margin", "100"},
      {"ord.slew_margin", "nan"},
      {"ord.cap_margin", "-0.1"},
      {"ord.cap_margin", "100"},
      {"ord.setup_margin", "-0.01"},
      {"ord.setup_margin", "inf"},
      {"hold.margin", "-0.01"},
      {"hold.margin", "nan"},
      {"buffer.path.dap_area_weight", "-1"},
      {"buffer.path.dap_area_weight", "inf"},
      {"buffer.path.use_dap", "yes"},
      {"buffer.path.rollback_on_final_placement", "maybe"},
  };
  for (const auto& [key, value] : invalid) {
    EXPECT_THROW(config.set(key, value), std::invalid_argument) << key;
  }
}

TEST(RepairConfig, ResynSettingsRoundTripAndValidation) {
  ecc::RepairConfig config;
  EXPECT_TRUE(config.resyn.enable);
  EXPECT_FALSE(config.resyn.force);
  EXPECT_TRUE(config.resyn.forbid_complex_gates);
  EXPECT_TRUE(config.resyn.lvt_only_map);
  EXPECT_TRUE(config.resyn.verify_cec);
  EXPECT_DOUBLE_EQ(config.resyn.min_delay_gain_pct, 3.0);
  EXPECT_DOUBLE_EQ(config.resyn.max_utilization, 0.80);
  EXPECT_DOUBLE_EQ(config.resyn.max_util_delta, 0.12);
  EXPECT_DOUBLE_EQ(config.resyn.area_delay_weight, 1.5);

  std::istringstream input(
      "[resyn]\n"
      "enable=false\n"
      "force=true\n"
      "forbid_complex_gates=false\n"
      "lvt_only_map=false\n"
      "slack_threshold_ns=-0.05\n"
      "min_delay_gain_pct=5.5\n"
      "max_utilization=0.82\n"
      "max_util_delta=0.08\n"
      "area_delay_weight=2.25\n"
      "verify_cec=false\n"
      "diag_min_lvt_ratio=0.8\n"
      "diag_max_wire_ratio=0.15\n"
      "diag_min_complex_delay_ratio=0.35\n"
      "diag_min_depth_clock_ratio=0.65\n");
  config.read(input);
  EXPECT_FALSE(config.resyn.enable);
  EXPECT_TRUE(config.resyn.force);
  EXPECT_FALSE(config.resyn.forbid_complex_gates);
  EXPECT_FALSE(config.resyn.lvt_only_map);
  EXPECT_NEAR(config.resyn.slack_threshold, -5e-11f, 1e-14f);
  EXPECT_DOUBLE_EQ(config.resyn.min_delay_gain_pct, 5.5);
  EXPECT_DOUBLE_EQ(config.resyn.max_utilization, 0.82);
  EXPECT_DOUBLE_EQ(config.resyn.max_util_delta, 0.08);
  EXPECT_DOUBLE_EQ(config.resyn.area_delay_weight, 2.25);
  EXPECT_FALSE(config.resyn.verify_cec);
  EXPECT_DOUBLE_EQ(config.resyn.diag_min_lvt_ratio, 0.8);
  EXPECT_DOUBLE_EQ(config.resyn.diag_max_wire_ratio, 0.15);
  EXPECT_DOUBLE_EQ(config.resyn.diag_min_complex_delay_ratio, 0.35);
  EXPECT_DOUBLE_EQ(config.resyn.diag_min_depth_clock_ratio, 0.65);

  const auto text = serialized(config);
  ecc::RepairConfig restored;
  std::istringstream saved(text);
  restored.read(saved);
  EXPECT_EQ(serialized(restored), text);

  const std::pair<const char*, const char*> invalid[] = {
      {"resyn.min_delay_gain_pct", "-1"},
      {"resyn.min_delay_gain_pct", "100"},
      {"resyn.min_delay_gain_pct", "nan"},
      {"resyn.max_utilization", "0"},
      {"resyn.max_utilization", "1.05"},
      {"resyn.max_util_delta", "0"},
      {"resyn.max_util_delta", "1.2"},
      {"resyn.area_delay_weight", "-0.5"},
      {"resyn.area_delay_weight", "nan"},
      {"resyn.slack_threshold_ns", "inf"},
      {"resyn.diag_min_lvt_ratio", "-0.1"},
      {"resyn.diag_min_lvt_ratio", "1.1"},
      {"resyn.diag_max_wire_ratio", "-0.05"},
      {"resyn.diag_max_wire_ratio", "1.5"},
      {"resyn.diag_min_complex_delay_ratio", "-0.1"},
      {"resyn.diag_min_depth_clock_ratio", "2.5"},
  };
  for (const auto& [key, value] : invalid) {
    EXPECT_THROW(config.set(key, value), std::invalid_argument) << key;
  }
}
