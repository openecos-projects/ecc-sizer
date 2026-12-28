// SPDX-FileCopyrightText: 2026 ICT, CAS
// SPDX-License-Identifier: Apache-2.0
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include "vt_groups.h"

namespace {
int failures = 0;

void require(bool condition, const std::string& what)
{
  if (!condition) {
    std::cerr << "FAIL: " << what << std::endl;
    ++failures;
  }
}

template <typename Fn>
bool throws(Fn fn)
{
  try {
    fn();
  } catch (const std::runtime_error&) {
    return true;
  }
  return false;
}

// Ascending leakage is slowest-first, matching cell_vtypes {s, m, f}.
void check_vt_axis_follows_leakage()
{
  const std::vector<std::pair<std::string, double>> cells{
      {"lib_lvt", 4.6},
      {"lib_hvt", 1.6},
      {"lib_svt", 2.8},
      {"lib_lvt", 4.7},
      {"lib_hvt", 1.7},
      {"lib_svt", 2.9},
  };
  const VtGroups groups = derive_vt_groups(cells, 3);
  require(groups.count == 3, "three libraries become three groups");
  require(groups.vt_of("lib_hvt") == 0, "least leaky library is the slowest");
  require(groups.vt_of("lib_svt") == 1, "middle leakage is the middle group");
  require(groups.vt_of("lib_lvt") == 2, "leakiest library is the fastest");
  require(groups.vt_of("not_a_library") == 0,
          "an unknown library falls back to the slowest slot");
}

void check_single_library_is_single_vt()
{
  const VtGroups groups = derive_vt_groups({{"only", 1.0}, {"only", 2.0}}, 3);
  require(groups.count == 1, "one library is one group");
  require(groups.vt_of("only") == 0, "its cells take the only slot");
}

// The sizing tables cannot represent more groups than cell_vtypes has slots,
// so an over-wide library set must fail instead of being truncated.
void check_too_many_libraries_is_an_error()
{
  require(throws([] {
            derive_vt_groups({{"a", 1.0}, {"b", 2.0}, {"c", 3.0}, {"d", 4.0}},
                             3);
          }),
          "four libraries exceed a three-slot axis");
}

// Guessing an order would mis-rank every retype decision, so refuse instead.
void check_unorderable_libraries_are_an_error()
{
  require(throws([] { derive_vt_groups({{"a", 2.0}, {"b", 2.0}}, 3); }),
          "equal mean leakage cannot order two libraries");
  require(throws([] { derive_vt_groups({{"a", 1.0}, {"b", 0.0}}, 3); }),
          "a library without leakage data cannot be ordered");
}

// Area names a drive, except where a PDK gives two drives the same area; then
// the leakage order among equal-area cells separates them, identically in
// every threshold library.
void check_drive_keys_separate_equal_area_cells()
{
  const std::vector<FamilyCell> family{
      {"hvt", 10.08, 1.0},  // ADDFCINX0P5 equivalent
      {"hvt", 10.08, 2.0},  // ADDFCINX1: same area, leakier
      {"lvt", 10.08, 5.0},
      {"lvt", 10.08, 9.0},
      {"hvt", 20.00, 3.0},  // a genuinely larger drive
  };
  const std::vector<DriveKey> keys = derive_drive_keys(family);

  require(!(keys[0] == keys[1]), "equal-area drives get distinct keys");
  require(keys[0] == keys[2], "the weaker drive pairs across thresholds");
  require(keys[1] == keys[3], "the stronger drive pairs across thresholds");
  require(!(keys[0] == keys[4]), "a different area is a different drive");
  require(keys[0] < keys[1], "weaker drives sort first");
  require(keys[1] < keys[4], "smaller areas sort before larger ones");
}

void check_drive_keys_are_stable_for_equal_leakage()
{
  const std::vector<FamilyCell> family{
      {"hvt", 5.0, 1.0},
      {"hvt", 5.0, 1.0},
  };
  const std::vector<DriveKey> keys = derive_drive_keys(family);
  require(keys[0].rank == 0 && keys[1].rank == 1,
          "indistinguishable cells keep their input order");
}

// SRAM memories, hard macros, IO pads, interface-timing models, and non-CORE
// LEF masters live in dedicated libraries that are not VT flavours; they must
// neither exceed the 3-slot VT cap nor inflate single/dual-VT group counts.
void check_non_standard_cells_are_excluded_from_vt_groups()
{
  const std::vector<VtLibraryCell> three_vt_plus_macros{
      {"lib_hvt", 1.6, false, false, false, false, true},
      {"lib_rvt", 2.8, false, false, false, false, true},
      {"lib_lvt", 4.6, false, false, false, false, true},
      {"sram_256x64", 50000.0, false, true, false, false, false},
      {"pll_macro", 12000.0, true, false, false, false, false},
      {"io_pads", 0.0, false, false, true, false, false},
      {"etm_block", 0.0, false, false, false, true, false},
      {"lef_block_only", 8000.0, false, false, false, false, false},
  };
  const VtGroups groups = derive_vt_groups_from_cells(three_vt_plus_macros, 3);
  require(groups.count == 3,
          "3-VT plus SRAM/macro/pad libraries still resolves to 3 VT groups");
  require(groups.vt_of("lib_hvt") == 0, "HVT stays slowest");
  require(groups.vt_of("lib_rvt") == 1, "RVT stays middle");
  require(groups.vt_of("lib_lvt") == 2, "LVT stays fastest");
  require(groups.vt_of("sram_256x64") == 0,
          "excluded SRAM library falls back to slot 0");
  require(groups.vt_of("io_pads") == 0,
          "excluded IO library falls back to slot 0");

  // Single-VT plus a positive-leakage SRAM and a zero-leakage IO library must
  // stay single-VT rather than becoming 2-VT or failing zero-leakage checks.
  const std::vector<VtLibraryCell> single_vt_plus_sram_and_io{
      {"lib_rvt", 2.8, false, false, false, false, true},
      {"sram_256x64", 50000.0, false, true, false, false, false},
      {"io_pads", 0.0, false, false, true, false, false},
  };
  const VtGroups single_groups =
      derive_vt_groups_from_cells(single_vt_plus_sram_and_io, 3);
  require(single_groups.count == 1,
          "single-VT plus SRAM/IO stays a single VT group");
  require(single_groups.vt_of("lib_rvt") == 0, "RVT takes slot 0");

  // A macro sharing a library name with standard cells must not skew that
  // library's mean leakage and invert the threshold ordering.
  const std::vector<VtLibraryCell> mixed_lib_macro{
      {"lib_hvt", 1.6, false, false, false, false, true},
      {"lib_hvt", 99999.0, true, false, false, false, false},
      {"lib_lvt", 4.6, false, false, false, false, true},
  };
  const VtGroups mixed_groups =
      derive_vt_groups_from_cells(mixed_lib_macro, 3);
  require(mixed_groups.vt_of("lib_hvt") == 0 &&
              mixed_groups.vt_of("lib_lvt") == 1,
          "macro leakage does not distort standard-cell library ordering");

  // Four genuine standard-cell libraries still fail as intended.
  const std::vector<VtLibraryCell> four_std_libs{
      {"ulvt", 8.0, false, false, false, false, true},
      {"lvt", 4.6, false, false, false, false, true},
      {"rvt", 2.8, false, false, false, false, true},
      {"hvt", 1.6, false, false, false, false, true},
  };
  require(throws([&] { derive_vt_groups_from_cells(four_std_libs, 3); }),
          "four standard-cell VT libraries still exceed a three-slot axis");
}

const std::vector<VtLibraryCell> ics55_9t_vt_cells{
    {"ICsprout55_9THVT", 1.6},
    {"ICsprout55_9TSVT", 2.8},
    {"ICsprout55_9TLVT", 4.6},
};

void check_ics55_9t_vt_groups(const std::vector<VtLibraryCell>& extra_cells)
{
  auto cells = ics55_9t_vt_cells;
  cells.insert(cells.end(), extra_cells.begin(), extra_cells.end());
  const VtGroups groups = derive_vt_groups_from_cells(cells, 3);

  require(groups.count == 3, "ICS55 9T has three VT groups");
  require(groups.vt_of("ICsprout55_9THVT") == 0, "ICS55 9T HVT takes slot 0");
  require(groups.vt_of("ICsprout55_9TSVT") == 1, "ICS55 9T SVT takes slot 1");
  require(groups.vt_of("ICsprout55_9TLVT") == 2, "ICS55 9T LVT takes slot 2");
  for (const auto& cell : extra_cells) {
    require(groups.rank.count(cell.libname) == 0,
            cell.libname + " does not contribute a VT group");
    require(groups.vt_of(cell.libname) == 0,
            cell.libname + " falls back to slot 0");
  }
}

void check_ics55_9t_with_io_and_macros()
{
  VtLibraryCell io{"ic055l_gpio3p3v_cdg_tt_v1p20_v3p30_25c", 0.0};
  io.is_pad = true;
  io.has_core_master = false;

  VtLibraryCell sram{"sram_256x64", 50000.0};
  sram.is_memory = true;
  sram.is_interface_timing = true;
  sram.has_core_master = false;

  VtLibraryCell pll{"PLL_TOP", 12000.0};
  pll.is_macro = true;
  pll.is_dont_use = true;
  pll.has_core_master = false;

  // LEF defaults to CORE when CLASS is omitted.
  VtLibraryCell pll_without_lef_class{"PLL_TOP_no_class", 12000.0};
  pll_without_lef_class.is_dont_use = true;
  pll_without_lef_class.has_timing_arcs = false;

  VtLibraryCell harden_mpc{"Harden_MPC", 8000.0};
  harden_mpc.is_interface_timing = true;
  harden_mpc.has_core_master = false;

  check_ics55_9t_vt_groups({io, sram, pll, pll_without_lef_class, harden_mpc});
}

void check_ics55_9t_with_auxiliary_libraries()
{
  VtLibraryCell physical_or_tie{"core_physical_and_tie", 0.0};
  physical_or_tie.is_physical_or_tie = true;
  check_ics55_9t_vt_groups({physical_or_tie});

  VtLibraryCell special_power{"special_power", 6.0};
  special_power.is_special_power_cell = true;
  check_ics55_9t_vt_groups({special_power});

  VtLibraryCell blackbox{"blackbox", 0.0};
  blackbox.has_timing_arcs = false;
  check_ics55_9t_vt_groups({blackbox});

  VtLibraryCell dont_use{"dont_use", 6.0};
  dont_use.is_dont_use = true;
  check_ics55_9t_vt_groups({dont_use});
}

void check_ics55_9t_rejects_four_logic_libraries()
{
  auto cells = ics55_9t_vt_cells;
  cells.push_back({"ICsprout55_9TULVT", 8.0});

  std::string error;
  try {
    derive_vt_groups_from_cells(cells, 3);
  } catch (const std::runtime_error& ex) {
    error = ex.what();
  }
  require(error.find(
              "more threshold-voltage libraries than the sizer can represent")
              != std::string::npos,
          "four CORE logic libraries exceed the sizer's VT capacity");
}
}  // namespace

int main()
{
  check_vt_axis_follows_leakage();
  check_single_library_is_single_vt();
  check_too_many_libraries_is_an_error();
  check_unorderable_libraries_are_an_error();
  check_drive_keys_separate_equal_area_cells();
  check_drive_keys_are_stable_for_equal_leakage();
  check_non_standard_cells_are_excluded_from_vt_groups();
  check_ics55_9t_with_io_and_macros();
  check_ics55_9t_with_auxiliary_libraries();
  check_ics55_9t_rejects_four_logic_libraries();
  if (failures != 0) {
    std::cerr << failures << " check(s) failed" << std::endl;
    return 1;
  }
  std::cout << "vt_groups: all checks passed" << std::endl;
  return 0;
}
