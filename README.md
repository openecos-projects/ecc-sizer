<!--
SPDX-FileCopyrightText: 2024-2026 ICT, CAS
SPDX-License-Identifier: Apache-2.0
-->

# ECC Sizer

ECC Sizer is an OpenROAD-integrated fork of TritonSizer that adapts the
original gate-sizing framework to OpenDB-backed design updates, OpenSTA/dbSta
timing evaluation, and OpenROAD Resizer-based repair flows.

The current codebase is intended for research and reproducibility work rather
than as a polished standalone EDA product. It keeps close integration with a
forked OpenROAD tree through Git submodules.

## Repository Layout

- `src/` - ECC Sizer source code and the `Sizer` executable target.
- `submit/` - benchmark submission wrapper files and command templates.
- `test/` - lightweight regression script scaffolding.
- `etc/` - build, dependency, coverage, and helper scripts.
- `cmake/` - project-specific CMake find modules.
- `thirdparty/OpenROAD/` - OpenROAD submodule used by the build.

OpenROAD also contains nested submodules, including OpenSTA and ABC:

- `thirdparty/OpenROAD/src/sta`
- `thirdparty/OpenROAD/third-party/abc`

## Prerequisites

The project uses CMake and a C++ compiler with C++17 support for the top-level
project. OpenROAD may require newer C++ settings internally. The local build
also expects the OpenROAD dependency stack to be available, including Tcl,
Boost, Eigen, OR-Tools, gperftools profiler, and the libraries required by the
OpenROAD modules enabled in the submodule.

The existing build has been verified in this checkout with:

- GCC 11.4
- CMake
- Tcl 8.6
- gperftools profiler
- OpenROAD, OpenSTA, and ABC initialized as submodules

## Clone And Initialize Submodules

Clone the repository and initialize submodules recursively:

```bash
git clone --recursive <repo-url> ecc-sizer
cd ecc-sizer
git submodule update --init --recursive
```

If the repository was cloned without `--recursive`, run:

```bash
git submodule sync --recursive
git submodule update --init --recursive
```

## Build

Configure and build with CMake:

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --target Sizer -j "$(nproc)"
```

The executable is generated at:

```text
build/src/Sizer
```

The helper script `etc/Build.sh` wraps the same CMake workflow and exposes a
few build options:

```bash
./etc/Build.sh -dir=build -threads="$(nproc)"
```

## Usage

The executable expects an environment file and a command file:

```bash
./build/src/Sizer -env <env_file> -f <cmd_file>
```

The repository includes submission-oriented template files:

- `submit/env_base_file`
- `submit/cmd_base_file`

These files may contain benchmark-specific paths or contest-flow assumptions.
Before running on a new design, update the Liberty, LEF, Verilog, SDC, DEF,
SPEF, output, and top-module settings for your local benchmark environment.

Equivalent-cell candidates are grouped through OpenROAD/OpenSTA equivalence
classes. Candidate order can be selected in the command file or environment
file:

```text
-equiv_cell_sort drive_resistance
-equiv_cell_sort leakage
```

The default is `drive_resistance`, which follows the OpenSTA equivalent-cell
order. The `leakage` mode sorts candidates in each equivalence class by leakage
power first.

Parasitic estimation defaults to placement RC for setup repair. Set the
following command-file option to run global routing and estimate RC from the
routed topology after detailed placement:

```text
-use_gr_rc 1
```

The accepted values are `0` and `1`; the default is `0` for setup repair.
When global-routing RC is enabled, the in-process congestion iteration budget
can be selected with `-gr_rc_congestion_iterations 10` or
`-gr_rc_congestion_iterations 50`; the default is `10`.

The setup flow runs `repair_design`, then `repair_timing -hold`, then
`repair_timing -setup`. This hold pass uses the loaded setup-corner libraries
and the configured `-hold_margin` (default `0.02` ns). A later hold-only pass
with MIN/FF libraries is still needed for fast-corner hold repair.

Hold-only repair uses propagated clocks and global-routing RC by default. Set
`-use_gr_rc 0` to select placement RC. The
`-gr_rc_congestion_iterations` setting is shared with setup repair. Sizer
legalizes the first hold-repair result, refreshes parasitics, runs one more
hold-repair pass, and legalizes again before exporting. Parasitics are
refreshed after the final legalization. Its target margin can be set in the
command file with `-hold_margin <ns>`; the default is `0.02` ns.

For hold repair before CTS, combine `-hold_only -ideal_clock -use_gr_rc 0`.
`-ideal_clock` keeps clocks ideal during initial parasitic estimation and
subsequent refreshes, so the unbuffered clock network is not propagated.

Post-route timing optimization can be enabled with `-postroute` (optionally
paired with `-spef <file>`):

```text
-postroute
-spef /path/to/design.spef
```

When `-postroute` is set without an explicit `-spef`, Sizer looks for
`<top>.spef` in the working directory or alongside the input DEF file, and
exits with an error if no SPEF file is found. Untouched and resized/VT-swapped
nets retain their SPEF parasitic networks (`reduceToPiElmore` is re-evaluated
with updated pin capacitances), while nets whose topology is modified or newly
created by buffer insertion, load splitting, or gate cloning automatically fall
back to incremental parasitic estimation (`placement` by default, or
`global_routing` when `-use_gr_rc 1` is enabled).

Pre-place repair (`-preplace` and `-preplace_gain`) uses a design-level maximum
fanout of `32`. If the input SDC sets a positive design-level `max_fanout`,
the effective limit is `min(32, max_fanout)`.

For single-VT libraries, `leakage` sorting is usually a good starting point
because the timing spread within an equivalence class is relatively limited and
lower-leakage candidates can improve the power/timing tradeoff. For multi-VT
libraries, `drive_resistance` sorting is recommended because candidate ordering
should preserve timing convergence before favoring lower-leakage, slower cells.

## Submodule Notes

The top-level repository tracks OpenROAD as a submodule. OpenROAD then tracks
OpenSTA and ABC as nested submodules. For reproducible builds, keep the
submodule commits committed in the parent repositories rather than relying only
on local branch checkouts.

When ECC enables Replay, Sizer uses OpenDB callbacks to remember affected
instances and writes their net changes at repair, legalization and sizing stage
boundaries. Changes restored within a stage produce no geometry patch. This
does not require a custom OpenROAD build.

Useful status checks:

```bash
git submodule status --recursive
git -C thirdparty/OpenROAD status --short --branch
git -C thirdparty/OpenROAD/src/sta status --short --branch
git -C thirdparty/OpenROAD/third-party/abc status --short --branch
```

## Releasing

Releases are published by pushing a version tag. The Release workflow
verifies the tag, rebuilds the self-contained Linux x64 package, and
publishes a GitHub Release with the tarball and its SHA256 checksums.

1. Bump the version in `default.nix` and the `SIZER_VERSION` default in
   `.github/scripts/build-sizer.sh`, then merge the change to `main`.
2. Tag the release commit and push the tag:

   ```bash
   git tag -a v0.1.0-alpha -m "Sizer 0.1.0-alpha"
   git push origin v0.1.0-alpha
   ```

The tag must match the `version` field in `default.nix` (without the
leading `v`), otherwise the workflow fails before building. Tags carrying
a prerelease suffix (for example `-alpha` or `-rc.1`) are published as
prereleases.

## References

- [TritonSizer](https://github.com/The-OpenROAD-Project/TritonSizer)

## License

The repository-level default license is Apache License 2.0. Some source files
retain BSD-3-Clause notices from prior academic gate-sizing code, and the
OpenROAD, OpenSTA, ABC, Boost, Tcl, gperftools, and other third-party
dependencies are governed by their own licenses. Review the license files in
the corresponding submodules and dependency packages before redistribution.

### Threshold-voltage groups

Sizer derives threshold-voltage groups from the loaded Liberty. Nothing
configures them, and no cell or library name is parsed to guess them.

A PDK ships one Liberty per threshold flavour, so a cell's source library
identifies its threshold. A higher threshold leaks less and switches slower,
so ordering those libraries by ascending mean cell leakage orders them
slowest-first, which is the order the backend's group slots already use. The
group count is the number of distinct standard-cell libraries in the set;
non-standard cells (SRAM memories, hard macros, IO pads, interface-timing
models, and cells without a `CORE` physical LEF master) are excluded so macro
and pad libraries do not inflate the group count or skew leakage means.

Pairing a cell with its counterparts at other thresholds uses the same
evidence. Area names a drive strength, except where a PDK gives two drives of
one function the same footprint and area; there the leakage order among
equal-area cells separates them, and that order is identical in every
threshold library of the set.

Two cases are refused rather than guessed, because either would silently
mis-rank every retype decision:

- more distinct libraries than the backend has group slots (three), and
- libraries whose mean leakage cannot order them, including a library that
  reports no cell leakage at all.

A single library is a single group. Library/RC files and hold corner selection
remain explicit inputs. Deriving the groups does not certify timing or physical
signoff for a process; the integration qualification for this revision uses
ICS55 v2.

One assumption is worth stating: a library is taken to hold one threshold
flavour. That is how ICS55 v1 and v2 ship, and it matches how iSTA derives its
own VT axis, so the two tools agree by construction. A library mixing
thresholds would collapse into a single group.
