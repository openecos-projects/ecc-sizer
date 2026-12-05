<!-- SPDX-License-Identifier: Apache-2.0 -->
# ECC Sizer

ECC Sizer repairs placed designs using OpenDB and OpenSTA. It provides
DRV/Setup repair, Path and Van Ginneken buffer search, and GOBI GPU buffer search.
See [docs](docs/README.md) for architecture, algorithms and benchmark results.

## Build and test

Use CMake 3.24+, a C++20 compiler, CUDA, and the dependencies of the vendored
OpenROAD (Tcl, Boost, Eigen, OR-Tools, Qt, etc.). CUDA sources use C++17.
GTest and Python are needed for tests.

```sh
git submodule update --init --recursive
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DBUILD_PYTHON=OFF
cmake --build build -j 8
ctest --test-dir build --output-on-failure -R '^ecc_sizer_'
```

The default CTest suite includes six candidate regressions on a three-gate
chain and a four-load net. Four replay reference ECOs and measure the legalized
design with Nangate45 placement RC and OpenSTA. Two run the production
ChainResize and SplitLoad probes and check the measured gain of their top
candidate. The area-limited chain reference gains 99.432 ps with 7.182 µm²
of added area. The guarded buffer reference gains 19.096 ps of setup slack
and 5.995 ps of hold slack with no increase in electrical violations.

To recheck optimality over all 216 chain assignments and 541 single-buffer
designs, run the audit in a fresh output directory and verify the results.

```sh
python3 scripts/audit_operator_candidates.py --fixtures chain wire --workers 4 --output results/oracle-replay
python3 tests/verify_candidate_oracles.py results/oracle-replay
```

Use one `build/` directory. VG and GOBI CUDA support are enabled by default.
On a machine without the CUDA toolkit, configure the same directory with
`-DENABLE_VG_CUDA=OFF -DENABLE_GOBI_CUDA=OFF`. GOBI requires a usable GPU;
VG defaults to its CPU solver even in a CUDA build. Select its GPU solver with
`--set buffer.vg.backend=cuda`; VG can fall back to CPU if unavailable.

## Run

An OpenROAD Tcl script loads LEF/Liberty, the design and SDC with standard
`read_*`/`link_design` commands:

```sh
build/src/Sizer design.tcl
build/src/Sizer design.tcl --flow vg
build/src/Sizer design.tcl --flow gobi
build/src/Sizer design.tcl --flow path
build/src/Sizer design.tcl --flow path,drv,setup,power --output results/repaired
```

Direct input is also supported:

```sh
build/src/Sizer --def design.def --lef tech.lef --lef cells.lef \
  --lib cells.lib --sdc design.sdc --rc rc.tcl
build/src/Sizer --odb design.odb --lib cells.lib --sdc design.sdc
```

Repeat `--lef` and `--lib` as needed, technology LEF first. ODB does not contain
Liberty models. Tcl paths are relative to the working directory. Output defaults
to `<input-stem>.sized.def`, `.v` and `.odb`; `--output PREFIX` selects another
location. Do not reuse an input file as the output prefix.

| Flow | Behavior |
|---|---|
| drv | Electrical repair with resize/VT, buffers and load downsizing |
| setup | Setup repair with resize/VT, side-branch buffering and load downsizing |
| cone-opt | Critical-cone multi-operator setup optimization (VT/sizing/pin-swap/buffer/clone/restructure/repeater-tree) with incremental legalization and local sandbox evaluation |
| fwd-slew | Forward topological weak-driver slew/cap tightening without buffer insertion |
| ord-design | OpenROAD `repair_design` structural DRV pass with incremental legalization |
| path | Path-driven buffer candidate search with measured STA feedback |
| vg | CPU/CUDA Van Ginneken tree search |
| gobi | GOBI CUDA forest search |
| ord | OpenROAD-style driver traversal with Sizer edits and acceptance |
| power | Resizing/VT power search with bounded DRV/setup recovery |
| fanout | Standalone fanout buffering |
| legalize | Placement legalization and timing refresh |
| hold | OpenROAD hold repair, legalization and a second repair pass |
| preplace / preplace-gain | Independent zero-wire-RC repair before placement |

The default is `drv,setup`. Stages run in order on the previously committed
design. Setup does not implicitly call Path, VG or GOBI. Buffer algorithms share
execution infrastructure but keep distinct search strategies. VG's
`buffer.vg.scope=setup` also considers negative-slack nets; GOBI selects DRV nets.

Repair uses one STA scene. Placed flows require core rows; preplace does not.
Path/VG/GOBI require placement RC. DRV, Setup, ORD, Power and Hold also support
`--spef FILE` or `read_spef`, and `--global-routing` with routing setup in Tcl.
Existing RC is retained; when missing it is derived from a usable LEF layer.
Use `--rc rc.tcl` for explicit RC. Input Tcl controls ideal/propagated clocks and
`set_dont_use`/`set_dont_touch`. SDC fanout limits are not relaxed by defaults.

OpenDP is the default legalizer. `--legalizer abacus` supports uniform
single-height row grids and fixed obstacles, falling back to OpenDP for
unsupported layouts. Both protect fixed/DNT cells and check placement.
Power recovery and final-placement Buffer search use outer ECO transactions:
failed validation restores the whole phase, including committed child edits.

## Configuration and logs

Ordinary runs need no tuning file. `--config FILE` and `--set KEY=VALUE` are
optional; command-line overrides apply after configuration files. Unknown keys
fail before loading the design. `--threads N` controls STA threads.

```sh
build/src/Sizer design.tcl --flow setup --set common.actions=resize
build/src/Sizer design.tcl --flow drv,setup --set setup.max_inserted_buffers=12
build/src/Sizer design.tcl --flow path --set buffer.max_inserted_buffers=unlimited
```

`common.actions` selects any subset of `resize,buffer,load_downsize`, or `none`.
Resize includes configured VT changes; VT suffixes must be specified explicitly.
Insertion caps are per stage; `unlimited` means no cap and `0` permits none.
Rejected ECOs do not consume committed insertion counts. VG/GOBI apply complete
tree plans, skipping those that do not fit.

For experimental WNS-focus VG buffer selection, set
`--set cone_opt.wns_vg_hold_roi=true` (ECC command file: `-wns_vg_hold_roi 1`).
The default is off. When a single-buffer alternative is available, both plans
are scored on the same local timing boundary, charging hold loss against setup gain.

Set `ECC_CLASS_TOP2=1` to try one additional candidate per nominated action
class on nets in the two most critical slack buckets of FastSize and local
TopoBreakthrough waves. In the topology sandbox, admitted buffer and clone
plans share the primary's boundary and polish slot with their alternative.
Other retained alternatives enter batch selection at their predicted rank. A
batch admits at most one candidate per driver net. A failed singleton can be
retried with its shortlisted sibling.
The default retains the original nominees. Set `ECC_TREE_MISS_TRACE=1` to
log per-candidate repeater-tree gate outcomes and the non-giant miss counter.

Path defaults to 32 search credits. A trial spends one; new WNS or TNS progress
earns fractional credits, capped at 32. Small accepted gains do not reset the
whole budget. There is no elapsed-time stopping condition. Placement and full
verification default to each trial. The benchmark profile instead selects
final placement/verification and incremental analysis. See
[configuration](docs/repair-config.md) for current settings.

Sizer diagnostics use spdlog: `--log-level debug|info|warn|error|off`, `--log FILE`.
Path reports accepted edits and phase events at info level; debug adds rejection
reasons, gains, candidates and search credits. VG/GOBI report backend and solve
cost. OpenROAD/STA use their own logger. Tcl failures stop the flow.

## Paper-based PBBI

```sh
build/src/Sizer design.tcl --flow pbbi --output repaired
build/src/Sizer design.tcl --flow pbbi,drv,setup --output repaired
python3 scripts/benchmark_ispd26.py --output results/ispd26-pbbi-benchmark-20261125 \
  --designs aes_cipher_top jpeg_encoder --profiles baseline vg path pbbi
```

PBBI uses its own path tree and cost-aware dynamic programming across fixed gate
arcs. It does not invoke the existing Path heuristic. The initial implementation
samples up to 64 setup paths and bounds each Pareto frontier at 128 candidates;
`buffer.pbbi.max_paths` and `buffer.pbbi.max_frontier=unlimited` control these
limits. A buffer count limit skips a whole path, never part of its joint plan.
Disjoint path plans are legalized and checked together with full STA; timing,
hold or electrical regression rolls back the batch.

This is an initial implementation of the buffer-only method in Sze et al.,
DAC 2005. Buffer-aware estimation is restricted to sampled paths, and unsampled
nets are not processed. Full-network buffer-aware STA and simultaneous gate
sizing are not implemented. See [algorithm details](docs/buffer-algorithms.md).

## Six-design benchmark

```sh
python3 scripts/benchmark_ispd26.py --output results/ispd26-benchmark-20261125
python3 scripts/benchmark_ispd26.py --output results/ispd26-benchmark-20261125 --report-only
python3 scripts/benchmark_ispd26.py --output results/ispd26-benchmark-20261125 --report-only --markdown
```

Inputs default to `benchmark/ispd26/`, containing the six `design/<name>/`
inputs (DEF, Verilog, SDC and `lib_setup.tcl`) and shared `platform/ASAP7/`.
Use `--benchmark /path/to/ISPD26` to select another dataset. Benchmark data
remain local and are excluded from Git.

The default runs AES, JPEG, Ariane and their v2 designs, each with baseline,
drv+setup, VG CPU, GOBI CUDA and Path. Every repaired output is independently
reloaded for placement, supply, forbidden-cell and STA/PPA checks. Successful
runs discard generated DEF/V/ODB and keep scripts, logs and JSON. Failed cases
retain their outputs. Identical completed cases can be reused by rerunning the
same command. `--dry-run` writes input scripts and executable commands only.
`--report-only` reads saved results and regenerates tables without loading the
binary or benchmark inputs; add `--markdown` for the comparison table.

Each task has `run.sh` for manual invocation. `comparison.md` contains the
drv+setup/VG/Path summary; `tables.txt` and `tables.md` contain GPU and Path tables.
`drv+setup` in report tables means `--flow drv,setup`.
The process timeout belongs to the benchmark runner, not the search algorithm.

## ECC / ICS55 benchmark

```sh
python3 scripts/benchmark_ecc.py --output results/ecc-ics55-benchmark-20261125 --update-docs
python3 scripts/benchmark_ecc.py --output results/ecc-ics55-benchmark-20261125 --report-only
```

Inputs default to `benchmark/ecc_ics55_inputs/`. The runner discovers both
placement snapshots (PR329: 36 designs; PR342: 32), verifies their hashes,
and reads the technology paths and dont-use patterns from each snapshot's
metadata. It preserves the input SDC and uses MET2 LEF RC for placement
estimation. All profiles use the four buffer types listed in the process metadata,
within GOBI's 32-type CUDA limit. The referenced PDK files must be accessible.

Each design runs baseline, drv+setup, VG, GOBI and Path, with the same independent
output checks and report format as the six-design benchmark. Use `--batches`,
`--designs` or `--profiles` to select a subset. `status.json` tracks progress;
`--update-docs` refreshes the ECC section of `docs/benchmark.md` after each design.
Successful runs discard generated DEF/V/ODB. Failed cases retain outputs for review.

## Code checks and architecture

```sh
python3 scripts/check_cpp.py --build-dir build --tool clang-tidy
python3 scripts/check_cpp.py --build-dir build --tool clangd
```

Use `--executable /usr/lib/llvm-18/bin/clang-tidy` or `clangd` if needed. The
checker reads the actual compilation database and translates NVCC flags for
Clang's CUDA parser. It does not replace compilation or GPU runtime tests.

[Architecture](docs/modules-and-classes.md) separates application/session,
analysis, repair, algorithms and actions. OpenDB is the topology source of truth;
OpenSTA owns models and timing. Algorithms expose read-only solving/candidate
APIs. Actions apply edits; repair owns STA acceptance, transactions and rollback.
