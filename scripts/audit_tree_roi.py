#!/usr/bin/env python3
"""Compare tree ranking rules at fixed full validation budgets on small circuits."""
import argparse
import csv
import math
import os
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
FIELDS = ("denominator", "local_setup_ps", "local_hold_cost_ps", "actual_setup_ps",
          "actual_hold_cost_ps", "delta_tns_ps", "delta_hold_wns_ps", "delta_hold_tns_ps",
          "delta_slew", "delta_cap", "delta_fanout", "delta_area_um2")


def run(binary, fixture, profile, index):
    env = dict(os.environ, ECC_ROI_TREE=fixture, ECC_ROI_PROFILE=str(profile),
               ECC_ROI_INDEX=str(index), OMP_NUM_THREADS="1")
    proc = subprocess.run([binary, "--gtest_filter=CandidateProbeTest.IndependentTreeRoiPolicy"],
                          cwd=ROOT / "thirdparty/OpenROAD/src/est", env=env, text=True,
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=120)
    if proc.returncode:
        raise RuntimeError(f"{fixture}/{profile}/{index}\n{proc.stdout}")
    prefix = "TREE_COUNT " if index < 0 else "TREE_ROI\t"
    value, = [line.removeprefix(prefix) for line in proc.stdout.splitlines()
              if line.startswith(prefix)]
    if index < 0:
        return int(value)
    key, *numbers = value.split("\t")
    data = dict(zip(FIELDS, map(float, numbers), strict=True))
    if not all(map(math.isfinite, data.values())) or data["denominator"] <= 0:
        raise ValueError(f"{key}: invalid measurements {data}")
    return dict(fixture=fixture, profile=profile, key=key, **data)


def write(path, rows):
    with path.open("w") as out:
        writer = csv.DictWriter(out, fieldnames=rows[0].keys(), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def compare(candidates):
    # The final labels take no part in ranking. Reject a failed electrical check
    # or nonpositive measured utility and return to the original tree.
    scored = []
    for c in candidates:
        d = c["denominator"]
        actual = (c["actual_setup_ps"] - c["actual_hold_cost_ps"]) / d
        valid = all(c[k] <= 0 for k in ("delta_slew", "delta_cap", "delta_fanout"))
        scored.append(dict(key=c["key"], setup=c["local_setup_ps"],
                           roi=c["local_setup_ps"] / d,
                           priced_roi=(c["local_setup_ps"] - c["local_hold_cost_ps"]) / d,
                           actual=actual, accepted=max(0.0, actual) if valid else 0.0))
    scored.insert(0, dict(key="no_edit", setup=0., roi=0., priced_roi=0.,
                          actual=0., accepted=0.))
    best = max(scored, key=lambda x: x["accepted"])
    rows = []
    for policy in ("setup", "roi", "priced_roi"):
        queue = sorted((x for x in scored if x[policy] > 0),
                       key=lambda x: -x[policy])
        for budget in (1, 2):
            trials = queue[:budget]
            winner = max([scored[0], *trials], key=lambda x: x["accepted"])
            rows.append(dict(fixture=candidates[0]["fixture"], profile=candidates[0]["profile"],
                             count=len(candidates), policy=policy, budget=budget,
                             validated=len(trials), nominees=",".join(x["key"] for x in trials),
                             winner=winner["key"], realized_score=winner["accepted"],
                             best=best["key"], best_score=best["accepted"],
                             regret=best["accepted"] - winner["accepted"]))
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, default=ROOT / "build/src/ecc_sizer_candidate_probe_test")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    binary = args.binary.resolve()
    records, decisions = [], []
    with ThreadPoolExecutor(args.workers) as pool:
        for fixture in ("tree", "large_tree", "polarity"):
            for profile in ("ample", "tight", "one_tight"):
                count = run(binary, fixture, profile, -1)
                candidates = list(pool.map(lambda i: run(binary, fixture, profile, i), range(count)))
                if not candidates or len({c["key"] for c in candidates}) != count:
                    raise ValueError(f"Incomplete candidate set in {fixture}/{profile}")
                records.extend(candidates)
                decisions.extend(compare(candidates))
    write(args.output / "candidates.tsv", records)
    write(args.output / "decisions.tsv", decisions)


if __name__ == "__main__":
    main()
