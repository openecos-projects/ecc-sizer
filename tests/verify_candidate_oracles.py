#!/usr/bin/env python3
"""Check the four finite-domain optimum claims against a fresh candidate audit."""
import argparse
import csv
import itertools
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from summarize_operator_audit import EPS, safe, summarize


def check(rows, domain, winner, expected_gain, eligible=lambda row: True):
    by_key = {row["key"]: row for row in rows}
    if set(by_key) != domain or len(rows) != len(domain):
        raise ValueError(f"{winner}: incomplete or duplicated domain "
                         f"({len(rows)} rows, {len(by_key)} keys, expected {len(domain)})")
    choices = [row for row in rows if eligible(row)]
    reference = by_key[winner]
    if not eligible(reference):
        raise ValueError(f"{winner}: expected reference is infeasible")
    best = max(choices, key=lambda row: row["delta_worst_slack"])
    gain = reference["delta_worst_slack"]
    if abs(gain - expected_gain) > EPS or best["delta_worst_slack"] - gain > EPS:
        raise ValueError(f"{winner}: expected {expected_gain} ps, measured {gain}; "
                         f"best measured {best['key']} at {best['delta_worst_slack']} ps")
    print(f"{winner}: {gain:.3f} ps, optimal within {EPS} ps over "
          f"{len(choices)} eligible / {len(domain)} enumerated")


def verify(folder):
    with (folder / "errors.tsv").open() as f:
        if any(csv.DictReader(f, delimiter="\t")):
            raise ValueError("audit contains failed measurements")
    summarize(folder)  # Also checks that all runs of each fixture use the same baseline.
    with (folder / "candidates.tsv").open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    for row in rows:
        for key in row:
            if key.startswith("delta_"):
                row[key] = float(row[key])
    def subset(fixture, operator):
        return [r for r in rows if (r["fixture"], r["operator"], r["net"]) == (fixture, operator, "n")]

    bufs = [f"BUF_X{drive}" for drive in (1, 2, 4, 8, 16, 32)]
    chain_domain = {",".join(p) for p in itertools.product(bufs, repeat=3)}
    chain = subset("chain", "OracleChain")
    check(chain, chain_domain, "BUF_X4,BUF_X8,BUF_X16", 100.823)
    check(chain, chain_domain, "BUF_X2,BUF_X4,BUF_X16", 99.432,
          lambda r: safe(r) and r["delta_area_um2"] <= 7.182 + 1e-6)
    cells = bufs + [f"CLKBUF_X{drive}" for drive in (1, 2, 3)]
    wire_domain = {"keep"} | {f"{mask},{site},{master}" for mask, site, master
                              in itertools.product(range(1, 16), (-1, 25, 85, 145), cells)}
    wire = subset("wire", "OracleBuffer")
    check(wire, wire_domain, "14,-1,CLKBUF_X1", 55.587)
    check(wire, wire_domain, "15,-1,BUF_X8", 19.096, safe)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    verify(parser.parse_args().folder)
