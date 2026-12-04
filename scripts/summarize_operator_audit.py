#!/usr/bin/env python3
"""Summarize candidate gains and within-net rankings from the isolated ECO audit."""
import argparse
import csv
from collections import defaultdict
from pathlib import Path
from statistics import median

EPS = 0.1  # ps


def safe(row):
    return (all(row['delta_' + key] >= -EPS for key in ('tns', 'hold_slack', 'hold_tns'))
            and all(row['delta_' + key] <= 0 for key in ('slew', 'cap', 'fanout')))


def write_tsv(path, header, records):
    with path.open('w') as out:
        writer = csv.writer(out, delimiter='\t')
        writer.writerow(header)
        writer.writerows(records)


def summarize(folder):
    with (folder / 'candidates.tsv').open() as f:
        rows = list(csv.DictReader(f, delimiter='\t'))
    baseline = {}
    groups = defaultdict(list)
    for r in rows:
        for key in list(r):
            if key.startswith(('before_', 'after_', 'delta_', 'prediction_')):
                r[key] = float(r[key])
        before = tuple(value for key, value in r.items() if key.startswith('before_'))
        if before != baseline.setdefault(r['fixture'], before):
            raise ValueError(f"Baseline drift in {r['fixture']}")
        if not r['operator'].startswith('Oracle'):
            groups[r['operator']].append(r)
    summary, ranks = [], []
    for op, records in sorted(groups.items()):
        per_net = defaultdict(list)
        for r in records:
            per_net[r['fixture'], r['net']].append(r)
        hits = 0
        ranked = 0
        for (fixture, net), subset in per_net.items():
            if len(subset) < 2:
                continue
            ranked += 1
            pick = max(subset, key=lambda r: r['prediction_ps'])
            best = max(subset, key=lambda r: r['delta_worst_slack'])
            regret = best['delta_worst_slack'] - pick['delta_worst_slack']
            hits += regret <= EPS
            ranks.append([op, fixture, net, len(subset), pick['id'], best['id'], regret])
        summary.append([op, len(records), sum(r['delta_worst_slack'] > EPS for r in records),
                        sum(r['delta_worst_slack'] > EPS and safe(r) for r in records),
                        median(r['prediction_ps'] for r in records),
                        median(r['delta_endpoint'] for r in records),
                        median(r['delta_worst_slack'] for r in records),
                        median(abs(r['prediction_ps'] - r['delta_worst_slack']) for r in records),
                        hits, ranked])
    write_tsv(folder/'operators.tsv',
              ['operator','candidates','wns_wins','guarded_wins','median_pred_ps','median_endpoint_ps',
               'median_wns_ps','median_abs_pred_minus_wns_ps','top1_hits','ranked_groups'],summary)
    write_tsv(folder/'rankings.tsv',['operator','fixture','net','count','pred_top_id','sta_top_id','regret_ps'],ranks)
    records = []
    for fixture, op_names in [('wire',['OracleBuffer','SplitLoad','GrBuffer','JointDapBuffer']),
                              ('chain',['OracleChain','ChainResize'])]:
        for op in op_names:
            subset = [r for r in rows if (r['fixture'],r['net'],r['operator']) == (fixture,'n',op)]
            for guard in (False, True):
                eligible = [r for r in subset if not guard or safe(r)]
                best = max(eligible,key=lambda r:r['delta_worst_slack'],default=None)
                records.append([fixture,op,guard,len(eligible),*([best[k] for k in
                    ('id','key','prediction_ps','delta_worst_slack','delta_tns','delta_hold_slack','delta_area_um2')] if best else ['']*7)])
    write_tsv(folder/'oracles.tsv',['fixture','operator','guarded','eligible','id','key','pred_ps','wns_ps',
                                   'tns_ps','hold_ps','area_um2'],records)
    return summary


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('folder', type=Path)
    summarize(parser.parse_args().folder)
