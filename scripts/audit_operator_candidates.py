#!/usr/bin/env python3
"""Measure production-generated setup ECOs independently on small placed circuits."""
import argparse
import concurrent.futures
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess

ROOT = Path(__file__).resolve().parents[1]
FIELDS = ('endpoint', 'worst_slack', 'tns', 'hold_slack', 'hold_tns', 'slew', 'cap', 'fanout', 'area_um2')
BASE = ['fixture', 'id', 'operator', 'net', 'key', 'prediction_ps']


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--binary', type=Path, default=ROOT/'build/src/ecc_sizer_candidate_probe_test')
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--fixtures', nargs='+', default=['chain','wire','fan','tree','logic','vt','large_tree','pin','longwire','capture','capture_x1','tree_portfolio','large_portfolio','polarity_portfolio'])
    parser.add_argument('--workers', type=int, default=4)
    args = parser.parse_args()
    binary, out = args.binary.resolve(), args.output.resolve()
    out.mkdir(parents=True, exist_ok=True)
    def run(fixture, pick):
        result = subprocess.run([binary, '--gtest_filter=CandidateProbeTest.IndependentPlacementSta'],
            env=dict(os.environ, ECC_AUDIT_FIXTURE=fixture, ECC_AUDIT_PICK=str(pick), OMP_NUM_THREADS='1'),
            cwd=ROOT/'thirdparty/OpenROAD/src/est', text=True, stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT, timeout=120)
        if result.returncode:
            path=out/f'{fixture}-{pick}.log'
            path.write_text(result.stdout)
            raise RuntimeError(f'{path.name}: exit {result.returncode}')
        marker='AUDIT_PLAN' if pick=='list' else 'AUDIT_MEASURE'
        return [s.split('\t')[1:] for s in result.stdout.splitlines() if s.startswith(marker+'\t')]

    plans=[]
    manifest={'binary_sha256': hashlib.sha256(binary.read_bytes()).hexdigest(), 'fixtures': {}}
    for fixture in args.fixtures:
        catalog=run(fixture,'list')
        manifest['fixtures'][fixture]=len(catalog)
        plans.extend([[fixture,*row] for row in catalog])
    (out/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    print(manifest, flush=True)
    def measure(plan):
        rows=run(plan[0],plan[1])
        if len(rows)!=1 or rows[0][:4]!=plan[1:5] or (not plan[2].startswith('RT/') and rows[0][4]!=plan[5]):
            raise RuntimeError(f'Candidate identity/prediction mismatch for {plan}')
        values=list(map(float,rows[0][5:]))
        if len(values)!=2*len(FIELDS) or not all(map(math.isfinite,values)):
            raise ValueError(f'Invalid measurement: {plan}')
        return [*plan[:5],rows[0][4],*values,*[b-a for a,b in zip(values[:len(FIELDS)],values[len(FIELDS):])]]
    with (out/'candidates.tsv').open('w') as f, concurrent.futures.ThreadPoolExecutor(args.workers) as pool:
        writer=csv.writer(f, delimiter='\t')
        writer.writerow(BASE+[prefix+k for prefix in ('before_','after_','delta_') for k in FIELDS])
        errors=[]
        futures=[pool.submit(measure,p) for p in plans]
        for plan,future in zip(plans,futures):
            try: writer.writerow(future.result())
            except Exception as exc: errors.append([*plan,str(exc)])
        with (out/'errors.tsv').open('w') as ef:
            csv.writer(ef,delimiter='\t').writerows([BASE+['reason'],*errors])
    print(f'{len(plans)-len(errors)}/{len(plans)} measured',flush=True)
    if errors: raise SystemExit(1)


if __name__=='__main__':
    main()
