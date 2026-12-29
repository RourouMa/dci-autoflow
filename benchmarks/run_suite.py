#!/usr/bin/env python3
"""Cold-run one DCI checkout. Keep the resulting directory for comparison."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
from hashlib import sha256
import json
import os
from pathlib import Path
import subprocess
import sys
import time


def read(p):
    return json.loads(p.read_text())


def checksum(p):
    h = sha256()
    with p.open('rb') as f:
        for block in iter(lambda: f.read(1 << 20), b''):
            h.update(block)
    return h.hexdigest()


def cli():
    a = argparse.ArgumentParser(description=__doc__)
    a.add_argument('--source', required=True, type=Path)
    a.add_argument('--out', required=True, type=Path)
    a.add_argument('--jobs', type=int, default=24)
    a.add_argument('--ratracer', required=True, type=Path)
    a.add_argument('--whole-pool', action='store_true')
    a.add_argument('--case', action='append', dest='cases')
    args = a.parse_args()
    src, out = args.source.resolve(), args.out.resolve()
    catalog = {p.stem: p for p in sorted((src/'cases').glob('*.json'))}
    cases = list(dict.fromkeys(args.cases or catalog))
    if not cases or not set(cases) <= catalog.keys():
        a.error('unknown or missing case')
    cpus = sorted(os.sched_getaffinity(0))[:args.jobs]
    if len(cpus) != args.jobs or not 1 <= args.jobs <= 24:
        a.error('choose 1 to 24 available logical CPUs')
    out.mkdir(parents=True, exist_ok=False)
    def git(*args):
        return subprocess.check_output(['git', *args], cwd=src, text=True).strip()
    if git('status', '--porcelain', '--untracked-files=no'):
        raise RuntimeError('commit tracked changes before measuring')
    lanes = min(2, len(cases), args.jobs)
    groups = [cpus[i::lanes] for i in range(lanes)]
    plan = dict(commit=git('rev-parse', 'HEAD'), cpus=groups, points=[[11,17],[19,23]],
                whole_pool=args.whole_pool, graphs={n:checksum(catalog[n]) for n in cases},
                ratracer=checksum(args.ratracer/'ratracer'))
    (out/'plan.json').write_text(json.dumps(plan, indent=2)+'\n')
    def lane(group, partition):
        for name in partition:
            root = out/name
            root.mkdir()
            command = [sys.executable, '-B', str(src/'run.py'), '--case', name,
                       '--out', str(root), '--jobs', str(len(group)), '--ratracer',
                       str(args.ratracer.resolve()), '--backend', 'auto']
            if args.whole_pool:
                command.append('--whole-pool')
            t = time.monotonic()
            with (root/'run.log').open('w') as log:
                print('START', name, group, flush=True)
                # Peak RSS is the maximum for one process, not the group sum.
                proc = subprocess.run(['taskset', '-c', ','.join(map(str,group)),
                                       '/usr/bin/time', '-f', '%U %S %M', '-o',
                                       str(root/'usage.txt'), *command],
                                      cwd=src, stdout=log, stderr=subprocess.STDOUT)
                wall = time.monotonic()-t
                if proc.returncode:
                    print('FAIL', name, proc.returncode, flush=True)
                    continue
                subprocess.run(command+['--verify-only'], cwd=src, stdout=log,
                               stderr=subprocess.STDOUT, check=True)
            d = root/name
            first = read(d/'11-17-trace/report.json')
            control = read(d/'19-23/report.json')
            exact = read(d/'analytic/report.json')
            if exact['exact_curvature_zeros'] != exact['dimension']**2:
                raise RuntimeError('non-flat result')
            if first['dimension'] > 600 or first['dimension'] != control['dimension']:
                raise RuntimeError('inconsistent cover')
            if len(read(catalog[name])['targets']) > exact['input_count']:
                raise RuntimeError('missing inputs')
            user, system, peak = (root/'usage.txt').read_text().split()
            row = dict(case=name, seconds=round(wall,3), cpu=round(float(user)+float(system),3),
                       peak_kib=int(peak), search=first['search_seconds'], control=control['search_seconds'],
                       replay=first['export_seconds'], lower=first.get('lower',{}).get('total_seconds',0),
                       trace=exact.get('ratRacer_seconds',0), firefly=exact.get('firefly_seconds',0),
                       exact=exact['exact_seconds'], basis=first['dimension'],
                       dimension=exact['dimension'], rows=first['ibp_rows'], selected=first['selected_ibps'],
                       curvature_zeros=exact['exact_curvature_zeros'], backend=exact['backend'],
                       graph=checksum(catalog[name]), selection=checksum(d/'11-17-trace/selection.txt'),
                       matrix=checksum(d/'analytic/connection.tsv'),
                       raw=checksum(d/'analytic/unreduced.tsv'),
                       basis_map=checksum(d/'analytic/basis-map.tsv'),
                       final_basis=checksum(d/'analytic/analytic-basis.txt'))
            (root/'accepted.json').write_text(json.dumps(row,indent=2)+'\n')
            print('PASS', name, row['seconds'], row['dimension'], flush=True)
    with ThreadPoolExecutor(lanes) as pool:
        jobs = [pool.submit(lane,g,cases[i::lanes]) for i,g in enumerate(groups)]
        for j in jobs:
            j.result()
    rows = [read(out/n/'accepted.json') for n in cases if (out/n/'accepted.json').is_file()]
    if rows:
        with (out/'summary.tsv').open('w', newline='') as f:
            w = csv.DictWriter(f, fieldnames=rows[0].keys(), delimiter='\t')
            w.writeheader()
            w.writerows(rows)
    if len(rows) != len(cases):
        raise RuntimeError('incomplete suite')


if __name__ == '__main__':
    cli()
