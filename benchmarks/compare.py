#!/usr/bin/env python3
"""Compare two completed runs, including different finite covers."""
import argparse
import csv
import json
import os
from pathlib import Path
import subprocess
import tempfile

from run_suite import read, checksum


def check(test, message):
    if not test:
        raise ValueError(message)


def data(root, case):
    item = read(root/case/'accepted.json')
    d = root/case/case
    paths = [d/'11-17-trace', d/'19-23', d/'analytic']
    for path in paths:
        report = read(path/'report.json')
        for name, digest in report['sha256'].items():
            check(checksum(path/name) == digest, f'modified artifact {path/name}')
    a = read(paths[-1]/'report.json')
    check(a['dimension'] == item['dimension'] and
          a['dimension']**2 == a['exact_curvature_zeros'] == item['curvature_zeros'],
          f'{case} inconsistent exact report')
    check(a['dimension'] + a['removed'] == item['basis'] <= 600, f'{case} invalid cover')
    for key, name in [('matrix', 'connection.tsv'), ('final_basis', 'analytic-basis.txt'),
                      ('basis_map', 'basis-map.tsv'), ('raw', 'unreduced.tsv')]:
        check(item[key] == a['sha256'][name], f'{case} invalid {key}')
    return item, a, paths[0], paths[-1]


def compare(root, left, right, plan, exe, out, name):
    inputs = root/'cases'/f'{name}.json'
    count = len(read(inputs)['targets'])
    old, _, q1, p1 = data(left, name)
    new, exact, q2, p2 = data(right, name)
    check(checksum(inputs) == plan['graphs'][name] == old['graph'] == new['graph'],
          f'{name} graph mismatch')
    for x, y in plan['points']:
        path = out/f'{name}-{x}-{y}.log'
        with path.open('w') as log:
            subprocess.run([exe, str(x), str(y), str(count), q1, p1, q2, p2],
                           stdout=log, stderr=subprocess.STDOUT, check=True)
        check('PASS ' in path.read_text(), f'incomplete cross-check in {path}')
    identical = all(old[k] == new[k] for k in ('matrix', 'final_basis', 'basis_map', 'raw'))
    if old['selection'] == new['selection'] and (q1/'basis.txt').read_bytes() == (q2/'basis.txt').read_bytes():
        check(identical, f'{name} same selected system and cover, different analytical result')
    ratio = old['seconds']/new['seconds']
    return dict(case=name, old_seconds=old['seconds'], new_seconds=new['seconds'],
                speedup=round(ratio, 4), slower=ratio < 1, old_dimension=old['dimension'],
                new_dimension=new['dimension'], old_kib=old['peak_kib'], new_kib=new['peak_kib'],
                same_matrices=identical, direct=exact.get('direct_outputs'),
                firefly=exact.get('firefly_outputs'), transfers=exact.get('transfer_count'),
                cross_checks=len(plan['points']), targets=count)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('baseline', type=Path)
    parser.add_argument('candidate', type=Path)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[1]
    a, b = read(args.baseline/'plan.json'), read(args.candidate/'plan.json')
    for key in ('points', 'graphs', 'cpus', 'ratracer'):
        check(a[key] == b[key], f'different {key}')
    check(list(a['graphs']) == list(b['graphs']), 'case order differs')
    check(len(a['points']) >= 2 and a['graphs'], 'missing controls')
    args.out.mkdir(parents=True, exist_ok=False)
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp)/'compare'
        subprocess.run([os.getenv('CXX', 'g++'), '-std=c++20', '-O3',
                        root/'benchmarks/compare.cpp', '-o', exe, '-lflint', '-lgmp',
                        '-lmpfr'], check=True)
        rows = []
        for name in a['graphs']:
            row = compare(root, args.baseline, args.candidate, a, exe, args.out, name)
            print(name, row['speedup'], 'PASS', flush=True)
            rows.append(row)
    with (args.out/'regression.tsv').open('w', newline='') as file:
        writer = csv.DictWriter(file, fieldnames=rows[0].keys(), delimiter='\t')
        writer.writeheader()
        writer.writerows(rows)
    summary = dict(baseline=a['commit'], candidate=b['commit'], cases=len(rows),
                   slower=[r['case'] for r in rows if r['slower']],
                   seconds_ratio=sum(r['old_seconds'] for r in rows)/sum(r['new_seconds'] for r in rows))
    (args.out/'result.json').write_text(json.dumps(summary, indent=2)+'\n')


if __name__ == '__main__':
    main()
