#!/usr/bin/env python3
"""Build the offline DCI solver, execute selected families, and check each result."""
import argparse
import concurrent.futures as futures
import fcntl
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import time

from verify import P, check_graph, verify, require

ROOT = Path(__file__).resolve().parent
FAMILIES = ('3ladder', '3tennis', '4a', '4b', '4c', '4d', '4e', '4f')
POINTS = ((11, 17), (19, 23))
FILES = ('basis.txt', 'connection.txt', 'probes.txt', 'solver.log')
SOURCES = [ROOT/'run.py', ROOT/'verify.py', *sorted((ROOT/'src').glob('*.hpp')),
           ROOT/'src/search.cpp']


def digest(data):
    return hashlib.sha256(data).hexdigest()


def read(path):
    return json.loads(path.read_text())


def dump(path, data):
    path.write_text(json.dumps(data, indent=2, sort_keys=True) + '\n')


def config(name):
    case = read(ROOT/'cases'/f'{name}.json')
    require(case['loops'] == int(name[0]), 'loop mismatch')
    require(len(case['targets']) == (2 if name in ('4d', '4f') else 1), 'wrong target count')
    for t in case['targets']:
        check_graph([case['loops'], *t])
    return case


def lines(graphs):
    return ''.join(' '.join(map(str, g)) + '\n' for g in graphs)


def solve(work, directory, case, xy):
    data = lines([[case['loops'], *g] for g in case['targets']])
    with (directory/'solver.log').open('w') as log:
        job = subprocess.run([str(work/'engine'), '14', '0', *map(str, xy)],
                             input=data, text=True, stdout=log, stderr=log,
                             cwd=directory)
    if job.returncode:
        tail = (directory/'solver.log').read_text().splitlines()[-5:]
        raise RuntimeError(f'engine exit {job.returncode}\n' + '\n'.join(tail))
    for file in ('miss',):
        (directory/file).unlink(missing_ok=True)


def inspect(directory, case):
    data = verify(directory, case)
    log = (directory/'solver.log').read_text()
    audit = re.findall(r'^checked (\d+) equations on 2 assignments$', log, re.M)
    ranks = re.findall(r'^rank (\d+) of (\d+) work (\d+)$', log, re.M)
    require(len(audit) == 1 and ranks, 'no recorded IBP audit')
    rank, columns, work = map(int, ranks[-1])
    return dict(data, ibp_rows=int(audit[0]), rank=rank, columns=columns,
                rounds=len(ranks), last_elimination_work=work,
                files={name: digest((directory/name).read_bytes()) for name in FILES})


def task(work, dest, name, case, xy, fingerprint, audit_only):
    x, y = xy
    path = dest/name/f'{x}-{y}'
    base = dict(family=name, prime=P, point=list(xy), fingerprint=fingerprint)
    if path.exists():
        report = read(path/'report.json')
        for k, v in {**base, **inspect(path, case)}.items():
            require(report.get(k) == v, f'{path} mismatch in {k}, use a fresh output directory')
        return 'rechecked', report
    require(not audit_only, f'missing output {path}')
    path.parent.mkdir(parents=True, exist_ok=True)
    stage = Path(tempfile.mkdtemp(prefix=f'.{x}-{y}-', dir=path.parent))
    try:
        start = time.monotonic()
        solve(work, stage, case, xy)
        report = {**base, **inspect(stage, case)}
        report['seconds'] = round(time.monotonic() - start, 3)
        dump(stage/'report.json', report)
        stage.rename(path)
    except Exception as e:
        raise RuntimeError(f'failed in {stage}: {e}') from e
    return 'computed', report


def run(args, dest, work):
    selected = list(dict.fromkeys(args.case or FAMILIES))
    points = list(dict.fromkeys(map(tuple, args.point or POINTS)))
    for x, y in points:
        require(1 < x < P-1 and 1 < y < P-1 and x != y and x+y != P,
                'use distinct regular field points, e.g. --point 11 17')
    cases = {name: config(name) for name in selected}
    code = {str(p.relative_to(ROOT)): digest(p.read_bytes()) for p in SOURCES}
    todo = []
    for n, c in cases.items():
        fingerprint = digest(json.dumps([code, c], sort_keys=True).encode())
        todo.extend((n, c, xy, fingerprint) for xy in points)
    if not args.verify_only and any(not (dest/n/f'{x}-{y}').exists()
                                    for n, _, (x, y), _ in todo):
        compiler = shutil.which(os.getenv('CXX', 'g++'))
        require(compiler, 'set CXX to a C++20 compiler')
        print('Building the C++20 solver', flush=True)
        subprocess.run([compiler, '-O3', '-std=c++20', '-Wall', '-Wextra',
                        str(ROOT/'src/search.cpp'), '-o', str(work/'engine')], check=True)
    # Start the expensive reductions first. Each process uses a single thread.
    todo.sort(key=lambda q: '4e 4c 4b 4a 3tennis 4f 4d 3ladder'.split().index(q[0]))
    results, errors = [], []
    with futures.ThreadPoolExecutor(max_workers=min(args.jobs, len(todo))) as pool:
        jobs = {pool.submit(task, work, dest, *q, args.verify_only): q for q in todo}
        for job in futures.as_completed(jobs):
            name, _, xy, _ = jobs[job]
            try:
                action, row = job.result()
                results.append(row)
                print(f"{name} {xy} {action}   dim={row['dimension']}   "
                      f"inputs={row['target_columns']}   curvature=0/{row['curvature_entries']}",
                      flush=True)
            except Exception as exc:
                errors.append(f'{name} {xy} {exc}')
                print(errors[-1], file=sys.stderr, flush=True)
    require(not errors, f'{len(errors)} failed runs')
    for n in selected:
        agree = {(r['files']['basis.txt'], r['files']['probes.txt'],
                  tuple(map(tuple, r['target_columns'])), r['rank']) for r in results if r['family'] == n}
        require(len(agree) == 1, f'{n} inconsistent rank, basis or inputs between points')
    print(f'PASS   {len(results)} systems   {dest}')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    choices = parser.add_mutually_exclusive_group()
    choices.add_argument('--case', choices=FAMILIES, action='append', help='repeatable')
    choices.add_argument('--all', action='store_true', help='run all eight (default)')
    parser.add_argument('--point', type=int, nargs=2, metavar=('X', 'Y'), action='append',
                        help='repeatable, defaults to (11,17) and (19,23)')
    parser.add_argument('--jobs', type=int, default=min(4, os.cpu_count() or 1))
    parser.add_argument('--out', type=Path, default=Path('runs'))
    parser.add_argument('--verify-only', action='store_true', help='recheck saved files')
    args = parser.parse_args()
    require(1 <= args.jobs <= 24, 'choose 1 through 24 workers')
    dest = args.out.resolve()
    if not args.verify_only:
        dest.mkdir(parents=True, exist_ok=True)
    with (dest/'.lock').open('a') as lock, tempfile.TemporaryDirectory() as work:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        run(args, dest, Path(work).resolve())


if __name__ == '__main__':
    try:
        main()
    except (ValueError, OSError, KeyError, RuntimeError, subprocess.CalledProcessError) as exc:
        sys.exit(f'FAIL   {exc}')
