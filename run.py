#!/usr/bin/env python3
"""Build the offline DCI solver, execute selected families, and check each result."""
import argparse
import concurrent.futures as futures
import csv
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
SOURCES = [ROOT/'run.py', ROOT/'verify.py', *sorted((ROOT/'src').glob('*.hpp')),
           ROOT/'src/search.cpp', *sorted((ROOT/'analytic').glob('*.cpp'))]


def digest(data):
    return hashlib.sha256(data).hexdigest()


def read(path):
    return json.loads(path.read_text())


def dump(path, data):
    path.write_text(json.dumps(data, indent=2, sort_keys=True) + '\n')


def load_graph(path):
    case = read(path)
    require(isinstance(case, dict) and set(case) == {'loops', 'targets'},
            'only graph inputs are allowed')
    n, targets = case['loops'], case['targets']
    require(type(n) is int and n in (3, 4), 'expected three or four loops')
    require(isinstance(targets, list) and 0 < len(targets) <= 600, 'missing or excessive targets')
    for t in targets:
        require(isinstance(t, list) and all(type(i) is int for i in t), 'integer indices required')
        check_graph([n, *t])
    require(len(set(map(tuple, targets))) == len(targets), 'repeated target')
    return case


def config(name):
    return load_graph(ROOT/'cases'/f'{name}.json')


def lines(graphs):
    return ''.join(' '.join(map(str, g)) + '\n' for g in graphs)


def digest_file(path):
    h = hashlib.sha256()
    with path.open('rb') as src:
        for part in iter(lambda: src.read(1 << 20), b''):
            h.update(part)
    return h.hexdigest()


def execute(cmd, cwd, log, stdin=None, timeout=None, env=None):
    t = time.monotonic()
    with (cwd/log).open('w') as out:
        proc = subprocess.run(cmd, input=stdin, cwd=cwd, text=True, timeout=timeout,
                              stdout=out, stderr=subprocess.STDOUT, env=env)
    if proc.returncode:
        tail = (cwd/log).read_text(errors='replace').splitlines()[-6:]
        raise RuntimeError(f'{cwd/log} exit {proc.returncode}\n' + '\n'.join(tail))
    return round(time.monotonic() - t, 4)


def build(work, rr, numeric):
    compiler = shutil.which(os.getenv('CXX', 'g++'))
    require(compiler, 'set CXX to a C++20 compiler')
    flags = [compiler, '-std=c++20', '-O3', '-Wall', '-Wextra']
    subprocess.run([*flags, ROOT/'src/search.cpp', '-o', work/'engine'], check=True)
    if numeric:
        return
    subprocess.run([*flags, ROOT/'analytic/algebra.cpp', '-pthread', '-lflint', '-lgmp', '-lmpfr',
                    '-o', work/'algebra'], check=True)
    if rr:
        libs = [rr/'build/lib'/f'lib{n}.a' for n in ('flint', 'mpfr', 'gmp', 'z')]
        require(all(x.is_file() for x in [rr/'ratbox.h', rr/'ratracer.h',
                                          rr/'ratracer', *libs]), 'incomplete RatRacer build')
        subprocess.run([compiler, '-O3', '-std=gnu++17', '-march=native', '-fopenmp',
                        '-ffunction-sections', '-fdata-sections', '-Wl,--gc-sections',
                        '-isystem', rr, '-isystem', rr/'build/include',
                        ROOT/'analytic/trace.cpp', *libs, '-ldl', '-lpthread',
                        '-o', work/'trace'], check=True)


def discover(work, d, case, xy, trace, strict, rounds):
    data = lines([[case['loops'], *g] for g in case['targets']])
    cmd = [work/'engine', str(rounds), *map(str, xy)]
    seconds = execute(cmd + (['trace'] if trace else []), d, 'solver.log', data)
    result = verify(d, case, strict=strict)
    log = (d/'solver.log').read_text()
    audit = re.findall(r'^checked (\d+) equations on 2 assignments$', log, re.M)
    ranks = re.findall(r'^rank (\d+) of (\d+) work (\d+)$', log.split('located ')[0], re.M)
    require(len(audit) == 1 and ranks, 'missing IBP audit')
    rank, columns, _ = map(int, ranks[-1])
    result.update(ibp_rows=int(audit[0]), rank=rank, columns=columns, rounds=len(ranks),
                  seconds=seconds, xy=xy)
    with (d/'rounds.tsv').open() as f:
        history = list(csv.DictReader(f, delimiter='\t'))
    require(len(history) == len(ranks) and int(history[-1]['accepted']) == result['dimension']
            and not int(history[-1]['unsafe']), 'unverified cover')
    result['search_seconds'] = round(sum(float(r['seconds']) for r in history), 4)
    result['export_seconds'] = round(seconds - result['search_seconds'], 4)
    if trace:
        result['selected_ibps'] = len((d/'selection.txt').read_text().splitlines())
    return result


def checkpoint(directory, stamp, compute):
    """Only validated atomic directories are reusable. Keep failed work for diagnosis."""
    if directory.exists():
        report = read(directory/'report.json')
        require(report['stamp'] == stamp, f'{directory} is from a different run, use --out')
        for k, v in report['sha256'].items():
            require(digest_file(directory/k) == v, f'modified file {directory/k}')
        return report
    directory.parent.mkdir(parents=True, exist_ok=True)
    tmp = Path(tempfile.mkdtemp(prefix='.pending-', dir=directory.parent))
    try:
        result = compute(tmp)
        result['stamp'] = stamp
        result['sha256'] = {p.name: digest_file(p) for p in tmp.iterdir() if p.is_file()}
        dump(tmp/'report.json', result)
        tmp.rename(directory)
        return result
    except Exception as exc:
        raise RuntimeError(f'{tmp}   {exc}') from exc


def export(work, stage, data, controls, backend, rr, threads):
    source = controls[0][0]
    for name in ('basis.txt', 'probes.txt', 'circuit.txt'):
        shutil.copyfile(source/name, stage/name)
    with (stage/'circuit.txt').open() as f:
        nodes, outputs = map(int, f.readline().split())
    stats = dict(nodes=nodes, outputs=outputs, exact_workers=threads)
    if rr:
        stats['ratRacer_seconds'] = execute(
            [work/'trace', 'circuit.txt', 'trace.rr'], stage, 'ratRacer.log')
    args = []
    for path, (x, y) in controls:
        args.extend([path/'connection.txt', str(x), str(y)])
    # A bounded small direct replay is useful for short traces. A large
    # expression at any intermediate step triggers a complete FireFly retry.
    route = backend
    if backend == 'auto':
        route = 'firefly' if rr and nodes >= 60000 else 'direct'
    attempts = [route]
    if backend == 'auto' and rr:
        attempts.append('direct' if route == 'firefly' else 'firefly')
    for i, mode in enumerate(attempts):
        t0 = time.monotonic()
        try:
            if mode == 'firefly':
                stats['firefly_seconds'] = execute(
                    [rr/'ratracer', 'load-trace', 'trace.rr', 'reconstruct', '--inmem',
                     f'--threads={threads}', '--to=firefly.txt'], stage, 'firefly-output.log')
            limit = 2000 if mode == 'direct' and i+1 < len(attempts) else 0
            stats['exact_seconds'] = execute(
                [work/'algebra', mode, str(limit), *args], stage, f'{mode}.log',
                env=dict(os.environ, DCI_EXACT_WORKERS=str(threads)))
            break
        except RuntimeError as exc:
            if i+1 == len(attempts):
                raise
            stats['retry'] = dict(previous=mode, seconds=time.monotonic()-t0,
                                  error=str(exc).splitlines()[-1])
    log = (stage/f'{mode}.log').read_text()
    m = re.search(r'exact curvature (\d+) zeros, dimension (\d+), removed (\d+)', log)
    require(m and log.count('checked numerical values') == len(args)//3, 'incomplete checks')
    zeros, dim, removed = map(int, m.groups())
    require(dim*dim == zeros and dim+removed == data['dimension'], 'basis dimension mismatch')
    stats.update(backend=mode, dimension=dim, removed=removed, exact_curvature_zeros=zeros,
                 input_count=len((stage/'probes.txt').read_text().splitlines()),
                 selected_ibps=data['selected_ibps'], total_rows=data['ibp_rows'])
    return stats


def run_family(work, args, points, code, name, rr, threads, executor):
    case = load_graph(args.input) if args.input else config(name)
    stamp = digest(json.dumps([code, case, args.rounds], sort_keys=True).encode())
    numeric = args.backend == 'numeric'
    root = args.out/name

    def at(i, xy):
        trace = i == 0 and not numeric
        path = root/(f'{xy[0]}-{xy[1]}' + ('-trace' if trace else ''))
        tag = digest(json.dumps([stamp, xy, trace, numeric]).encode())
        if args.verify_only:
            require(path.is_dir(), f'no completed run at {path}')

        def stage(tmp):
            return discover(work, tmp, case, xy, trace, numeric, args.rounds)
        report = checkpoint(path, tag, stage)
        require(verify(path, case, strict=numeric)['dimension'] == report['dimension'],
                'inconsistent matrix')
        print(f"{name} {xy} span={report['dimension']} rows={report['ibp_rows']} "
              f"curvature residual entries={report['curvature_nonzero']}", flush=True)
        return path, xy, report

    jobs = [executor.submit(at, i, xy) for i, xy in enumerate(points)]
    futures.wait(jobs)
    pairs = [j.result() for j in jobs]
    dims = {(r['sha256']['basis.txt'], r['sha256']['probes.txt'], r['rank']) for _, _, r in pairs}
    require(len(dims) == 1, 'inconsistent bases or ranks between points')
    if numeric:
        return
    dest = root/'analytic'
    tag = digest(json.dumps([stamp, points, args.backend,
                             [r['sha256'] for _, _, r in pairs]], sort_keys=True).encode())
    if args.verify_only:
        require(dest.is_dir(), f'missing analytic result in {dest}')
    def compute(tmp):
        return export(work, tmp, pairs[0][2], [(d, xy) for d, xy, _ in pairs],
                      args.backend, rr, threads)
    report = checkpoint(dest, tag, compute)
    print(f"{name} exact dimension={report['dimension']} "
          f"curvature=0/{report['exact_curvature_zeros']} backend={report['backend']}", flush=True)


def main():
    a = argparse.ArgumentParser(description=__doc__)
    choices = a.add_mutually_exclusive_group()
    choices.add_argument('--case', choices=FAMILIES, action='append')
    choices.add_argument('--input', type=Path, help='a JSON file containing loops and targets')
    choices.add_argument('--all', action='store_true')
    a.add_argument('--point', type=int, nargs=2, action='append', metavar=('X','Y'))
    a.add_argument('--backend', choices=['auto','direct','firefly','numeric'], default='auto')
    a.add_argument('--ratracer', type=Path, default=os.getenv('RATRACER_ROOT'))
    a.add_argument('--jobs', type=int, default=min(4, os.cpu_count() or 1))
    a.add_argument('--rounds', type=int, default=32)
    a.add_argument('--out', type=Path, default=Path('runs'))
    a.add_argument('--verify-only', action='store_true')
    args = a.parse_args()
    args.out = args.out.resolve()
    require(1 <= args.jobs <= 24 and args.rounds >= 1, 'invalid worker or round limit')
    names = ['custom'] if args.input else list(dict.fromkeys(args.case or FAMILIES))
    points = list(dict.fromkeys(map(tuple, args.point or POINTS)))
    for x, y in points:
        require(1 < x < P-1 and 1 < y < P-1 and x != y and x+y != P, 'invalid point')
    require(len(points) >= 2 or args.backend == 'numeric', 'analytic export requires two distinct points')
    rr = args.ratracer.resolve() if args.ratracer and args.backend in ('auto', 'firefly') else None
    if args.backend == 'firefly' and not args.verify_only:
        require(rr, 'set RATRACER_ROOT to a built RatRacer source tree')
    code = {str(p.relative_to(ROOT)): digest_file(p) for p in SOURCES}
    if not args.verify_only:
        args.out.mkdir(parents=True, exist_ok=True)
    with (args.out/'.lock').open('a') as lock, tempfile.TemporaryDirectory() as tmp:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        work = Path(tmp)
        if not args.verify_only:
            build(work, rr, args.backend=='numeric')
        groups = min(len(names), max(1, args.jobs // len(points)))
        threads = max(1, args.jobs//groups)
        errors = []
        with futures.ThreadPoolExecutor(max_workers=groups) as families, \
                futures.ThreadPoolExecutor(max_workers=min(args.jobs,groups*len(points))) as pool:
            pending = {families.submit(run_family, work, args, points, code, n, rr,
                                       threads, pool): n for n in names}
            for job in futures.as_completed(pending):
                try:
                    job.result()
                except Exception as exc:
                    errors.append(str(exc))
                    print(f'FAIL {pending[job]}   {exc}', file=sys.stderr, flush=True)
        require(not errors, f'{len(errors)} families incomplete')
    print(f'PASS {len(names)} families at {len(points)} points   {args.out}')


if __name__ == '__main__':
    try:
        main()
    except (ValueError, RuntimeError, OSError, subprocess.CalledProcessError) as exc:
        sys.exit(f'FAIL   {exc}')
