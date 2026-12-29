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
           ROOT/'src/search.cpp', *sorted((ROOT/'analytic').glob('*.cpp')),
           *sorted((ROOT/'analytic').glob('*.hpp'))]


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


def lower_paths(cache):
    """Use only complete, content-addressed files in this solver namespace."""
    if cache is None:
        return []
    return [str(p) for p in sorted(cache.glob('*.lower-map'))
            if re.fullmatch('[0-9a-f]{64}', p.stem) and p.is_file()
            and digest_file(p) == p.stem]


def publish_lower(cache, source, checksum):
    """Readers see either the old file or a complete, validated new shard."""
    cache.mkdir(parents=True, exist_ok=True)
    target = cache/f'{checksum}.lower-map'
    if target.is_file() and digest_file(target) == checksum:
        return
    with tempfile.TemporaryDirectory(dir=cache) as tmp:
        out = Path(tmp)/'transfer'
        shutil.copyfile(source, out)
        require(digest_file(out) == checksum, 'lower cache changed during publication')
        out.replace(target)


def discover(work, d, case, xy, trace, strict, rounds, whole_pool=False,
             joint_sources=False, cache=None, inline_sources=False):
    data = lines([[case['loops'], *g] for g in case['targets']])
    cmd = [work/'engine', str(rounds), *map(str, xy), 'trace' if trace else 'numeric']
    if whole_pool:
        cmd.append('--whole-pool')
    if trace and inline_sources:
        cmd.append('--inline-sources')
    if trace and joint_sources:
        cmd.append('--joint-sources')
    if trace and not joint_sources and cache is not None:
        cmd.append('--cache-maps')
        (d/'lower.paths').write_text(''.join(path + '\n' for path in lower_paths(cache)))
    seconds = execute(cmd, d, 'solver.log', data)
    (d/'lower.paths').unlink(missing_ok=True)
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
    result['incremental_rounds'] = sum(int(r['prefix_rows']) > 0 for r in history)
    result['rows_eliminated'] = sum(int(r['rows']) - int(r['prefix_rows']) for r in history)
    result['elimination_seconds'] = round(sum(float(r['elimination_seconds']) for r in history), 4)
    result['projection_seconds'] = round(sum(float(r['projection_seconds']) for r in history), 4)
    for i, r in enumerate(history):
        if int(r['prefix_rows']):
            require(i and not whole_pool and int(r['prefix_rows']) == int(history[i-1]['rows'])
                    and int(r['kept_pivots']) == int(ranks[i-1][0]), 'invalid incremental prefix')
        require(int(r['kept_pivots']) + int(r['new_pivots']) == int(ranks[i][0]),
                'inconsistent pivot count')
    if trace:
        result['transfer_count'] = len((d/'sources.txt').read_text().splitlines())
        result['coupled_seconds'] = float(re.search(r'^coupled replay seconds (\S+)$', log, re.M)[1])
        if not joint_sources:
            with (d/'lower.tsv').open() as f:
                lower, = csv.DictReader(f, delimiter='\t')
            result['lower'] = {k: float(v) if k.endswith('seconds') else int(v)
                               for k, v in lower.items()}
            require(0 <= int(lower['cache_hits']) <= int(lower['pivots']) <= int(lower['rows']),
                    'invalid lower transfer')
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


def export(work, stage, data, controls, backend, rr, threads, expand=False):
    source = controls[0][0]
    for name in ('basis.txt', 'probes.txt', 'circuit.txt', 'sources.txt'):
        shutil.copyfile(source/name, stage/name)
    with (stage/'circuit.txt').open() as f:
        nodes, outputs = map(int, f.readline().split())
    stats = dict(nodes=nodes, outputs=outputs, exact_workers=threads)
    mode = ('blocks' if rr else 'direct') if backend == 'auto' else backend
    if rr:
        extra = ['blocks'] if mode == 'blocks' else []
        stats['ratRacer_seconds'] = execute(
            [work/'trace', 'circuit.txt', 'trace.rr', *extra], stage, 'ratRacer.log')
    direct = outputs if mode == 'direct' else 0
    if mode == 'blocks':
        log = (stage/'ratRacer.log').read_text()
        count, direct, large = map(int, re.search(
            r'blocks (\d+) direct (\d+) firefly (\d+)', log).groups())
        require(direct + large == outputs, 'inconsistent block totals')
        stats['blocks'] = count
    stats.update(direct_outputs=direct, firefly_outputs=outputs-direct)
    args = []
    for path, (x, y) in controls:
        args.extend([path/'connection.txt', str(x), str(y)])

    def reconstruct(trace, output, log):
        return execute([rr/'ratracer', 'load-trace', trace, 'reconstruct', '--inmem',
                        f'--threads={threads}', f'--to={output}'], stage, log)

    if outputs > direct:
        stats['firefly_seconds'] = reconstruct('trace.rr', 'firefly.txt', 'firefly-output.log')
    env = dict(os.environ, DCI_EXACT_WORKERS=str(threads))
    env.pop('DCI_EXPAND_CURVATURE', None)
    if expand:
        env['DCI_EXPAND_CURVATURE'] = '1'
    start = time.monotonic()
    try:
        limit = 2000 if mode == 'blocks' else 0
        stats['exact_seconds'] = execute(
            [work/'algebra', mode, str(limit), *args], stage, f'{mode}.log', env=env)
    except RuntimeError:
        # Only a size guard can trigger this retry. An incomplete trace,
        # failed anchor, or nonflat result must stop the run.
        if mode != 'blocks' or 'intermediate polynomial limit' not in (stage/'blocks.log').read_text():
            raise
        stats['direct_attempt_seconds'] = round(time.monotonic()-start,4)
        stats['ratRacer_seconds'] += execute(
            [work/'trace', 'direct.txt', 'spill.rr'], stage, 'spill-trace.log')
        stats['firefly_seconds'] = stats.get('firefly_seconds',0) + reconstruct(
            'spill.rr', 'spill.txt', 'spill-reconstruct.log')
        with (stage/'firefly.txt').open('ab') as dest, (stage/'spill.txt').open('rb') as src:
            dest.write(b'\n')
            shutil.copyfileobj(src, dest)
        stats.update(spilled_outputs=direct, direct_outputs=0, firefly_outputs=outputs)
        mode = 'spill'
        stats['exact_seconds'] = execute(
            [work/'algebra', mode, '0', *args], stage, 'spill.log', env=env)
    log = (stage/f'{mode}.log').read_text()
    m = re.search(r'exact curvature (\d+) zeros, dimension (\d+), removed (\d+)', log)
    require(m and log.count('checked numerical values') == len(args)//3, 'incomplete checks')
    zeros, dim, removed = map(int, m.groups())
    maps, uses, seconds = re.search(
        r'maps (\d+) uses (\d+) composition seconds (\S+)', log).groups()
    require(int(maps)==data['transfer_count'], 'transfer count changed')
    stats.update(transfer_count=int(maps), transfer_uses=int(uses),
                 composition_seconds=float(seconds),
                 curvature_proof=re.search(r'curvature proof (\w+)', log)[1])
    require(dim*dim == zeros and dim+removed == data['dimension'], 'basis dimension mismatch')
    for step in ('evaluation', 'controls', 'certification'):
        stats[step+'_seconds'] = float(re.search(rf'^{step} seconds (\S+)$', log, re.M)[1])
    stats.update(backend=mode, dimension=dim, removed=removed, exact_curvature_zeros=zeros,
                 input_count=len((stage/'probes.txt').read_text().splitlines()),
                 selected_ibps=data['selected_ibps'], total_rows=data['ibp_rows'])
    return stats


def run_family(work, args, points, code, name, rr, threads, executor):
    case = load_graph(args.input) if args.input else config(name)
    stamp = digest(json.dumps([code, case, args.rounds, args.whole_pool, args.joint_sources,
                               args.no_lower_cache, args.inline_sources, args.expand_curvature], sort_keys=True).encode())
    cache = None
    if not args.joint_sources and not args.no_lower_cache:
        version = digest(json.dumps([code, P, points[0]], sort_keys=True).encode())
        cache = (args.lower_cache or args.out/'.lower-cache')/version
    numeric = args.backend == 'numeric'
    root = args.out/name

    def at(i, xy):
        trace = i == 0 and not numeric
        path = root/(f'{xy[0]}-{xy[1]}' + ('-trace' if trace else ''))
        tag = digest(json.dumps([stamp, xy, trace, numeric]).encode())
        if args.verify_only:
            require(path.is_dir(), f'no completed run at {path}')

        def stage(tmp):
            return discover(work, tmp, case, xy, trace, numeric, args.rounds,
                            args.whole_pool, args.joint_sources, cache, args.inline_sources)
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
                      args.backend, rr, threads, args.expand_curvature)
    report = checkpoint(dest, tag, compute)
    source, _, first = pairs[0]
    if not args.verify_only and cache is not None and 'lower.cache' in first['sha256']:
        publish_lower(cache, source/'lower.cache', first['sha256']['lower.cache'])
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
    a.add_argument('--whole-pool', action='store_true', help='reorder all equations at every round')
    a.add_argument('--inline-sources', action='store_true', help='inline even short shared transfers')
    a.add_argument('--expand-curvature', action='store_true', help='recompute the quotient curvature independently')
    a.add_argument('--joint-sources', action='store_true', help='solve pure lower rows with the coupled rows')
    cache = a.add_mutually_exclusive_group()
    cache.add_argument('--lower-cache', type=Path, help='share validated lower transfers across output roots')
    cache.add_argument('--no-lower-cache', action='store_true', help='keep shared maps in memory only')
    a.add_argument('--verify-only', action='store_true')
    args = a.parse_args()
    args.out = args.out.resolve()
    if args.lower_cache:
        args.lower_cache = args.lower_cache.resolve()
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
