#!/usr/bin/env python3
"""Verify and summarize matched cold runs of the three DCI versions."""
import argparse
from pathlib import Path
import csv

from compare import check, data
from run_suite import read, checksum


def validate(summary, runs, plans, cases):
    old, new = plans
    result = read(summary / 'result.json')
    check(result['baseline'] == old['commit'] and result['candidate'] == new['commit'],
          'inconsistent source revisions')
    check(result['cases'] == len(cases), 'incomplete comparison')
    with (summary / 'regression.tsv').open() as f:
        rows = list(csv.DictReader(f, delimiter='\t'))
    check([r['case'] for r in rows] == cases, 'missing or reordered cases')
    for row in rows:
        name = row['case']
        a, b = (run[name] for run in runs)
        check(a['seconds'] == float(row['old_seconds']) and
              b['seconds'] == float(row['new_seconds']), f'{name} inconsistent timings')
        for x, y in old['points']:
            log = (summary / f'{name}-{x}-{y}.log').read_text()
            lines = 2 * (a['dimension'] + b['dimension'])
            probes = 6 * int(row['targets'])
            check(f'PASS {lines} differential rows and {probes} target rows at {x},{y}'
                  in log, f'{name} missing independent comparison')


def report(roots, comparisons):
    plans = [read(root / 'plan.json') for root in roots]
    cases = list(plans[0]['graphs'])
    check(cases and len(plans[0]['points']) >= 2, 'empty comparison')
    for plan in plans:
        check(all(plan[k] == plans[0][k] for k in ('graphs', 'cpus', 'ratracer', 'points'))
              and list(plan['graphs']) == cases, 'inconsistent settings')
    runs = []
    for root in roots:
        entries = {}
        for name in cases:
            row, exact, numeric, _ = data(root, name)
            check(row['graph'] == plans[0]['graphs'][name], f'{name} graph mismatch')
            check(row['selection'] == checksum(numeric / 'selection.txt'),
                  f'{name} selected IBPs changed')
            entries[name] = dict(row, details=exact, stats=read(numeric / 'report.json'))
        runs.append(entries)
    check(not any(p["whole_pool"] for p in plans[:3]), 'expected default search policies')
    if len(roots) == 4:
        check(plans[3]['whole_pool'] and plans[3]['commit'] == plans[2]['commit'],
              'expected the same candidate with --whole-pool')
        validate(comparisons[2], (runs[0], runs[3]), (plans[0], plans[3]), cases)
    for i, path in enumerate(comparisons[:2]):
        validate(path, (runs[i], runs[2]), (plans[i], plans[2]), cases)
    return render(plans, runs, sorted(cases))


def render(plans, runs, cases):
    lines = ['# 从原始积分到完整解析系统的性能回归', '']
    emit = lines.append
    a, b, c = runs[:3]
    names = ('全量重排', '稳定增量', '分块优化')
    emit('、'.join(f'{n}版本 `{p["commit"][:10]}`' for n, p in zip(names, plans)) + '。')
    emit('')
    emit('计算使用 ' + ' 和 '.join(str(tuple(pt)) for pt in plans[0]['points'])
         + ' 两组数值点。各版本使用相同的输入、CPU 分组和 RatRacer 可执行文件。')
    emit('')
    emit('## 端到端耗时')
    emit('')
    emit('| 案例 | 全量秒 | 增量秒 | 优化秒 | 全量/优化 | 增量/优化 |')
    emit('|---|---:|---:|---:|---:|---:|')
    totals = [sum(run[n]['seconds'] for n in cases) for run in runs[:3]]
    for n in cases + ['合计']:
        x, y, z = totals if n == '合计' else [run[n]['seconds'] for run in runs[:3]]
        emit(f'| {n} | {x:.2f} | {y:.2f} | {z:.2f} | {x/z:.3f}× | {y/z:.3f}× |')
    emit('')
    emit('计时包含编译、搜索、解析求值、精确验收和写盘。合计为各例墙钟时间之和。另行执行的文件复核和跨版本检查不计入。')
    emit('')
    for label, run in zip(names, runs[:2]):
        slower = [n for n in cases if run[n]['seconds'] < c[n]['seconds']]
        emit(f'相比{label}，优化版在 {len(cases)-len(slower)}/{len(cases)} 例中用时更短或持平。'
             + ('用时增加的案例为 ' + '、'.join(slower) + '。' if slower else ''))
        emit('')
    emit('## 解析结果与换基检查')
    emit('')
    emit('| 案例 | 全量维数 | 增量维数 | 优化维数 | 优化覆盖 | 零曲率分量 | 与增量版逐字节一致 |')
    emit('|---|---:|---:|---:|---:|---:|---|')
    for n in cases:
        same = all(b[n][k] == c[n][k] for k in ('raw', 'matrix', 'final_basis', 'basis_map'))
        emit(f"| {n} | {a[n]['dimension']} | {b[n]['dimension']} | {c[n]['dimension']} | "
             f"{c[n]['basis']} | {c[n]['curvature_zeros']:,} | {'是' if same else '否'} |")
    emit('')
    emit('逐字节比较覆盖约化前后的两个矩阵文件、最终基底和换基矩阵。逐版在有理函数域验收可积性。跨版本在上述各点独立检查输入、两个方向的微分和全部方程，换基时包含换基系数的导数。')
    emit('')
    if len(runs) == 4:
        d = runs[3]
        emit('## 固定全量重排策略的对照')
        emit('')
        emit('优化分支使用 `--whole-pool`。两侧都对全池重排，保留新版的低圈预处理、分块后端和精确检查器。')
        emit('')
        emit('| 案例 | 全量秒 | 新版全量秒 | 加速比 | 选中行相同 | 解析文件相同 | 新版维数 |')
        emit('|---|---:|---:|---:|---|---|---:|')
        for n in cases:
            x, y = a[n]['seconds'], d[n]['seconds']
            selected = a[n]['selection'] == d[n]['selection']
            same = all(a[n][k] == d[n][k] for k in ('raw', 'matrix', 'final_basis', 'basis_map'))
            emit(f"| {n} | {x:.2f} | {y:.2f} | {x/y:.3f}× | {'是' if selected else '否'} | "
                 f"{'是' if same else '否'} | {d[n]['dimension']} |")
        x, y = totals[0], sum(d[n]['seconds'] for n in cases)
        emit(f'| 合计 | {x:.2f} | {y:.2f} | {x/y:.3f}× | | | |')
        emit('')
        names += ('新版全量',)
    emit('## 分阶段耗时与内存')
    emit('')
    emit('| 案例 | 版本 | 首点搜索秒 | 首点导出秒 | trace 秒 | FireFly 秒 | 解析检查器秒 | CPU 秒 | 峰值 GiB |')
    emit('|---|---|---:|---:|---:|---:|---:|---:|---:|')
    for n in cases:
        for run, label in zip(runs, names):
            r = run[n]
            emit(f"| {n} | {label} | {r['search']:.2f} | {r['replay']:.2f} | {r['trace']:.2f} | "
                 f"{r['firefly']:.2f} | {r['exact']:.2f} | {r['cpu']:.1f} | {r['peak_kib']/2**20:.2f} |")
    emit('')
    emit('两点搜索并行，表中只列首点。导出包含选行、符号回代和核验。解析检查器包含读取、直接求值、合成、精确回代及可积性验证。峰值为单个进程的最大常驻内存，CPU 秒包含所有子进程。')
    emit('')
    emit('## 优化版默认策略的系数分工')
    emit('')
    emit('| 案例 | 定位 IBP / 全池 | 低圈约化秒 | 前置映射 / 代入次数 | 耦合回代秒 | 延后映射 / 使用次数 | FLINT | FireFly | 超限转交 | 合成秒 | 精确认证秒 |')
    emit('|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|')
    for n in cases:
        row = c[n]
        t = row['details']
        early = row['stats']['lower']
        emit(f"| {n} | {row['selected']:,} / {row['rows']:,} | {row['lower']:.3f} | "
             f"{early['unique_maps_used']} / {early['map_uses']} | "
             f"{row['stats']['coupled_seconds']:.3f} | {t['transfer_count']} / {t['transfer_uses']} | "
             f"{t['direct_outputs']:,} | {t['firefly_outputs']:,} | {t.get('spilled_outputs', 0)} | "
             f"{t['composition_seconds']:.4f} | {t['certification_seconds']:.2f} |")
    emit('')
    emit('前置映射在低圈独立消元后直接代入，延后映射在耦合消元后拆出，由解析检查器合成。两者均按不同映射数和总使用次数分别列出。冷启动不使用已有的磁盘缓存。')
    emit('')
    emit('两个后端计数包含输入检验、权重和映射，超限转交已计入 FireFly。低圈处理和耦合回代包含在导出中。合成与精确认证包含在解析检查器计时中。')
    return '\n'.join(lines) + '\n'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for field in ['baseline', 'incremental', 'candidate', 'vs_baseline', 'vs_incremental']:
        parser.add_argument(field, type=Path)
    parser.add_argument('--full', nargs=2, type=Path, metavar=('FULL_RUN', 'FULL_CHECK'))
    args = parser.parse_args()
    roots = [args.baseline, args.incremental, args.candidate]
    comparisons = [args.vs_baseline, args.vs_incremental]
    if args.full:
        roots.append(args.full[0])
        comparisons.append(args.full[1])
    print(report(roots, comparisons), end='')


if __name__ == '__main__':
    main()
