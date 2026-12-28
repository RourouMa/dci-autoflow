"""Audit the sparse finite-field connection without using the elimination engine."""

from collections import defaultdict
from itertools import combinations
from pathlib import Path

P = 2147483647


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def check_graph(graph):
    """Check vertex weights and every internal UV cluster in this DCI setup."""
    n, *edges = graph
    require(0 <= n <= 4 and len(edges) == 4*n + n*(n-1)//2, 'wrong graph size')
    require(all(abs(x) <= 60 for x in edges), 'index out of range')
    links = dict(zip(combinations(range(n), 2), edges[4*n:]))
    for i in range(n):
        total = sum(edges[4*i:4*i+4]) + sum(v for e, v in links.items() if i in e)
        require(total == 4, f'wrong weight at {i} in {graph}')
    for k in range(2, n+1):
        for group in combinations(range(n), k):
            power = sum(links[e] for e in combinations(group, 2))
            require(power < 2*(k-1), f'unsafe cluster {group} in {graph}')


def graphs(path):
    result = []
    for line in Path(path).read_text().splitlines():
        g = tuple(map(int, line.split()))
        check_graph(g)
        result.append(g)
    return result


def check_row(z, source):
    for j, value in z.items():
        if value % P:
            raise ValueError(f'{source}, column {j}, nonzero residue {value % P}')


def multiply_add(out, row, matrix, sign):
    for k, (a, _, _) in row.items():
        if a:
            for j, (b, _, _) in matrix[k].items():
                out[j] += sign * a * b


def flatness(x, y, strict=True):
    """For column I, test (d_x Y - d_y X + Y X - X Y) I = 0 entrywise."""
    count = 0
    for i in range(len(x)):
        z = defaultdict(int)
        for j, (_, dx, _) in y[i].items():
            z[j] += dx
        for j, (_, _, dy) in x[i].items():
            z[j] -= dy
        multiply_add(z, y[i], x, 1)
        multiply_add(z, x[i], y, -1)
        if strict:
            check_row(z, f'curvature row {i}')
        count += sum(a % P != 0 for a in z.values())
    return count


def verify(directory, case, strict=True):
    basis = graphs(directory/'basis.txt')
    probes = graphs(directory/'probes.txt')
    targets = [(case['loops'], *t) for t in case['targets']]
    n = len(basis)
    require(0 < n <= 600 and len(set(basis)) == n, 'invalid basis')
    require(probes[:len(targets)] == targets, 'input order mismatch')
    rows = [{} for _ in range(2*n + 3*len(probes))]
    with (directory/'connection.txt').open() as f:
        for line in f:
            i, j, v, dx, dy = map(int, line.split())
            require(0 <= i < len(rows) and 0 <= j < n and j not in rows[i],
                    'bad or repeated coordinate')
            require(all(0 <= a < P for a in (v, dx, dy)), 'bad residue')
            rows[i][j] = (v, dx, dy)
    x, y = rows[:n], rows[n:2*n]
    count = flatness(x, y, strict)
    # Independently compare each graph derivative with the product rule for its
    # reduction. This includes every eliminated preferred representative.
    slots = []
    for i in range(len(probes)):
        base = 2*n + 3*i
        r = rows[base]
        require(any(t[0] for t in r.values()), 'empty probe')
        if i < len(targets):
            slots.append(sorted(r))
        for axis, matrix in enumerate((x, y)):
            z = defaultdict(int)
            multiply_add(z, r, matrix, 1)
            for j, t in r.items():
                z[j] += t[1+axis]
            for j, t in rows[base+1+axis].items():
                z[j] -= t[0]
            check_row(z, f'probe {i}, derivative {axis}')
    echelon = {}
    for i in range(len(targets)):
        row = {j: v for j, (v, _, _) in rows[2*n + 3*i].items() if v}
        while row:
            j = min(row)
            if j not in echelon:
                scale = pow(row[j], -1, P)
                echelon[j] = {k: v*scale % P for k, v in row.items()}
                break
            factor = row[j]
            for k, value in echelon[j].items():
                row[k] = (row.get(k, 0) - factor*value) % P
                if not row[k]:
                    del row[k]
        require(row, 'input directions collapsed')
    reachable = {j for indices in slots for j in indices}
    todo = list(reachable)
    while todo:
        i = todo.pop()
        for matrix in (x, y):
            for j, (value, _, _) in matrix[i].items():
                if value and j not in reachable:
                    reachable.add(j)
                    todo.append(j)
    return dict(dimension=n, reachable_at_point=len(reachable),
                outside_target_paths=sorted(set(range(n)) - reachable), levels=[sum(g[0] == k for g in basis) for k in range(5)],
                curvature_entries=n*n, curvature_nonzero=count, target_columns=slots,
                extra_probes=len(probes)-len(targets), checked_derivatives=2*len(probes),
                x_entries=sum(map(len, x)), y_entries=sum(map(len, y)))
