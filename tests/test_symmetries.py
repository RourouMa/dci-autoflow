"""Run independent searches after permuting equivalent graph labels."""

from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from itertools import combinations, permutations, product
import os
from pathlib import Path
import tempfile
import unittest

import run


def relabel(case, order, mask):
    n = case['loops']
    targets = []
    for original in case['targets']:
        links = dict(zip(combinations(range(n), 2), original[4*n:]))
        external = [j ^ 2 if (mask >> (j % 2)) & 1 else j for j in range(4)]
        graph = [original[4*i + j] for i in order for j in external]
        graph.extend(links[tuple(sorted(edge))] for edge in combinations(order, 2))
        targets.append(graph)
    return dict(loops=n, targets=targets)


@unittest.skipUnless(os.getenv('DCI_ORBIT_TEST') == '1', 'set DCI_ORBIT_TEST=1 to test all labels')
class Symmetries(unittest.TestCase):
    def test_relabeling(self):
        with tempfile.TemporaryDirectory() as wd, ThreadPoolExecutor(2) as pool:
            work = Path(wd)
            run.build(work, None, numeric=True)

            def trial(case):
                with tempfile.TemporaryDirectory(dir=wd) as tmp:
                    dest = Path(tmp)
                    report = run.discover(work, dest, case, (31, 37), False, True, 32)
                    files = ('basis.txt', 'connection.txt', 'decisions.tsv')
                    hashes = tuple(sha256((dest/f).read_bytes()).digest() for f in files)
                    return report['dimension'], hashes

            for name in run.FAMILIES:
                case = run.config(name)
                if case['loops'] != 3:
                    continue
                with self.subTest(name=name):
                    cases = [relabel(case, order, mask) for order, mask in
                             product(permutations(range(case['loops'])), range(4))]
                    self.assertEqual(len(set(pool.map(trial, cases))), 1)
