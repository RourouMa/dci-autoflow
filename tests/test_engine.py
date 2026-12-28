import tempfile
import unittest
from pathlib import Path

import run
from verify import P, check_graph, flatness, verify


class TestDCI(unittest.TestCase):
    def test_catalog(self):
        data = [run.config(n) for n in run.FAMILIES]
        self.assertEqual([len(c['targets']) for c in data], [1, 1, 1, 1, 1, 2, 1, 2])
        for case in data:
            self.assertTrue(all(g not in case['targets'][:i]
                                for i, g in enumerate(case['targets'])))

    def test_cluster(self):
        with self.assertRaisesRegex(ValueError, 'unsafe cluster'):
            check_graph([2, 2, 0, 0, 0, 0, 2, 0, 0, 2])
        with self.assertRaisesRegex(ValueError, 'weight'):
            check_graph([1, 0, 1, 1, 1])

    def test_commutator_sign(self):
        # X=E12 and Y=E21. YX-XY is diag(-1,1).
        x = [{1: (1, 0, 0)}, {}]
        y = [{0: (0, 1, 0)}, {0: (1, 0, 0), 1: (0, P-1, 0)}]
        flatness(x, y)
        del y[0][0]
        with self.assertRaisesRegex(ValueError, 'curvature'):
            flatness(x, y)

    def test_reject_inconsistent_probe(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d)
            for name in ('basis', 'probes'):
                (p/(name+'.txt')).write_text('1 1 1 1 1\n')
            case = {'loops': 1, 'targets': [[1, 1, 1, 1]]}
            conn = p/'connection.txt'
            conn.write_text('2 0 1 0 0\n3 0 1 0 0\n')
            with self.assertRaisesRegex(ValueError, 'probe'):
                verify(p, case)
