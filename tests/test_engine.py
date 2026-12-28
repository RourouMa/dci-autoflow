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

    def test_identity_independent_of_label(self):
        original = run.config('4d')
        with tempfile.TemporaryDirectory() as d:
            graph = Path(d)/'anonymous.json'
            run.dump(graph, original)
            self.assertEqual(run.load_graph(graph), original)
            for forbidden in ('basis', 'ibp', 'seed', 'ordering', 'round'):
                run.dump(graph, dict(original, **{forbidden: []}))
                with self.assertRaisesRegex(ValueError, 'only graph'):
                    run.load_graph(graph)

    def test_checkpoint_integrity(self):
        with tempfile.TemporaryDirectory() as d:
            path = Path(d)/'ok'
            def compute(work):
                (work/'artifact').write_text('result')
                return {'ok': True}
            run.checkpoint(path, 'v', compute)
            self.assertTrue(run.checkpoint(path, 'v', None)['ok'])
            with self.assertRaisesRegex(ValueError, 'different run'):
                run.checkpoint(path, 'modified', None)
            (path/'artifact').write_text('corrupt')
            with self.assertRaisesRegex(ValueError, 'modified file'):
                run.checkpoint(path, 'v', compute)

    def test_residual_is_not_an_acceptance(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d)
            (p/'basis.txt').write_text('1 1 1 1 1\n0\n')
            (p/'probes.txt').write_text('1 1 1 1 1\n')
            (p/'connection.txt').write_text('0 1 0 0 1\n4 0 1 0 0\n')
            case = {'loops': 1, 'targets': [[1, 1, 1, 1]]}
            self.assertEqual(verify(p, case, strict=False)['curvature_nonzero'], 1)
            with self.assertRaisesRegex(ValueError, 'curvature'):
                verify(p, case)
