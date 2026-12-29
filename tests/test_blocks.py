"""Small exact identities. All input matrices are created in temporary storage."""
import os
from pathlib import Path
import subprocess
import tempfile
import unittest

import run


@unittest.skipUnless(os.getenv('DCI_COLD_TEST') == '1', 'set DCI_COLD_TEST=1 for exact checks')
class Blocks(unittest.TestCase):
    def test_transfer_and_descent(self):
        # d_x I = 0, d_y I_1 = x(I_0 - I_1).
        # The only curvature defect is I_0 - I_1. The original probe I_0
        # and the second y row use the same lower transfer.
        with tempfile.TemporaryDirectory() as wd:
            d = Path(wd)
            subprocess.run([os.getenv('CXX', 'g++'), '-std=c++20', '-O2',
                            run.ROOT/'analytic/algebra.cpp', '-o', d/'algebra',
                            '-pthread', '-lflint', '-lgmp', '-lmpfr'], check=True)
            (d/'basis.txt').write_text('0\n1 1 1 1 1\n')
            (d/'sources.txt').write_text('0\n')
            (d/'probes.txt').write_text('0\n')
            (d/'circuit.txt').write_text('4 4\nc 1 0\nx 0 0\nc 0 0\n- 2 1\n'
                                         '7 0 0\n3 1 3\n3 2 1\n4 2 0\n')
            (d/'direct.txt').write_text('1 2\nc 1 0\n7 0 0\n4 2 0\n')
            (d/'firefly.txt').write_text('A_3_1 = -x;\nA_3_2 = x;\n')
            (d/'blocks.tsv').write_text('header\n7 0 0 map 0 0 0 0 direct\n'
                                        '3 1 1 matrix 1 1 1 1 firefly\n'
                                        '3 2 2 weight 0 0 1 0 firefly\n'
                                        '4 2 3 weight 0 0 0 0 direct\n')
            controls = []
            for x, y in run.POINTS:
                path = d/f'anchor-{x}'
                path.write_text(f'3 0 {x} 1 0\n3 1 {run.P-x} {run.P-1} 0\n4 0 1 0 0\n')
                controls += [path, str(x), str(y)]

            def solve(mode='blocks', expand=False, success=True):
                env = os.environ.copy()
                env.pop('DCI_EXPAND_CURVATURE', None)
                if expand:
                    env['DCI_EXPAND_CURVATURE'] = '1'
                proc = subprocess.run([d/'algebra', mode, '0', *controls], cwd=d,
                                      env=env, text=True, capture_output=True)
                self.assertEqual(proc.returncode == 0, success, proc.stderr)
                return proc.stderr

            self.assertIn('curvature proof descent', solve())
            files = ['connection.tsv', 'basis-map.tsv', 'unreduced.tsv']
            first = [(d/f).read_bytes() for f in files]
            self.assertIn('curvature proof expanded', solve('direct', expand=True))
            self.assertEqual(first, [(d/f).read_bytes() for f in files])
            (d/'firefly.txt').write_text('A_3_1 = -x;\nA_3_2 = x+1;\n')
            self.assertIn('jet mismatch', solve(success=False))
            (d/'firefly.txt').write_text('A_3_1 = -x;\n')
            self.assertIn('incomplete FireFly output', solve(success=False))
            (d/'firefly.txt').write_text('A_3_1 = -x;\nA_3_1 = -x;\n')
            self.assertIn('duplicate output', solve(success=False))
