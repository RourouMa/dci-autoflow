"""Optional cold runs. No fixture other than a raw input diagram is needed."""

import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]


@unittest.skipUnless(os.getenv('DCI_COLD_TEST') == '1', 'set DCI_COLD_TEST=1 for end-to-end runs')
class Reproduction(unittest.TestCase):
    def test_anonymous_graph(self):
        with tempfile.TemporaryDirectory() as wd:
            temp = Path(wd)
            catalog, unknown = temp/'catalog', temp/'anonymous'
            input_path = temp/'new.json'
            shutil.copyfile(ROOT/'cases/3ladder.json', input_path)

            def launch(*args, expected=0):
                proc = subprocess.run([sys.executable, '-B', ROOT/'run.py', '--jobs', '2', *args],
                                      cwd=wd, text=True, stdout=subprocess.PIPE,
                                      stderr=subprocess.STDOUT)
                self.assertEqual(proc.returncode, expected, proc.stdout)
                return proc.stdout

            cache = temp/'lower maps'
            launch('--case', '3ladder', '--backend', 'direct', '--out', catalog,
                   '--lower-cache', cache)
            original = json.loads((catalog/'3ladder/11-17-trace/report.json').read_text())
            self.assertGreater(original['incremental_rounds'], 0)
            self.assertGreater(original['lower']['map_uses'], original['lower']['unique_maps_used'])
            self.assertEqual(original['lower']['block_hit'], 0)
            # The solver sees the same graph without a family label. Exercise
            # a second analytic backend whenever it is installed.
            mode = 'auto' if os.environ.get('RATRACER_ROOT') else 'direct'
            args = ['--input', input_path, '--backend', mode, '--out', unknown,
                    '--lower-cache', cache]
            launch(*args)
            launch(*args, '--verify-only')
            warm = json.loads((unknown/'custom/11-17-trace/report.json').read_text())
            self.assertEqual(warm['lower']['block_hit'], 1)
            self.assertEqual(warm['lower']['pivots'], warm['lower']['cache_hits'])
            self.assertEqual(warm['lower']['elimination_seconds'], 0)
            control = temp/'joint'
            launch('--input', input_path, '--backend', 'direct', '--out', control, '--joint-sources')
            for rel in ('11-17-trace/decisions.tsv', '11-17-trace/selection.txt',
                        'analytic/analytic-basis.txt', 'analytic/connection.tsv'):
                self.assertEqual((catalog/'3ladder'/rel).read_bytes(),
                                 (unknown/'custom'/rel).read_bytes(), rel)
                self.assertEqual((control/'custom'/rel).read_bytes(),
                                 (unknown/'custom'/rel).read_bytes(), rel)
            result = unknown/'custom/analytic'
            report = json.loads((result/'report.json').read_text())
            self.assertEqual(report['exact_curvature_zeros'], report['dimension']**2)
            self.assertLessEqual(report['dimension'], 600)
            self.assertGreater(report['transfer_count'], 0)
            self.assertGreaterEqual(report['transfer_uses'], 2*report['transfer_count'])
            self.assertEqual(report['outputs'], report['direct_outputs']+report['firefly_outputs'])
            if mode == 'auto':
                self.assertEqual(report['backend'], 'blocks')
                self.assertGreater(report['direct_outputs'], 0)
                self.assertGreater(report['firefly_outputs'], 0)
                self.assertTrue((result/'blocks.tsv').is_file())
            with (result/'connection.tsv').open('a') as file:
                file.write('corrupt\n')
            self.assertIn('modified file', launch(*args, '--verify-only', expected=1))
