import hashlib
import os
from pathlib import Path
import subprocess
import tempfile
import unittest

import run


class TransferTest(unittest.TestCase):
    def test_elimination_and_maps(self):
        with tempfile.TemporaryDirectory() as wd:
            binary = Path(wd)/'transfer'
            subprocess.run([os.getenv('CXX', 'g++'), '-std=c++20', '-O1',
                            Path(__file__).resolve().with_name('transfer.cpp'),
                            '-o', binary], cwd=wd, check=True)
            proc = subprocess.run([binary], cwd=wd, capture_output=True, text=True)
            self.assertEqual(proc.returncode, 0, proc.stderr)

    def test_map_integrity(self):
        with tempfile.TemporaryDirectory() as wd:
            p = Path(wd)/'source'
            p.write_bytes(b'valid')
            key = hashlib.sha256(p.read_bytes()).hexdigest()
            cache = Path(wd)/'shared'
            run.publish_lower(cache, p, key)
            path, = run.lower_paths(cache)
            Path(path).write_bytes(b'corrupt')
            self.assertEqual(run.lower_paths(cache), [])
            run.publish_lower(cache, p, key)
            self.assertEqual(run.lower_paths(cache), [path])
            p.write_bytes(b'wrong')
            with self.assertRaisesRegex(ValueError, 'changed'):
                run.publish_lower(cache, p, 'f'*64)
