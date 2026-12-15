"""Deterministic report helper tests, not an LLM-following evaluation."""
import copy
import importlib.util
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
HELPER = ROOT / 'skills/refcheck/scripts/report_scope.py'
spec = importlib.util.spec_from_file_location('skill_report_scope', HELPER)
helper = importlib.util.module_from_spec(spec)
spec.loader.exec_module(helper)


class SkillScopeTests(unittest.TestCase):
    def load(self, name):
        return json.loads((ROOT / f'examples/alternaria/recorded/reports/{name}/summary.json').read_text())

    def test_real_alternaria_cases(self):
        for case, expected, code in [('correct', 'PASS', 0), ('wrong_number', 'MISMATCH', 1),
                                      ('missing_annotation', 'INCOMPLETE', 3)]:
            doc = self.load(case)
            before = copy.deepcopy(doc)
            got, rc = helper.assess(doc)
            self.assertEqual((got['scoped_status'], rc), (expected, code))
            self.assertEqual(doc, before)

    def test_historical_who_pass_is_not_full_coverage(self):
        doc = json.loads((ROOT / 'results/who2023_h37rv/summary.json').read_text())
        got, rc = helper.assess(doc)
        self.assertEqual(got['original_verdict'], 'PASS')
        self.assertEqual((got['scoped_status'], rc), ('INCOMPLETE', 3))
        self.assertEqual(got['counts']['unsupported'], 210 + 48739)
        self.assertTrue(got['coverage_warning'])

    def test_counters_disagree(self):
        doc = self.load('correct')
        doc['n_ok'] += 1
        with self.assertRaisesRegex(ValueError, 'Inconsistent n_ok'):
            helper.assess(doc)

    def test_invalid_count_rows(self):
        for value in (-1, True, 0.5, '1'):
            doc = self.load('correct')
            doc['counts'][0]['n'] = value
            with self.assertRaises(ValueError):
                helper.assess(doc)
        doc = self.load('correct')
        doc['counts'].append(doc['counts'][0])
        with self.assertRaises(ValueError):
            helper.assess(doc)
        doc = self.load('correct')
        doc['counts'][0]['status'] = 'new_unknown_status'
        with self.assertRaises(ValueError):
            helper.assess(doc)

    def test_wrong_schema_is_not_pass(self):
        for doc in ({}, [], {'tool': 'refcheck', 'mode': 'release_integrity'}):
            with self.assertRaises(ValueError):
                helper.assess(doc)

    def test_empty_check_is_incomplete(self):
        doc = self.load('correct')
        doc.update(counts=[], n_ok=0, n_mismatch=0, n_not_found=0, verdict='INCOMPLETE')
        got, rc = helper.assess(doc)
        self.assertEqual((got['scoped_status'], rc), ('INCOMPLETE', 3))

    def test_failures_not_upgraded(self):
        doc = self.load('correct')
        doc['verdict'] = 'INCOMPLETE'
        with self.assertRaises(ValueError):
            helper.assess(doc)
        doc = self.load('wrong_number')
        doc['verdict'] = 'PASS'
        with self.assertRaises(ValueError):
            helper.assess(doc)

    def test_cli_returns_expected_codes_and_keeps_report(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / 'summary.json'
            for case, expected in [('correct', 0), ('wrong_number', 1), ('missing_annotation', 3)]:
                raw = json.dumps(self.load(case)).encode()
                path.write_bytes(raw)
                proc = subprocess.run([sys.executable, '-I', '-B', str(HELPER), str(path)], capture_output=True, text=True)
                self.assertEqual(proc.returncode, expected)
                self.assertEqual(path.read_bytes(), raw)
                self.assertIn('report_sha256', json.loads(proc.stdout))
            path.write_text('{"tool":"refcheck","tool":"refcheck"}')
            proc = subprocess.run([sys.executable, '-I', '-B', str(HELPER), str(path)], capture_output=True, text=True)
            self.assertEqual(proc.returncode, 2)
            self.assertEqual(proc.stdout, '')


if __name__ == '__main__':
    unittest.main()
