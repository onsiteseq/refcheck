"""Regression checks for the sample-identity example; public fixture only, no network."""
import hashlib
import json
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
EXAMPLE = ROOT / 'examples/identity_tb'
FIXTURE = ROOT / 'tests/fixtures/identity'
BINARY = ROOT / '.lake/build/bin/refcheck'
VOLATILE = {'checker_binary_sha256'}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


class IdentityExampleTests(unittest.TestCase):
    def test_recorded_fixture_hashes_match_the_fixture(self):
        recorded = json.loads((EXAMPLE / 'recorded/evidence.json').read_text())
        for name, expected in recorded['fixture_sha256'].items():
            self.assertEqual(sha(FIXTURE / name), expected, name)

    def test_recorded_reports_match_their_hashes(self):
        recorded = json.loads((EXAMPLE / 'recorded/evidence.json').read_text())
        for case, result in recorded['cases'].items():
            for name, expected in result['reports_sha256'].items():
                self.assertEqual(sha(EXAMPLE / 'recorded/reports' / case / name), expected, f'{case}/{name}')

    def test_rule_is_declared_in_every_command(self):
        recorded = json.loads((EXAMPLE / 'recorded/evidence.json').read_text())
        for case, result in recorded['cases'].items():
            for option in ('--min-depth', '--min-support-pct', '--max-support-pct', '--min-defining',
                           '--max-discordant', '--max-ambiguous'):
                self.assertIn(option, result['command'], case)

    def test_readme_table_agrees_with_the_recorded_run(self):
        cases = json.loads((EXAMPLE / 'recorded/evidence.json').read_text())['cases']
        for readme in ('README.md', 'README.ru.md'):
            text = (EXAMPLE / readme).read_text()
            for verdict in ('MATCH', 'MISMATCH', 'INCOMPLETE'):
                n = sum(1 for c in cases.values() if c['verdict'] == verdict)
                self.assertEqual(len(re.findall(rf'\| \*\*{verdict}\*\*, ', text)), n, f'{readme}: {verdict}')
        self.assertEqual(cases['swap_h37rv_as_2.2.1.1']['tally']['discordant'], 31)
        self.assertEqual(cases['swap_beijing_as_4.9']['tally']['discordant'], 31)

    @unittest.skipUnless(BINARY.is_file(), 'built checker required')
    def test_example_reproduces_recorded_evidence(self):
        recorded = json.loads((EXAMPLE / 'recorded/evidence.json').read_text())
        work = Path(tempfile.mkdtemp(prefix='refcheck-identity-'))
        try:
            out = work / 'run'
            subprocess.run(['python3', '-I', '-B', str(EXAMPLE / 'run.py'), '--out', str(out)],
                           cwd=ROOT, check=True, capture_output=True, text=True, timeout=300)
            fresh = json.loads((out / 'evidence.json').read_text())
        finally:
            shutil.rmtree(work, ignore_errors=True)
        self.assertEqual({k: v for k, v in fresh.items() if k not in VOLATILE},
                         {k: v for k, v in recorded.items() if k not in VOLATILE})
        cases = fresh['cases']
        self.assertEqual(fresh['checker_version'], '0.4.0-dev0')
        self.assertEqual((cases['h37rv_as_4.9']['exit_code'], cases['h37rv_as_4.9']['verdict']), (0, 'MATCH'))
        self.assertEqual(cases['h37rv_as_4.9']['also_match'], ['4'])
        self.assertEqual(cases['sister_h37rv_as_4.9.1']['tally']['discordant'], 3)
        # Missing or mixed data never becomes a verdict either way.
        for case in ('mixture_as_4.9', 'shallow_as_4.9', 'renamed_contig_as_4.9'):
            self.assertEqual((cases[case]['exit_code'], cases[case]['verdict']), (3, 'INCOMPLETE'), case)
            self.assertEqual(cases[case]['tally']['discordant'], 0, case)
        self.assertIn('mixed_signal', cases['mixture_as_4.9']['reasons'])

    def test_match_is_not_presented_as_proof_of_origin(self):
        for readme in ('README.md',):
            text = ' '.join((EXAMPLE / readme).read_text().split())
            self.assertIn('It is not proof of where a sample came from.', text)
        text = ' '.join((EXAMPLE / 'README.ru.md').read_text().split())
        self.assertIn('Это не доказательство происхождения образца.', text)


if __name__ == '__main__':
    unittest.main()
