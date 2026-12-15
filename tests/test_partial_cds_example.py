"""Regression checks for the partial-CDS example; public fixture only, no network."""
import hashlib
import json
import re
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
EXAMPLE = ROOT / 'examples/partial_cds'
BINARY = ROOT / '.lake/build/bin/refcheck'
VOLATILE = {'checker_binary_sha256'}


class PartialCdsExampleTests(unittest.TestCase):
    def test_fixture_hashes_match_provenance(self):
        provenance = json.loads((EXAMPLE / 'fixture/provenance.json').read_text())
        for name, expected in provenance['fixture_sha256'].items():
            got = hashlib.sha256((EXAMPLE / 'fixture' / name).read_bytes()).hexdigest()
            self.assertEqual(got, expected, name)

    def test_genbank_sequence_and_offset_support_diagnostic(self):
        for accession, offset, codon, residue in (
                ('QB299683.1', 1, 'GGT', 'G'), ('KJ654046.1', 2, 'AAT', 'N')):
            text = (EXAMPLE / 'fixture' / f'{accession}.gb').read_text()
            self.assertTrue(text.rstrip().endswith('//'))
            self.assertIn(f'/codon_start={offset}', text)
            sequence = ''.join(re.findall('[acgt]+', text.split('ORIGIN', 1)[1].split('//')[0])).upper()
            fasta = ''.join((EXAMPLE / 'fixture' / f'{accession}.fasta').read_text().splitlines()[1:])
            self.assertEqual(sequence, fasta)
            self.assertEqual(sequence[offset - 1:offset + 2], codon)
            self.assertIn(f'/translation="{residue}', text)
        self.assertEqual(sequence[:3], 'AAA')  # Unshifted comparison yields Lys instead of Asn.

    def test_provenance_records_the_codon_start_pair(self):
        provenance = json.loads((EXAMPLE / 'fixture/provenance.json').read_text())
        starts = {row['accession']: row['codon_start'] for row in provenance['records']}
        self.assertEqual(starts, {'QB299683.1': 1, 'KJ654046.1': 2})

    def test_claims_assert_one_position_each(self):
        for name in ('supported', 'partial_base_only', 'partial_protein_diagnostic', 'wrong_base'):
            rows = (EXAMPLE / 'fixture/claims' / f'{name}.tsv').read_text().strip().splitlines()
            self.assertEqual(len(rows), 2, name)
        # The limitation case must differ from the supported one only by a shifted frame, not by sequence.
        diagnostic = (EXAMPLE / 'fixture/claims/partial_protein_diagnostic.tsv').read_text()
        base_only = (EXAMPLE / 'fixture/claims/partial_base_only.tsv').read_text()
        self.assertIn('\tA\t', diagnostic)
        self.assertIn('\tA\t', base_only)

    @unittest.skipUnless(BINARY.is_file(), 'built checker required')
    def test_example_reproduces_recorded_evidence(self):
        recorded = json.loads((EXAMPLE / 'recorded/evidence.json').read_text())
        work = Path(tempfile.mkdtemp(prefix='refcheck-partial-cds-'))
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
        self.assertEqual(cases['supported_residue']['checks_ok'], 2)
        self.assertEqual(cases['partial_base_only']['checks_ok'], 1)
        self.assertEqual(cases['partial_protein_diagnostic']['mismatch_cause'],
                         ['ref_residue', 'Asn1', 'Lys1'])
        self.assertEqual(cases['wrong_base_control']['exit_code'], 1)
        # The diagnostic must fail on the residue only: the supplied base still agrees.
        self.assertEqual(cases['partial_protein_diagnostic']['checks_ok'], 1)

    def test_limitation_is_not_presented_as_a_source_error(self):
        for name in ('README.md', 'README.ru.md'):
            text = (EXAMPLE / name).read_text()
            self.assertIn('codon_start=2', text)
            self.assertRegex(text, r'(not an error in the NCBI record|не ошибка в записи NCBI)')


if __name__ == '__main__':
    unittest.main()
