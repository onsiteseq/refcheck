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
        for name in ('supported', 'partial_base_only', 'partial_residue', 'wrong_frame_residue', 'wrong_base'):
            rows = (EXAMPLE / 'fixture/claims' / f'{name}.tsv').read_text().strip().splitlines()
            self.assertEqual(len(rows), 2, name)
        # The in-frame claim and its control differ only in the asserted residue (Asn vs Lys), not in the base.
        def fields(name):
            return (EXAMPLE / 'fixture/claims' / f'{name}.tsv').read_text().splitlines()[1].split('\t')
        good, bad = fields('partial_residue'), fields('wrong_frame_residue')
        self.assertEqual(good[:6], bad[:6])
        self.assertEqual((good[6], bad[6]), ('N', 'K'))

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
        self.assertEqual(fresh['checker_version'], '0.4.0-dev0')
        self.assertEqual(cases['supported_residue']['checks_ok'], 3)
        self.assertEqual(cases['partial_base_only']['checks_ok'], 1)
        # codon_start=2 applied: Asn1 and the full annotated translation agree.
        self.assertEqual((cases['partial_residue_in_frame']['exit_code'],
                          cases['partial_residue_in_frame']['checks_ok']), (0, 3))
        # Ignoring the offset is caught, in both directions.
        self.assertEqual(cases['wrong_frame_control']['mismatch_causes'], [['ref_residue', 'Lys1', 'Asn1']])
        altered = cases['altered_codon_start_control']
        self.assertEqual(altered['injected_edit'], ['/codon_start=2', '/codon_start=1'])
        self.assertEqual([c[0] for c in altered['mismatch_causes']], ['ref_residue', 'annotated_translation'])
        self.assertEqual(cases['wrong_base_control']['exit_code'], 1)

    def test_limitation_is_not_presented_as_a_source_error(self):
        for name in ('README.md', 'README.ru.md'):
            text = (EXAMPLE / name).read_text()
            self.assertIn('codon_start=2', text)
            self.assertRegex(text, r'(not an error in the NCBI record|не ошибка в записи NCBI)')
            self.assertIn('partial_cds_numbering', text)
            self.assertIn('partial_cds_coordinate_origin', text)


if __name__ == '__main__':
    unittest.main()
