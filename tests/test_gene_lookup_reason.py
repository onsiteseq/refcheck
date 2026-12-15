"""Why a named gene was not found must be machine-readable (CAPS-307).

«Гена нет в аннотации», «в аннотации нет /gene=» и «аннотация не передана» — разные
утверждения. Прежде все три давали один not_found с текстом «гена нет в аннотации»,
из-за чего отсутствие квалификатора читалось как отсутствие гена. Синтетический
референс, сети нет.
"""
import csv
import json
import subprocess
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
BINARY = ROOT / '.lake/build/bin/refcheck'
SEQUENCE = 'ATGAAATAA'
FASTA = f'>SYNTH01.1 synthetic record for gene-lookup reasons\n{SEQUENCE}\n'
HEADER = 'item\tposition\tref\talt\tgene\tcodon\tresidue\tnote\n'


def genbank(qualifiers):
    body = ''.join(' ' * 21 + line + '\n' for line in qualifiers)
    return (f'LOCUS       SYNTH01                    {len(SEQUENCE)} bp    DNA     linear   SYN\n'
            'DEFINITION  Synthetic record for gene-lookup reasons.\n'
            'VERSION     SYNTH01.1\n'
            'FEATURES             Location/Qualifiers\n'
            '     CDS             1..9\n' + body +
            'ORIGIN\n        1 ' + SEQUENCE.lower() + '\n//\n')


WITH_GENE = genbank(['/gene="abc"', '/codon_start=1', '/product="alpha protein"',
                     '/translation="MK"'])
WITHOUT_GENE = genbank(['/codon_start=1', '/product="alpha protein"', '/translation="MK"'])


@unittest.skipUnless(BINARY.is_file(), 'built checker required')
class GeneLookupReasonTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory(dir=ROOT / '.lake')
        self.addCleanup(temp.cleanup)
        self.base = Path(temp.name)
        (self.base / 'ref.fasta').write_text(FASTA)

    def claims(self, gene):
        path = self.base / f'claims_{gene or "nogene"}.tsv'
        path.write_text(HEADER + f'SYNTH01.1\t1\tA\t\t{gene}\t1\tM\tsynthetic\n')
        return path

    def run_genome(self, gene, genbank_text=WITH_GENE, extra=(), name='out'):
        out = self.base / name
        command = [str(BINARY), 'genome', '--fasta', str(self.base / 'ref.fasta'),
                   '--claims', str(self.claims(gene)), '--table', '1', '--out', str(out), *extra]
        if genbank_text is not None:
            path = self.base / f'{name}.gb'
            path.write_text(genbank_text)
            command += ['--genbank', str(path)]
        finished = subprocess.run(command, capture_output=True, text=True, timeout=120)
        summary = json.loads((out / 'summary.json').read_text())
        with (out / 'findings.tsv').open() as handle:
            findings = list(csv.DictReader(handle, delimiter='\t'))
        residue = next(row for row in findings if row['kind'] == 'ref_residue')
        return finished.returncode, summary, residue

    def test_named_gene_is_found_without_a_reason(self):
        code, summary, residue = self.run_genome('abc')
        self.assertEqual((code, summary['verdict']), (0, 'PASS'))
        self.assertEqual((residue['status'], residue['reason']), ('ok', ''))
        self.assertEqual(summary['n_named_cds'], 1)

    def test_absent_gene_says_it_is_absent_from_the_annotation(self):
        code, summary, residue = self.run_genome('xyz')
        self.assertEqual((code, summary['verdict']), (3, 'INCOMPLETE'))
        self.assertEqual(residue['reason'], 'gene_absent_from_annotation')
        self.assertIn('нет среди /gene= и /locus_tag', residue['note'])

    def test_annotation_without_gene_qualifier_is_not_gene_absence(self):
        code, summary, residue = self.run_genome('abc', WITHOUT_GENE)
        self.assertEqual((code, summary['verdict']), (3, 'INCOMPLETE'))
        self.assertEqual(residue['reason'], 'annotation_lacks_gene_qualifier')
        self.assertIn('это не отсутствие гена', residue['note'])
        self.assertEqual(summary['n_named_cds'], 0)
        self.assertEqual(summary['n_genbank_features'], 1)

    def test_missing_annotation_is_reported_as_such(self):
        code, _, residue = self.run_genome('abc', None)
        self.assertEqual(code, 3)
        self.assertEqual(residue['reason'], 'no_annotation_supplied')
        self.assertIn('аннотация не передана', residue['note'])

    def test_product_is_not_matched_unless_asked(self):
        code, summary, residue = self.run_genome('alpha protein')
        self.assertEqual((code, summary['verdict']), (3, 'INCOMPLETE'))
        self.assertEqual(residue['reason'], 'gene_absent_from_annotation')
        self.assertEqual(summary['inputs']['match_product'], 'false')

    def test_product_match_is_opt_in_and_recorded(self):
        code, summary, residue = self.run_genome('alpha protein', extra=('--match-product',))
        self.assertEqual((code, summary['verdict']), (0, 'PASS'))
        self.assertEqual((residue['status'], residue['reason']), ('ok', 'matched_by_product'))
        self.assertIn('имя продукта — не имя гена', residue['note'])
        self.assertEqual(summary['inputs']['match_product'], 'true')

    def test_product_match_does_not_rescue_a_truly_absent_name(self):
        code, _, residue = self.run_genome('xyz', extra=('--match-product',))
        self.assertEqual(code, 3)
        self.assertEqual(residue['reason'], 'gene_absent_from_annotation')

    def test_gene_qualifier_still_wins_over_the_product(self):
        code, summary, residue = self.run_genome('abc', extra=('--match-product',))
        self.assertEqual((code, summary['verdict']), (0, 'PASS'))
        self.assertEqual(residue['reason'], '')


if __name__ == '__main__':
    unittest.main()
