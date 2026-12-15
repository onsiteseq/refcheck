"""Regression checks for documented manuscript corrections; no external data/network."""
import importlib.util
import json
from pathlib import Path
import subprocess
import unittest

ROOT = Path(__file__).resolve().parents[1]
PATH = ROOT / 'examples/alternaria/numbering_evidence.py'
spec = importlib.util.spec_from_file_location('numbering_evidence', PATH)
numbering = importlib.util.module_from_spec(spec)
spec.loader.exec_module(numbering)


class ManuscriptCorrectionTests(unittest.TestCase):
    def test_numbering_evidence_reproduces(self):
        stored = ROOT / 'examples/alternaria/numbering/recorded/evidence.json'
        self.assertEqual(numbering.evidence(), json.loads(stored.read_text()))

    def test_fixture_not_replaced_by_alignment_target(self):
        actual = numbering.fixture_protein()
        targets = numbering.fasta(ROOT / 'examples/alternaria/numbering/reference-proteins.faa')
        self.assertEqual(len(actual), 306)
        self.assertEqual(actual[276], 'H')
        self.assertNotEqual(actual, targets['XP_018386725.1'])
        self.assertEqual(targets['AGS56259.1'][277], 'H')

    def test_full_axiom_audit(self):
        result = subprocess.run(['lake', 'env', 'lean', 'Audit.lean'], cwd=ROOT,
                                text=True, capture_output=True, check=True)
        lines = [x for x in result.stdout.splitlines() if 'depends on axioms:' in x]
        self.assertTrue(lines)
        choice = [x for x in lines if 'Classical.choice' in x]
        self.assertEqual(len(choice), 1)
        self.assertIn('RefCheck.Allele.same_iff', choice[0])
        for line in lines:
            self.assertNotIn('sorryAx', line)
            self.assertNotIn('Lean.ofReduceBool', line)

    def test_declarations_and_axiom_disclosure_present(self):
        for lang in ('en', 'ru'):
            text = (ROOT / f'manuscript/article-{lang}.md').read_text()
            self.assertIn('Classical.choice', text)
            self.assertIn('RefCheck.Allele.same_iff', text)
            if lang == 'en':
                for phrase in ('## Funding', '## Competing interests',
                               'founder of OnSiteSeq', 'Academic status:** PhD student'):
                    self.assertIn(phrase, text)

    def test_bibliographic_corrections(self):
        for lang in ('en', 'ru'):
            text = (ROOT / f'manuscript/article-{lang}.md').read_text()
            for phrase in ('Birch P. R. J.', 'Cooke D. E. L.', 'Matson M. E. H.',
                           'Feldgarden M., Brover V., Fedorov B.', '8(6):000832',
                           '12:114', '39(1):61–68', '10(2):giab008'):
                self.assertIn(phrase, text)

    def test_revision_two_preserves_publication_and_nonclinical_scope(self):
        text = (ROOT / 'manuscript/article-en.md').read_text()
        self.assertLess(text.index('## Scope and intended use'), text.index('## 1.'))
        self.assertIn('not intended or evaluated for diagnosis or treatment decisions', text)
        # Revision 2 was deposited on 12 December 2026; the text must say so and must
        # not let the revision-1 DOI stand for the new material.
        self.assertIn('deposited as a linked new version', text)
        self.assertNotIn('not yet deposited', text)
        self.assertNotIn('accompany this submission', text)
        self.assertIn('historical class B result', text)
        self.assertNotIn('development-only *E. coli* graph prototype', text)
        self.assertIn('### 5.1. What a reader can check independently', text)

    def test_partial_cds_limitation_is_not_claimed_as_automatic_rejection(self):
        text = (ROOT / 'manuscript/article-en.md').read_text()
        self.assertIn('### 2.4. Partial CDS', text)
        self.assertIn('not automatic safe rejection by the checker', text)
        self.assertIn('expected `Asn1`, observed `Lys1`', text)
        self.assertIn('two applications of one panel, not 72 independent references', text)

    def test_version_and_consumer_scope_explained(self):
        # The consumer is named by its pinned source snapshot, not by an
        # internal package name: the hash is what identifies it to a reader.
        consumer = {
            'en': 'internal bacterial antimicrobial-resistance workflow',
            'ru': 'внутренний конвейер анализа антимикробной резистентности бактерий',
        }
        for lang in ('en', 'ru'):
            text = (ROOT / f'manuscript/supplement-{lang}.md').read_text()
            for phrase in ('`0.1.0`', '`0.3.0`', consumer[lang],
                           '7565eaf87c8834044a9769a24d00fee7c8a9779a', 'AGS56259.1'):
                self.assertIn(phrase, text)


if __name__ == '__main__':
    unittest.main()
