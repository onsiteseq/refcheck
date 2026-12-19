#!/usr/bin/env python3
"""Run six partial-CDS cases offline with the compiled Lean checker.

From refcheck/: python3 -I examples/partial_cds/run.py --out out/partial-cds-demo
Needs only Python 3, a built .lake/build/bin/refcheck and this fixture of public NCBI records.
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import shutil
import subprocess

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent

VERSION = '0.4.0-dev0'
# case -> (accession, claims file, exit code, verdict, ok, mismatch, not_found)
CASES = {
    'supported_residue': ('QB299683.1', 'supported.tsv', 0, 'PASS', 3, 0, 0),
    'partial_base_only': ('KJ654046.1', 'partial_base_only.tsv', 0, 'PASS', 1, 0, 0),
    'partial_residue_in_frame': ('KJ654046.1', 'partial_residue.tsv', 0, 'PASS', 3, 0, 0),
    'wrong_frame_control': ('KJ654046.1', 'wrong_frame_residue.tsv', 1, 'MISMATCH', 2, 1, 0),
    'altered_codon_start_control': ('KJ654046.1', 'partial_residue.tsv', 1, 'MISMATCH', 1, 2, 0),
    'wrong_base_control': ('QB299683.1', 'wrong_base.tsv', 1, 'MISMATCH', 0, 1, 0),
}
# Each control case must fail for the stated reasons, not merely exit nonzero.
EXPECTED_CAUSE = {
    'wrong_frame_control': [('ref_residue', 'Lys1', 'Asn1')],
    'altered_codon_start_control': [
        ('ref_residue', 'Asn1', 'Lys1'),
        ('annotated_translation', '220 aa', '220 aa; остаток 1: в /translation Asn, в трансляции Lys')],
    'wrong_base_control': [('genome_base', 'A', 'G')],
}
# Injected error: the record's own /codon_start=2 is rewritten to 1 in a copy. Nothing else changes,
# so only the frame can explain a failure. The original fixture is never modified.
ALTERED = {'altered_codon_start_control': ('/codon_start=2', '/codon_start=1')}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify_fixture():
    doc = json.loads((HERE / 'fixture/provenance.json').read_text())
    for name, expected in doc['fixture_sha256'].items():
        if sha(HERE / 'fixture' / name) != expected:
            raise ValueError(f'Fixture checksum mismatch: {name}')
    return doc


def command(case):
    accession, claims, *_ = CASES[case]
    prefix = f'cases/{case}'
    # Relative paths only: the reports then depend on the inputs, not on where the example was run.
    return ['genome',
            '--fasta', f'{prefix}/{accession}.fasta',
            '--genbank', f'{prefix}/{accession}.gb',
            '--claims', f'{prefix}/{claims}',
            '--table', '1',
            '--out', f'reports/{case}']


def prepare(out):
    out.mkdir(parents=True, exist_ok=False)  # never overwrite a user's results
    for case, (accession, claims, *_) in CASES.items():
        dst = out / 'cases' / case
        dst.mkdir(parents=True)
        for name in (f'{accession}.fasta', f'{accession}.gb'):
            shutil.copyfile(HERE / 'fixture' / name, dst / name)
        shutil.copyfile(HERE / 'fixture/claims' / claims, dst / claims)
        if case in ALTERED:
            old, new = ALTERED[case]
            record = dst / f'{accession}.gb'
            text = record.read_text()
            if text.count(old) != 1:
                raise ValueError(f'{case}: expected exactly one {old!r} in {accession}.gb')
            record.write_text(text.replace(old, new))


def inspect_case(out, case, returncode):
    accession, claims, exit_code, verdict, ok, mismatch, missing = CASES[case]
    report = out / 'reports' / case
    summary = json.loads((report / 'summary.json').read_text())
    if (summary.get('tool'), summary.get('version'), summary.get('mode'), summary.get('lean')) != (
            'refcheck', VERSION, 'genome', '4.36.0'):
        raise ValueError(f'{case}: expected RefCheck {VERSION} genome / Lean 4.36.0')
    got = (returncode, summary['verdict'], summary['n_ok'], summary['n_mismatch'], summary['n_not_found'])
    want = (exit_code, verdict, ok, mismatch, missing)
    if got != want:
        raise ValueError(f'{case}: expected {want}, observed {got}')
    unsupported = sum(row['n'] for row in summary['counts'] if row['status'] == 'unsupported')
    if unsupported:
        raise ValueError(f'{case}: unsupported checks must not be hidden by this example: {unsupported}')
    with (report / 'findings.tsv').open() as handle:
        findings = list(csv.DictReader(handle, delimiter='\t'))
    failures = [row for row in findings if row['status'] == 'mismatch']
    causes = [(row['kind'], row['expected'], row['observed']) for row in failures]
    if causes != EXPECTED_CAUSE.get(case, []):
        raise ValueError(f'{case}: expected causes {EXPECTED_CAUSE.get(case, [])}, observed {causes}')
    # Every residue of a 5'-partial CDS must say which numbering it used.
    for row in findings:
        if row['kind'] == 'ref_residue' and accession == 'KJ654046.1' and row['reason'] != 'partial_cds_numbering':
            raise ValueError(f'{case}: residue of a partial CDS without partial_cds_numbering: {row}')
    return {'accession': accession, 'claims_file': claims, 'exit_code': returncode, 'verdict': verdict,
            'checks_ok': ok, 'checks_mismatch': mismatch, 'checks_not_found': missing,
            'checks_unsupported': unsupported,
            'mismatch_causes': EXPECTED_CAUSE.get(case, []),
            'injected_edit': ALTERED.get(case),
            'command': ['refcheck'] + command(case),
            'inputs_sha256': {name: sha(out / 'cases' / case / name)
                              for name in (f'{accession}.fasta', f'{accession}.gb', claims)},
            'reports_sha256': {name: sha(report / name) for name in ('summary.json', 'findings.tsv', 'loci.tsv')}}


def run_example(out, binary):
    binary = binary.resolve()
    if not binary.is_file():
        raise ValueError('Build the checker first: cd refcheck && lake build')
    provenance = verify_fixture()
    prepare(out)
    evidence = {
        'schema': 'refcheck-partial-cds-example/1',
        'cases': {},
        'checker_binary_sha256': sha(binary),
        'checker_version': VERSION,
        'checker_sources_sha256': {str(p.relative_to(ROOT)): sha(p)
                                  for p in sorted([ROOT / 'Main.lean', *(ROOT / 'RefCheck').glob('*.lean')])},
        'toolchain': (ROOT / 'lean-toolchain').read_text().strip(),
        'fixture_provenance_sha256': sha(HERE / 'fixture/provenance.json'),
        'fixture_accessions': provenance['records'],
        'runner_sha256': sha(Path(__file__)),
        'finding': ('Since 0.4 the genome path applies /codon_start: residues of a partial CDS are counted from '
                    'its first complete codon, as in the record\'s own /translation, and are marked '
                    'partial_cds_numbering. For every partial CDS with a residue assertion, the whole protein in '
                    'that frame is compared with /translation; both records agree over their full length '
                    '(156 and 220 residues). Ignoring codon_start (Lys1) and a copy with codon_start rewritten '
                    'to 1 are both rejected. RefCheck 0.3.1 did not apply the offset and reported Lys1 here.'),
        'not_checked': ['Whether the NCBI annotation, its codon_start, genetic code or translation is biologically '
                        'correct: agreement with /translation is internal consistency of the record',
                        'Numbering relative to the full-length protein: residues of a partial CDS are numbered '
                        'from its first complete codon',
                        'Species identity, mapping specificity or cross-mapping between related oomycetes',
                        'Race, fungicide response or any phenotype',
                        'Assertions and references not supplied to this example'],
        'coverage_caveat': ('Single-position assertions and two full annotated translations in two short public '
                            'records. This example shows the frame handling and its controls; it is not a benchmark '
                            'and does not generalise to other catalogues or to complete annotation checking.'),
        'evidence_categories': {
            'supported_residue': 'QB299683.1 has codon_start=1 and an open 5\' end; base, first residue and the full 156-residue translation agree.',
            'partial_base_only': 'KJ654046.1 has codon_start=2; only the base is asserted, as in the downstream packages prepared with 0.3.1.',
            'partial_residue_in_frame': 'KJ654046.1, codon_start=2 applied: Asn1 and the full 220-residue translation agree. Under 0.3.1 this case was the diagnostic that reported Lys1.',
            'wrong_frame_control': 'Injected error: the residue read from base 1 (Lys) is asserted, so a mismatch is the expected outcome.',
            'altered_codon_start_control': 'Injected error: a copy of the record with /codon_start rewritten to 1; the record\'s own translation exposes the wrong frame.',
            'wrong_base_control': 'Injected error: the expected base alone is changed, so a detected mismatch is the expected outcome.',
        },
    }
    for case in CASES:
        proc = subprocess.run([str(binary)] + command(case), cwd=out, capture_output=True, text=True, timeout=60)
        log = out / 'reports' / case
        log.mkdir(parents=True, exist_ok=True)
        (log / 'stdout.txt').write_text(proc.stdout)
        (log / 'stderr.txt').write_text(proc.stderr)
        result = inspect_case(out, case, proc.returncode)
        evidence['cases'][case] = result
        print(f"{case}: {result['verdict']} (exit {result['exit_code']}), ok={result['checks_ok']}, "
              f"mismatch={result['checks_mismatch']}, causes={result['mismatch_causes']}")
    (out / 'evidence.json').write_text(json.dumps(evidence, ensure_ascii=False, indent=2, sort_keys=True) + '\n')
    (out / 'EXPLANATION.txt').write_text(
        'Partial CDS: residues in the frame the record declares\n\n'
        'QB299683.1 (codon_start=1, <1..>469): base, Gly1 and the full 156-residue /translation agree -> PASS, 3 checks.\n'
        'KJ654046.1 (codon_start=2), base only: PASS, 1 check.\n'
        'KJ654046.1 (codon_start=2), Asn1 and the full 220-residue /translation agree -> PASS, 3 checks.\n'
        '  RefCheck 0.3.1 did not apply the offset here and reported Lys1.\n'
        'KJ654046.1, Lys1 asserted (codon_start ignored): MISMATCH, exit 1.\n'
        'KJ654046.1 copy with /codon_start rewritten to 1: MISMATCH on the residue and on /translation, exit 1.\n'
        'QB299683.1 with the expected base changed G->A: MISMATCH, exit 1.\n\n'
        'Residues of a partial CDS are numbered from its first complete codon (reason partial_cds_numbering),\n'
        'not from the start of the full-length protein. c./n. coordinates on a 5\'-partial CDS have no c.1 and\n'
        'are reported unsupported (partial_cds_coordinate_origin), not guessed.\n'
        'No phenotype, species identity or annotation correctness is established here.\n'
        'See evidence.json and reports/*/findings.tsv for exact scope and hashes.\n')
    return evidence


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--out', type=Path, required=True, help='New, nonexistent output directory')
    ap.add_argument('--binary', type=Path, default=ROOT / '.lake/build/bin/refcheck')
    args = ap.parse_args()
    try:
        run_example(args.out.resolve(), args.binary)
    except (ValueError, OSError, subprocess.SubprocessError) as exc:
        raise SystemExit(f'Example failed: {exc}')


if __name__ == '__main__':
    main()
