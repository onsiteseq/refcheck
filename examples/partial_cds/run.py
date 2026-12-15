#!/usr/bin/env python3
"""Run four partial-CDS cases offline with the compiled Lean checker.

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

# case -> (accession, claims file, exit code, verdict, ok, mismatch, not_found)
CASES = {
    'supported_residue': ('QB299683.1', 'supported.tsv', 0, 'PASS', 2, 0, 0),
    'partial_base_only': ('KJ654046.1', 'partial_base_only.tsv', 0, 'PASS', 1, 0, 0),
    'partial_protein_diagnostic': ('KJ654046.1', 'partial_protein_diagnostic.tsv', 1, 'MISMATCH', 1, 1, 0),
    'wrong_base_control': ('QB299683.1', 'wrong_base.tsv', 1, 'MISMATCH', 0, 1, 0),
}
# Each diagnostic/control case must fail for the stated reason, not merely exit nonzero.
EXPECTED_CAUSE = {
    'partial_protein_diagnostic': ('ref_residue', 'Asn1', 'Lys1'),
    'wrong_base_control': ('genome_base', 'A', 'G'),
}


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


def inspect_case(out, case, returncode):
    accession, claims, exit_code, verdict, ok, mismatch, missing = CASES[case]
    report = out / 'reports' / case
    summary = json.loads((report / 'summary.json').read_text())
    if (summary.get('tool'), summary.get('version'), summary.get('mode'), summary.get('lean')) != (
            'refcheck', '0.3.1', 'genome', '4.36.0'):
        raise ValueError(f'{case}: expected RefCheck 0.3.1 genome / Lean 4.36.0')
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
    if case in EXPECTED_CAUSE:
        want_cause = EXPECTED_CAUSE[case]
        if len(failures) != 1 or (failures[0]['kind'], failures[0]['expected'], failures[0]['observed']) != want_cause:
            raise ValueError(f'{case}: expected cause {want_cause}, observed {failures}')
    elif failures:
        raise ValueError(f'{case}: unexpected mismatches {failures}')
    return {'accession': accession, 'claims_file': claims, 'exit_code': returncode, 'verdict': verdict,
            'checks_ok': ok, 'checks_mismatch': mismatch, 'checks_not_found': missing,
            'checks_unsupported': unsupported,
            'mismatch_cause': EXPECTED_CAUSE.get(case),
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
        'checker_version': '0.3.1',
        'checker_sources_sha256': {str(p.relative_to(ROOT)): sha(p)
                                  for p in sorted([ROOT / 'Main.lean', *(ROOT / 'RefCheck').glob('*.lean')])},
        'toolchain': (ROOT / 'lean-toolchain').read_text().strip(),
        'fixture_provenance_sha256': sha(HERE / 'fixture/provenance.json'),
        'fixture_accessions': provenance['records'],
        'runner_sha256': sha(Path(__file__)),
        'finding': ('A partial CDS with codon_start=2 or 3 shifts the annotated translation. This genome path '
                    'does not apply that offset, so a residue assertion taken from the annotated translation '
                    'compares in the wrong frame. The defensible handling is to keep the base assertion and '
                    'exclude the residue assertion, not to restate the expected residue.'),
        'not_checked': ['Whether the NCBI annotation or translation is correct',
                        'Complete translation of either CDS',
                        'Species identity, mapping specificity or cross-mapping between related oomycetes',
                        'Race, fungicide response or any phenotype',
                        'Assertions and references not supplied to this example'],
        'coverage_caveat': ('Four single-position assertions in two short public records. This example reproduces '
                            'the limitation and the controls; it is not a benchmark and does not generalise to '
                            'other catalogues or to complete annotation checking.'),
        'evidence_categories': {
            'supported_residue': 'QB299683.1 has codon_start=1; the base and the first annotated residue both agree.',
            'partial_base_only': 'KJ654046.1 has codon_start=2; only the base is asserted, which is the handling used in the downstream packages.',
            'partial_protein_diagnostic': 'Deliberate diagnostic of a tool limitation, not an error found in NCBI and not a biological result.',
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
              f"mismatch={result['checks_mismatch']}, cause={result['mismatch_cause']}")
    (out / 'evidence.json').write_text(json.dumps(evidence, ensure_ascii=False, indent=2, sort_keys=True) + '\n')
    (out / 'EXPLANATION.txt').write_text(
        'Partial CDS: what this checker can and cannot assert\n\n'
        'QB299683.1 (codon_start=1): base and first annotated residue agree -> PASS, 2 checks.\n'
        'KJ654046.1 (codon_start=2), base only: PASS, 1 check.\n'
        'KJ654046.1 (codon_start=2), residue from the annotated translation: MISMATCH,\n'
        '  expected Asn1, observed Lys1 - the offset is not applied by this path.\n'
        'QB299683.1 with the expected base changed G->A: MISMATCH, exit 1.\n\n'
        'The third case is a limitation of this checking path, not an error in the NCBI record.\n'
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
