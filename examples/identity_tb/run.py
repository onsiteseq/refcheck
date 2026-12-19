#!/usr/bin/env python3
"""Run nine sample-identity cases offline with the compiled Lean checker.

From refcheck/: python3 -I examples/identity_tb/run.py --out out/identity-demo
Needs only Python 3, a built .lake/build/bin/refcheck and tests/fixtures/identity
(base counts from public ENA reads and four Napier 2020 lineage fingerprints).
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
FIXTURE = ROOT / 'tests/fixtures/identity'

VERSION = '0.4.0-dev0'
# The rule is declared here, in the open: refcheck has no default thresholds.
RULE = {'min-depth': 10, 'min-support-pct': 80, 'max-support-pct': 20,
        'min-defining': 2, 'max-discordant': 1, 'max-ambiguous': 2}
FIXTURE_SHA256 = {
    'fingerprints.tsv': '8ac8fea037552fe658b9b4b96a10614d7350d96136a7cdfe4fa8c82392ff7f62',
    'SRR33906923.counts.tsv': '1ea3e148b997212d310b0035f2b448328d3d6f0d39117e98eba17004fdf8aae1',
    'SRR33884383.counts.tsv': '1fd7bdc25e1c2b7272354013faf678f7e7e03d90740a3d7797476b53470654ce',
}
H37RV, BEIJING = 'SRR33906923', 'SRR33884383'
# case -> (counts: run accession, or a derived set, claimed lineage, exit, verdict,
#          (defining_concordant, concordant, discordant, ambiguous, uncovered), reasons, also_match)
CASES = {
    'h37rv_as_4.9': (H37RV, '4.9', 0, 'MATCH', (3, 418, 0, 0, 0), [], ['4']),
    'beijing_as_2.2.1.1': (BEIJING, '2.2.1.1', 0, 'MATCH', (2, 421, 0, 0, 0), [], []),
    'h37rv_as_4': (H37RV, '4', 0, 'MATCH', (3, 278, 0, 0, 0), [], ['4.9']),
    'swap_h37rv_as_2.2.1.1': (H37RV, '2.2.1.1', 1, 'MISMATCH', (0, 390, 31, 0, 0), [], ['4', '4.9']),
    'swap_beijing_as_4.9': (BEIJING, '4.9', 1, 'MISMATCH', (0, 387, 31, 0, 0), [], ['2.2.1.1']),
    'sister_h37rv_as_4.9.1': (H37RV, '4.9.1', 1, 'MISMATCH', (0, 418, 3, 0, 0), [], ['4', '4.9']),
    'mixture_as_4.9': ('mixture', '4.9', 3, 'INCOMPLETE', (0, 387, 0, 31, 0),
                       ['mixed_signal', 'too_few_defining_concordant'], []),
    'shallow_as_4.9': ('shallow', '4.9', 3, 'INCOMPLETE', (0, 0, 0, 0, 418), ['too_few_defining_concordant'], []),
    'renamed_contig_as_4.9': ('renamed', '4.9', 3, 'INCOMPLETE', (0, 0, 0, 0, 418),
                              ['too_few_defining_concordant'], []),
}
# Derived count sets. Each is a plain transformation of the real counts, written into the run
# directory, so the reports depend on its bytes and the transformation is stated here.
DERIVED = {
    'mixture': 'both runs added position by position (about 1:2 H37Rv to Beijing)',
    'shallow': 'H37Rv counts divided by 10 and rounded down (about 4x instead of 39x)',
    'renamed': 'H37Rv counts with the contig named chr instead of NC_000962.3',
}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_counts(path):
    comments, rows = [], []
    for line in path.read_text().splitlines():
        if line.startswith('#'):
            comments.append(line)
        else:
            rows.append(line.split('\t'))
    return comments, rows[0], rows[1:]


def write_counts(path, comments, header, rows):
    path.write_text('\n'.join(comments + ['\t'.join(header)] + ['\t'.join(map(str, r)) for r in rows]) + '\n')


def derive(kind, dst):
    comments, header, h37rv = read_counts(FIXTURE / f'{H37RV}.counts.tsv')
    if header != ['contig', 'position', 'A', 'C', 'G', 'T']:
        raise ValueError(f'unexpected counts header {header}')
    note = [f'# derived: {DERIVED[kind]}']
    if kind == 'mixture':
        _, _, beijing = read_counts(FIXTURE / f'{BEIJING}.counts.tsv')
        other = {(r[0], r[1]): r for r in beijing}
        if set(other) != {(r[0], r[1]) for r in h37rv}:
            raise ValueError('the two count sets cover different positions')
        rows = [[r[0], r[1]] + [int(a) + int(b) for a, b in zip(r[2:], other[(r[0], r[1])][2:])] for r in h37rv]
    elif kind == 'shallow':
        rows = [[r[0], r[1]] + [int(x) // 10 for x in r[2:]] for r in h37rv]
    elif kind == 'renamed':
        rows = [['chr'] + r[1:] for r in h37rv]
    else:
        raise ValueError(kind)
    write_counts(dst, note, header, rows)


def verify_fixture():
    for name, expected in FIXTURE_SHA256.items():
        if sha(FIXTURE / name) != expected:
            raise ValueError(f'Fixture checksum mismatch: {name}')
    # Where the full result set is present, the fixture must be its exact four-lineage subset.
    full = ROOT / 'results/identity_tb/fingerprints_napier2020.tsv'
    if full.is_file():
        lines = full.read_text().splitlines()
        keep = {'4', '4.9', '4.9.1', '2.2.1.1'}
        subset = [lines[0]] + [ln for ln in lines[1:] if ln.split('\t')[0] in keep]
        if subset != (FIXTURE / 'fingerprints.tsv').read_text().splitlines():
            raise ValueError('fixture fingerprints are not the four-lineage subset of results/identity_tb')


def counts_name(case):
    source = CASES[case][0]
    return f'{source}.counts.tsv'


def command(case):
    source, claim, *_ = CASES[case]
    prefix = f'cases/{case}'
    rule = [x for k, v in RULE.items() for x in (f'--{k}', str(v))]
    # Relative paths only: the reports then depend on the inputs, not on where the example was run.
    return ['identity', '--fingerprints', f'{prefix}/fingerprints.tsv',
            '--counts', f'{prefix}/{counts_name(case)}', '--claim', claim,
            '--sample', source, *rule, '--out', f'reports/{case}']


def prepare(out):
    out.mkdir(parents=True, exist_ok=False)  # never overwrite a user's results
    for case, (source, *_rest) in CASES.items():
        dst = out / 'cases' / case
        dst.mkdir(parents=True)
        shutil.copyfile(FIXTURE / 'fingerprints.tsv', dst / 'fingerprints.tsv')
        if source in DERIVED:
            derive(source, dst / counts_name(case))
        else:
            shutil.copyfile(FIXTURE / counts_name(case), dst / counts_name(case))


def inspect_case(out, case, returncode):
    source, claim, exit_code, verdict, tally, reasons, also = CASES[case]
    report = out / 'reports' / case
    summary = json.loads((report / 'summary.json').read_text())
    if (summary.get('tool'), summary.get('version'), summary.get('mode'), summary.get('lean')) != (
            'refcheck', VERSION, 'identity', '4.36.0'):
        raise ValueError(f'{case}: expected RefCheck {VERSION} identity / Lean 4.36.0')
    if summary['rule'] != {k.replace('-', '_'): str(v) for k, v in RULE.items()} and \
            summary['rule'] != {k.replace('-', '_'): v for k, v in RULE.items()}:
        raise ValueError(f'{case}: the report does not carry the declared rule: {summary["rule"]}')
    t = summary['tally']
    got_tally = tuple(int(t[k]) for k in ('defining_concordant', 'concordant', 'discordant', 'ambiguous', 'uncovered'))
    if int(t['n_markers']) != sum(got_tally[1:]):
        raise ValueError(f'{case}: classes do not partition the markers: {t}')
    got = (returncode, summary['verdict'], summary['reasons'])
    if got != (exit_code, verdict, reasons):
        raise ValueError(f'{case}: expected {(exit_code, verdict, reasons)}, observed {got}')
    if tally is not None and got_tally != tally:
        raise ValueError(f'{case}: expected tally {tally}, observed {got_tally}')
    if also is not None and summary['also_match'] != also:
        raise ValueError(f'{case}: expected also_match {also}, observed {summary["also_match"]}')
    with (report / 'findings.tsv').open() as handle:
        findings = list(csv.DictReader(handle, delimiter='\t'))
    discordant = [f"{r['marker']}:{r['expected_base']}" for r in findings if r['call'] == 'discordant']
    defining = [f"{r['marker']}:{r['expected_base']}:{r['call']}" for r in findings if r['role'] == 'defining']
    return {'counts': source, 'claim': claim, 'exit_code': returncode, 'verdict': verdict,
            'reasons': reasons, 'also_match': summary['also_match'],
            'tally': {k: int(v) for k, v in t.items()},
            'defining_markers': defining,
            'discordant_markers_first5': discordant[:5],
            'derived_counts': DERIVED.get(source),
            'command': ['refcheck'] + command(case),
            'inputs_sha256': {name: sha(out / 'cases' / case / name)
                              for name in ('fingerprints.tsv', counts_name(case))},
            'reports_sha256': {name: sha(report / name)
                               for name in ('summary.json', 'findings.tsv', 'fingerprints.tsv')}}


def run_example(out, binary):
    binary = binary.resolve()
    if not binary.is_file():
        raise ValueError('Build the checker first: cd refcheck && lake build')
    verify_fixture()
    prepare(out)
    evidence = {
        'schema': 'refcheck-identity-example/1',
        'cases': {},
        'rule': RULE,
        'checker_binary_sha256': sha(binary),
        'checker_version': VERSION,
        'checker_sources_sha256': {str(p.relative_to(ROOT)): sha(p)
                                  for p in sorted([ROOT / 'Main.lean', *(ROOT / 'RefCheck').glob('*.lean')])},
        'toolchain': (ROOT / 'lean-toolchain').read_text().strip(),
        'fixture_sha256': FIXTURE_SHA256,
        'runner_sha256': sha(Path(__file__)),
        'finding': ('With one declared rule, H37Rv (SRR33906923) agrees with lineage 4.9 and the Beijing isolate '
                    '(SRR33884383) with 2.2.1.1 on every covered marker. Swapping the two claims gives MISMATCH '
                    'with 31 discordant markers each way, and the closest sister lineage 4.9.1 is rejected on its '
                    'three defining markers. A mixture of the two runs, a tenfold shallower run and counts on a '
                    'differently named contig give INCOMPLETE, never MATCH or MISMATCH.'),
        'not_checked': ['Base counting: alignment and pileup are done by an external adapter (trusted base)',
                        'Whether the Napier 2020 barcode itself is correct or complete for these lineages',
                        'The lineage of SRR33884383 independently of the same barcode: it was named 2.2.1.1 by '
                        'the TB capsule, which uses that barcode',
                        'Lineages outside the four fingerprints of the fixture: also_match lists only those',
                        'Provenance of a sample: MATCH means agreement with the declared fingerprint under the '
                        'declared rule, not proof of where the sample came from',
                        'Drug resistance, phenotype or any clinical meaning'],
        'coverage_caveat': ('Two public ONT runs of one species and four lineage fingerprints. This example shows the '
                            'decision rule and its controls on real counts; it is not a benchmark of lineage typing.'),
    }
    for case in CASES:
        proc = subprocess.run([str(binary)] + command(case), cwd=out, capture_output=True, text=True, timeout=60)
        log = out / 'reports' / case
        log.mkdir(parents=True, exist_ok=True)
        (log / 'stdout.txt').write_text(proc.stdout)
        (log / 'stderr.txt').write_text(proc.stderr)
        result = inspect_case(out, case, proc.returncode)
        evidence['cases'][case] = result
        t = result['tally']
        print(f"{case}: {result['verdict']} (exit {result['exit_code']}), defining_concordant="
              f"{t['defining_concordant']}, discordant={t['discordant']}, ambiguous={t['ambiguous']}, "
              f"uncovered={t['uncovered']}, reasons={result['reasons']}, also_match={result['also_match']}")
    (out / 'evidence.json').write_text(json.dumps(evidence, ensure_ascii=False, indent=2, sort_keys=True) + '\n')
    (out / 'EXPLANATION.txt').write_text(
        'Sample identity: is sample S lineage L?\n\n'
        'Rule (declared, no defaults): min depth 10; concordant from 80 % support; discordant up to 20 %;\n'
        'at least 2 defining markers concordant; at most 1 discordant and 2 ambiguous markers.\n\n'
        'H37Rv (SRR33906923) as 4.9: MATCH, exit 0; 3 of 3 defining markers, 418 of 418 concordant.\n'
        'Beijing isolate (SRR33884383) as 2.2.1.1: MATCH, exit 0; 2 of 2 defining markers.\n'
        'H37Rv as 4 (the parent lineage): MATCH, exit 0. A broader lineage is also true; also_match shows 4.9.\n'
        'H37Rv as 2.2.1.1 and the Beijing isolate as 4.9: MISMATCH, exit 1, 31 discordant markers each.\n'
        'H37Rv as the sister lineage 4.9.1: MISMATCH, exit 1, on its 3 defining markers.\n'
        'Both runs mixed: INCOMPLETE, exit 3, mixed_signal; 31 markers ambiguous, no fingerprint matches.\n'
        'H37Rv at a tenth of the depth: INCOMPLETE, exit 3: too few covered defining markers.\n'
        'Counts on a contig named chr: INCOMPLETE, exit 3: nothing observed, nothing decided.\n\n'
        'MATCH means agreement with the declared fingerprint under the declared rule, not proof of origin.\n'
        'Base counts and the fingerprint are the trusted base; only the decision rule is proved.\n'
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
