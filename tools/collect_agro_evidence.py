#!/usr/bin/env python3
"""Record Agro checker evidence without modifying source packs; inputs are external."""
import argparse
import csv
import hashlib
import io
import json
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--agro', type=Path, required=True)
    ap.add_argument('--out', type=Path, required=True)
    args = ap.parse_args()
    agro = args.agro.resolve()
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=False)
    binary = ROOT / '.lake/build/bin/refcheck'
    cases = {
        'botrytis': ('botrytis_cinerea', 'refcheck.fasta', 'refcheck.gff', 117),
        'phytophthora': ('phytophthora_infestans', 'references/targets.fasta', 'references/targets.gff', 32),
    }
    evidence = {'schema': 'refcheck-agro-evidence/1', 'date': '2026-12-04',
                'binary_sha256': sha(binary),
                'toolchain': (ROOT / 'lean-toolchain').read_text().strip(),
                'sources_sha256': {str(p.relative_to(ROOT)): sha(p) for p in
                                   sorted([ROOT / 'Main.lean', *(ROOT / 'RefCheck').glob('*.lean')])},
                'agro_commit': subprocess.check_output(['git', '-C', str(agro), 'rev-parse', 'HEAD'], text=True).strip(),
                'cases': {},
                'scope': 'Supported single-base markers and CDS checks only; no phenotype or read-level validation. External full inputs are NOT redistributed here.'}
    for case, (pack, fasta, gff, expected) in cases.items():
        src = agro / 'packs' / pack
        inputs = {'fasta': src / fasta, 'gff': src / gff, 'markers': src / 'markers.tsv'}
        argv = [str(binary), 'markers']
        for key, path in inputs.items():
            argv += ['--' + key, str(path)]
        argv += ['--table', '1']
        if case == 'botrytis':
            argv += ['--locus-table', 'cytb=4']
        target = out / case
        cmd = argv + ['--out', str(target)]
        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=120)
        summary = json.loads((target / 'summary.json').read_text())
        unsupported = sum(c['n'] for c in summary['counts'] if c['status'] == 'unsupported')
        assert (proc.returncode, summary['verdict'], summary['n_ok'], summary['n_mismatch'], summary['n_not_found'], unsupported) == (0, 'PASS', expected, 0, 0, 0), summary
        (target / 'stdout.txt').write_text(proc.stdout)
        (target / 'stderr.txt').write_text(proc.stderr)
        evidence['cases'][case] = {
            'command': ['refcheck'] + cmd[1:], 'exit_code': proc.returncode,
            'inputs': {k: {'path_in_pack': str(p.relative_to(src)), 'sha256': sha(p)} for k, p in inputs.items()},
            'reports_sha256': {p.name: sha(p) for p in sorted(target.iterdir())},
            'ok': expected, 'unsupported': unsupported,
        }
        if case == 'botrytis':
            with inputs['markers'].open() as handle:
                reader = csv.DictReader(handle, delimiter='\t')
                fields, rows = reader.fieldnames, list(reader)
            row = next(r for r in rows if r['marker'] == 'A198E')
            row.update(marker='E198A', ref_codon='GAG', alt_codon='GCG', ref_aa='E', alt_aa='A')
            buf = io.StringIO()
            writer = csv.DictWriter(buf, fieldnames=fields, delimiter='\t', lineterminator='\n')
            writer.writeheader()
            writer.writerows(rows)
            negative = out / 'botrytis-injected-markers.tsv'
            negative.write_text(buf.getvalue())
            negargv = list(argv)
            negargv[negargv.index('--markers') + 1] = str(negative)
            negtarget = out / 'botrytis_injected'
            negcmd = negargv + ['--out', str(negtarget)]
            negproc = subprocess.run(negcmd, capture_output=True, text=True, timeout=120)
            negsummary = json.loads((negtarget / 'summary.json').read_text())
            assert (negproc.returncode, negsummary['verdict'], negsummary['n_mismatch']) == (1, 'MISMATCH', 2), negsummary
            with (negtarget / 'findings.tsv').open() as handle:
                failures = [r for r in csv.DictReader(handle, delimiter='\t') if r['status'] == 'mismatch']
            assert {r['kind'] for r in failures} == {'marker_ref_codon', 'marker_ref_aa'}, failures
            (negtarget / 'stdout.txt').write_text(negproc.stdout)
            (negtarget / 'stderr.txt').write_text(negproc.stderr)
            evidence['cases']['botrytis_injected'] = {
                'command': ['refcheck'] + negcmd[1:], 'exit_code': negproc.returncode,
                'changed_fields': {'marker': 'E198A', 'ref_codon': 'GAG', 'alt_codon': 'GCG', 'ref_aa': 'E', 'alt_aa': 'A'},
                'markers_sha256': sha(negative), 'mismatches': failures,
                'reports_sha256': {p.name: sha(p) for p in sorted(negtarget.iterdir())},
                'category': 'Deliberate inconsistent wild-type encoding, not an error discovered in the curated pack',
            }
    (out / 'evidence.json').write_text(json.dumps(evidence, ensure_ascii=False, indent=2, sort_keys=True) + '\n')
    print('Botrytis: 117 ok; injected E198A: 2 mismatches; Phytophthora: 32 ok')


if __name__ == '__main__':
    main()
