#!/usr/bin/env python3
"""Describe generic RefCheck CLI coverage without altering its report or inputs."""
import argparse
import hashlib
import json
import sys
from pathlib import Path

STATUSES = ('ok', 'mismatch', 'not_found', 'unsupported')


def assess(doc):
    if not isinstance(doc, dict) or doc.get('tool') != 'refcheck' or doc.get('mode') not in ('markers', 'genome', 'who'):
        raise ValueError('Expected a generic RefCheck markers/genome/who summary, not a platform wrapper')
    if doc.get('verdict') not in ('PASS', 'MISMATCH', 'INCOMPLETE'):
        raise ValueError('Missing or unsupported original verdict')
    if not isinstance(doc.get('counts'), list):
        raise ValueError('Missing per-kind counts')
    totals = dict.fromkeys(STATUSES, 0)
    seen = set()
    for row in doc['counts']:
        if not isinstance(row, dict):
            raise ValueError('Invalid count row')
        kind, status, n = row.get('kind'), row.get('status'), row.get('n')
        if (not isinstance(kind, str) or not kind or status not in STATUSES
                or type(n) is not int or n < 0 or (kind, status) in seen):
            raise ValueError('Invalid, duplicate or unsupported count row')
        seen.add((kind, status))
        totals[status] += n
    for key, status in (('n_ok', 'ok'), ('n_mismatch', 'mismatch'), ('n_not_found', 'not_found')):
        if type(doc.get(key)) is not int or doc[key] != totals[status]:
            raise ValueError(f'Inconsistent {key} versus per-kind counts')
    if totals['mismatch']:
        derived, code = 'MISMATCH', 1
    elif not totals['ok'] or totals['not_found'] or totals['unsupported']:
        derived, code = 'INCOMPLETE', 3
    else:
        derived, code = 'PASS', 0
    # A conservative original failure is never upgraded; reject inconsistent failure labels.
    if doc['verdict'] != derived and not (doc['verdict'] == 'PASS' and derived == 'INCOMPLETE' and totals['unsupported']):
        raise ValueError('Original verdict inconsistent with reported counts')
    return {
        'schema': 'refcheck-skill-scope/1', 'original_verdict': doc['verdict'],
        'scoped_status': derived, 'counts': totals,
        'coverage_warning': doc['verdict'] == 'PASS' and derived != 'PASS',
        'scope': 'Only checks enumerated in this report; excluded upstream assertions and input authenticity not verified',
        'not_proved': 'This helper, report aggregation and agent behavior are outside the proved Lean comparison core',
    }, code


def no_duplicates(pairs):
    doc = {}
    for key, value in pairs:
        if key in doc:
            raise ValueError('Duplicate JSON key')
        doc[key] = value
    return doc


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('summary', type=Path)
    args = ap.parse_args()
    try:
        raw = args.summary.read_bytes()
        result, code = assess(json.loads(raw, object_pairs_hook=no_duplicates))
        result['report_sha256'] = hashlib.sha256(raw).hexdigest()
    except (OSError, ValueError, TypeError) as exc:
        print(f'Invalid report: {exc}', file=sys.stderr)
        return 2
    print(json.dumps(result, ensure_ascii=False, indent=2, sort_keys=True))
    return code


if __name__ == '__main__':
    raise SystemExit(main())
