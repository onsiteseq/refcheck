#!/usr/bin/env python3
"""Reproduce SdhB numbering evidence; outside the Lean-proved comparison core."""
import argparse
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
AA = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
CODONS = dict(zip((a + b + c for a in 'TCAG' for b in 'TCAG' for c in 'TCAG'), AA))


def fasta(path):
    records = {}
    key = None
    for line in path.read_text().splitlines():
        if line.startswith('>'):
            key = line[1:].split()[0]
            if key in records:
                raise ValueError('Duplicate accession')
            records[key] = ''
        elif line.strip():
            if key is None:
                raise ValueError('Missing FASTA header')
            records[key] += line.strip().upper()
    return records


def fixture_protein():
    records = fasta(HERE / 'fixture/reference.fasta')
    exons = []
    for line in (HERE / 'fixture/annotation.gff').read_text().splitlines():
        if not line or line.startswith('#'):
            continue
        row = line.split('\t')
        if row[2] == 'CDS':
            if row[6] != '-':
                raise ValueError('Expected this fixture to be minus strand')
            exons.append((int(row[3]), int(row[4]), row[0]))
    if len(exons) != 4 or len({e[2] for e in exons}) != 1:
        raise ValueError('Expected four exons on one contig')
    joined = ''.join(records[seqid][start - 1:end] for start, end, seqid in sorted(exons))
    cds = joined.translate(str.maketrans('ACGT', 'TGCA'))[::-1]
    if len(cds) % 3:
        raise ValueError('Incomplete codon')
    protein = ''.join(CODONS[cds[i:i + 3]] for i in range(0, len(cds), 3))
    if not protein.endswith('*') or '*' in protein[:-1]:
        raise ValueError('Expected one terminal stop')
    return protein[:-1]


def align(a, b):
    """Needleman-Wunsch: match +2, mismatch -1, linear gap -2; diagonal-first ties."""
    n, m = len(a), len(b)
    scores = [[0] * (m + 1) for _ in range(n + 1)]
    for i in range(1, n + 1):
        scores[i][0] = -2 * i
    for j in range(1, m + 1):
        scores[0][j] = -2 * j
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            scores[i][j] = max(scores[i - 1][j - 1] + (2 if a[i - 1] == b[j - 1] else -1),
                               scores[i - 1][j] - 2, scores[i][j - 1] - 2)
    x, y = [], []
    i, j = n, m
    while i or j:
        if i and j and scores[i][j] == scores[i - 1][j - 1] + (2 if a[i - 1] == b[j - 1] else -1):
            x.append(a[i - 1]); y.append(b[j - 1]); i -= 1; j -= 1
        elif i and scores[i][j] == scores[i - 1][j] - 2:
            x.append(a[i - 1]); y.append('-'); i -= 1
        else:
            x.append('-'); y.append(b[j - 1]); j -= 1
    return ''.join(reversed(x)), ''.join(reversed(y)), scores[n][m]


def evidence():
    refs = fasta(HERE / 'numbering/reference-proteins.faa')
    protein = fixture_protein()
    a, b, score = align(refs['AGS56259.1'], protein)
    pa = pb = 0
    site = None
    for column, (ca, cb) in enumerate(zip(a, b), 1):
        pa += ca != '-'
        pb += cb != '-'
        if pa == 278 and ca != '-':
            site = {'column_1based': column, 'literature_position': pa, 'literature_residue': ca,
                    'fixture_position': pb, 'fixture_residue': cb}
    if site != {'column_1based': 278, 'literature_position': 278, 'literature_residue': 'H',
                'fixture_position': 277, 'fixture_residue': 'H'}:
        raise ValueError('Numbering correspondence did not reproduce')
    files = ['fixture/reference.fasta', 'fixture/annotation.gff',
             'numbering/reference-proteins.faa', 'numbering_evidence.py']
    return {'schema': 'refcheck-numbering-evidence/1',
            'method': 'Global Needleman-Wunsch; match +2, mismatch -1, linear gap -2; ties diagonal, deletion, insertion',
            'translation': 'Four fixture CDS exons, minus-strand reverse complement, NCBI table 1; terminal stop omitted',
            'scope': 'Inspectable sequence correspondence, not a Lean proof, homology discovery or phenotype validation',
            'sha256': {name: hashlib.sha256((HERE / name).read_bytes()).hexdigest() for name in files},
            'literature_accession': 'AGS56259.1', 'literature_length': len(refs['AGS56259.1']),
            'fixture_length': len(protein), 'fixture_protein': protein,
            'alignment_target_accession': 'XP_018386725.1',
            'alignment_target_species': 'Alternaria alternata (not the NL03003 assembly protein)',
            'alignment_score': score, 'aligned_literature': a, 'aligned_fixture': b, 'site': site}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--out', type=Path, required=True)
    args = ap.parse_args()
    data = evidence()
    args.out.mkdir(parents=True, exist_ok=False)
    (args.out / 'evidence.json').write_text(json.dumps(data, indent=2, sort_keys=True) + '\n')
    lines = ['AGS56259.1 / translated NL03003 fixture; global alignment, outside Lean core.']
    a, b = data['aligned_literature'], data['aligned_fixture']
    for start in range(0, len(a), 60):
        lines += [a[start:start + 60], ''.join(':' if x == y else ' ' for x, y in zip(a[start:start + 60], b[start:start + 60])), b[start:start + 60], '']
    lines += ['H278 (AGS56259.1) aligns to H277 (translated fixture).']
    (args.out / 'alignment.txt').write_text('\n'.join(lines) + '\n')
    print('Numbering evidence: H278 / H277 reproduced')


if __name__ == '__main__':
    main()
