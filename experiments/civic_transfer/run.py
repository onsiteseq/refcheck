#!/usr/bin/env python3
"""Apply the locked CIViC→ClinVar protocol (standard library, offline)."""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
import json
from pathlib import Path
import re
import subprocess

CV_SHA = '1d910abfb5b576d92abcf042e118dd7ae1c6cf9e91382931093ae5555816206a'
CIVIC_SHA = '13dc4ececa68dbee6e74a7e49e4684ffaf57d324bddda18fe577ba9cc00f2528'
MAP_SHA = '0097e6b24cc9ae5cb4fb5c075dffbae36b4ec0c90a61d428f039eb82e64e4a17'
NAME = re.compile(r'(?:p\.)?([A-Z][a-z]{2}|[A-Z])([1-9][0-9]*)([A-Z][a-z]{2}|[A-Z])')
CV_P = re.compile(r'\(p\.([^()]+)\)$')
AA = dict(zip('Ala Cys Asp Glu Phe Gly His Ile Lys Leu Met Asn Pro Gln Arg Ser Thr Val Trp Tyr'.split(),
              'ACDEFGHIKLMNPQRSTVWY', strict=True))
AA.update({c: c for c in tuple(AA.values())})
FIELDS = ('gene', 'accession', 'position', 'ref', 'alt', 'protein', 'id')
MODES = ('protein_singleton', 'genomic_exact', 'guard_protein_pool', 'guard_union_pool')


def require(ok, text):
    if not ok:
        raise ValueError(text)


def sha(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def protein(s):
    m = NAME.fullmatch(s)
    return (f'{AA[m[1]]}{m[2]}{AA[m[3]]}' if m and m[1] in AA and m[3] in AA and AA[m[1]] != AA[m[3]] else '')


def snv(p, r, a):
    return bool(re.fullmatch('[1-9][0-9]*', p)) and r in ('A', 'C', 'G', 'T') and a in ('A', 'C', 'G', 'T') and r != a


def raw_civic(path, accessions):
    groups, excluded = defaultdict(list), Counter()
    with path.open() as h:
        for r in csv.DictReader(h, delimiter='\t'):
            gene, chrom, p, stop, ref, alt = (r[k] for k in ('gene', 'chromosome', 'start', 'stop', 'reference_bases', 'variant_bases'))
            tag = protein(r['variant'])
            if not gene or gene in {'BRCA1', 'BRCA2'} or r['is_flagged'] != 'false' or r['reference_build'] != 'GRCh37':
                excluded['gene_build_or_flag'] += 1
                continue
            if not tag or not snv(p, ref, alt) or p != stop or chrom not in accessions:
                excluded['not_simple_missense_snv'] += 1
                continue
            acc = accessions[chrom]
            if f'{acc}:g.{p}{ref}>{alt}' not in {s.strip() for s in r['hgvs_descriptions'].split(',')}:
                excluded['no_matching_genomic_hgvs'] += 1
                continue
            groups[(gene, acc, p, ref, alt)].append((tag, r['variant_id']))
    rows = []
    for k, values in groups.items():
        if len({p for p, _ in values}) != 1:
            excluded['conflicting_labels_rows'] += len(values)
            continue
        tag, vid = min(values, key=lambda p: int(p[1]))
        rows.append((*k, tag, vid))
        excluded['duplicate_rows'] += len(values) - 1
    return sorted(rows, key=lambda row: int(row[-1])), dict(excluded)


def raw_clinvar(path, accessions, genes):
    gene_bytes = {g.encode() for g in genes}
    found = set()
    with gzip.open(path, 'rb') as h:
        ix = {name: i for i, name in enumerate(h.readline().decode().rstrip('\r\n').split('\t'))}
        for line in h:
            if b'\tGRCh37\t' not in line:
                continue
            head = line.split(b'\t', 5)
            if head[4] not in gene_bytes or head[1] != b'single nucleotide variant':
                continue
            r = line.decode().rstrip('\r\n').split('\t')
            get = lambda key: r[ix[key]]
            gene, acc, chrom, p, ref, alt, vid, name = (get(k) for k in ('GeneSymbol','ChromosomeAccession', 'Chromosome',
                'PositionVCF', 'ReferenceAlleleVCF', 'AlternateAlleleVCF', 'VariationID', 'Name'))
            if get('Assembly') == 'GRCh37' and accessions.get(chrom) == acc and snv(p, ref, alt):
                match = CV_P.search(name)
                found.add((gene, acc, p, ref, alt, protein(match[1]) if match else '', vid))
    return sorted(found)


def put_rows(path, fields, rows):
    text = '\t'.join(fields) + '\n' + ''.join('\t'.join(map(str, r)) + '\n' for r in rows)
    if path.suffix == '.gz':
        with path.open('wb') as raw, gzip.GzipFile(filename='', fileobj=raw, mode='wb', mtime=0) as h:
            h.write(text.encode())
    else:
        path.write_text(text, encoding='utf-8')


def get_rows(path):
    opener = gzip.open if path.suffix == '.gz' else Path.open
    with opener(path, 'rt') as f:
        reader = csv.reader(f, delimiter='\t')
        require(tuple(next(reader)) == FIELDS, f'wrong subset columns: {path}')
        return list(map(tuple, reader))


def lean_key(k, assembly='GRCh37'):
    acc, pos, ref, alt = k
    return dict(assembly=assembly, accession=acc, position=int(pos), ref=ref, alt=alt)


def eval_all(queries, targets, executable):
    by_p, by_k = defaultdict(set), defaultdict(set)
    for gene, *k, p, vid in targets:
        key = tuple(k)
        by_k[gene, key].add(vid)
        if p:
            by_p[gene, p].add(key)
    pairs = {}
    for gene, *k, p, _ in queries:
        key = tuple(k)
        pool = by_p[gene, p] | ({key} if (gene, key) in by_k else set())
        for c in sorted(pool):
            pairs[key, c] = None
    a = ('NC_000001.10', '12', 'A', 'T')
    a_key = lean_key(a)
    cases = [(a_key, a_key, 'SAME'), (a_key, {**a_key, 'alt':'G'}, 'DIFFERENT'),
             (a_key, {**a_key, 'position':13}, 'DIFFERENT'), (a_key, {**a_key, 'accession':'NC_000002.11'}, 'DIFFERENT'),
             (a_key, None, 'UNRESOLVED'), (a_key, {**a_key, 'assembly':'GRCh38'}, 'UNRESOLVED'),
             (a_key, {**a_key, 'position':0}, 'UNRESOLVED'), (a_key, {**a_key, 'ref':'N'}, 'UNRESOLVED')]
    request = [[lean_key(q), lean_key(c)] for q, c in pairs] + [[q,c] for q,c,_ in cases]
    proc = subprocess.run([str(executable.resolve())], input=json.dumps(request)+'\n', text=True,
                          capture_output=True, check=True, timeout=60)
    labels = json.loads(proc.stdout)
    expected = ['SAME' if q == c else 'DIFFERENT' for q,c in pairs] + [v for _,_,v in cases]
    require(labels == expected, 'Lean disagrees with Python key equality or a control')
    judged = dict(zip(pairs, labels[:len(pairs)], strict=True))
    observed, paired = [], []
    for gene, *k, p, vid in queries:
        key = tuple(k)
        candidates = by_p[gene, p]
        exact = (gene, key) in by_k
        def decide(pool, available):
            chosen = next(iter(pool)) if len(pool) == 1 else None
            singleton = 'abstain' if chosen is None else 'correct' if chosen == key else 'wrong'
            verified = [c for c in pool if judged[key,c] == 'SAME']
            union = pool | ({key} if available else set())
            verified_union = [c for c in union if judged[key,c] == 'SAME']
            return (singleton, 'correct' if available else 'abstain',
                    'correct' if verified else 'abstain', 'correct' if verified_union else 'abstain')
        outcome = decide(candidates, exact)
        other = next(iter(candidates)) if outcome[0] == 'wrong' else None
        observed.append((vid, gene, *key, p, int(exact), len(candidates), *outcome,
                         ','.join(sorted(by_k.get((gene, key), ()))) or '-',
                         ':'.join(other) if other else '-',
                         ','.join(sorted(by_k[gene, other])) if other else '-'))
        if exact:
            paired.append((vid, gene, *outcome, *decide(candidates-{key}, False)))
    summary = {'lean_python_agreement': len(pairs), 'lean_controls': len(cases), 'query_count': len(queries),
               'gene_count': len({q[0] for q in queries}), 'target_rows': len(targets),
               'candidate_counts': dict(Counter(str(r[8]) for r in observed)),
               'observed': {m: dict(Counter(r[9+i] for r in observed)) for i,m in enumerate(MODES)},
               'observed_singleton_by_exact_availability': {str(p):dict(Counter(r[9] for r in observed if r[7] == p))
                                                           for p in (0,1)},
               'observed_singleton_by_gene': {g:dict(Counter(r[9] for r in observed if r[1] == g))
                                              for g in sorted({r[1] for r in observed})},
               'depletion': {'query_count': len(paired), 'before': {m:dict(Counter(r[2+i] for r in paired)) for i,m in enumerate(MODES)},
                             'after': {m:dict(Counter(r[6+i] for r in paired)) for i,m in enumerate(MODES)},
                             'singleton_transitions': dict(Counter(f'{r[2]}_to_{r[6]}' for r in paired))}}
    return summary, observed, paired


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--out', type=Path, required=True)
    ap.add_argument('--lean', type=Path, required=True)
    ap.add_argument('--raw', type=Path, help='directory with civic.tsv, assembly.txt, variant_summary.txt.gz')
    ap.add_argument('--replay', type=Path, help='directory with checked-in reduced inputs')
    args = ap.parse_args()
    require(bool(args.raw) != bool(args.replay), 'choose either --raw or --replay')
    args.out.mkdir(parents=True, exist_ok=True)
    if args.raw:
        for name, want in [('civic.tsv', CIVIC_SHA), ('assembly.txt', MAP_SHA), ('variant_summary.txt.gz', CV_SHA)]:
            require(sha(args.raw / name) == want, f'wrong snapshot: {name}')
        accessions = {}
        with (args.raw/'assembly.txt').open() as f:
            for line in f:
                if not line.startswith('#'):
                    c=line.rstrip().split('\t')
                    if c[1] == 'assembled-molecule' and c[3] == 'Chromosome':
                        accessions[c[0]]=c[6]
        require(len(accessions) == 24, 'unexpected primary chromosome map')
        queries, excluded = raw_civic(args.raw/'civic.tsv', accessions)
        targets = raw_clinvar(args.raw/'variant_summary.txt.gz', accessions, {r[0] for r in queries})
    else:
        names = ('civic_subset.tsv', 'clinvar_subset.tsv.gz', 'cohort.json')
        manifest = dict(line.split()[::-1] for line in (args.replay/'subsets.sha256').read_text().splitlines())
        for name in names:
            require(sha(args.replay/name) == manifest[name], f'wrong reduced snapshot: {name}')
        queries, targets = (get_rows(args.replay/n) for n in names[:2])
        excluded = json.loads((args.replay/'cohort.json').read_text())
    put_rows(args.out/'civic_subset.tsv', FIELDS, queries)
    put_rows(args.out/'clinvar_subset.tsv.gz', FIELDS, targets)
    (args.out/'cohort.json').write_text(json.dumps(excluded, indent=2, sort_keys=True)+'\n')
    (args.out/'subsets.sha256').write_text(''.join(f'{sha(args.out/n)}  {n}\n' for n in ('civic_subset.tsv','clinvar_subset.tsv.gz','cohort.json')))
    summary, rows, paired = eval_all(queries, targets, args.lean)
    put_rows(args.out/'observed.tsv', ('civic_id',*FIELDS[:-1], 'exact_present', 'protein_candidates', *MODES,
                                      'exact_cv_ids', 'single_wrong_allele', 'single_wrong_cv_ids'), rows)
    put_rows(args.out/'depletion.tsv', ('civic_id','gene',*(f'before_{m}' for m in MODES),*(f'after_{m}' for m in MODES)), paired)
    (args.out/'summary.json').write_text(json.dumps(summary, indent=2, sort_keys=True)+'\n')


if __name__ == '__main__':
    main()
