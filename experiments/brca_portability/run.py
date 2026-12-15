#!/usr/bin/env python3
"""CAPS-134 deterministic comparison of published BRCA SNVs and ClinVar."""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path
import re
import subprocess
import xml.etree.ElementTree as ET
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
GENES = {'BRCA1': ('17', 'NC_000017.10', 'NP_009225.1'),
         'BRCA2': ('13', 'NC_000013.10', 'NP_000050.3')}
TRANSCRIPTS = {'NM_007294.3': 'NP_009225.1', 'NM_007294.4': 'NP_009225.1',
               'NM_000059.4': 'NP_000050.3'}
AA = dict(zip('Ala Cys Asp Glu Phe Gly His Ile Lys Leu Met Asn Pro Gln Arg Ser Thr Val Trp Tyr'.split(),
              'ACDEFGHIKLMNPQRSTVWY', strict=True))
AA.update({c: c for c in tuple(AA.values())})
P = re.compile(r'(?:p\.)?([A-Z][a-z]{2}|[A-Z])([1-9][0-9]*)([A-Z][a-z]{2}|[A-Z])')
CV_P = re.compile(r'\(p\.([^()]+)\)$')
CV_NM = re.compile(r'^(NM_[0-9]+\.[0-9]+)\(')
DNA = frozenset('ACGT')


def require(condition, message):
    if not condition:
        raise ValueError(message)


def hashfile(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def protein(tag):
    m = P.fullmatch(tag)
    if m and m[1] in AA and m[3] in AA and AA[m[1]] != AA[m[3]]:
        return f'{AA[m[1]]}{m[2]}{AA[m[3]]}'
    return ''


def valid_snv(pos, ref, alt):
    return re.fullmatch(r'[1-9][0-9]*', pos) and ref in DNA and alt in DNA and ref != alt


def sheet(path, index):
    with ZipFile(path) as z:
        strings = [''.join(t.text or '' for t in e.findall('.//{*}t'))
                   for e in ET.fromstring(z.read('xl/sharedStrings.xml'))]
        with z.open(f'xl/worksheets/sheet{index}.xml') as f:
            for _, row in ET.iterparse(f, events=('end',)):
                if row.tag.endswith('}row'):
                    values = {}
                    for c in row:
                        address = c.get('r').rstrip('0123456789')
                        value = c.findtext('{*}v', '')
                        values[address] = strings[int(value)] if c.get('t') == 's' else value
                    yield int(row.get('r')), values
                    row.clear()


def published(path, gene):
    is1 = gene == 'BRCA1'
    chrom = GENES[gene][0]
    header_at, cols = (3, 'BCDEFNO') if is1 else (2, 'BCHIKG')
    expected = (['chromosome', 'position (hg19)', 'reference', 'alt', 'transcript_ID', 'protein_variant', 'consequence']
                if is1 else ['Chrom', 'GRCh37Location', 'REF', 'ALT', 'Amino acid change (p.)', 'EventType'])
    by_allele, stats = defaultdict(list), Counter()
    for n, r in sheet(path, 1 if is1 else 3):
        cells = [r.get(c, '').strip() for c in cols]
        if n == header_at:
            require(cells == expected, f'{path}: unexpected headers {cells}')
        if n <= header_at:
            continue
        if is1:
            c, pos, ref, alt, nm, raw, effect = cells
        else:
            c, pos, ref, alt, raw, effect = cells
            nm = ''
        if effect != 'Missense':
            continue
        stats['missense_rows'] += 1
        p = protein(raw)
        if c != chrom or not valid_snv(pos, ref, alt) or not p:
            stats['invalid_or_unsupported_rows'] += 1
            continue
        allele = (int(pos), ref, alt)
        if is1:
            require(p == ''.join(r.get(c, '') for c in 'LKM'), f'{gene} row {n}: p. and AA columns disagree')
        else:
            require(r.get('D') == '_'.join((chrom, pos, ref, alt)), f'{gene} row {n}: GRCh37 fields disagree')
        by_allele[allele].append((n, raw, p, nm))
    clean = {}
    for allele, rows in by_allele.items():
        if len({(p, nm) for _, _, p, nm in rows}) != 1:
            stats['contradictory_alleles'] += 1
        else:
            clean[allele] = rows[0]
            stats['exact_duplicate_rows'] += len(rows) - 1
    stats['eligible_alleles'] = len(clean)
    return clean, dict(stats)


def cv_rows(path):
    with gzip.open(path, 'rt', encoding='utf-8', newline='') as source:
        for r in csv.DictReader(source, delimiter='\t', quoting=csv.QUOTE_NONE):
            gene = r.get('GeneSymbol')
            if gene not in GENES or r['Assembly'] != 'GRCh37' or r['Type'] != 'single nucleotide variant':
                continue
            chrom, acc, _ = GENES[gene]
            if r['Chromosome'] != chrom or r['ChromosomeAccession'] != acc:
                continue
            pos, ref, alt = (r[k] for k in ('PositionVCF', 'ReferenceAlleleVCF', 'AlternateAlleleVCF'))
            if not valid_snv(pos, ref, alt):
                continue
            yield gene, int(pos), ref, alt, r['VariationID'], r['Name']


def load_proteins(src):
    for nm, np in TRANSCRIPTS.items():
        t = (src / f'{nm}.gb').read_text()
        require(re.findall(r'^VERSION\s+(\S+)', t, re.M) == [nm], f'wrong transcript: {nm}')
        require(re.findall(r'/protein_id="([^"]+)"', t) == [np], f'wrong translation link: {nm}')
    seqs = {}
    for _, _, np in GENES.values():
        first, *lines = (src / f'{np}.faa').read_text().splitlines()
        require(first.split()[0] == '>' + np, f'wrong RefSeq version: {np}')
        seqs[np] = ''.join(lines)
    return seqs


def verify_claims(work, seqs, binary):
    grouped = defaultdict(list)
    for row in work:
        if row['np']:
            grouped[row['np']].append(row)
        else:
            row.update(lean='UNRESOLVED', python='UNRESOLVED', observed='')
    def payload(row):
        p = row['p']
        return [int(p[1:-1]), p[0]]
    req = [{'sequence': seqs[np], 'claims': [payload(r) for r in rows]} for np, rows in grouped.items()]
    result = subprocess.run([str(binary.resolve())], input=json.dumps(req) + '\n', check=True,
                            text=True, capture_output=True, timeout=60)
    for (np, rows), answers in zip(grouped.items(), json.loads(result.stdout), strict=True):
        sequence = seqs[np]
        for r, answer in zip(rows, answers, strict=True):
            k, w = payload(r)
            observed = sequence[k-1:k]
            independent = ('UNRESOLVED' if not observed or observed == 'X'
                           else 'MATCH' if observed == w else 'MISMATCH')
            require(answer == independent, f'Lean / Python discrepancy: {r}')
            r.update(lean=answer, python=independent, observed=observed)


def table(path, header, rows):
    with path.open('w', encoding='utf-8', newline='') as f:
        w = csv.writer(f, delimiter='\t', lineterminator='\n')
        w.writerow(header)
        w.writerows(rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--inputs', type=Path, required=True)
    ap.add_argument('--out', type=Path, required=True)
    ap.add_argument('--lean', type=Path, required=True)
    ap.add_argument('--cv-subset', type=Path,
                    help='replay using the pinned reduced snapshot in results/brca_portability')
    a = ap.parse_args()
    with (HERE / 'inputs.tsv').open() as f:
        for r in csv.DictReader(f, delimiter='\t'):
            if a.cv_subset and r['file'] == 'variant_summary.txt.gz':
                continue
            require(hashfile(a.inputs / r['file']) == r['sha256'], f'wrong input: {r["file"]}')
    cv_header = ('gene', 'pos', 'ref', 'alt', 'variation_id', 'name')
    if a.cv_subset:
        with (HERE.parents[1] / 'results/brca_portability/clinvar_subset.sha256').open() as f:
            require(hashfile(a.cv_subset) == f.read().split()[0], 'wrong reduced ClinVar snapshot')
        with gzip.open(a.cv_subset, 'rt', newline='') as f:
            raw_cv = sorted((r['gene'], int(r['pos']), r['ref'], r['alt'], r['variation_id'], r['name'])
                            for r in csv.DictReader(f, delimiter='\t'))
    else:
        raw_cv = sorted(cv_rows(a.inputs / 'variant_summary.txt.gz'))
    a.out.mkdir(parents=True, exist_ok=True)
    subset_file = a.out / 'clinvar_subset.tsv.gz'
    with subset_file.open('wb') as raw, gzip.GzipFile(filename='', fileobj=raw, mode='wb', mtime=0) as zipped:
        with io.TextIOWrapper(zipped, encoding='utf-8', newline='') as f:
            w = csv.writer(f, delimiter='\t', lineterminator='\n')
            w.writerow(cv_header)
            w.writerows(raw_cv)
    (a.out / 'clinvar_subset.sha256').write_text(f'{hashfile(subset_file)}  {subset_file.name}\n')
    cvs, by_p = defaultdict(set), defaultdict(set)
    for gene, pos, ref, alt, vid, name in raw_cv:
        k = (pos, ref, alt)
        h = CV_P.search(name)
        p = protein(h[1]) if h else ''
        nm = CV_NM.match(name)
        cvs[gene, k].add((vid, p, nm[1] if nm else '', name))
        if p:
            by_p[gene, p].add(k)
    data, checks, stats = [], [], {}
    for gene, (chrom, accession, modern) in GENES.items():
        paper, stats[gene] = published(a.inputs / (gene.lower() + '.xlsx'), gene)
        key = lambda k: hashlib.sha256('|'.join(map(str, ('CAPS-134-v1', gene, chrom, *k))).encode('ascii')).hexdigest()
        for rank, k in enumerate(sorted(paper, key=key), start=1):
            n, raw_p, p, nm = paper[k]
            vidp = sorted(cvs.get((gene, k), ()))
            hits = by_p.get((gene, p), set())
            wrong = sorted(hits - {k})
            def fmt(x):
                return f'{accession}:{x[0]}:{x[1]}>{x[2]}'
            rid = fmt(k)
            author = dict(gene=gene, allele=rid, mode='paper_explicit', p=p, nm=nm, np=TRANSCRIPTS.get(nm, ''))
            control = dict(author, mode='paper_modern_control', np=modern)
            checks.extend((author, control))
            for vid, cp, cnm, _ in vidp:
                if cp:
                    checks.append(dict(gene=gene, allele=rid, mode='clinvar_explicit', p=cp, nm=cnm,
                                       np=TRANSCRIPTS.get(cnm, ''), variation_id=vid))
            data.append(dict(gene=gene, rank=rank, pilot=rank <= 40, paper_row=n, allele=rid, p=p, raw_p=raw_p,
                             cv_exact=bool(vidp), cv_p=any(cp for _, cp, _, _ in vidp),
                             true_hit=k in hits, wrong_n=len(wrong),
                             wrong_alleles=';'.join(fmt(x) for x in wrong),
                             wrong_cv_ids=';'.join(','.join(sorted({v for v, cp, _, _ in cvs[gene, x] if cp == p}))
                                                   for x in wrong),
                             exact_cv_ids=','.join(sorted({v for v, _, _, _ in vidp})),
                             exact_cv_p=','.join(sorted({cp for _, cp, _, _ in vidp if cp})),
                             exact_cv_names=';'.join(sorted({name for _, _, _, name in vidp})),
                             author=author, control=control))
    require(all(s['eligible_alleles'] >= 40 for s in stats.values()), 'not enough eligible rows')
    verify_claims(checks, load_proteins(a.inputs), a.lean)
    bh = ('gene', 'rank', 'pilot', 'paper_row', 'allele', 'p', 'raw_p', 'cv_exact', 'cv_p', 'true_hit', 'wrong_n',
          'wrong_alleles', 'wrong_cv_ids', 'exact_cv_ids', 'exact_cv_p', 'exact_cv_names')
    table(a.out / 'alleles.tsv', (*bh, 'paper_explicit', 'paper_modern_control'),
          ((*[r[k] for k in bh], r['author']['lean'], r['control']['lean']) for r in data))
    ch = ('gene', 'allele', 'mode', 'p', 'nm', 'np', 'variation_id', 'lean', 'python', 'observed')
    table(a.out / 'residues.tsv', ch, ((r.get(k, '') for k in ch) for r in checks))
    def summarize(rows):
        n = lambda pred: sum(pred(r) for r in rows)
        exact_p = lambda r: r['cv_exact'] and r['cv_p']
        return dict(total=len(rows), cv_exact=n(lambda r: r['cv_exact']), cv_exact_with_p=n(exact_p),
                    true_hits=n(lambda r: r['true_hit']), wrong_rows=n(lambda r: r['wrong_n'] > 0),
                    wrong_pairs=sum(r['wrong_n'] for r in rows),
                    wrong_with_true_hit=n(lambda r: r['wrong_n'] > 0 and r['true_hit']),
                    wrong_with_no_exact=n(lambda r: r['wrong_n'] > 0 and not r['cv_exact']),
                    false_split_available_p=n(lambda r: exact_p(r) and not r['true_hit']),
                    exact_without_p=n(lambda r: r['cv_exact'] and not r['cv_p']),
                    explicit=dict(Counter(r['author']['lean'] for r in rows)),
                    modern_control=dict(Counter(r['control']['lean'] for r in rows)),
                    wrong_rows_matching_modern=n(lambda r: r['wrong_n'] > 0 and r['control']['lean'] == 'MATCH'))
    summary = {'assembly': 'GRCh37', 'paper_inclusion': stats, 'clinvar_snapshot_rows': len(raw_cv),
               'paper_pilot': {g: summarize([r for r in data if r['pilot'] and (r['gene'] == g or g == 'all')])
                               for g in (*GENES, 'all')},
               'paper_full': {g: summarize([r for r in data if r['gene'] == g or g == 'all']) for g in (*GENES, 'all')},
               'residue_verdicts_by_mode': {mode: dict(Counter(r['lean'] for r in checks if r['mode'] == mode))
                                            for mode in ('paper_explicit', 'paper_modern_control', 'clinvar_explicit')},
               'lean_checks_agreeing_with_independent_python': sum(bool(r['np']) for r in checks)}
    (a.out / 'summary.json').write_text(json.dumps(summary, indent=2, sort_keys=True) + '\n')


if __name__ == '__main__':
    main()
