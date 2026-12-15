#!/usr/bin/env python3
"""Replay the public MAVISp TP53 table join without executing upstream code."""
import argparse
import csv
import hashlib
import json
from pathlib import Path

PIN = {
    'metatable_pancancer_TP53.csv': 'c9f4538928be6ff311dbdb5ad3960da74f45453fcc8f2be31c89346d3ccd801d',
    'TP53-simple_mode.csv': '700f6c056eced259c644795d4e7cbd83ad903792a5dc04922e9a44a7be698b30',
}
CASES = {'C124S': 'p.Cys124Ser', 'Q192H': 'p.Gln192His'}


def require(ok, why):
    if not ok:
        raise ValueError(why)


def rows(path, delimiter=','):
    with path.open(encoding='utf-8', newline='') as f:
        reader = csv.DictReader(f, delimiter=delimiter)
        return [(reader.line_num, row) for row in reader]


def parts(value):
    return [s.strip() for s in value.split(',') if s.strip()]


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--mavisp', required=True, type=Path)
    ap.add_argument('--clinvar-extract', required=True, type=Path)
    args = ap.parse_args()
    for name, expected in PIN.items():
        with (args.mavisp / name).open('rb') as f:
            require(hashlib.file_digest(f, 'sha256').hexdigest() == expected, f'unexpected revision: {name}')
    inp = rows(args.mavisp / 'metatable_pancancer_TP53.csv')
    out = rows(args.mavisp / 'TP53-simple_mode.csv')
    cv = {r['VariationID']: r for _, r in rows(args.clinvar_extract, '\t') if r['Assembly'] == 'GRCh37'}
    multi = [r for _, r in out if len(set(parts(r['ClinVar Variation ID']))) > 1]
    categories = [r for r in multi if len(set(parts(r['ClinVar Germline Interpretation'])) - {'nan'}) > 1]
    result = {'output_rows': len(out), 'multi_id_rows': len(multi),
              'multi_id_rows_with_distinct_germline_label_strings': len(categories), 'traces': []}
    for m, protein in CASES.items():
        [(i, source)] = [(n, r) for n, r in inp if r['ref_aa'] + r['aa_position'] + r['alt_aa'] == m]
        [(o, target)] = [(n, r) for n, r in out if r['Mutation'] == m]
        require(target['HGVSp'].endswith(':' + protein), 'unexpected protein annotation')
        require(source['genomic_mutation'] == target['HGVSg'], 'genomic strings differ across stages')
        ids = parts(source['clinvar_variant_id'])
        labels = parts(source['clinvar_germline_classification'])
        require(ids == parts(target['ClinVar Variation ID']), 'ID changes during join')
        require(labels == parts(target['ClinVar Germline Interpretation']), 'label changes during join')
        require(len(ids) == 2 and len(set(labels)) == 2, 'expected two different source IDs and labels')
        alleles = []
        for vid, label in zip(ids, labels, strict=True):
            r = cv[vid]
            require(r['GeneSymbol'] == 'TP53' and r['Name'].endswith(f'({protein})'), 'wrong ClinVar provenance')
            require(r['ClinicalSignificance'] == label, 'classification changed between snapshots')
            pos, ref, alt = (r[k] for k in ('PositionVCF', 'ReferenceAlleleVCF', 'AlternateAlleleVCF'))
            require(f'hg19,17:g.{pos}{ref}>{alt}' in target['HGVSg'], 'not found in MAVISp output HGVSg')
            alleles.append({'id': vid, 'g': f"{r['ChromosomeAccession']}:g.{pos}{ref}>{alt}", 'label': label})
        require(alleles[0]['g'] != alleles[1]['g'], 'genomic alleles are identical')
        result['traces'].append({'protein': protein, 'mutation_key': m, 'input_line': i,
                                 'output_line': o, 'alleles': alleles})
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == '__main__':
    main()
