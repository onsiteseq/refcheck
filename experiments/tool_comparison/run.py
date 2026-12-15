#!/usr/bin/env python3
"""Compare what RefCheck, bcftools, Mutalyzer and VariantValidator can examine.

The comparison is confined to one question: when a catalogue's residue numbering is
offset by one from the consumer's reference, which tools can see it? See PROTOCOL.md.

Offline by default. Network services are queried only with --online; their replies are
written into the evidence record so the comparison can be reread without requerying.
"""

import argparse
import hashlib
import json
import os
import pathlib
import re
import subprocess
import sys
import urllib.parse
import urllib.request

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent.parent
ALT = ROOT / 'examples/alternaria/fixture'
PCDS = ROOT / 'examples/partial_cds/fixture'

USER_AGENT = 'refcheck-tool-comparison/1.0'
MUTALYZER = 'https://mutalyzer.nl/api'
VARIANTVALIDATOR = 'https://rest.variantvalidator.org/VariantValidator/variantvalidator'

COMPLEMENT = str.maketrans('ACGTacgt', 'TGCAtgca')

_BASES = 'TCAG'
_AAS = ('FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTT'
        'NNKKSSRRVVVVAAAADDEEGGGG')
TABLE1 = {a + b + c: _AAS[i] for i, (a, b, c) in enumerate(
    (a, b, c) for a in _BASES for b in _BASES for c in _BASES)}
TABLE4 = dict(TABLE1, TGA='W')          # mould mitochondrial


def sha256(path):
    return hashlib.sha256(pathlib.Path(path).read_bytes()).hexdigest()


def revcomp(s):
    return s.translate(COMPLEMENT)[::-1]


def read_fasta(path):
    return ''.join(l.strip() for l in open(path) if not l.startswith('>')).upper()


def read_cds_exons(path):
    """CDS exons of the single gene in the fixture GFF, in translation order."""
    exons = []
    strand = None
    for line in open(path):
        f = line.rstrip('\n').split('\t')
        if len(f) > 7 and f[2] == 'CDS':
            exons.append((int(f[3]), int(f[4])))
            strand = f[6]
    if strand not in ('+', '-'):
        raise SystemExit(f'{path}: no stranded CDS features')
    return sorted(exons, key=lambda e: -e[0] if strand == '-' else e[0]), strand


def splice(seq, exons, strand):
    if strand == '-':
        return ''.join(revcomp(seq[s - 1:e]) for s, e in exons)
    return ''.join(seq[s - 1:e] for s, e in exons)


def cds_index_to_genomic(idx, exons, strand):
    """Genomic coordinate (1-based) of base `idx` (0-based) of the spliced CDS."""
    rem = idx
    for s, e in exons:
        length = e - s + 1
        if rem < length:
            return e - rem if strand == '-' else s + rem
        rem -= length
    raise IndexError(idx)


def run(cmd, **kw):
    return subprocess.run(cmd, text=True, capture_output=True, **kw)


def tool_version(binary, args, pattern):
    try:
        out = run([binary] + args).stdout + run([binary] + args).stderr
    except FileNotFoundError:
        return None
    m = re.search(pattern, out)
    return m.group(0) if m else out.strip().splitlines()[0] if out.strip() else None


# ---------------------------------------------------------------- measurements

def census(outdir, bcftools):
    """Exhaustive: every adjacent codon pair of the fixture gene."""
    seq = read_fasta(ALT / 'reference.fasta')
    exons, strand = read_cds_exons(ALT / 'annotation.gff')
    cds = splice(seq, exons, strand)
    n = len(cds) // 3
    codons = [cds[3 * i:3 * i + 3] for i in range(n)]
    protein = ''.join(TABLE1.get(c, 'X') for c in codons)

    contig = next(l[1:].split()[0] for l in open(ALT / 'reference.fasta') if l.startswith('>'))

    records = []
    for p in range(1, n):                      # pair (p, p+1), 1-based residues
        asserted = codons[p - 1][0]            # base the catalogue states
        actual = codons[p][0]                  # base the consumer's codon really has
        gpos = cds_index_to_genomic(3 * p, exons, strand)
        # VCF REF is always written on the plus strand
        ref = asserted.translate(COMPLEMENT) if strand == '-' else asserted
        alt = 'A' if ref != 'A' else 'C'
        records.append({
            'residue_from': p, 'residue_to': p + 1,
            'residue_asserted': protein[p - 1], 'residue_actual': protein[p],
            'codon_asserted': codons[p - 1], 'codon_actual': codons[p],
            'genomic_position': gpos, 'vcf_ref': ref, 'vcf_alt': alt,
            'base_identical': asserted == actual,
            'residue_identical': protein[p - 1] == protein[p],
        })

    vcf = outdir / 'numbering_shift.vcf'
    with open(vcf, 'w') as fh:
        fh.write('##fileformat=VCFv4.2\n')
        fh.write(f'##contig=<ID={contig},length={len(seq)}>\n')
        fh.write('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n')
        for r in sorted(records, key=lambda r: r['genomic_position']):
            name = f"shift_{r['residue_from']}_to_{r['residue_to']}"
            fh.write(f"{contig}\t{r['genomic_position']}\t{name}\t"
                     f"{r['vcf_ref']}\t{r['vcf_alt']}\t.\t.\t.\n")

    ref_fasta = outdir / 'reference.fasta'
    ref_fasta.write_bytes((ALT / 'reference.fasta').read_bytes())
    proc = run([bcftools, 'norm', '--check-ref', 'w', '-f', str(ref_fasta), str(vcf)])
    (outdir / 'bcftools_check_ref_w.stderr').write_text(proc.stderr)
    flagged = {(int(m.group(1)), m.group(2))
               for m in re.finditer(r'^REF_MISMATCH\t\S+\t(\d+)\t(\S+)', proc.stderr, re.M)}
    flagged_pos = {pos for pos, _ in flagged}
    for r in records:
        r['bcftools_flagged'] = r['genomic_position'] in flagged_pos

    unflagged = [r for r in records if not r['bcftools_flagged']]
    # protocol step 2: strict rerun of the first unflagged record in genomic order
    confirm = None
    if unflagged:
        first = min(unflagged, key=lambda r: r['genomic_position'])
        one = outdir / 'single_unflagged.vcf'
        with open(one, 'w') as fh:
            fh.write('##fileformat=VCFv4.2\n')
            fh.write(f'##contig=<ID={contig},length={len(seq)}>\n')
            fh.write('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n')
            fh.write(f"{contig}\t{first['genomic_position']}\tsingle\t"
                     f"{first['vcf_ref']}\t{first['vcf_alt']}\t.\t.\t.\n")
        strict = run([bcftools, 'norm', '--check-ref', 'e', '-f', str(ref_fasta), str(one)])
        confirm = {
            'record': first,
            'exit_code': strict.returncode,
            'stderr': strict.stderr.strip(),
        }
        (outdir / 'bcftools_check_ref_e.stderr').write_text(strict.stderr)

    return {
        'gene': 'AsSdhB',
        'contig': contig,
        'protein_length': n,
        'pairs': n - 1,
        'bcftools_unflagged': sum(1 for r in records if not r['bcftools_flagged']),
        'bcftools_flagged': sum(1 for r in records if r['bcftools_flagged']),
        'base_identical': sum(1 for r in records if r['base_identical']),
        'residue_identical': sum(1 for r in records if r['residue_identical']),
        'invisible_to_base_check_but_visible_to_residue_check':
            sum(1 for r in records if not r['bcftools_flagged']
                and not r['residue_identical']),
        'strict_confirmation': confirm,
        'records': records,
    }


def cross_gene_census():
    """Same first-base census on two independent genes, to show the proportion is
    not a property of the fixture gene. Not pooled: three genes are not a sample."""
    out = {}
    for acc in ('QB299683.1', 'KJ654046.1'):
        gb = (PCDS / f'{acc}.gb').read_text()
        m = re.search(r'/codon_start=(\d+)', gb)
        codon_start = int(m.group(1)) if m else 1
        seq = read_fasta(PCDS / f'{acc}.fasta')[codon_start - 1:]
        seq = seq[:len(seq) // 3 * 3]
        codons = [seq[3 * i:3 * i + 3] for i in range(len(seq) // 3)]
        protein = [TABLE4.get(c, 'X') for c in codons]
        pairs = len(codons) - 1
        out[acc] = {
            'codon_start': codon_start,
            'codons': len(codons),
            'pairs': pairs,
            'first_base_identical': sum(1 for i in range(pairs)
                                        if codons[i][0] == codons[i + 1][0]),
            'residue_identical': sum(1 for i in range(pairs)
                                     if protein[i] == protein[i + 1]),
        }
    return out


def partial_cds_frames():
    """Which base does each record's annotated frame start at, and what is nearby."""
    out = {}
    for acc in ('QB299683.1', 'KJ654046.1'):
        gb = (PCDS / f'{acc}.gb').read_text()
        seq = read_fasta(PCDS / f'{acc}.fasta')
        m = re.search(r'/codon_start=(\d+)', gb)
        codon_start = int(m.group(1)) if m else 1
        t = re.search(r'/translation="([^"]+)"', gb, re.S)
        declared = re.sub(r'\s+', '', t.group(1)) if t else None
        frame1 = seq[0:]
        frame_declared = seq[codon_start - 1:]
        out[acc] = {
            'codon_start': codon_start,
            'first_bases': seq[:6],
            'declared_translation_prefix': declared[:12] if declared else None,
            'first_residue_from_base1': TABLE4.get(frame1[:3]),
            'first_residue_from_codon_start': TABLE4.get(frame_declared[:3]),
            # protocol step 3: the base at c.4 under each possible origin
            'base_at_c4_if_origin_base1': seq[3],
            'base_at_c4_if_origin_codon_start': seq[codon_start - 1 + 3],
        }
    return out


# ------------------------------------------------------------------- network

def fetch(url):
    req = urllib.request.Request(url, headers={
        'User-Agent': USER_AGENT, 'Accept': 'application/json'})
    try:
        with urllib.request.urlopen(req, timeout=180) as r:
            return r.status, r.read().decode('utf-8', 'replace')
    except urllib.error.HTTPError as e:
        return e.code, e.read().decode('utf-8', 'replace')
    except Exception as e:                                  # noqa: BLE001
        return None, f'{type(e).__name__}: {e}'


def mutalyzer(description):
    quoted = urllib.parse.quote(description, safe='')
    status, body = fetch(f'{MUTALYZER}/normalize/{quoted}')
    try:
        parsed = json.loads(body)
    except ValueError:
        return {'description': description, 'status': status, 'raw': body[:2000]}
    core = parsed.get('custom', parsed)
    return {
        'description': description,
        'status': status,
        'normalized_description': core.get('normalized_description'),
        'corrected_description': core.get('corrected_description'),
        'protein_description': (core.get('protein') or {}).get('description'),
        'errors': [{'code': e.get('code'), 'details': e.get('details')}
                   for e in core.get('errors') or []],
        'infos': [{'code': i.get('code'), 'details': i.get('details')}
                  for i in core.get('infos') or []],
    }


def variantvalidator(description):
    quoted = urllib.parse.quote(description, safe='')
    status, body = fetch(f'{VARIANTVALIDATOR}/GRCh38/{quoted}/all')
    try:
        parsed = json.loads(body)
    except ValueError:
        return {'description': description, 'status': status, 'raw': body[:2000]}
    warnings = []
    for key, value in parsed.items():
        if isinstance(value, dict) and value.get('validation_warnings'):
            warnings.extend(value['validation_warnings'])
    return {'description': description, 'status': status,
            'flag': parsed.get('flag'), 'validation_warnings': warnings}


def query_services(frames):
    kj = frames['KJ654046.1']
    # exactly one of these two can be accepted; which one identifies the frame origin
    discriminating = [
        f"KJ654046.1:c.4{kj['base_at_c4_if_origin_base1']}>A",
        f"KJ654046.1:c.4{kj['base_at_c4_if_origin_codon_start']}>A",
    ]
    out = {
        'mutalyzer_version': None,
        'mutalyzer': [],
        'variantvalidator': [],
        'discriminating_descriptions': discriminating,
    }
    status, body = fetch(f'{MUTALYZER}/version')
    try:
        out['mutalyzer_version'] = json.loads(body)
    except ValueError:
        out['mutalyzer_version'] = {'status': status, 'raw': body[:200]}

    for d in discriminating + ['QB299683.1:c.1G>A', 'KJ654046.1:c.1A>C']:
        out['mutalyzer'].append(mutalyzer(d))
    for d in ['QB299683.1:c.1G>A', 'KJ654046.1:c.4C>A']:
        out['variantvalidator'].append(variantvalidator(d))
    return out


# ---------------------------------------------------------------------- main

def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--out', required=True, help='output directory; must not exist')
    ap.add_argument('--bcftools', default='bcftools', help='path to the bcftools binary')
    ap.add_argument('--online', action='store_true',
                    help='also query Mutalyzer and VariantValidator')
    args = ap.parse_args()

    outdir = pathlib.Path(args.out)
    if outdir.exists():
        raise SystemExit(f'{outdir} already exists; refusing to overwrite')
    outdir.mkdir(parents=True)

    bcftools_version = tool_version(args.bcftools, ['--version'], r'bcftools \S+')
    if bcftools_version is None:
        raise SystemExit(f'bcftools not found at {args.bcftools!r}; pass --bcftools PATH')

    evidence = {
        'protocol': 'experiments/tool_comparison/PROTOCOL.md',
        'tools': {
            'bcftools': bcftools_version,
            'refcheck': (ROOT / 'lakefile.toml').read_text().split('version = "')[1].split('"')[0],
        },
        'inputs': {
            str(p.relative_to(ROOT)): sha256(p)
            for p in sorted(list(ALT.glob('*')) + list(PCDS.glob('*.gb'))
                            + list(PCDS.glob('*.fasta')))
            if p.is_file()
        },
        'census': census(outdir, args.bcftools),
        'cross_gene_census': cross_gene_census(),
        'partial_cds_frames': partial_cds_frames(),
    }
    if args.online:
        evidence['services'] = query_services(evidence['partial_cds_frames'])

    (outdir / 'evidence.json').write_text(json.dumps(evidence, indent=2, sort_keys=True))

    c = evidence['census']
    print(f"gene {c['gene']}: {c['protein_length']} residues, {c['pairs']} adjacent pairs")
    print(f"  bcftools --check-ref flagged     : {c['bcftools_flagged']}")
    print(f"  bcftools --check-ref did not flag: {c['bcftools_unflagged']} "
          f"({100 * c['bcftools_unflagged'] / c['pairs']:.1f} %)")
    print(f"  of those, the residue does differ: "
          f"{c['invisible_to_base_check_but_visible_to_residue_check']}")
    print(f"  shifts with an identical residue : {c['residue_identical']} "
          f"({100 * c['residue_identical'] / c['pairs']:.1f} %)")
    if c['strict_confirmation']:
        s = c['strict_confirmation']
        print(f"  strict rerun of first unflagged record: exit {s['exit_code']}")
    for acc, g in evidence['cross_gene_census'].items():
        print(f"{acc}: {g['codons']} codons, first base identical "
              f"{g['first_base_identical']}/{g['pairs']} "
              f"({100 * g['first_base_identical'] / g['pairs']:.1f} %)")
    for acc, f in evidence['partial_cds_frames'].items():
        print(f"{acc}: codon_start={f['codon_start']}, "
              f"first residue from base 1 = {f['first_residue_from_base1']}, "
              f"from codon_start = {f['first_residue_from_codon_start']}")
    if args.online:
        for r in evidence['services']['mutalyzer']:
            verdict = 'accepted' if not r['errors'] else \
                      '; '.join(e['code'] for e in r['errors'])
            print(f"Mutalyzer {r['description']}: {verdict}"
                  f"{' / protein ' + r['protein_description'] if r['protein_description'] else ''}")
        for r in evidence['services']['variantvalidator']:
            print(f"VariantValidator {r['description']}: flag={r.get('flag')}")
    print(f"\nevidence: {outdir / 'evidence.json'}")


if __name__ == '__main__':
    main()
