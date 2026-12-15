# Partial CDS: a limit this checker found in itself

Two short public NCBI records, four single-position assertions, no network after the build.

```bash
cd refcheck
lake build
python3 -I examples/partial_cds/run.py --out out/partial-cds-demo
```

| Case | Record | Assertion | Observed outcome |
|---|---|---|---|
| Supported residue | QB299683.1, `codon_start=1` | base G1 and first residue Gly1 | PASS, 2 checks |
| Base only | KJ654046.1, `codon_start=2` | base A1 only | PASS, 1 check |
| Protein diagnostic | KJ654046.1, `codon_start=2` | first residue Asn1, from the annotated translation | MISMATCH, exit 1: expected `Asn1`, observed `Lys1` |
| Negative control | QB299683.1 | expected base changed G→A | MISMATCH, exit 1 on `genome_base` |

## What the third case means

`KJ654046.1` is a partial `cox1` CDS annotated `<1..>660` with `codon_start=2`: its first complete
codon is AAT at bases 2–4, so the annotated translation (`AIL86827.1`) begins with Asn. This
`genome` path does not apply that offset, so it compares bases 1–3, AAA, and reports Lys.

**This is a limitation of the checking path, not an error in the NCBI record.** The first annotated residue agrees with the offset
specified by the record; the checker simply cannot express the shifted frame here.

The defensible handling — the one used in the downstream packages where this surfaced — is to keep
the base assertion and **exclude** the residue assertion for such records, rather than restate the
expected residue to match what the tool computes. Excluding an unsupported assertion narrows what a
PASS promises; it does not widen it.

## Where it came from

The limitation appeared while preparing two separate downy-mildew knowledge packages
(*Plasmopara halstedii* on sunflower, *Peronospora destructor* on onion). Each package checked a
shared panel of 36 versioned records: 36 base assertions and 15 first-residue assertions agreed,
with no mismatches or missing results, and a deliberately altered expected base was rejected with
exit 1. Nine of the shared records carry `codon_start=2/3`, and their residue assertions are
excluded for the reason above. Those packages are not redistributed here; the technical note is
[`docs/field-notes/caps-150-2026-12-05.md`](../../docs/field-notes/caps-150-2026-12-05.md).

## Scope

Four assertions in two records. This example reproduces the limitation and the controls. It does
**not** establish annotation correctness, complete translations, species identity of any real
sample, mapping specificity, cross-mapping between related oomycetes, race, fungicide response or
any phenotype. Table 1 is supplied explicitly; both residue assertions concern a first codon where
tables 1 and 4 agree, and a complete mitochondrial translation would require the appropriate table,
which RefCheck does not infer from an organism name.

The two GenBank responses were retrieved directly from NCBI EFetch on 8 December 2026 and retained
byte-for-byte, including record terminators. Their ORIGIN sequences agree with the retained FASTA.
See `zenodo/RIGHTS.md` for third-party data terms.

The two GenBank responses were retrieved directly from NCBI EFetch on 8 December 2026 and retained
byte-for-byte, including record terminators. Their ORIGIN sequences agree with the retained FASTA.
See `zenodo/RIGHTS.md` for third-party data terms.

`recorded/` holds the reports and `evidence.json` from an actual run; `fixture/provenance.json`
carries accessions, `codon_start` values, URLs and SHA-256 of every input.
