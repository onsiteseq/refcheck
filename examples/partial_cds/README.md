# Partial CDS: residues in the frame the record declares

Two short public NCBI records, six cases, no network after the build.

```bash
cd refcheck
lake build
python3 -I examples/partial_cds/run.py --out out/partial-cds-demo
```

| Case | Record | Assertion | Observed outcome (0.4.0-dev0) |
|---|---|---|---|
| Supported residue | QB299683.1, `<1..>469`, `codon_start=1` | base G1, first residue Gly1 | PASS, 3 checks: base, residue, full 156-residue `/translation` |
| Base only | KJ654046.1, `<1..>660`, `codon_start=2` | base A1 only | PASS, 1 check |
| Residue in frame | KJ654046.1, `codon_start=2` | first residue Asn1, from the annotated translation `AIL86827.1` | PASS, 3 checks: base, residue, full 220-residue `/translation` |
| Control: frame ignored | KJ654046.1 | Lys1 — what bases 1–3 encode if `codon_start` is ignored | MISMATCH, exit 1: expected `Lys1`, observed `Asn1` |
| Control: altered record | copy of KJ654046.1 with `/codon_start=2` rewritten to `1` | Asn1 | MISMATCH, exit 1, on the residue **and** on `/translation` |
| Control: wrong base | QB299683.1 | expected base changed G→A | MISMATCH, exit 1 on `genome_base` |

## How a partial CDS is read

`KJ654046.1` is a partial `cox1` CDS annotated `<1..>660` with `codon_start=2`: its first complete
codon is AAT at bases 2–4, so the annotated translation begins with Asn. Since 0.4 the frame is
taken from `/codon_start` (GenBank) or from the phase of the first CDS in coding order (GFF3), and
the protein is the translation from the first complete codon. This is the specification in the
proved core (`Locus.protein`, `residueAt_eq`); for a complete CDS it is the same protein as before
(`protein_complete`).

Three things are decided explicitly and reported with a machine-readable `reason`, not guessed:

- **`partial_cds_numbering`**: residues of a 5′-partial CDS are numbered from the record's first
  complete codon, as in its `/translation` and protein accession, **not** from the start of the
  full-length protein. A catalogue numbered against the full protein will disagree, which is a
  numbering inconsistency to resolve, not a silent renumbering.
- **`partial_cds_coordinate_origin`**: `c.`/`n.` coordinates on a 5′-partial CDS are reported
  unsupported. In HGVS `c.1` is the first base of the initiation codon, and such a record has none.
- **`invalid_codon_start`**: `/codon_start` outside 1–3 (or a GFF phase outside 0–2) makes residue
  checks unsupported.

For each partial CDS with a residue assertion the whole protein in that frame is compared with the
record's own `/translation` (`checkAnnotatedTranslation`). This is an independent check of the frame:
in the altered copy the residue is wrong **and** the translation disagrees from residue 1. A 3′-partial
CDS may end in two bases; NCBI translates them when every completion of the codon gives the same
residue (`CC?` is always Pro), and the specification follows that rule (`tailResidue`). Features with
`/transl_except`, `/exception` or `/ribosomal_slippage` are not compared, because their protein does
not follow from frame and table.

## Under 0.3.1 this was a limitation

RefCheck 0.3.1 did not apply `codon_start`. It compared bases 1–3 of KJ654046.1, AAA, and reported
Lys1 against the annotated Asn1.
**That was a limitation of the checking path, not an error in the NCBI record.** The handling then was to keep the base assertion and exclude the residue assertion,
not to restate the expected residue to whatever the tool computed. The manuscript describes 0.3.1
(tag `v0.3.1`); its reports are archived with that release.

## Where it came from

The limitation appeared while preparing two separate downy-mildew knowledge packages
(*Plasmopara halstedii* on sunflower, *Peronospora destructor* on onion). Each package checked a
shared panel of 36 versioned records: 36 base assertions and 15 first-residue assertions agreed,
with no mismatches or missing results, and a deliberately altered expected base was rejected with
exit 1. Nine of the shared records carry `codon_start=2/3`, and under 0.3.1 their residue assertions
were excluded for the reason above. Those packages are not redistributed here; the technical note is
[`docs/field-notes/caps-150-2026-12-05.md`](../../docs/field-notes/caps-150-2026-12-05.md).

## Scope

Single-position assertions and two full annotated translations in two records. This example shows the
frame handling and its controls. It does **not** establish that the NCBI annotation, its
`codon_start`, genetic code or translation is biologically correct — agreement with `/translation`
is internal consistency of the record — nor species identity of any real sample, mapping specificity,
cross-mapping between related oomycetes, race, fungicide response or any phenotype. Table 1 is supplied
explicitly; neither record carries `/transl_table`, which in GenBank means table 1. RefCheck does not
infer a genetic code from an organism name.

The two GenBank responses were retrieved directly from NCBI EFetch on 8 December 2026 and retained
byte-for-byte, including record terminators. Their ORIGIN sequences agree with the retained FASTA.
See `zenodo/RIGHTS.md` for third-party data terms.

`recorded/` holds the reports and `evidence.json` from an actual run; `fixture/provenance.json`
carries accessions, `codon_start` values, URLs and SHA-256 of every input.
