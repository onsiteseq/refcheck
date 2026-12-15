# RefCheck 0.3.1: input contract across organisms

RefCheck is a **reference–catalogue consistency checker**, not an organism-specific caller.
There is no organism switch in the core marker checks. Supply the sequence, annotation,
coordinate conventions, genetic code and explicit assertions; do not infer them from filenames.

## Three generic input paths

| Input | Command | Suitable assertions | Current boundary |
|---|---|---|---|
| FASTA + GFF3 + marker TSV | `refcheck markers` | Gene/codon numbering, reference and alternative codons/residues, changed-base coordinate, CDS structure/phases | The marker-position check expects one changed nucleotide; arbitrary multi-base edits/indels are not fully validated. |
| FASTA + genome-coordinate TSV, optionally GenBank | `refcheck genome` | Expected reference bases at genomic positions; optionally named residues in annotated CDS | Single reference contig in the current CLI; no automatic assembly liftover, orthologue discovery or reference selection. A gene name is matched against `/gene=` and `/locus_tag`, and against `/product=` only with `--match-product`. |
| Versioned protein sequences + `reference_claims.json` | `cloud/release_audit.py` with `refcheck_claims` | Expected residue at an explicit sequence-1-based position | Does not validate the alternative allele, phenotype or origin of the supplied sequence. |

`refcheck who` is an adapter-oriented path for WHO-style HGVS/VCF input, not a different biology core.
It currently leaves some variant types unsupported. A database-snapshot hash audit is a separate
integrity check, **not** a biological-assertion check.

## New organism, same marker check

From `refcheck/`, after `lake build`:

```bash
.lake/build/bin/refcheck markers \
  --fasta reference.fasta --gff annotation.gff --markers markers.tsv \
  --table 1 --out out/my-check
```

Marker TSV columns:

```text
locus  marker  codon_start_nt  position_nt  ref_codon  alt_codon  ref_aa  alt_aa
```

Actual separators must be tabs. Coordinates are **1-based genomic positions on the supplied
FASTA contig**, not CDS offsets. On the minus strand, `codon_start_nt` is the first base in coding
orientation (the largest genomic position of the codon); codons and residues are in coding
orientation. Exons, strand and phases must be explicit in the GFF. The marker name, such as H277Y,
uses CDS-relative amino-acid numbering for **that reference**, not an unconverted literature number.

For a mitochondrial locus using table 4, add an explicit override such as `--locus-table cytb=4`.
Use only tables the checker supports. RefCheck does not discover which code is biologically
appropriate. The [Alternaria example](../examples/alternaria/README.md) runs this very command path.

## Interpretation is scoped

- A mismatch is an inconsistency among the supplied statements/files, not automatically an error
  in the source paper, a sequencing error, or an antimicrobial-resistance phenotype.
- A missing locus/annotation prevents the requested check. It does not establish gene absence.
  Since 0.3.1 `genome` findings carry a `reason` column so the three cases are told apart by
  machine, not only by prose: `gene_absent_from_annotation` (the annotation names genes and this
  one is not among them), `annotation_lacks_gene_qualifier` (no CDS carries `/gene=` or
  `/locus_tag`, so the name has nothing to match and absence is not established), and
  `no_annotation_supplied` (no `--genbank`). `summary.json` reports `n_named_cds` beside
  `n_genbank_features`.
- `--match-product` additionally matches a name against CDS `/product=`. It is off by default,
  because a product description is not a gene name; a match is reported with
  `reason=matched_by_product` and `inputs.match_product=true`. `/gene=` and `/locus_tag` always
  win. Only CDS features are indexed: a `/product=` on an `mRNA` or `mat_peptide` feature is
  ignored, since its coordinates belong to a different feature. A product value wrapped onto a
  second line is read only as far as its first line, which can cause a miss, never a false match.
- Hashes bind results to bytes, not to biological truth or source authenticity.
- Some old CLI modes emit PASS with `unsupported` findings. Until verdict aggregation is revised,
  inspect `counts` and report unsupported/missing checks separately. Never claim universal completeness
  from the top-level verdict alone. The introductory runner explicitly requires unsupported=0.
- Coordinate conversion, parsers, sequence retrieval, annotation and alignment are outside the
  selected proved core. Keep their provenance and test them independently.

## A new adapter must leave an evidence trail

Record source accession/version, source URL, sequence and catalogue hashes, genetic code,
coordinate convention and conversion, exact command, checker version/binary/source hashes,
per-check outcomes and what was not checked. Separate:

1. observed reference/catalogue disagreement;
2. deliberate negative control;
3. adapter or integrity failure;
4. unsupported or missing evidence.

Do not silently renumber variants, invent annotations, pick a wild type, or change an organism
just to obtain PASS. Adapters may express a source assertion, but must not precompute the answer
and substitute it as the expected value.
