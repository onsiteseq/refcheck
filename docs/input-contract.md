# RefCheck 0.4.0-dev0: input contract across organisms

RefCheck is a **reference–catalogue consistency checker**, not an organism-specific caller.
There is no organism switch in the core marker checks. Supply the sequence, annotation,
coordinate conventions, genetic code and explicit assertions; do not infer them from filenames.

## Three generic input paths

| Input | Command | Suitable assertions | Current boundary |
|---|---|---|---|
| FASTA + GFF3 + marker TSV | `refcheck markers` | Gene/codon numbering, reference and alternative codons/residues, changed-base coordinate, CDS structure/phases | The marker-position check expects one changed nucleotide; arbitrary multi-base edits/indels are not fully validated. |
| FASTA + genome-coordinate TSV, optionally GenBank | `refcheck genome` | Expected reference bases at genomic positions; optionally named residues in annotated CDS | Several contigs (chromosome, plasmids) need a `contig` column naming each claim's sequence; without it a multi-contig FASTA is an input error (exit 2). A GenBank file holds one record and is bound to the FASTA contig named by its LOCUS or VERSION. No automatic assembly liftover, orthologue discovery or reference selection. A gene name is matched against `/gene=` and `/locus_tag`, and against `/product=` only with `--match-product`. |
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

## Several contigs (since 0.4.0-dev0)

A position is meaningful only together with the sequence it belongs to. Before 0.4 the `genome` and
`who` paths silently used the first FASTA record, so a plasmid position could be checked against the
chromosome.

| Situation | Result | `reason` |
|---|---|---|
| One contig, no `contig` column | as in 0.3.1 | — |
| Several contigs, no `contig` column | input error, exit 2 | — |
| `contig` names a sequence absent from the FASTA | `not_found` (INCOMPLETE), not a comparison with another contig | `contig_absent_from_fasta` |
| Several contigs, empty `contig` in a row | `unsupported` | `contig_not_declared` |
| Duplicate contig names in the FASTA | input error | — |
| GenBank with several records | input error: only one record per file | — |
| Several contigs and GenBank | the record is bound to the contig named by LOCUS or VERSION; if none or several match, input error | — |
| Residue claim on a contig the GenBank record does not describe | `not_found` | `annotation_not_for_contig` |

## Partial CDS and declared frames (since 0.4.0-dev0)

The frame of a CDS is read, not inferred: GenBank `/codon_start=1|2|3`, or in GFF3 the phase of the
first CDS in coding order. Open ends come from `<`/`>` in a GenBank location (in gene orientation: on
the minus strand `>` opens the 5′ end) and from NCBI `start_range`/`end_range` attributes in GFF3.

| Situation | What RefCheck does | `reason` |
|---|---|---|
| Residue claim on a CDS with `codon_start` 2 or 3, or a 5′-open end | checks it in the record's frame; residues are numbered from the first complete codon, as in `/translation`, not from the full-length protein | `partial_cds_numbering` |
| `c.`/`n.` claim on a 5′-partial CDS | **unsupported**: HGVS `c.1` is the first base of the initiation codon, which such a record does not have | `partial_cds_coordinate_origin` |
| `/codon_start` outside 1–3, GFF phase outside 0–2 | residue and marker checks **unsupported** | `invalid_codon_start` |
| Partial CDS with a residue claim and a `/translation` | the whole protein in that frame is compared with `/translation` (`annotated_translation`); a 3′ tail of two bases counts only if all four completions give one residue, as NCBI translates it | — |
| `/transl_except`, `/exception`, `/ribosomal_slippage` | `/translation` is not compared: that protein does not follow from frame and table | — |
| 5′-partial CDS integrity | start codon not checked; 3′-partial: stop and length modulo 3 not checked. `loci.tsv` carries `frame` and `partial` so this is visible | — |

For a complete CDS (frame 0, both ends closed) the protein is unchanged from 0.3.1; this is proved
(`Locus.protein_complete`). The generic CLI still reports PASS when some findings are unsupported
(see below); the packaged wrapper's scoped verdict does not.

## Genes across the origin of a circular molecule (since 0.4.0-dev0)

Before 0.4 the segments of a GenBank location were sorted by coordinate, so
`join(4411000..4411532,1..100)` was assembled as `1..100` + `4411000..4411532` and the protein began
in the wrong place. The segments now keep the order of the record, which INSDC defines as the order
along the plus strand; `join(complement(b),complement(a))` is reversed to the same order as
`complement(join(a,b))`.

| Situation | What RefCheck does | `reason` |
|---|---|---|
| Location passes position 1 (`join(4411000..4411532,1..100)`), `--circular` given | checked; the end of the record is read first | — |
| Same location without `--circular` | residue, `c.`/`n.`/`p.` and integrity checks **unsupported**: a linear molecule cannot pass its own start | `origin_spanning_on_linear` |
| GFF3 CDS with an end beyond the contig length (how GFF3 writes such genes) | locus and its markers **unsupported**, INCOMPLETE; the bases past the end are not read as `N` | `cds_beyond_contig_end` |

Negative controls 40–46 build a 30-bp circular chromosome with a gene on each strand across the
origin, and check both INSDC spellings of the minus-strand location.

## Sample identity (since 0.4.0-dev0)

`refcheck identity` checks "sample *S* is lineage *L*" against a fingerprint of *L* with read counts at
its positions. All six thresholds are mandatory; a missing one, or `--max-support-pct` not below
`--min-support-pct`, is an input error. Exit codes: 0 MATCH, 1 MISMATCH, 3 INCOMPLETE, 2 input error.

| Situation | Result | `reason` |
|---|---|---|
| Fingerprint position absent from the counts | marker uncovered, note `no_observation`; never discordant | — |
| Too many ambiguous markers | INCOMPLETE | `mixed_signal` |
| Fewer concordant defining markers than max(1, `--min-defining`) | INCOMPLETE | `too_few_defining_concordant` |
| Claimed name not in the fingerprints file | INCOMPLETE (CLI); input error in the capsule | `fingerprint_not_found` |
| Same position twice in one fingerprint, or twice in the counts | input error | — |

Formats, the rule, how to read `also_match` and the worked example on two public *M. tuberculosis*
runs: [`examples/identity_tb/README.md`](../examples/identity_tb/README.md).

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
