---
title: "RefCheck: supplementary methods and numerical results"
lang: en-US
---

# RefCheck: supplementary methods and numerical results

*Companion to the manuscript dated 15 December 2026. Source and supporting evidence, all versions: [doi:10.5281/zenodo.24834307](https://doi.org/10.5281/zenodo.24834307). Historical reports retain their original verdicts and unsupported counts. This is not an independent clinical benchmark, and nothing here is a diagnostic, prognostic or treatment claim.*

## S1. Scope and evidence classes

The concept DOI above always resolves to the latest archive version; manuscript revision 1 (`0.3.0-manuscript-r1`) is DOI 10.5281/zenodo.24843480 and the first release is 10.5281/zenodo.24834308, both unchanged and individually citable. `CORRECTIONS.md` documents the differences between revisions; the checker remains version `0.3.0`.

Section 5.1 of the main text groups results into three classes: (A) self-contained in the revision-3 source archive, (B) historical public-source checks with an incomplete rerun bundle, and (C) internal records without an independently rerunnable package. Revision 3 is deposited as a linked new version; the earlier version DOIs do not contain the tool comparison of S7. Class A covers the Lean build and axiom audit, the self-contained Python tests, the three Alternaria cases, the four partial-CDS cases, the H277/H278 alignment evidence and the tool comparison of S7. Class B covers the WHO, barcode, reference-difference and AMRFinderPlus residue checks. Class C covers the curated Agro and downy-mildew source packages, the consumer panel genomes, container images and the internal acceptance runs of S6. The primary independently inspectable support for the software claims is class A; B and C supply historical context, not independent replication.

Several archived generic CLI JSON reports retain the earlier `0.1.0` core version string, including reports regenerated with that executable; the distribution and Cloud wrapper described here are `0.3.0`. The instruction skill has its own `0.1.0` version. These are separate versioned components, not changes to historical results.

The study combines case explanations, constructed negative controls, larger catalogue checks and deployment examples. These are not interchangeable observations. Alternaria's wrong-number and missing-CDS cases, Botrytis's E198A case and the altered expected bases of the downy-mildew packages are deliberate controls. H37Rv/barcode nucleotide differences are observed disagreements with a supplied reference. The initial AMRFinderPlus numbering problem was our adapter defect. The partial-CDS residue diagnostic is a limitation of our own checking path. Missing CDS and unsupported representations are incomplete evidence, not disagreements or gene-absence calls.

The small Alternaria example is self-contained. The full source pack result is recorded separately in `examples/alternaria/full-pack-evidence.json`. Botrytis and Phytophthora were rerun on 2026-12-04; `results/agro_publication_20261204/evidence.json` records commands, source commit, input and output SHA-256 and checker source/binary hashes. The source repository may be private; retaining a report does not make its omitted input independently obtainable. Full Agro genomes and packs are not included in the published Zenodo archive. The collector accepts a source path and refuses to overwrite its output:

```bash
python3 -I -B tools/collect_agro_evidence.py \
  --agro /path/to/agro-packages --out out/agro-evidence
```

For Botrytis the collector checks the source single-base TSV subset, not all 18 curated markers. The 117 checks concern six CDS and 15 single-base markers; three multi-base markers remain the separate builder's responsibility. Phytophthora's 32 checks cover two CDS and four supported markers. Unsupported counts in both successful runs are zero.

### Inspectable H277/H278 correspondence

The literature-reference protein AGS56259.1 (*A. solani*) contains 307 residues. Translating the four minus-strand CDS exons of the supplied NL03003 fixture using genetic code table 1 gives 306 residues, excluding the terminal stop. The source alignment target XP_018386725.1 is a 306-residue *A. alternata* protein, not the protein encoded by the NL03003 assembly; we do not substitute that target sequence for the fixture translation.

A global Needleman–Wunsch alignment of AGS56259.1 to the fixture translation uses match +2, mismatch −1 and linear gap −2, with deterministic tie priority diagonal, deletion, insertion. It places AGS56259.1 H278 and fixture H277 in alignment column 278. The local, ungapped excerpt is:

```text
AGS56259.1 263 ERQDALNNSMSLYRCHTILNCSRTCPKGLN 292
NL03003    262 ERQDALNNSMSLYRCHTILNCSRTCPKGLN 291
```

The shared H is the 16th residue of each excerpt. Full aligned sequences, the translated fixture protein, hashes and method are retained in `examples/alternaria/numbering/recorded/`; versioned protein records and source attribution are beside them. Reproduce into a new output directory with:

```bash
python3 -I -B examples/alternaria/numbering_evidence.py \
  --out out/numbering-evidence
```

This is inspectable sequence/alignment evidence, not a Lean proof of homology, an independent annotation or a phenotype assertion. It does not alter the marker, fixture or three control outcomes.

## S2. Larger datasets and counting units

### WHO 2023 against H37Rv

The report `results/who2023_h37rv/summary.json` records 100,456 successful checks: 17,107 reference-residue, 13,594 gene-coordinate reference-base, 56,424 VCF protein, 13,268 VCF nucleotide and 63 CDS-integrity checks. There were no mismatches and no missing findings. It also records 210 unsupported HGVS descriptions without a usable positional assertion and 48,739 unsupported VCF indels. Its historical PASS must therefore be read as success of supported comparisons, not whole-catalogue validation. The reports are not modified to hide this aggregation defect.

Initial omission of circular topology produced 420 apparent disagreements in the `dnaA` promoter. The gene begins at genomic position 1; upstream c.-104 is near the other end of the circular genome. The GenBank LOCUS field reads `linear`. The checker therefore requires an explicit `--circular` choice; a file field is not an independent determination of chromosome topology.

### Napier barcode and the ancestral reference

There are 421 base assertions and 421 accompanying residue assertions. Against MTBCA, 421 bases and 419 residues match, while 2 residue assertions cannot resolve a CDS in the supplied annotation: Rv1504c and Rv1949c. INCOMPLETE is retained. Three initially unresolved gene names were resolved by using the source's locus-tag field instead: Efp/efp, nrdl/nrdI, mmpL13b/Rv1146. This transfers an existing identifier, not a new annotation or inferred protein answer.

Against H37Rv, 6 base assertions disagree; at all six positions the genome carries the catalogue alternative. All 419 resolvable residue assertions still agree because those substitutions are synonymous. The genome-base and protein checks answer different questions. The separate reference-difference table has 1338 rows; each reference column checked against its respective FASTA gives 1338 matches and PASS. Adapter: `tools/tb_barcode_to_claims.py`; evidence: `results/tb_barcode` and `results/tb_diff`.

### AMRFinderPlus and the consumer panel

The consumer is an internal bacterial antimicrobial-resistance workflow. The source snapshot `7565eaf87c8834044a9769a24d00fee7c8a9779a` identifies its panel and comparison scripts; `results/consumer-provenance.json` records the source URL, file hashes and linkage to the archived summary counts. These results concern that historical panel, not an assertion about all later engine versions. Full database/panel inputs are not redistributed.

The snapshot is 2026-08-07.1. The engine declares 17 packs representing 15 organism groups. Protein assertions produce 1315 matches, all 15 reports PASS, skipped source rows 0. In the full point-mutation table of 1515 rows, 28 enterococcal names preserve literature numbering rather than reference-protein numbering. The adapter must use `mutation_position`. Seventeen multi-residue rows expand into 57 single-residue assertions under the documented consecutive-position convention; all match. This validates those reference residues, not alternative-allele effects or deletions as biological events.

An external alignment-based panel comparison yields 1542 compared positions: 1470 matched, 72 differed, and 31 of the differing panel residues equal the catalogue alternative. Differences occur in 7 of 17 packs. These counts depend on orthologue identification and alignment, outside the proved core. Ten packs had no differences among compared positions. The panel is used for species assignment, so these results alone do not demonstrate an engine A mutation-calling defect. Evidence: `results/bact_amr_claims` and `results/panel_vs_db`.

### Partial CDS: codon_start and the two downy-mildew packages

Two separate packages were prepared, *Plasmopara halstedii* (sunflower) and *Peronospora destructor* (onion); one combined package for both hosts would conflate two organisms. Verified target accessions are QB299683.1, QB299684.1, PX648573.1 and XM_024719101.1 for *P. halstedii*, and KJ654046.1, KJ654195.1, JQ966211.1 and MZ226685.1 for *P. destructor*.

Each package checks the **same** panel of 36 versioned records, which also includes host and non-target records, with the same reference assertions; the packages differ in context and in the record chosen for the negative control. Per package: 36 `genome_base` and 15 `ref_residue` successful checks, 51 in total, no mismatches and no missing findings. These are two applications of one panel, not 72 independent references. Changing only the expected base of QB299683.1 (G→A) or of KJ654046.1 (A→C) produced a `genome_base` MISMATCH with exit code 1 in the respective package.

Nine of the 36 shared records annotate a CDS with `codon_start=2` or `3`: JF304714.1, KC733447.1, KJ654046.1, KJ654195.1, PQ901291.1, PQ901292.1, PZ507956.1, PZ507979.1 and QB299684.1. The `genome` path does not transfer the `codon_start` qualifier into its locus model, so a residue assertion taken from the annotated translation of such a record is compared in the wrong frame. Protein-level assertions for these nine records are therefore excluded in the packages, and base-level checks are retained; the excluded set is recorded explicitly rather than absorbed into the successful counts. Supported protein coverage is consequently narrower than record coverage, and a package-level PASS must not be read as validation of every translation or reading frame.

The portable form of this finding is `examples/partial_cds/`, which redistributes two complete short public GenBank records and four single-position claim files, and is class A:

```bash
python3 -I -B examples/partial_cds/run.py --out out/partial-cds-demo
```

| Case | Record | Assertion | Verdict | ok | mismatch |
|---|---|---|---|---:|---:|
| `supported_residue` | QB299683.1, `codon_start=1` | base G1, residue Gly1 | PASS | 2 | 0 |
| `partial_base_only` | KJ654046.1, `codon_start=2` | base A1 | PASS | 1 | 0 |
| `partial_protein_diagnostic` | KJ654046.1, `codon_start=2` | residue Asn1 | MISMATCH | 1 | 1 |
| `wrong_base_control` | QB299683.1 | base A1 (deliberately wrong) | MISMATCH | 0 | 1 |

: Output of the portable `examples/partial_cds/` runner: the verdict for each case with its counts of agreeing and mismatching checks.

The diagnostic's single mismatch is `ref_residue`, expected `Asn1`, observed `Lys1`, while its `genome_base` check still agrees; the control's single mismatch is `genome_base`. The runner requires those exact causes, not merely a nonzero exit code. Genetic code table 1 is supplied explicitly: both residue assertions concern a first codon (GGT→Gly, AAT→Asn) where genetic code tables 1 and 4 agree, and a complete mitochondrial translation would need the appropriate code, which RefCheck does not infer from an organism name. This example establishes neither the correctness of the NCBI annotation, nor complete translations, species identity of any real sample, mapping specificity, cross-mapping between related oomycetes, race, nor fungicide response. The source packages are class C and are not redistributed; the technical note is `docs/field-notes/caps-150-2026-12-05.md`.

### Rice-pathogen markers

The result has 29 successful checks, no mismatches and an INCOMPLETE verdict because AVR_Co39 lacks a CDS in the supplied GFF. The Bos1 CDS consists of five exons with a total length of 3924 bases; 856 is one exon's length, not the complete CDS length. Mitochondrial `cyt_b` requires genetic code table 4. Evidence: `results/rice_markers`.

## S3. Proof audit and tests

`lake build` compiles the checker and embedded parser tests. `lake env lean Audit.lean` prints axiom dependencies; `results/axioms.txt` is a historical record, and the archival build records a fresh audit separately. `Audit.lean` specifies the audited theorem set. The auxiliary theorem `RefCheck.Allele.same_iff` depends on `propext`, `Classical.choice` and `Quot.sound`; other listed comparison theorems do not require `Classical.choice`. No listed theorem depends on `sorryAx` or `Lean.ofReduceBool`. This distinction is preserved rather than describing the complete audit as choice-free. Python tests cover release auditing, assertion auditing and the introductory fixture. The 23 historical controls in `tests/negative_controls.sh` include positive and incomplete cases as well as injected inconsistencies; 23 is the number of tested scenarios, not 23 independently observed catalogue errors.

The controls cover wrong reference residues/bases, foreign numbering, topology, strand, code table, VCF allele, codon frame/number, ref/alt orientation, GFF phase, wrong barcode/reference pairing and empty input. They require external pinned tuberculosis and rice inputs:

```bash
bash tests/negative_controls.sh /path/to/tub/references /path/to/rice/utils
```

Without those inputs, a deposit user can still run the complete three-case Alternaria experiment and self-contained tests; the archive does not promise a full offline rerun of all historical datasets.

## S4. Historical runtime observations

`results/timing.json` describes a development VM with AMD EPYC-Genoa CPU and 8 available cores. Wall times were 3.9 s for WHO, 0.7 s for the barcode, 0.3 s for the reference-difference table, 1.9 s for the 15 AMRFinderPlus groups, 6.0 s for the alignment-based panel comparison, and a fraction of a second for rice. The combined elapsed time was approximately 13 s. These are observations in that environment, not a controlled performance comparison or a latency guarantee. They exclude toolchain installation, reference acquisition and some resource-preparation steps.

## S5. Generic commands and interpretation

```bash
.lake/build/bin/refcheck who --fasta H37Rv.fasta --genbank H37Rv.gbk \
  --catalogue catalogue_master.tsv --vcf genomic_coordinates.vcf.gz \
  --circular --out out/who
.lake/build/bin/refcheck genome --fasta MTBCA.fasta --genbank H37Rv.gbk \
  --claims claims.tsv --circular --out out/barcode
.lake/build/bin/refcheck markers --fasta targets.fasta --gff targets.gff \
  --markers markers.tsv --locus-table cyt_b=4 --out out/markers
```

These commands specify interfaces, not packaged full inputs. Source accessions and historical input hashes are in the corresponding report directories. Absolute paths in historical reports identify the original invocation, not a portable download location. The archive inventory preserves original report bytes; personal workstation path components are not evidence of biological provenance. Do not infer completeness or truth from a checksum or PASS alone.

## S6. Internal acceptance records (class C)

These records are listed for completeness and traceability. They are **not** evidence for any claim in the main text, because an outside reader cannot rerun them; the main text marks them as such and relies on class A examples for the reproducible software claims instead.

Two complete image verification suites passed with networking disabled on an internal build virtual machine: 25 wrapper scenarios followed by nine pairs of repeated mode and control runs, whose stable artefacts matched byte for byte. End-to-end runs of the packaged image on an internal container platform subsequently reproduced the supported marker result (9 successful checks) and all three expected demonstration outcomes; two earlier runs were interrupted by a worker being recreated, which is recorded rather than omitted. The archived record `cloud/card_docs/cloud-acceptance.json` identifies the image digest, run identifiers and artefact hashes, and `cloud/RELEASE_PLAN.md` describes the build and registration sequence. The deployed image's resource profile was raised to 2 vCPU, 4 GB RAM and 10 GB disk through the registry interface because the initial 1 vCPU label was not accepted by the host; the image digest and bundle hash were verified unchanged. That is an infrastructure decision, not a measurement of required resources for user data.

Local acceptance of the manuscript materials is reproducible by contrast: `lake build`, the axiom audit, the Python test suite, both examples and `manuscript/check_numbers.py` all run from the extracted archive.

## S7. Comparison with existing tools (class A)

Protocol: `experiments/tool_comparison/PROTOCOL.md`, written after exploratory runs against the three tools and before the census was computed. The census is deterministic and exhaustive over a fixed sequence, so there is no cohort selection and no stopping rule: every adjacent codon pair of the fixture gene is included and every per-position verdict is recorded. Runner: `experiments/tool_comparison/run.py`; recorded outputs, input hashes and verbatim service replies: `results/tool_comparison/`.

Versions: RefCheck 0.3.1; `bcftools` 1.17 with htslib 1.17; Mutalyzer 3.2.0.dev0 reporting API 2.2; the LOVD syntax checker 1.1.2 reached through the VariantValidator REST interface. Service replies describe each service's supported scope at the time of the query and are reproduced rather than paraphrased.

### Blind-spot census

Inputs are the portable *Alternaria* fixture: a 1083 bp window of CP022030.1 with a four-exon minus-strand CDS annotation (phases 0/2/2/0), giving a 921 bp spliced CDS and a 307-residue protein. For every adjacent codon pair the assertion implied by a one-residue numbering offset is encoded as a single VCF record at the genomic coordinate of the later codon, with the plus-strand REF base implied by the catalogue's codon.

: Table 5. Visibility of a one-residue numbering offset in the 306 adjacent codon pairs of the *Alternaria* fixture gene.

| Outcome for the shifted assertion | Pairs | Share |
|---|---:|---:|
| `bcftools norm --check-ref` reports `REF_MISMATCH` | 223 | 72.9 % |
| `bcftools norm --check-ref` does not flag it | 83 | 27.1 % |
| — of those, the residue differs (visible to a residue comparison) | 71 | 23.2 % |
| Residue unchanged: invisible to both a base and a residue comparison | 13 | 4.2 % |

A strict rerun of the first unflagged record in genomic order, on that record alone, returns exit code 0 and reports no mismatch. The proportion follows from codon composition—a codon is three bases and a substitution names one—so it is reported per gene and not pooled: the two *cox1* records give 49/155 (31.6 %) and 64/218 (29.4 %) adjacent pairs sharing their first base. Three genes are not a sample of genes and no population proportion is claimed.

### Reading-frame origin of a partial CDS

KJ654046.1 is annotated `<1..>660` with `/codon_start=2`, so its declared translation begins with Asn at record bases 2–4 rather than Lys at bases 1–3. Two mutually exclusive descriptions differing only in the base asserted at `c.4` discriminate the origin: `c.4T>A` is the base found there if the coding frame starts at record base 1, `c.4C>A` if it starts at base 2.

: Table 6. Discriminating test of the coordinate origin Mutalyzer uses for a partial CDS annotated `codon_start=2`.

| Description | Implied origin | Reply |
|---|---|---|
| `KJ654046.1:c.4T>A` | record base 1 | accepted, normalised to `KJ654046.1(cox1):c.4T>A` |
| `KJ654046.1:c.4C>A` | record base 2 (`codon_start=2`) | `ESEQUENCEMISMATCH`: "`C` was not found in the reference sequence; `T` was found instead." |

Exactly one is accepted, which identifies the origin as the first base of the record: `codon_start=2` is not applied. The protein consequence returned for the accepted description, `p.(Ser2_Ser220delinsThr)`, correspondingly disagrees with the record's own annotated translation (`AIL86827.1`, beginning `NHKDIGT…`), whose second residue is His. `Ser2` is the residue encoded by record bases 4–6: the consequence is computed in the frame starting at record base 1, which reads `KS*` and does not encode the annotated protein. For both records the service reports `IWHOLETRANSCRIPTEXON`—"No exon features found … The entire transcript was assumed as one exon". It returns `p.?` for a substitution at `c.1`, which follows from the general rule for initiation-codon changes rather than from the CDS being partial; the substitution at `c.4` receives a definite consequence. For QB299683.1, annotated `codon_start=1`, no discrepancy arises. This is an interoperability observation about the partial-CDS interface, corroborating Section 2.4 from an independent implementation; HGVS does not fix where `c.1` lies in a CDS that lacks its initiation codon, so the coordinate origin is a convention, whereas a consequence named after the annotated protein but computed in another frame is not.

### Declared scope of the hosted validators

VariantValidator returned `flag: warning` for both accessions, with the verbatim statement: "Currently, variant descriptions using QB299683.1 are not yet supported. This does not necessarily mean the description is not valid according to the HGVS nomenclature. Supported reference sequence IDs are from NCBI Refseq, Ensembl, and LRG." The operative difference for the consumer-reference question is that an assembly window with a `miniprot` annotation, a filtered GFF or a locally assembled genome has no accession to submit.

### What was not measured

Nothing here measures sensitivity, specificity, predictive value or clinical performance, and no tool is shown returning an incorrect answer about the reference state it was asked to check; the protein consequence discussed above lies outside that question. The comparison establishes which questions each tool can be asked on the consumer's own files, not which tool is better.
