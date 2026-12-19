---
title: "RefCheck: checking mutation catalogues against the references that pipelines actually use"
subject: "RefCheck 0.3.1 source-and-materials release"
lang: en-US
date: "15 December 2026"
author: "Roman Anatolyevich Gorbenko"
---

# RefCheck: checking mutation catalogues against the references that pipelines actually use

**Affiliation:** Department of Bioinformatics, Pirogov Russian National Research Medical University (Pirogov University), Moscow, Russia.

**Academic status:** PhD student.

**Correspondence:** [gorbenko.ra@phystech.edu](mailto:gorbenko.ra@phystech.edu).

**ORCID:** [0009-0006-4442-4288](https://orcid.org/0009-0006-4442-4288).

*15 December 2026, revision 3. The checker source is a public repository: [github.com/onsiteseq/refcheck](https://github.com/onsiteseq/refcheck), tagged `v0.3.1`. Source and supporting materials for this revision are archived on Zenodo: [doi:10.5281/zenodo.25251036](https://doi.org/10.5281/zenodo.25251036); the concept DOI [doi:10.5281/zenodo.24834307](https://doi.org/10.5281/zenodo.24834307) resolves to the latest archived version. Earlier revisions remain separately citable.*

## Abstract

A mutation name is meaningful only relative to a sequence, annotation and coordinate convention. Moving it from a publication or database into a pipeline can introduce an inconsistency even when neither source is wrong. We present RefCheck, an executable reference–catalogue consistency checker with selected comparison functions proved in Lean 4. It is research-use software that compares supplied files: it does not diagnose, does not predict phenotype and does not inform treatment or any product-use decision. Four case studies illustrate numbering, reference state, strand and a partial-CDS limitation. Two portable demonstrations supply complete inputs, hashes and recorded reports; the other cases retain historical reports with their narrower reproducibility scope. In *Alternaria solani*, a histidine is numbered H277 in the pipeline reference and H278 in the literature reference, and a deliberately mixed numbering system is detected. In *Botrytis cinerea*, the B05.10 reference already carries A198 at the β-tubulin site described by the literature marker E198A, so a reference allele is not a wild-type allele. In *Phytophthora infestans*, a minus-strand RPA190 variant has complementary genomic and coding descriptions. In two downy-mildew packages, a partial *cox1* CDS annotated `codon_start=2` exposes a limit of the checker itself: the annotated translation is shifted, the residue comparison is therefore unsupported, and the defensible response is to exclude that assertion rather than restate the expected residue. Historical checks of public-source catalogues are reported with input identifiers and hashes, not a complete rerun bundle: 100,456 supported checks of the WHO tuberculosis catalogue, six nucleotide disagreements when a lineage barcode is applied to H37Rv rather than an ancestral reference, and 1,315 matching AMRFinderPlus reference-residue assertions. Reports keep successful, mismatching, missing and unsupported checks separate; coverage counts, not a verdict alone, define the guarantee.

## Scope and intended use

This is software for checking files against each other. It is **research-use software, not intended or evaluated for diagnosis or treatment decisions**: it does not diagnose, does not estimate resistance or susceptibility, does not predict any phenotype, and does not recommend treatment, antimicrobial choice or product application. Its outcomes—`PASS`, `MISMATCH`, `INCOMPLETE`—are statements about whether supplied assertions agree with supplied sequences and annotations. They are not clinical, diagnostic or biological determinations, and agreement with a reference is not evidence of susceptibility.

The analyses reported here use published reference sequences, public catalogue assertions, curated annotations and deliberately constructed inconsistency controls. They involve **no human participants, no identifiable patient data, no clinical specimens and no animal experiments**. The tuberculosis and antimicrobial-resistance catalogues appear only as sources of coordinate and residue assertions to be checked for internal consistency against a stated reference; we make no claim about their clinical correctness, and no result here should be used to guide the care of any patient or the treatment of any crop.


## 1. A familiar mutation name is not a complete specification

A catalogue may say “SdhB H278Y”. A pipeline additionally needs to know: which SdhB sequence, which annotated CDS, which strand, which genetic code, and which reference numbering? A familiar name does not supply those answers. Nor does choosing a well-known reference establish that it carries the literature wild-type residue.

This problem occurs at the interface between resources. A curated database can be internally correct while a consumer combines its names with a different reference. The resulting inconsistency need not crash the pipeline. It may instead lead to a wrong coordinate, an inverted reference/alternative interpretation, or an unjustified negative call.

Our question is deliberately narrower than variant interpretation: **do the explicit statements in this package agree with the exact reference sequence and annotation that the consumer supplies?** We begin with four examples; proof details and larger numerical results follow rather than lead the presentation.

## 2. Four examples: numbering, reference state, strand and frame

### 2.1. Alternaria: H277 and H278 can both be legitimate names

The curated *A. solani* package uses strain NL03003, assembly GCA_002952155.1. Its SdhB contains 306 residues and the histidine of interest is H277. The source package records the corresponding residue as H278 in the 307-residue literature reference AGS56259.1 [1]. An explicit alignment with the protein translated from the fixture CDS is provided in Supplementary Methods S1. That cross-reference correspondence is supplied by curation and alignment; RefCheck does not independently establish it.

To make the check inspectable, we extracted only 1,083 bases from chromosome CP022030.1, positions 1,345,474–1,346,556. The window retains four CDS exons, introns and minus-strand orientation. Positions are shifted by the single recorded offset; no bases are changed. The ordinary, organism-independent `markers` mode checks the window with one H277Y assertion.

Three runs use copies of these inputs:

| Case | Input change | Observed outcome |
|---|---|---|
| Correct | None: H277Y with NL03003 coordinates | PASS: 9 successful checks, no missing or unsupported checks |
| Mixed numbering | Only the marker name H277Y is changed to H278Y | MISMATCH: expected marker number 278, observed 277 |
| Missing evidence | CDS annotation is removed from the GFF copy | INCOMPLETE: 2 `not_found` findings, no successful checks |

: Three runs on copies of the *Alternaria solani* H277Y inputs: an unchanged control, an injected marker-numbering error, and a copy with the CDS annotation removed.

The second run is an **injected error**, not a newly discovered error in a publication. H278Y is not intrinsically wrong; it is inconsistent with the unchanged NL03003 coordinates. The third run does not show that a biological gene is absent: it shows that the supplied annotation is insufficient.

The correct run checks CDS integrity, exon phases, marker number, reference and alternative codons/residues, and the changed-base coordinate. A successful run does not verify a phenotype, the cross-reference alignment, or the biological correctness of the supplied miniprot gene model. The full source package has a separate recorded result of 57 successful checks; the small example does not stand in for that larger scope.

### 2.2. Botrytis: a reference allele is not necessarily a wild-type allele

The B05.10 reference for *B. cinerea* (GCF_000143535.2) carries Ala at β-tubulin position 198. The literature convention describes the relevant change from the wild-type glutamate as E198A [2]. A pipeline that equates “same as B05.10” with “no resistance marker” would therefore confuse a reference state with a literature wild-type state.

The curated package makes the distinction explicit. A198E describes restoration of the literature wild-type residue relative to B05.10; it is not classified as resistance merely because it differs from B05.10. This is a rule about interpretation, not a claim that RefCheck measures susceptibility.

We reran the supported single-base marker subset and CDS checks: **117 successful checks**, no mismatches, missing or unsupported findings. In a separate control we deliberately encoded the site as if B05.10 carried Glu: marker E198A, codons GAG→GCG. RefCheck returned two mismatches: reference codon expected GAG but observed GCG, and residue expected Glu198 but observed Ala198. Both belong to one deliberately inconsistent marker encoding.

Three multi-base markers in the source package are checked by a separate builder, not by this single-base RefCheck result. We do not count those builder checks as proved RefCheck checks. The practical lesson is to record both the sequence-reference allele and the literature baseline, rather than infer either from the word “reference”.

### 2.3. Phytophthora: complementary descriptions are not contradictory

The *P. infestans* RPA190 locus, PITG_03855, lies on the minus strand of DS028121.1:3,688,707–3,694,142. The source package keeps the plus-genome substitution T>A and the coding description `c.1145A>T`; the coding codon changes TAT→TTT, giving Y382F [3,4]. The complementary nucleotide letters describe the same event in different orientations. A transcription of one representation into a field expecting the other would introduce an inconsistency.

The package's two CDS and supported markers yielded **32 successful checks**, with no mismatches, missing or unsupported findings. This is a consistency result, not proof that Y382F independently predicts mefenoxam response. The source package explicitly retains that biological limitation [4]. No deliberate strand error is presented here as an observed error in the literature.

### 2.4. Partial CDS: a limit the checker found in itself

The three cases above concern what a catalogue says. The fourth concerns what the checker can honestly assert. While two separate downy-mildew packages were prepared—*Plasmopara halstedii* on sunflower and *Peronospora destructor* on onion—a residue assertion that was consistent with its public record was reported as a disagreement.

`KJ654046.1` is a partial *cox1* CDS annotated `<1..>660` with `codon_start=2` [13]: the first complete codon is AAT at bases 2–4, so the annotated translation `AIL86827.1` begins with Asn. The `genome` path does not apply that offset. It therefore compares bases 1–3, AAA, and reports Lys:

| Case | Record | Assertion | Observed outcome |
|---|---|---|---|
| Supported residue | QB299683.1, `codon_start=1` | base G1 and first residue Gly1 | PASS, 2 successful checks |
| Base only | KJ654046.1, `codon_start=2` | base A1 alone | PASS, 1 successful check |
| Frame diagnostic | KJ654046.1, `codon_start=2` | first residue Asn1, from the annotated translation | MISMATCH: expected `Asn1`, observed `Lys1`; the base still agrees |
| Negative control | QB299683.1 | expected base changed G→A | MISMATCH on `genome_base`, exit code 1 |

: Four partial-CDS cases drawn from two downy mildew records, including the frame diagnostic that exposed a limit of the checker and a negative control with a deliberately altered expected base.

The third row is **a limitation of this checking path, not an error in the public record**: the first annotated residue agrees with the offset specified by the record, and the checker cannot express the shifted frame. The response was to keep the base assertion and **exclude** the residue assertion for such records, not to restate the expected residue as whatever the tool computes. Nine records of the shared 36-record panel carry `codon_start=2/3` and are handled that way. Excluding an unsupported assertion narrows what a PASS promises; it does not widen it.

Both packages checked that shared panel, which also contains host and non-target records: 36 base assertions and 15 first-residue assertions agreed, with no mismatches and no missing results, and a deliberately altered expected base was rejected with exit code 1 in each package. These are two applications of one panel, not 72 independent references, and not a validation of species identification, race or fungicide response.

This case illustrates why unsupported scope must be recorded rather than suppressed. The current generic CLI does not recognise this offset as unsupported: it emits the mismatch shown above. Excluding protein claims is an external preparation policy, not automatic safe rejection by the checker. A checker that silently adjusted the expected residue here would have produced a PASS and destroyed the evidence that a frame convention was never checked. The four cases are reproducible from the public records and claim files in `examples/partial_cds/`.

Together these cases ask four different questions: **which numbering system, which starting allele, which strand—and is the comparison supported at all for the record at hand?** They need explicit answers before downstream interpretation.

## 3. A reusable checker rather than an organism-specific rule

RefCheck has no Alternaria/Botrytis/Phytophthora branch in its core marker comparisons. The input contract supplies sequence, annotation, coordinate convention, supported genetic-code table and explicit assertions. The same core handles bacterial chromosomes and spliced eukaryotic CDS when those inputs are representable.

Supported paths include FASTA/GFF3 with marker TSV; genomic-coordinate assertions with optional GenBank annotation; and versioned protein-residue assertions. A WHO-oriented adapter also handles supported HGVS/VCF statements. Coordinates in the marker TSV are one-based positions on the supplied FASTA, whereas codon and amino-acid strings use coding orientation. Mitochondrial loci require an explicit appropriate code, such as genetic code table 4 for `cytb`; RefCheck does not discover that choice from an organism name.

Adapters must expose, not conceal, conversion decisions. They may transfer source fields, expand an explicitly stated residue string or apply a documented coordinate offset, but they must not calculate the observed residue and substitute it as the expected answer. Orthologue selection, alignments and gene models remain external evidence.

### 3.1. Outcomes and the current coverage limitation

The intended interpretation is straightforward: a disagreement is MISMATCH; insufficient evidence without a disagreement is INCOMPLETE; a fully supported, nonempty scoped check can PASS. Throughout this manuscript a *verdict* is the outcome of comparing files—whether supplied assertions agree with supplied references—and carries no clinical, diagnostic or phenotypic meaning. In the present general CLI, however, `unsupported` findings do not always change a top-level PASS to INCOMPLETE. This is a real implementation limitation, not a property proved away by the core.

Accordingly, all results must retain the four per-check categories: `ok`, `mismatch`, `not_found`, `unsupported`. The introductory runner additionally rejects any unsupported checks and verifies exact expected verdicts and causes. A build policy must state which claims are required and reject missing/unsupported required checks rather than rely on the top-level string alone. Existing reports are not relabelled to make them look more complete.

### 3.2. An optional agent skill, not another checker

The distribution includes the **RefCheck instruction skill 0.1.0** (`skills/refcheck/`): a `SKILL.md` entry point, mode-selection and reporting references, command templates and a read-only report helper. Following the lightweight instruction/reference/template pattern illustrated by Clair-skills [11], it guides an assistant to request explicit references and conventions, choose a supported interface, run the existing Lean executable and explain coverage without silently editing the assertions. The helper preserves the original verdict and emits a separate conservative scoped status when reported checks are missing or unsupported; it neither changes the general CLI nor verifies the report against its inputs. No additional model service is introduced, and the skill need not be used for direct command-line execution. Its helper is covered by deterministic tests; agent adherence and usability have not been evaluated, and neither the skill nor the helper is part of the proved core.

![From explicit inputs to scoped evidence and a separate decision policy. The dashed preparation step can use an adapter and optionally an agent skill; the computation does not depend on the skill. The strict policy shown is not the current general CLI verdict: a historical PASS with unsupported findings does not satisfy it. The policy applies only to the supplied scope and additionally needs input binding and required-claim enumeration in a production build gate.](figures/workflow-en.pdf){width=95%}

## 4. What the proof adds—and where it stops

Selected executable functions have machine-checked equivalence theorems in Lean 4.36.0, without Mathlib. In particular, the fast exon traversal agrees with a positional specification, a minus-strand CDS has the specified reverse-complement sequence, and a residue computed from its codon agrees with translation of the complete CDS. Further theorems specify reference-residue, gene-base, genome-base and supported VCF comparisons, GFF phases and genetic-code relationships. The axiom audit records the dependencies of each audited theorem; the selected comparison core uses `propext` and, for some results, `Quot.sound`. The separately audited auxiliary theorem `RefCheck.Allele.same_iff` also uses `Classical.choice`. No audited theorem depends on `sorryAx` or `Lean.ofReduceBool`; no `sorry` or `native_decide` is used in these audited proofs.

This is a bounded guarantee: it connects executable comparisons to their mathematical specifications under their stated assumptions. It is **not** a proof of the whole application. Format parsers, source retrieval, fixture extraction, adapters, annotation, alignment, coverage aggregation and report production remain outside the selected proved core. The kernel/compiler and external decompression also belong to the trusted execution environment. Tests and deliberately inconsistent inputs are necessary even with the proofs.

The contribution is therefore not a new definition of biological correctness. It is an executable, specified consistency layer accompanied by evidence of what it actually checked.

## 5. Beyond the introductory cases

Detailed counts, unsupported categories, provenance and timings are provided in the supplementary text and recorded reports. The datasets have different units and scopes; their counts must not be pooled into a clinical performance measure.

### 5.1. What a reader can check independently

Results below differ in how far an outside reader can go without us. We state the class for each rather than presenting them as one body of evidence.

| Class | What it takes | Results in this class |
|---|---|---|
| **A. Self-contained in the revision-3 source archive** | Python 3 and the pinned Lean toolchain; no biological downloads (`bcftools` only for the Section 7 rerun) | Lean build and a fresh axiom audit; self-contained tests; the three Alternaria cases and the four partial-CDS cases, with their controls; the H277/H278 alignment evidence; the tool comparison of Section 7 |
| **B. Historical checks of public-source data; incomplete rerun bundle** | Pinned source identifiers and hashes are retained, but acquisition, subset reconstruction or adapters may require additional work | WHO 2023 against H37Rv; the Napier barcode against MTBCA and H37Rv; the reference-difference table; the AMRFinderPlus reference-residue assertions |
| **C. Recorded but not independently reproducible** | Not available outside the project | Curated Agro and panel source packages, internal build and deployment acceptance runs, container images |

: Reproducibility classes for the results reported here, and what an outside reader needs in order to repeat each.

Class A is the primary reproducible evidence for the software claims. Its revision-3 bundle is archived on Zenodo as a linked new version; the partial-CDS example and the tool comparison are not contained in the earlier public releases. Class B retains historical results, accessions, versions and input hashes, but public availability of a source alone does not make the archived calculation end-to-end reproducible. In particular, consumer-specific subset selection and some adapters are not supplied. Class C records are contextual observations, not independently checkable support for the software claims. None of these classes is an independent replication by another group.

### 5.2. Public catalogue checks

**Tuberculosis.** Against H37Rv, the WHO 2023 catalogue [5] produced 100,456 successful supported checks and no mismatches. The historical CLI report says PASS but also records 210 unsupported descriptions and 48,739 unsupported VCF indels: this is not complete validation of that catalogue, and still less an assessment of its clinical use. Circular topology must be explicit for the `dnaA` promoter near the chromosome origin.

For the Napier barcode [6], all 421 reference bases agreed with the ancestral MTBCA reference. Of 421 residue assertions, 419 resolved and agreed; two lacked a matching CDS in the supplied annotation, so the result remained INCOMPLETE. Applying the same barcode assertions to H37Rv produced six base-level mismatches where H37Rv carries the catalogue alternative. The corresponding residue checks still agreed because the substitutions are synonymous. Protein checks alone would miss this incompatibility.

**AMRFinderPlus and consumer references.** All 1,315 reference-residue assertions for the 15 organism groups used by a bacterial antimicrobial-resistance analysis workflow (archived panel snapshot identified in Supplementary Methods S2) agreed with proteins from the same database snapshot, 2026-08-07.1 [7]; the database is public, but the consumer-specific assertion selection and its extraction adapter are not a complete public rerun bundle, so this is a historical class B result. An initial set of 28 apparent disagreements was caused by our adapter taking numbers from names rather than the database's `mutation_position` field. We classify these as an adapter defect, not errors in AMRFinderPlus. Separately, alignment-based comparison with 17 consumer panel genomes found 72 differences among 1,542 comparable positions; 31 panel residues equalled the catalogue alternative. That panel is class C: it is not redistributed, the comparison depends on orthologue selection and alignment outside the proved core, and in that workflow the panel serves species assignment rather than point-mutation calling, so these differences do not establish a calling error in it.

**Incomplete annotation.** Rice-pathogen marker checks gave 29 successful checks but INCOMPLETE because a supplied locus lacked CDS annotation. A suspected Bos1 length error disappeared after examining the complete spliced CDS rather than one exon. Neither case establishes gene absence or a defective biological reference.

## 6. Where to place the check in a workflow

The checks above are most useful before something is built from them. One location is **before constructing a derived resource**, such as a graph or an index that fixes a coordinate anchor: an assertion that disagrees with its reference is cheaper to find before the derived structure exists than after. A second is **before packaging an executable analysis** as a versioned package in which code and a knowledge snapshot are fixed together. In a *P. aeruginosa* resistance-mechanism workflow, the pre-build step regenerates assertions from the inputs to be packaged, compares them with the evidence and checks database bytes against the audited snapshot, which reduces the risk that an old report is attached to changed inputs. The two downy-mildew packages of Section 2.4 use the same arrangement, with the partial-CDS exclusions recorded explicitly. Such a gate is an implemented integration in selected workflows, not a universal property of every package; the gate scripts live in the respective private repositories and are class C evidence.

The checker is distributed as a versioned release offering marker, genomic, supported WHO, explicit protein-residue, byte-integrity and explicit demonstration modes. The packaging wrapper binds declared files to SHA-256, enumerates input assertions and computes a strict scoped verdict: missing or unsupported checks and empty assertion tables cannot yield PASS, while the original generic CLI verdict remains visible in the raw report. These wrapper policies and parsers are tested, not part of the proved comparison core. Internal build-and-deployment acceptance runs are recorded in the archive (Supplementary Methods S6) and are deliberately **not** used here as evidence for any claim about the checker's correctness; nothing in this manuscript depends on a reader trusting them.

The independently inspectable support for the software claims is the class A source bundle: selected proofs, their audit and self-contained examples with controls. Class B reports provide historical context; class C deployment records are not needed to run or evaluate those examples.

Checks of database hashes, taxonomic-database completeness, primer matching or mapping coverage should keep their own names. Calling every preflight check “RefCheck” would blur the distinction between sequence-assertion consistency, byte integrity and assay validation.

## 7. Comparison with existing tools

Reference-aware variant validation is established practice. Mutalyzer validates HGVS descriptions and supports batch processing, programmatic interfaces and local deployment [8]. VariantValidator validates and maps sequence-variation descriptions [9]. We do not claim that such tools only handle one input or can only run online. `bcftools norm --check-ref` supplies a standard check of VCF REF against a FASTA [10]. Those tools should remain appropriate choices for the problems they cover.

To establish what each tool is able to examine, we ran all of them on the same portable fixtures, confining the comparison to one question: if a catalogue's residue numbering is offset by one from the reference a consumer holds, which tools can see it? Versions were RefCheck 0.3.1, `bcftools` 1.17 (htslib 1.17), Mutalyzer 3.2.0.dev0 (API 2.2) and the LOVD syntax checker 1.1.2 reached through the VariantValidator REST interface. A tool that cannot accept an input is out of scope for that input, which is not the same as being wrong; none of the results below shows any tool returning an incorrect answer about the reference state it was asked to check. The one output beyond that question, a protein consequence returned alongside a normalised description, is described separately.

For the *Alternaria* fixture gene we enumerated **all 306 adjacent codon pairs**—an exhaustive census with no case selection—and encoded, for each, the assertion a consumer would make if the catalogue's numbering ran one residue ahead. `bcftools norm --check-ref` flags 223 of these as `REF_MISMATCH` and **does not flag 83 (27.1 %)**; for 71 of the 83 the residue itself differs, so the shift is invisible to a base-level check while a residue-level comparison still sees it, and for the remaining 13 (4.2 %) the residue is unchanged and the shift is invisible to both. A strict rerun of the first unflagged record returns exit code 0 with no reported mismatch, so the silent pass is confirmed and not merely an absent warning. The cause is structural rather than a defect: a codon is three bases, a substitution names one, and when the neighbouring codon shares that base the REF comparison succeeds although the residue assertion is false. The proportion depends on each gene's composition and is not pooled—three genes are not a sample of genes—but two independent checks give 49/155 (31.6 %) and 64/218 (29.4 %) on the two *cox1* records. The deeper point is the input contract: to pose the question to `--check-ref` at all, the genomic coordinate must already exist, and for this gene deriving it requires the minus strand, four CDS exons and their phases—precisely the computation whose failure produces the shift. There is no field in which “the reference residue at position 278 is His” can be stated.

The partial-CDS limitation of Section 2.4 also appears, independently, outside our implementation. For KJ654046.1, whose CDS is annotated `codon_start=2`, we submitted two mutually exclusive descriptions differing only in the base asserted at `c.4`. Mutalyzer accepted the one implied by an origin at record base 1 and rejected the alternative with `ESEQUENCEMISMATCH`, which identifies the origin unambiguously: the `c.` coordinate is counted from the first base of the record and `codon_start=2` is not applied. The protein consequence returned for the accepted description, `p.(Ser2_Ser220delinsThr)`, correspondingly does not agree with the record's own annotated translation, whose second residue is His. Its `Ser2` is the residue encoded by record bases 4–6, so the consequence is computed in the frame that starts at record base 1, where the record's own sequence reads `KS*` (lysine, serine, then a stop codon) and the annotated protein is not encoded. For both records the service reports that no exon features were found and the entire transcript was assumed to be one exon. It returns `p.?` for a substitution at `c.1`, as for any change to the initiation codon; this is not a partial-CDS safeguard, and the substitution at `c.4` receives a definite consequence. That an independent implementation meets the same `codon_start` offset indicates a property of the partial-CDS interface rather than a quirk of one checker.

VariantValidator returned `flag: warning` for both accessions and states its scope explicitly: “Currently, variant descriptions using QB299683.1 are not yet supported. This does not necessarily mean the description is not valid according to the HGVS nomenclature. Supported reference sequence IDs are from NCBI Refseq, Ensembl, and LRG.” This is a correctly declared boundary. The substantive difference is not which accessions are supported but that a consumer's reference need not have an accession at all: an assembly window carrying a `miniprot` annotation, a filtered GFF or a locally assembled genome has no input slot in a hosted service that retrieves its reference by identifier.

AMRFinderPlus also performs extensive source curation [7]; agreement with its own protein references is a useful control, not evidence that RefCheck discovers errors overlooked by its curators. The consumer-reference question is distinct from source curation.

What RefCheck adds is therefore the combination of an organism-independent explicit-input contract over the consumer's own files, residue-, codon-, strand- and frame-level comparison with selected proved executable cores, per-check coverage evidence that keeps unsupported cases separate from passes, negative controls, and a non-zero exit that can gate a build before a derived resource or package is constructed. We make no “first” claim and no claim of superiority: these measurements compare the questions each tool can be asked, not accuracy against a phenotype, and sensitivity, specificity and clinical performance were not measured. The protocol, runner and recorded outputs, including the verbatim service replies, accompany the release (Supplementary Methods S7).

## 8. Reproducibility and limitations

The smallest complete experiment needs Python 3, the pinned Lean toolchain and no biological database download. From the supplied `refcheck/` directory:

```bash
lake build
lake env lean Audit.lean
python3 -I -B examples/alternaria/run.py --out out/alternaria-demo
python3 -I -B examples/partial_cds/run.py --out out/partial-cds-demo
```

Each output directory must not already exist. After the toolchain has been obtained and the checker built, both examples need no network. Expected outcomes are recorded beside the inputs: PASS with 9 checks, MISMATCH on the marker number and INCOMPLETE with 2 missing findings for Alternaria; PASS with 2 and 1 checks, the `Asn1`/`Lys1` frame diagnostic and the rejected wrong base for the partial-CDS cases. Nonzero exit codes in the deliberately failing cases are expected, and each runner succeeds only when the cause agrees as well as the count. The runners record exact case inputs, unmodified JSON/TSV reports, commands, toolchain, binary/source hashes and the excluded scope. File hashes bind evidence to bytes; they do not authenticate the source or prove biological truth.

The source-and-materials archive of this revision is publicly deposited at **[doi:10.5281/zenodo.25251036](https://doi.org/10.5281/zenodo.25251036)** [12], as a linked new version of the preceding records, to which the concept DOI [10.5281/zenodo.24834307](https://doi.org/10.5281/zenodo.24834307) resolves; the earlier version DOIs continue to identify revisions 1 and 2, which contain neither the tool comparison nor these revised PDFs. The description below refers to the revision-3 bundle, not to the contents of the earlier deposits. The checker source is additionally a public repository, [github.com/onsiteseq/refcheck](https://github.com/onsiteseq/refcheck), tagged `v0.3.1`. It includes RU/EN manuscript sources and PDFs, supplementary methods/results, the bilingual workflow figure and its source, selected checker source and proofs, tests, both example fixtures with their public-record provenance, recorded evidence and the optional instruction skill. `MANIFEST.sha256` inventories included bytes; `SNAPSHOT.json` records the exact source snapshot; `VALIDATION/` contains preparation logs, and `reproduce.sh` builds and runs the self-contained examples and tests after extraction. Citation/deposit metadata carry the author's affiliation, ORCID and correspondence address. The package deliberately excludes full genomes, database snapshots, reads and unrelated legacy experiments. Botrytis/Phytophthora, the downy-mildew packages and the larger datasets have report evidence but require their separately obtained pinned inputs for a complete rerun, as Section 5.1 states. Archive integrity verification is not the same as rerunning every dataset. Original software is licensed under BSD-3-Clause; the original manuscripts, figures, prose and report contributions under CC BY 4.0. Third-party material retains its own terms and attribution, as detailed in the archive's `RIGHTS.md`. The archival record identified by the DOI above is the citable object for this work.

Remaining limitations include the general CLI's unsupported/PASS aggregation; no handling of the `codon_start` offset of a partial CDS in the genomic path, as Section 2.4 shows; incomplete support for multi-base edits and indels; dependence on correct parsers and annotations; no automatic reference selection or cross-assembly liftover; and lack of an independent phenotyped benchmark. The small controls measure detection of constructed inconsistencies, not sensitivity, specificity or predictive value in field or clinical samples.

## 9. Conclusion

The useful question is not “is this reference popular?” or “is this mutation name familiar?”, but “does this particular assertion agree with these particular files?” Alternaria makes the numbering question visible, Botrytis separates a reference allele from a wild-type baseline, Phytophthora makes strand conventions explicit, and the partial *cox1* CDS shows the checker reaching its own limit and recording that fact instead of hiding it. RefCheck supplies a bounded, inspectable check at that interface. Its results are most useful when their scope, missing evidence and unsupported cases travel with the successful checks.

## Data and code availability

The checker source is a public repository: [github.com/onsiteseq/refcheck](https://github.com/onsiteseq/refcheck), tagged `v0.3.1`, BSD-3-Clause. The source-and-materials archive of this revision is public on Zenodo as [doi:10.5281/zenodo.25251036](https://doi.org/10.5281/zenodo.25251036) [12], deposited as a linked new version of the preceding releases, which remain unchanged and available. It includes the partial-CDS example, this manuscript, selected Lean proofs, tests, both portable fixtures, the Section 7 comparison protocol with its runner and recorded outputs, the optional skill and historical reports. An earlier version DOI must not be read as containing those additions. The archive contains a file manifest, source hashes, preparation logs and `reproduce.sh`; it does not bundle the Lean toolchain or all historical external datasets. The partial-CDS fixture redistributes two complete short public GenBank records, QB299683.1 and KJ654046.1, unmodified and with their accession.version, so that case can be rechecked directly against NCBI. Main-text Figure 1 and its source are included. Supplementary Methods S1–S7 accompany this manuscript. External accession/version identifiers and their input hashes are provided in the archive and supplementary text. Original software is BSD-3-Clause; original manuscript, figures and prose/report contributions are CC BY 4.0, with third-party exceptions described in `RIGHTS.md`.

## Study materials and ethics scope

These analyses use published reference sequences, public catalogue assertions, curated annotations and deliberately constructed inconsistency controls. They involve no human participants, no recruitment, no identifiable patient records, no clinical specimens and no animal experiments, and no institutional ethics approval or exemption is claimed. No patient records, clinical specimens or sensitive datasets were used in these analyses or included in the source archive. As stated in *Scope and intended use*, the results are statements about agreement between files and must not be used to guide the treatment of any patient or the management of any crop. Earlier CIViC/BRCA/MAVISp replay materials are outside this study and are not redistributed in the Zenodo package.

## Authorship

Roman Anatolyevich Gorbenko is the sole author of this work.

## Funding

This work received no grant funding.

## Competing interests

Roman Anatolyevich Gorbenko is the founder of OnSiteSeq, a commercial platform that packages bioinformatics analyses and in which the software described here is used. The checker itself is released as open-source software under BSD-3-Clause, and the archived release cited above is openly available.

## Use of AI-assisted tools

Claude Code was used to assist with software development, testing, manuscript drafting and English–Russian translation. This assistance is distinct from the optional RefCheck instruction skill in Section 3.2: the executable checker does not require an LLM service. Automated assistance is not evidence of biological correctness and does not extend the scope of the Lean proofs. Responsibility for the submitted work remains with its human author; the tool is not an author.

## References

1. Mallik I., Arabiat S., Pasche J. S., Bolton M. D., Patel J. S., Gudmestad N. C. Molecular characterization and detection of mutations associated with resistance to succinate dehydrogenase-inhibiting fungicides in *Alternaria solani*. *Phytopathology*. 2014;104:40–49. [doi:10.1094/PHYTO-02-13-0041-R](https://doi.org/10.1094/PHYTO-02-13-0041-R). Curated package 0.1.0 uses NCBI GCA_002952155.1, CP022030.1; source commit and hashes are in `examples/alternaria/fixture/provenance.json`. H277/H278 correspondence is a curated input, not a new homology result.
2. Banno S., Fukumori F., Ichiishi A., Okada K., Uekusa H., Kimura M., Fujimura M. Genotyping of benzimidazole-resistant and dicarboximide-resistant mutations in *Botrytis cinerea* using real-time polymerase chain reaction assays. *Phytopathology*. 2008;98:397–404. [doi:10.1094/PHYTO-98-4-0397](https://doi.org/10.1094/PHYTO-98-4-0397). Curated package 0.1.0 uses B05.10 GCF_000143535.2; input hashes are in `results/agro_publication_20261204/evidence.json`.
3. Randall E., Young V., Sierotzki H., Scalliet G., Birch P. R. J., Cooke D. E. L., Csukai M., Whisson S. C. Sequence diversity in the large subunit of RNA polymerase I contributes to Mefenoxam insensitivity in *Phytophthora infestans*. *Molecular Plant Pathology*. 2014;15(7):664–676. [doi:10.1111/mpp.12124](https://doi.org/10.1111/mpp.12124). Curated package 0.1.0 uses DS028121.1 and protein EEY66296.1.
4. Matson M. E. H., Small I. M., Fry W. E., Judelson H. S. Metalaxyl Resistance in *Phytophthora infestans*: Assessing Role of RPA190 Gene and Diversity Within Clonal Lineages. *Phytopathology*. 2015;105(12):1594–1600. [doi:10.1094/PHYTO-05-15-0129-R](https://doi.org/10.1094/PHYTO-05-15-0129-R).
5. World Health Organization. *Catalogue of mutations in Mycobacterium tuberculosis complex and their association with drug resistance*. 2nd edition, 2023. [WHO record](https://www.who.int/publications/i/item/9789240082410).
6. Napier G. et al. Robust barcoding and identification of *Mycobacterium tuberculosis* lineages for epidemiological and clinical studies. *Genome Medicine*. 2020;12:114. [doi:10.1186/s13073-020-00817-3](https://doi.org/10.1186/s13073-020-00817-3).
7. Feldgarden M., Brover V., Fedorov B., Haft D. H., Prasad A. B., Klimke W. Curation of the AMRFinderPlus databases: applications, functionality and impact. *Microbial Genomics*. 2022;8(6):000832. [doi:10.1099/mgen.0.000832](https://doi.org/10.1099/mgen.0.000832).
8. Lefter M., Vis J. K., Vermaat M., den Dunnen J. T., Taschner P. E. M., Laros J. F. J. Mutalyzer 2: next generation HGVS nomenclature checker. *Bioinformatics*. 2021;37:2811–2817. [doi:10.1093/bioinformatics/btab051](https://doi.org/10.1093/bioinformatics/btab051).
9. Freeman P. J. et al. VariantValidator: Accurate validation, mapping, and formatting of sequence variation descriptions. *Human Mutation*. 2018;39(1):61–68. [doi:10.1002/humu.23348](https://doi.org/10.1002/humu.23348).
10. Danecek P. et al. Twelve years of SAMtools and BCFtools. *GigaScience*. 2021;10(2):giab008. [doi:10.1093/gigascience/giab008](https://doi.org/10.1093/gigascience/giab008).
11. HKU-BAL. *Clair-skills: agent skill for Clair-family variant callers*. Source repository, accessed 4 December 2026. [github.com/HKU-BAL/Clair-skills](https://github.com/HKU-BAL/Clair-skills). Cited for the instruction/reference/template organization, not as validation of the RefCheck skill.
12. Gorbenko R. A. *RefCheck: checking mutation catalogues against the references that pipelines actually use*, version 0.3.1. Zenodo, 2026. [doi:10.5281/zenodo.25251036](https://doi.org/10.5281/zenodo.25251036). Source-and-materials release for this revision; the concept DOI [doi:10.5281/zenodo.24834307](https://doi.org/10.5281/zenodo.24834307) resolves to the latest version, and revisions 1 and 2 remain citable as [doi:10.5281/zenodo.24843480](https://doi.org/10.5281/zenodo.24843480) and [doi:10.5281/zenodo.25126929](https://doi.org/10.5281/zenodo.25126929).
13. National Center for Biotechnology Information. GenBank records [QB299683.1](https://www.ncbi.nlm.nih.gov/nuccore/QB299683.1) (*Plasmopara halstedii* *cox1*, partial cds, `codon_start=1`) and [KJ654046.1](https://www.ncbi.nlm.nih.gov/nuccore/KJ654046.1) (*Peronospora destructor* *cox1*, partial cds, `codon_start=2`), retrieved directly from NCBI EFetch on 8 December 2026. GenBank responses are redistributed unmodified in `examples/partial_cds/fixture/`; cited as the inputs of Section 2.4, not as validation of their annotation.
