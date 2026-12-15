# RefCheck in five minutes: one marker, two coordinate systems

**Question:** does a catalogue entry agree with the reference sequence and annotation that we will actually use?

This is a real *Alternaria solani* SdhB example, not a fabricated DNA sequence. The source pack records the same relevant histidine as **H277 in NL03003** and **H278 in a literature reference**. Both names can be legitimate in their own reference systems. Copying H278Y into NL03003 coordinates without converting the numbering is inconsistent.

RefCheck does **not** decide whether an isolate is fungicide-resistant. It checks the supplied sequence-level statements before a downstream analysis uses them.

[Русская версия](README.ru.md) · [Provenance](fixture/provenance.json) · [Generic input contract](../../docs/input-contract.md)

## Run it

From the `refcheck/` directory, with the pinned Lean toolchain and Python 3 installed:

```bash
lake build
python3 -I examples/alternaria/run.py --out out/alternaria-demo
```

Use a new output directory on each run. The runner refuses to overwrite existing results.
The first build needs the Lean toolchain; after it is installed/built, the example runs without network access. No Agro repository, reads, full genome, conda or BLAST is needed.

Expected output:

```text
correct: PASS (exit 0), ok=9, mismatch=0, not_found=0
wrong_number: MISMATCH (exit 1), ok=8, mismatch=1, not_found=0
missing_annotation: INCOMPLETE (exit 3), ok=0, mismatch=0, not_found=2
```

The negative cases are successful demonstrations: the **runner** exits 0 only when the checker returns the expected verdict and cause for every case. The checker itself exits 1 on mismatch and 3 on incomplete input.

## What happened?

| Case | What we supplied | What the checker established |
|---|---|---|
| `correct` | H277Y, the pinned reference window, four CDS exons on the minus strand | Nine checks agree: CDS integrity, exon phases, marker name/number, reference and alternative codons/residues, and the changed-base coordinate. |
| `wrong_number` | The identical sequence, annotation and coordinates; **only** `marker=H277Y` changed to `H278Y` | `marker_number`: expected **278**, observed **277** from the supplied CDS coordinates. The catalogue name and its coordinate disagree. This is an injected error, not an error in the source paper. |
| `missing_annotation` | The correct marker and sequence, but CDS/GFF deliberately removed | No CDS can be resolved: `INCOMPLETE`. RefCheck cannot establish whether the marker is consistent. This is not evidence that the biological gene is absent. |

To see the mistake directly, open `out/alternaria-demo/reports/wrong_number/findings.tsv`. The row has `kind=marker_number`, `status=mismatch`, `expected=278`, `observed=277`.

The runner changes a single field on a **copy** of `fixture/markers.tsv`:

```text
AsSdhB  H277Y  93  93  CAC  TAC  H  Y
        ↓
AsSdhB  H278Y  93  93  CAC  TAC  H  Y
```

Tabs are used in the actual TSV. Nothing is changed in the source pack. The 1,083-base window includes introns; RefCheck uses the annotation rather than assuming codons are consecutive genome triplets. Window positions equal original genomic positions minus 1,345,474 plus one; source coordinates and hashes are recorded in the provenance file.

## What is—and is not—proved?

The compiled Lean checker executes the comparisons. Selected core functions have machine-checked equivalence theorems. That is **not** a proof of the complete pipeline, parser, source annotation, literature alignment, or report aggregation.

A PASS here means **these nine supported checks for this marker agree with these supplied files**. It does not prove:

- a resistance phenotype or a treatment recommendation;
- that H277 and H278 are homologous across references (that correspondence is supplied by the curated pack);
- that miniprot's gene model is biologically correct;
- that a sample contains *A. solani* or carries an allele;
- that all markers or all possible variant types were checked.

In other CLI modes the current top-level verdict can be PASS even when `unsupported` findings exist. **Read the coverage counts, not just the verdict.** This example's runner explicitly rejects unsupported findings; it does not silently strengthen the general CLI's guarantee.

## Evidence, not just a screenshot

The run writes:

- `cases/`: exact inputs for each case;
- `reports/`: the checker's unedited TSV/JSON and stdout/stderr;
- `evidence.json`: commands, expected/observed verdicts, input/report hashes, checker binary hash, Lean-source hashes, toolchain, scope and evidence categories;
- `EXPLANATION.txt`: a short human-readable interpretation.

`recorded/` contains one actual run. Another output directory should produce identical files with the same binary and sources. A different compiler/build may produce a different binary hash even when biological findings agree.

Categories are kept separate: the source pack's reference-numbering difference; our deliberately injected bad name; the deliberately missing annotation; and adapter/integrity failures (which are not biological mismatches).

## Reconstruct the small fixture (optional)

A user running the demo does not need the original pack. To audit the extraction, obtain the pinned source pack and run:

```bash
python3 -I examples/alternaria/build_fixture.py \
  --pack /path/to/onsiteseq_agro/packs/alternaria_solani \
  --out out/reconstructed-alternaria-fixture
```

The extractor verifies pinned source hashes, slices a chromosome window and subtracts a coordinate offset. It does not translate or decide whether claims are correct. Compare the generated FASTA, GFF, TSV and provenance with `fixture/`. Extraction and annotation are outside the proven core.

Reference data originate from NCBI assembly **GCA_002952155.1**, chromosome **CP022030.1**. The source pack's BSD-3-Clause license is retained in [SOURCE_LICENSE.txt](SOURCE_LICENSE.txt); it does not relicense NCBI records or the cited papers. No patient data are included. This repository is not a public release/DOI merely because the example is present.
