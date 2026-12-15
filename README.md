# RefCheck

**Does this catalogue entry actually apply to the reference your pipeline loads?**

A mutation name is meaningful only relative to a sequence, an annotation and a
coordinate convention. Moving an entry from a publication or a database into a
pipeline can introduce an inconsistency even when neither source is wrong.
RefCheck checks that a catalogue assertion — a base, a codon, a residue, a
position — agrees with the reference files actually supplied, and reports what
it could *not* check rather than hiding it inside a verdict.

Selected comparison functions are proved in [Lean 4](https://lean-lang.org/).

## What it does not do

RefCheck is research-use software that compares supplied files. It does not
diagnose, does not predict phenotype, does not establish that a catalogue is
biologically correct, and does not inform treatment or product-use decisions.
A `PASS` means the supported comparisons agreed — not that the catalogue is
validated.

## One example, start to finish

In *Alternaria solani* the SdhB residue of interest is numbered **H277** in the
NL03003 reference and **H278** in the literature reference. Both can be right,
each in its own coordinate system. What happens if they are mixed?

```bash
lake build
python3 -I -B examples/alternaria/run.py --out out/alternaria-demo
```

| Input | Result |
|---|---|
| Unchanged: H277Y with NL03003 coordinates | `PASS`, 9 successful checks |
| Marker renamed H277Y → H278Y, coordinates untouched | `MISMATCH`: expected 278, observed 277 |
| CDS annotation removed from the GFF copy | `INCOMPLETE`: 2 `not_found`, no successful checks |

The second case is an **injected error**, not a discovery about a publication.
The third does not show that a gene is absent — it shows that the supplied
annotation is insufficient to answer.

## A limit the checker found in itself

```bash
python3 -I -B examples/partial_cds/run.py --out out/partial-cds-demo
```

Two public GenBank records of a partial *cox1* CDS are redistributed here
unmodified. One is annotated `codon_start=2`. The `genome` path does not carry
that qualifier into its locus model, so a residue assertion taken from the
annotated translation is compared in the wrong frame. The response was to
**exclude** the unsupported assertion, not to restate the expected residue as
whatever the tool computes. Excluding an unsupported assertion narrows what a
`PASS` promises; it does not widen it.

## What is proved, and what is not

```bash
lake build                      # compiles the checker and its parser tests
lake env lean Audit.lean        # prints axiom dependencies of the audited set
python3 -m pytest tests/        # Python-side tests
```

`Audit.lean` names the audited theorem set. No listed theorem depends on
`sorryAx` or `Lean.ofReduceBool`. The auxiliary theorem
`RefCheck.Allele.same_iff` depends on `propext`, `Classical.choice` and
`Quot.sound`; the other listed comparison theorems do not require
`Classical.choice`. This distinction is kept rather than describing the whole
audit as choice-free.

Parsers, report writers and packaging policy are **tested, not proved**. They
are outside the proved comparison core.

## Layout

| Path | Contents |
|---|---|
| `RefCheck/`, `*.lean` | checker core and its proofs |
| `examples/` | self-contained runnable cases with their fixtures |
| `tests/` | Python tests and `negative_controls.sh` |
| `results/` | recorded evidence for the reported runs |
| `experiments/` | historical portability experiments |
| `tools/` | adapters that turn third-party tables into claim files |
| `skills/` | optional instruction skill for agent use |
| `manuscript/` | manuscript sources, figures and the number-consistency check |
| `docs/` | input contract and field notes |

## How this compares with existing tools

Reference-aware validation is established practice, and the tools that do it
remain the right choice for the problems they cover. The difference is which
question can be asked, and of which files. `experiments/tool_comparison/` runs
RefCheck, `bcftools norm --check-ref`, Mutalyzer and VariantValidator on the
same portable fixtures and records the answers.

Enumerating **all 306 adjacent codon pairs** of the *Alternaria* fixture gene —
an exhaustive census, no case selection — a one-residue numbering offset goes
unflagged by a reference-base check in **83 cases (27.1 %)**, confirmed by a
strict rerun returning exit code 0; in 71 of those the residue itself differs,
so a residue-level comparison still sees it. The cause is structural rather
than a defect: a codon is three bases and a substitution names one. Two
independent *cox1* genes give 31.6 % and 29.4 %, so this follows from codon
composition rather than from this fixture.

A discriminating test shows Mutalyzer counting the coding coordinate of the
partial CDS `KJ654046.1` from the first base of the record, not applying its
`codon_start=2`; the same offset the checker found in itself therefore also
appears in an independent implementation. No tool here is shown returning a
wrong answer to the question put to it, and no superiority is claimed:
sensitivity, specificity and clinical performance were not measured.

```bash
python3 -I experiments/tool_comparison/run.py --out out/tool-comparison \
  --bcftools "$(command -v bcftools)"      # add --online to requery the services
```

## Reproducing the reported numbers

`manuscript/check_numbers.py` re-derives the numbers quoted in the manuscript
from the recorded reports and fails on any disagreement.
`tests/negative_controls.sh` runs 23 scenarios — positive, incomplete and
deliberately inconsistent — but needs externally pinned tuberculosis and rice
inputs, which are not redistributed here. Without them the Alternaria and
partial-CDS examples and the Python tests still run end to end.

Larger historical checks (the WHO tuberculosis catalogue, a lineage barcode
against H37Rv, AMRFinderPlus reference residues) are reported with input
identifiers and hashes in `results/`, not as a complete rerun bundle. Retaining
a report does not make its inputs independently obtainable.

## Citation

Archived release, concept DOI (always resolves to the latest version):
[10.5281/zenodo.24834307](https://doi.org/10.5281/zenodo.24834307)

This version, `v0.3.1`, is archived as
[10.5281/zenodo.25251036](https://doi.org/10.5281/zenodo.25251036). The archive is the broader
object: it also carries the Cloud packaging directory and the deposit tooling, which this
repository does not distribute.

## Licence and third-party material

Original code is BSD-3-Clause; see `LICENSE`. The GenBank records under
`examples/partial_cds/fixture/` are unmodified public NCBI records, kept with
their `accession.version` so the case can be rechecked directly against NCBI.
Third-party tables referenced by `tools/` retain their own terms and are not
redistributed here.
