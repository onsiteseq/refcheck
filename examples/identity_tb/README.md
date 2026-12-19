# Sample identity: is sample *S* lineage *L*?

The other RefCheck modes compare a catalogue with a reference: the expected base, codon or residue
against the FASTA and annotation an analysis loads. None of them looks at the sample. A mislabelled
control strain, a swapped tube or a drifted line still gives PASS, because the reference has not changed.

`refcheck identity` checks a different statement: **sample *S* is lineage *L*.** The claim is compared
with a *fingerprint* of *L* (a list of positions and the bases *L* carries there), using read counts
from the sample at those positions. Thresholds are mandatory. A position that cannot be seen gives
`INCOMPLETE`, never a match and never a mismatch.

This example runs nine cases offline on real counts from two public *M. tuberculosis* ONT runs, with no
network after the build:

```bash
cd refcheck
lake build
python3 -I examples/identity_tb/run.py --out out/identity-demo
```

| Case | Counts | Claim | Outcome (0.4.0-dev0) |
|---|---|---|---|
| Positive | H37Rv, SRR33906923, ~39× | 4.9 | **MATCH**, exit 0: 3 of 3 defining markers, 418 of 418 markers concordant |
| Positive | Beijing isolate, SRR33884383, ~81× | 2.2.1.1 | **MATCH**, exit 0: 2 of 2 defining markers, 421 of 421 concordant |
| Broader claim | H37Rv | 4 (parent of 4.9) | **MATCH**, exit 0: also true. `also_match` names 4.9 |
| Control: swapped label | H37Rv | 2.2.1.1 | **MISMATCH**, exit 1: 31 discordant markers |
| Control: swapped label | Beijing isolate | 4.9 | **MISMATCH**, exit 1: 31 discordant markers |
| Control: closest sister | H37Rv | 4.9.1 | **MISMATCH**, exit 1: all 3 defining markers of 4.9.1 discordant |
| Control: mixture | both runs added, ~1:2 | 4.9 | **INCOMPLETE**, exit 3: 31 markers ambiguous (`mixed_signal`) |
| Control: too shallow | H37Rv counts ÷ 10, ~4× | 4.9 | **INCOMPLETE**, exit 3: 418 markers uncovered |
| Control: wrong contig name | H37Rv counts on `chr` | 4.9 | **INCOMPLETE**, exit 3: nothing observed, nothing decided |

All nine use one rule, declared in `run.py`: minimum depth 10, concordant from 80 % support,
discordant up to 20 %, at least 2 defining markers concordant, at most 1 discordant and 2 ambiguous
markers.

## Inputs

**Fingerprints** (`fingerprints.tsv`, one file may hold many lineages):

| Column | Meaning |
|---|---|
| `fingerprint` | lineage name, the value given to `--claim` |
| `marker` | label for the report |
| `contig`, `position` | 1-based position; the contig name must match the counts exactly |
| `base` | **the base the lineage carries**, A/C/G/T |
| `role` | `defining` or `background` |

The base is the lineage's own base, not "ref/alt relative to the reference". The reference can itself
carry a lineage variant: H37Rv *is* lineage 4.9, so a fingerprint written as "alt = variant" would
invert every call made against H37Rv. Negative control 21 in `tests/negative_controls.sh` writes the
ancestral base into the 4.9 fingerprint and gets `MISMATCH` on the defining markers.

A **defining** marker carries the base that sets *L* apart: *L* has it, other lineages do not. A
**background** marker carries a base *L* should share with others (the derived base of an ancestor,
the ancestral base of an unrelated branch). Background agreement says little, since any sample from
another branch can supply it, so `MATCH` requires agreement on **defining** markers.

**Counts** (`counts.tsv`): `contig`, `position`, `A`, `C`, `G`, `T`, the number of reads with each base.
Lines starting with `#` are comments; the adapter records its quality thresholds there. A
fingerprint position with no row counts as zero reads, and the finding carries `no_observation`.

## The rule is declared, never defaulted

| Option | Meaning | Here |
|---|---|---|
| `--min-depth N` | a marker with fewer reads is *uncovered* | 10 |
| `--min-support-pct P` | the expected base in at least P % of reads: *concordant* | 80 |
| `--max-support-pct Q` | the expected base in at most Q % of reads: *discordant* | 20 |
| `--min-defining K` | MATCH needs at least max(1, K) concordant defining markers | 2 |
| `--max-discordant D` | more than D discordant markers: MISMATCH | 1 |
| `--max-ambiguous M` | more than M ambiguous markers: no MATCH | 2 |

Leaving any option out, or giving `Q ≥ P` or `P > 100`, is an input error (exit 2). These are the
values of this example, not a recommendation: depth and support thresholds depend on the platform's
error rate, ploidy and the expected purity of the material, and the person making the claim states them.
The report repeats the rule in `summary.json`, so a verdict is never separated from what it assumed.

## How the verdict is reached

Each marker falls into exactly one class:

- **uncovered**: zero reads, or fewer than `--min-depth`. Zero reads is uncovered even with
  `--min-depth 0`;
- **concordant**: covered, and the expected base has at least P % of the reads;
- **discordant**: covered, and the expected base has at most Q % of the reads;
- **ambiguous**: covered, with support between Q and P.

Then, in this order:

1. more discordant markers than `--max-discordant`: **MISMATCH** (exit 1), however many agree;
2. ambiguous markers within `--max-ambiguous` and at least max(1, `--min-defining`) concordant defining
   markers: **MATCH** (exit 0);
3. otherwise **INCOMPLETE** (exit 3), with `reasons`: `mixed_signal` (too many ambiguous),
   `too_few_defining_concordant`, `fingerprint_not_found` (the claimed name is not in the file).

An uncovered marker never becomes discordant. Missing data cannot turn into evidence against the claim,
and it cannot turn into evidence for it.

## Reading the result

**`also_match`**. Every fingerprint in the file is evaluated with the same rule, and `fingerprints.tsv` in
the report lists them all. A lineage nested in another matches both, so H37Rv claimed as 4.9 lists 4,
and claimed as 4 lists 4.9. With the full set of 90 Napier 2020 fingerprints (`results/identity_tb/`),
H37Rv matches only 4 and 4.9, the Beijing isolate only 2, 2.2, 2.2.1 and 2.2.1.1, and the other
fingerprints give MISMATCH. Claim the most specific lineage you mean. Ancestors in `also_match` are
expected. A sister or unrelated lineage there means the fingerprints do not separate the two, and the
claim needs other evidence.

**Few defining markers**. The 2.2.1.1 fingerprint has two defining markers, exactly `--min-defining 2`.
With `--min-defining 3` it could never reach MATCH, only INCOMPLETE. The number of defining markers a
fingerprint has is a property of the fingerprint, and it limits what can be claimed with it.

**A mixture looks like this.** At the three defining markers of 4.9 the mixed counts carry the 4.9 base
in 50 of 122, 43 of 138 and 51 of 124 reads: neither ≥ 80 % nor ≤ 20 %. Nothing in the file matches.
Contamination, a mixed culture or two tubes pooled give this signature, and it is reported rather than
resolved.

**Wrong contig name.** Counts on `chr` against a fingerprint on `NC_000962.3` leave every marker uncovered
with `no_observation`. RefCheck does not guess that two names mean the same sequence.

## Outputs

- `findings.tsv`: one row per marker of the claimed fingerprint: position, role, expected base,
  `A C G T`, depth, class, `no_observation` if there was no row;
- `fingerprints.tsv`: every fingerprint in the file with its counts by class and its verdict;
- `summary.json`: claim, verdict, reasons, the declared rule, counts by class, `also_match`, the list of
  proved properties and the trusted base.

## Producing the inputs

For *M. tuberculosis* the repository carries two small adapters:

- `tools/tb_barcode_to_fingerprints.py napier2020_barcode.tsv NC_000962.3 > fingerprints.tsv` builds
  a fingerprint for every lineage in the Napier 2020 barcode from the lineage hierarchy alone. A
  lineage's own markers are `defining` with the derived base. An ancestor's markers are `background`
  with the derived base. A descendant's markers are left out, since inside *L* they can be either base.
  Every other marker is `background` with the ancestral base.
- `tools/pileup_counts.py --bam S.bam --fasta REF.fasta --fingerprints fingerprints.tsv --min-mapq 20
  --min-baseq 10 > counts.tsv` runs `samtools mpileup` at the fingerprint positions and counts bases. It
  writes its thresholds into the header.

The counts in `tests/fixtures/identity/` came from reads downloaded from ENA (MD5 checked against the
file report), aligned with minimap2 2.31 (`-ax map-ont`) to NC_000962.3 and counted with samtools 1.25.
`results/identity_tb/inputs.sha256` records the hash of every read file, BAM, reference and barcode.
The fixture fingerprints are the four-lineage subset (4, 4.9, 4.9.1, 2.2.1.1) of the full 90-lineage set
there, and `run.py` checks that.

For another organism, write the fingerprint yourself in the format above. The checker is not specific to
tuberculosis. Only these two adapters are.

## What is proved, and what is not

Proved in `RefCheck/Identity.lean` and listed in `Audit.lean` (no `sorry`, no `Classical.choice`):

| Theorem | Statement |
|---|---|
| `classify_concordant_iff`, `classify_discordant_iff`, `classify_ambiguous_iff`, `classify_uncovered_iff` | each class holds exactly under the inequality above |
| `tally_partition` | every marker is in exactly one class |
| `verdict_mismatch_iff` | MISMATCH ⇔ more discordant markers than declared |
| `verdict_match_iff` | MATCH ⇔ discordant and ambiguous within limits and ≥ max(1, K) defining concordant |
| `verdict_match_has_defining_evidence` | every MATCH rests on at least one covered, concordant defining marker |
| `verdict_empty` | an empty fingerprint is INCOMPLETE |
| `uncovered_never_discordant` | an uncovered marker is never discordant |

**Trusted, not proved:** the base counts (alignment and pileup are done by an external adapter), the
correctness and origin of the fingerprint, TSV parsing, and the Lean kernel and compiler. `MATCH` means
that the data agree with the declared fingerprint under the declared rule. It is not proof of where a
sample came from.

## Scope

Two public ONT runs of one species, four fingerprints in the fixture and 90 in `results/identity_tb/`.
This example shows the decision rule and its controls on real counts. It is not a benchmark of lineage
typing. The lineage of SRR33884383 was named 2.2.1.1 by the tuberculosis capsule, which uses the same
barcode, so its MATCH checks the rule, not the lineage independently. No drug resistance, phenotype or
clinical meaning is established here.

Not covered and not tested: RNA-seq counts, where a base that is not expressed is invisible (it will be
uncovered, so INCOMPLETE, not MISMATCH), allele-specific expression can look like a mixture, and RNA
editing sites must be left out of a fingerprint. Also untested: diploid or polyploid samples, whose
heterozygous markers fall between the thresholds, and cell-line authentication, which in practice uses
STR profiles RefCheck does not read.

The mode is in the 0.4.0-dev0 checker. The published Cloud capsule CAPS-2026-00108 is still 0.3.1.

`recorded/` holds the reports and `evidence.json` from an actual run. `tests/test_identity_example.py`
reruns the example and compares the result with it.
