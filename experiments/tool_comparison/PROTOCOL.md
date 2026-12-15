# Tool comparison protocol: what a reference-state check can and cannot see

Written after exploratory runs against the three tools, before the census reported in
`results/tool_comparison/` was computed. The census is deterministic and exhaustive over a
fixed sequence, so there is no cohort selection and no stopping rule to pre-register: every
adjacent codon pair of the fixture gene is included, and the per-position verdicts of all
tools are recorded, not a selected subset. This is a comparison of what each tool is able to
examine, not a benchmark of accuracy against a phenotype.

## Question

A catalogue asserts a reference state at a protein position. A consumer applies that
assertion to the reference files it actually holds. If the consumer's numbering is offset by
one residue from the catalogue's, which tools can see it?

The comparison is confined to this question. None of the tools is being asked to interpret a
variant, predict a phenotype, or choose a reference.

## Tools and versions

| Tool | Version | How invoked | Question it answers |
|---|---|---|---|
| RefCheck | 0.3.1 | local binary from `lake build` | does this assertion agree with this FASTA and this GFF? |
| `bcftools norm --check-ref` | 1.17 (htslib 1.17) | local | does the VCF REF base equal the FASTA base at this genomic position? |
| Mutalyzer 3 | 3.2.0.dev0, API 2.2 | `https://mutalyzer.nl/api/normalize/{description}` | is this HGVS description valid against the retrieved reference? |
| VariantValidator | LOVD syntax checker 1.1.2 via REST | `https://rest.variantvalidator.org/` | is this HGVS description valid and mappable? |

Network services are queried only under `--online`; their replies are recorded verbatim so the
comparison can be reread without repeating the queries. A service's answer is a statement about
its own supported scope at the time of the query, not a defect.

## Inputs

The portable fixtures already in this repository, so a reader reruns the comparison without
obtaining anything:

- `examples/alternaria/fixture/` — `reference.fasta` (1083 bp window of CP022030.1) and
  `annotation.gff` (four CDS exons, minus strand, phases 0/2/2/0), giving a 921 bp spliced CDS
  and a 307-residue protein.
- `examples/partial_cds/fixture/` — GenBank records QB299683.1 (`codon_start=1`) and
  KJ654046.1 (`codon_start=2`), both annotated `cox1` partial CDS.

Input bytes are hashed with SHA-256 into the evidence record.

## Measurements

1. **Blind-spot census, exhaustive.** For every adjacent codon pair (p, p+1) of the fixture
   gene, construct the assertion a consumer would make if the catalogue's numbering were one
   residue ahead: the reference base at the first position of codon p, asserted at codon p+1.
   Encode each as one VCF record at the genomic coordinate of codon p+1 on the window, with the
   plus-strand REF base implied by the catalogue's codon. Run
   `bcftools norm --check-ref w` once over all records and count those it does not flag. In
   parallel, record whether the residue itself differs between p and p+1, which is what a
   residue-level comparison sees. Report both counts over the same denominator.
2. **Single-position confirmation.** For the first unflagged record in genomic order, rerun
   `bcftools norm --check-ref e` on that record alone and record the exit code, so the silent
   pass is confirmed by a strict run and not only by the absence of a warning line.
3. **Reading-frame origin of a partial CDS.** For KJ654046.1, whose annotated CDS carries
   `codon_start=2`, submit two mutually exclusive descriptions to Mutalyzer that differ only in
   the base asserted at `c.4`: the base found there if the coding frame starts at record base 1,
   and the base found there if it starts at base 2. Exactly one can be accepted; which one is
   accepted identifies the origin the service uses. Record the protein consequence it returns
   for both partial-CDS records.
4. **Declared scope of the hosted validators.** Submit the same two accessions to
   VariantValidator and record its reply verbatim, including any statement about which
   reference sequence identifiers it supports.
5. **RefCheck on the same inputs.** Run the recorded example runners and take their verdicts
   from the unmodified reports, not from a reimplementation inside this experiment.

## Reporting rules

Report counts, not a verdict alone. State for each tool the question it was asked and the
input it would need in order to be asked the question at all; a tool that cannot accept an
input is out of scope for that input, which is not the same as being wrong. Do not claim that
any tool is incorrect, superseded, or outperformed. Do not pool the census across genes: the
per-gene proportion depends on that gene's composition, and three genes are not a sample of
genes. Nothing here measures sensitivity, specificity, or clinical performance.
