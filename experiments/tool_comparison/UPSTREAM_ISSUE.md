# Upstream report to Mutalyzer: `codon_start` / GFF3 phase not applied

Filed 19.12.2026: https://github.com/mutalyzer/mutalyzer/issues/122

Target: `mutalyzer/mutalyzer` (protein prediction), with a pointer to `mutalyzer/retriever` (GFF3
parsing). Account: `onsiteseq`. Approved by the author 19.12.2026. Reproduced against the live
service (`/api/version`: mutalyzer 3.2.0.dev0, API 2.2) on 19.12.2026.

---

**Title:** Protein consequence for a CDS with `codon_start=2` (GFF3 phase 1) is computed in frame 1 and labelled with the annotated protein

Thank you for Mutalyzer. While comparing tools for a paper on checking variant catalogues against
reference annotations, we came across one behaviour with partial CDSs that we think you may want
to know about.

**Record.** [KJ654046.1](https://www.ncbi.nlm.nih.gov/nuccore/KJ654046.1), a *cox1* fragment:
`CDS <1..>660`, `/codon_start=2`, `/protein_id="AIL86827.1"`, translation `NHKDIGTLYL…`.
In the NCBI GFF3 this arrives as phase `1` on the CDS line
(`KJ654046.1 Genbank CDS 1 660 . + 1 …partial=true;start_range=.,1`).
The sequence starts `aaatcataaagatattggga…`: from base 2 it reads `N H K D I G T…` (the annotated
protein); from base 1 it reads `K S *`.

**Observed** (`/api/normalize`, 19.12.2026):

| Description | Result |
|---|---|
| `KJ654046.1:c.4T>A` | accepted; protein `KJ654046.1(AIL86827.1):p.(Ser2_Ser220delinsThr)` |
| `KJ654046.1:c.4C>A` | `ESEQUENCEMISMATCH`: "`C` was not found in the reference sequence; `T` was found instead." |
| `KJ654046.1:c.5A>G` | `ESEQUENCEMISMATCH`: "`A` was not found …; `C` was found instead." |

So `c.1` is placed at record base 1, and the protein consequence is computed in the frame starting
there. `Ser2` is the codon at bases 4–6 (`TCA`), whereas residue 2 of AIL86827.1 is His. The
reported change (`Ser2_Ser220delinsThr`, i.e. most of the protein) follows from comparing against a
frame-1 translation that contains a stop at codon 3. The result carries the `AIL86827.1` label, but
it does not describe that protein.

**Where it seems to come from** (current `main`, read only, not tested by us):

- `mutalyzer_retriever/parsers/gff3.py` reads `partial`, but as far as we can see it does not read the
  GFF3 phase column, so `codon_start` is lost from the model;
- `mutalyzer/protein.py`, `get_protein_description()` translates `cds_seq` from its first base.

**Not a claim about `c.` numbering.** HGVS does not define where `c.1` lies in a CDS that lacks its
initiation codon, so counting from the first base of the CDS feature is a defensible convention.
The issue is only that the protein consequence is named after the annotated protein but computed in a
different frame. Records like this are not rare in GenBank: partial CDSs from amplicon sequencing (for
example *cox1* barcoding fragments such as this one) often start with `codon_start` 2 or 3.

**Possible fixes**, whichever fits your model best:
1. apply the phase when building the protein (translate from `cds_start + phase`), so `p.` matches
   the annotated `/translation`; or
2. for CDSs with a non-zero phase or a 5′ partial start, return `p.?` together with an info/warning
   code, as is already done for initiation-codon changes.

A small check either way: for KJ654046.1 the reference protein Mutalyzer builds should start
`NHKDIGT`, as `/translation` does.

We noticed this independently of our own tool, which had made the same `codon_start` slip and now
tests for it. We are happy to provide more examples or to test a patch.
