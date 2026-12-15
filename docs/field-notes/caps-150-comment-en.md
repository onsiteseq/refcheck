# Additional application: reference checks and partial-CDS scope in CAPS-150

*Draft author comment, 5 December 2026. Not posted. This example is not included
in the manuscript/archive dated 4 December 2026. Before posting, add an accessible
link to the accompanying technical note and evidence.*

A subsequent application of RefCheck to two separate plant-pathogen packages,
*Plasmopara halstedii* (sunflower downy mildew) and *Peronospora destructor*
(onion downy mildew), illustrates both the utility and the limits of the checker.

Each package uses the same panel of 36 versioned reference records, including
host and non-target records. RefCheck 0.3.0 reproduced 36 explicit nucleotide
checks and 15 first-residue checks for selected annotated CDS, with no mismatches
or missing results. These are two applications of a shared panel, not 72
independent references or complete sequence/translation validation. Deliberately
changing an expected nucleotide in QB299683.1 or KJ654046.1 produced a MISMATCH
and exit code 1 in the respective package.

The application also exposed a limitation of the current GenBank-to-locus path
in `genome` mode: it does not apply the `codon_start` offset for partial CDS.
Nine shared records have `codon_start=2/3`. In a reproduced diagnostic using
KJ654046.1 (`codon_start=2`), the annotated first residue is Asn, whereas the
unshifted comparison reports Lys. This reflects a frame-handling limitation,
not evidence that the NCBI annotation is incorrect. Protein assertions for those
nine records are explicitly excluded from the downstream gates; nucleotide
checks are retained. Expected residues are not changed to accommodate the tool.

This example supports reproducible checking with explicit scope, not validation
of mapping specificity, sample species identity, fungicide resistance or
biological causality. The selected Lean comparison functions do not constitute
a proof of the parser, downstream wrapper or entire gate. Pinned source revisions,
input hashes and locally rerun reports accompany the technical note.

---

Preparation materials: [technical note](caps-150-2026-12-05.md) ·
[machine-readable evidence](caps-150-evidence.json).
