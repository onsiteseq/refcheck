# Choose a supported check

The agent should read the actual checkout's `docs/input-contract.md` before constructing
new inputs. Filenames are not a coordinate convention.

| What the user has | Interface | Check / boundary |
|---|---|---|
| Genome/target FASTA + GFF3 CDS + markers TSV | `refcheck markers` | CDS/phases, name/number, ref/alt codons/residues, single changed-base position; not arbitrary multi-base edits/indels |
| Explicit genome position and expected ref bases | `refcheck genome` | Single-contig FASTA in current CLI; optional GenBank for residue assertions; no automatic liftover |
| Explicit sequence ID/version, sequence hash, sequence-1-based residue | `cloud/release_audit.py --claims-bin ... --smoke ...` | Protein reference residue only; no alternative allele or phenotype |
| WHO-form HGVS/VCF plus FASTA/GenBank | `refcheck who` | Supported comparisons; inspect all unsupported categories, especially indels |
| Files and a trusted byte manifest | Release audit | Byte integrity only; not biological truth or catalogue consistency |

Marker TSV requires tabs, with columns:

```text
locus  marker  codon_start_nt  position_nt  ref_codon  alt_codon  ref_aa  alt_aa
```

Marker positions are **1-based genomic positions in the supplied FASTA**, not cDNA offsets.
`codon_start_nt` is the first base in coding orientation; on minus strand it is the highest
genomic position of that codon. Codon/residue strings use coding orientation. GFF must make
strand/exons/phases explicit. A nuclear default does not automatically cover mitochondrial
loci: table 4 must be declared for a locus requiring it, e.g. `--locus-table cytb=4`.

Three questions illustrated by the manuscript:

- Alternaria: NL03003 H277 versus literature H278; correspondence is external curation.
- Botrytis: B05.10 Ala198 is not the literature wild-type Glu198.
- Phytophthora: plus-genome T>A and minus-strand coding c.1145A>T can describe the same event.

Never resolve these questions by changing the expected value to the observed one. Preserve
both source assertion and explicit, evidenced conversion if a conversion is justified.
