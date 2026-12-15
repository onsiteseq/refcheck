#!/usr/bin/env python3
"""Extract the small SdhB example from a pinned Alternaria pack; never edits the pack.

This adapter only slices a reference and subtracts a coordinate offset. It does not
translate sequences or decide whether a biological claim is true. The example runner
checks the extracted files using RefCheck's compiled Lean executable.

python3 -I examples/alternaria/build_fixture.py --pack PATH --out NEW_DIRECTORY
"""
import argparse
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path

CHROM, START, END = "CP022030.1", 1345474, 1346556
WINDOW = "CP022030.1_window_1345474_1346556"
PINNED = {
    "references/source/nl03003.fna.gz": "a13a65aa003bc722dccf6f077a5d1e93c7f40d47d531df0f53a80498d4c4716c",
    "references/source/sdh_miniprot.gff": "af9f7bf7ed2d2b68f4fc9c9631dc0f439f72213fcb1dcf962e8a8b4bd9629bbe",
    "refcheck.gff": "ee9e8d3cb038fab35a119dc3817f5bc080977e940424fabbce84c7f5a1a1d4d0",
    "markers.tsv": "45ce94ac756b5c70e5078568b722ffe71ddc5bc9e748be7f7c6d127d5e28a5e6",
}


def digest(data):
    return hashlib.sha256(data).hexdigest()


def extract(pack):
    for name, want in PINNED.items():
        if digest((pack / name).read_bytes()) != want:
            raise ValueError(f"Source has changed: {name}. Review provenance before updating this example.")
    sequence, active = [], False
    with gzip.open(pack / "references/source/nl03003.fna.gz", "rt") as handle:
        for line in handle:
            if line.startswith(">"):
                if active:
                    break
                active = line[1:].split()[0] == CHROM
            elif active:
                sequence.append(line.strip())
    sequence = "".join(sequence)
    if len(sequence) < END:
        raise ValueError("Source chromosome absent or too short")
    # Retain genomic plus orientation; GFF retains the minus strand and exon phases.
    window = sequence[START - 1:END]
    fasta = f">{WINDOW}\n" + "".join(window[i:i + 60] + "\n" for i in range(0, len(window), 60))
    gff = ["##gff-version 3"]
    for line in (pack / "refcheck.gff").read_text().splitlines():
        if line.startswith("#") or not line:
            continue
        fields = line.split("\t")
        if fields[0] != CHROM:
            continue
        if not START <= int(fields[3]) <= int(fields[4]) <= END:
            raise ValueError("Feature crosses extraction boundary")
        fields[0] = WINDOW
        fields[3], fields[4] = str(int(fields[3]) - START + 1), str(int(fields[4]) - START + 1)
        gff.append("\t".join(fields))
    if len(gff) != 6:  # one gene, four CDS features
        raise ValueError("Expected one SdhB gene with four CDS features")
    with (pack / "markers.tsv").open() as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        header = reader.fieldnames
        rows = [r for r in reader if r["locus"] == "AsSdhB" and r["marker"] == "H277Y"]
    if len(rows) != 1:
        raise ValueError("Expected exactly one AsSdhB:H277Y marker")
    row = rows[0]
    for key in ("codon_start_nt", "position_nt"):
        row[key] = str(int(row[key]) - START + 1)
    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=header, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerow(row)
    return {"reference.fasta": fasta.encode("ascii"), "annotation.gff": ("\n".join(gff) + "\n").encode("ascii"),
            "markers.tsv": buf.getvalue().encode("ascii")}


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--pack", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    files = extract(args.pack)
    args.out.mkdir(parents=True, exist_ok=False)
    for name, data in files.items():
        (args.out / name).write_bytes(data)
    provenance = {
        "schema": "refcheck-example-provenance/1", "example": "alternaria-sdhb-numbering",
        "source_repository": "https://gitverse.ru/onsiteseq/onsiteseq_agro",
        "source_commit": "aa03c9a5e234b59a2424a56a34b4d7ee08fd76ed",
        "source_pack": "packs/alternaria_solani", "pack_version": "0.1.0",
        "assembly": "GCA_002952155.1", "strain": "NL03003", "chromosome": CHROM,
        "genomic_interval_1based_inclusive": [START, END], "extracted_bases": END - START + 1,
        "coordinate_conversion": "example_position = original_position - 1345474 + 1; strand/phases unchanged",
        "annotation_origin": "Curated protein-to-genome miniprot 0.18-r281 alignment from source pack; not an independent reannotation",
        "protein_alignment_target": "XP_018386725.1",
        "marker_interpretation_source": "Source pack records NL03003 H277 and literature H278 as corresponding residues; this example does not independently prove that correspondence",
        "literature": ["https://pubmed.ncbi.nlm.nih.gov/23901829/", "https://pubmed.ncbi.nlm.nih.gov/30673534/", "https://pubmed.ncbi.nlm.nih.gov/31545700/"],
        "assembly_url": "https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_002952155.1/",
        "source_sha256": PINNED, "fixture_sha256": {k: digest(v) for k, v in files.items()},
        "distribution": "NCBI reference sequence excerpt and locally curated annotation/marker; no patient reads or full genome included. Source-pack BSD-3-Clause notice retained in SOURCE_LICENSE.txt."
    }
    (args.out / "provenance.json").write_text(json.dumps(provenance, ensure_ascii=False, indent=2, sort_keys=True) + "\n")
    print(f"Extracted {len(files['reference.fasta'])} FASTA bytes ({END - START + 1} reference bases).")


if __name__ == "__main__":
    main()
