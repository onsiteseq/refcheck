#!/usr/bin/env python3
"""napier2020_barcode.tsv -> fingerprints.tsv для `refcheck identity`.

Баркод Napier 2020 называет для каждой SNP позицию H37Rv, предковое основание (`ref`),
производное (`alt`) и линию, в которой возникло производное. Отпечаток линии L строится
по иерархии имён и только по ней:

* маркер самой L — производное основание, роль `defining`;
* маркер предка L (`4` для `4.9`) — производное основание, роль `background`:
  он согласуется с L, но его несут и сёстры L, поэтому сам по себе L не устанавливает;
* маркер потомка L (`4.9.1` для `4.9`) — пропускается: внутри L он может быть любым;
* маркер любой другой ветви — предковое основание, роль `background`.

Отпечаток задаёт основание линии, а не «ref/alt относительно референса»: H37Rv сам
несёт производные основания линии 4.9, и запись через ref/alt перевернула бы вызов.
Адаптер ничего не считает по геному и не решает, совпал ли маркер: это делает refcheck.

Использование: tb_barcode_to_fingerprints.py napier2020_barcode.tsv CONTIG > fingerprints.tsv
"""
import csv
import sys

OUT = ["fingerprint", "marker", "contig", "position", "base", "role"]


def relation(marker_lineage: str, lineage: str) -> str:
    if marker_lineage == lineage:
        return "self"
    if lineage.startswith(marker_lineage + "."):
        return "ancestor"
    if marker_lineage.startswith(lineage + "."):
        return "descendant"
    return "other"


def _order(name: str):
    """Числовые линии по номерам (4.10 после 4.9), названные (M.bovis) — после них."""
    parts = name.split(".")
    if all(p.isdigit() for p in parts):
        return (0, [int(p) for p in parts], "")
    return (1, [], name)


def fingerprints(rows, contig):
    lineages = sorted({r["lineage"] for r in rows}, key=_order)
    positions = [r["position"] for r in rows]
    if len(positions) != len(set(positions)):
        raise SystemExit("в баркоде повторяется позиция: отпечаток был бы неоднозначен")
    for lin in lineages:
        for r in rows:
            rel = relation(r["lineage"], lin)
            if rel == "descendant":
                continue
            base = r["alt"] if rel in ("self", "ancestor") else r["ref"]
            role = "defining" if rel == "self" else "background"
            yield [lin, f"lineage{r['lineage']}:{r['position']}", contig, r["position"], base, role]


def main(path, contig):
    rows = list(csv.DictReader(open(path, encoding="utf-8"), delimiter="\t"))
    w = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    w.writerow(OUT)
    for row in fingerprints(rows, contig):
        w.writerow(row)


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2])
