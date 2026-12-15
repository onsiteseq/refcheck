#!/usr/bin/env python3
"""napier2020_barcode.tsv (onsiteseq_tub) -> claims.tsv для `refcheck genome`.

Только перекладывает поля: позиция, эталонное основание, альтернативное, ген и — если
в столбце amino_acid стоит «263K» — номер кодона и буква остатка. Ни координат, ни
трансляции адаптер не считает: это делает refcheck.

Использование: tb_barcode_to_claims.py napier2020_barcode.tsv > claims.tsv
"""
import csv
import re
import sys

AA = re.compile(r"^(\d+)([A-Z*])$")
OUT = ["item", "position", "ref", "alt", "gene", "codon", "residue", "note"]


def main(path):
    w = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    w.writerow(OUT)
    for r in csv.DictReader(open(path, encoding="utf-8"), delimiter="\t"):
        m = AA.match((r.get("amino_acid") or "").strip())
        codon, residue = (m.group(1), m.group(2)) if m else ("", "")
        # Для утверждения об остатке берём ЛОКУС-ТЕГ, а не имя гена: имена в баркоде не всегда
        # разрешаются в аннотации H37Rv (`Efp` против `efp`, `nrdl` против `nrdI` — заглавная I
        # записана строчной l, `mmpL13b` против безымянной CDS Rv1146), а локус-теги разрешаются.
        # Имя гена остаётся в примечании.
        locus = (r.get("locus") or "").strip() or (r.get("gene") or "").strip()
        w.writerow([f"lineage{r['lineage']}:{r['position']}", r["position"], r["ref"], r["alt"],
                    locus, codon, residue,
                    f"strand={r.get('strand', '')} gene={r.get('gene', '')}"])


if __name__ == "__main__":
    main(sys.argv[1])
