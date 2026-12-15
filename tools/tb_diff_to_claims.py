#!/usr/bin/env python3
"""mtbca_h37rv_diff.tsv (onsiteseq_tub) -> claims.tsv для `refcheck genome`.

Таблица отличий утверждает: в позиции pos у H37Rv стоит основание h37rv, у предка MTBCA — mtbca.
Адаптер перекладывает поля; какая из колонок проверяется, задаётся аргументом --column.

Использование: tb_diff_to_claims.py mtbca_h37rv_diff.tsv --column h37rv > claims.tsv
"""
import argparse
import csv
import sys

ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
ap.add_argument("path")
ap.add_argument("--column", default="h37rv", choices=["h37rv", "mtbca"])
a = ap.parse_args()
other = "mtbca" if a.column == "h37rv" else "h37rv"
w = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
w.writerow(["item", "position", "ref", "alt", "note"])
for r in csv.DictReader(open(a.path, encoding="utf-8"), delimiter="\t"):
    w.writerow([f"diff:{r['pos']}", r["pos"], r[a.column], r[other], f"колонка {a.column}"])
