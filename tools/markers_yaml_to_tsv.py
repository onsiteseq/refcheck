#!/usr/bin/env python3
"""resistance_markers.yaml (onsiteseq_rice) -> markers.tsv для `refcheck markers`.

Только перекладывает поля, ничего не вычисляет: все проверки делает refcheck.
Использование: markers_yaml_to_tsv.py resistance_markers.yaml > markers.tsv
"""
import sys
import yaml

FIELDS = ["locus", "marker", "codon_start_nt", "position_nt", "ref_codon", "alt_codon", "ref_aa", "alt_aa"]

def main(path):
    db = yaml.safe_load(open(path, encoding="utf-8"))
    print("\t".join(FIELDS))
    for locus, t in (db.get("targets") or {}).items():
        for name, m in (t.get("markers") or {}).items():
            row = [locus, name] + [str(m.get(k, "")) for k in FIELDS[2:]]
            print("\t".join(row))

if __name__ == "__main__":
    main(sys.argv[1])
