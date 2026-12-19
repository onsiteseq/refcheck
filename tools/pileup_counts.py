#!/usr/bin/env python3
"""BAM -> counts.tsv для `refcheck identity`: прочтения по основаниям в позициях отпечатка.

Доверенная база режима identity: здесь, а не в доказанном ядре, решается, какое
прочтение несёт какое основание. Поэтому адаптер делает минимум — вызывает
`samtools mpileup` в позициях отпечатка и считает символы столбца оснований — и
записывает пороги качества в шапку файла.

* `.`/`,` — основание референса в этой позиции, `ACGT`/`acgt` — сами основания;
* `*` и `#` (делеция), `N`, `>`/`<` (пропуск сплайсинга) не считаются ни за одно основание;
* `^X` (начало прочтения с MAPQ X), `$` и вставки/делеции `+n…`/`-n…` после основания
  пропускаются — они не про эту позицию.

Позиция без единого прочтения выводится с нулями (`mpileup -a`): «не покрыто» решает
refcheck, а не адаптер.

Использование:
  pileup_counts.py --bam S.bam --fasta REF.fasta --fingerprints fp.tsv
                   --min-mapq 20 --min-baseq 10 [--samtools PATH] > counts.tsv
"""
import argparse
import csv
import os
import subprocess
import sys
import tempfile

BASES = "ACGT"


def count_bases(ref_base: str, column: str) -> dict:
    """Счётчики A/C/G/T по столбцу оснований mpileup."""
    out = {b: 0 for b in BASES}
    ref = ref_base.upper()
    i, n = 0, len(column)
    while i < n:
        ch = column[i]
        if ch == "^":
            i += 2
            continue
        if ch in "+-":
            j = i + 1
            while j < n and column[j].isdigit():
                j += 1
            if j == i + 1:
                raise ValueError(f"нет длины после {ch!r} в {column!r}")
            i = j + int(column[i + 1:j])
            continue
        if ch in ".,":
            if ref in out:
                out[ref] += 1
        elif ch.upper() in out:
            out[ch.upper()] += 1
        elif ch in "$*#Nn><":
            pass
        else:
            raise ValueError(f"неизвестный символ {ch!r} в {column!r}")
        i += 1
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bam", required=True)
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--fingerprints", required=True)
    ap.add_argument("--min-mapq", type=int, required=True)
    ap.add_argument("--min-baseq", type=int, required=True)
    ap.add_argument("--samtools", default="samtools")
    a = ap.parse_args()

    sites = sorted({(r["contig"], int(r["position"]))
                    for r in csv.DictReader(open(a.fingerprints, encoding="utf-8"), delimiter="\t")})
    with tempfile.NamedTemporaryFile("w", suffix=".pos", delete=False) as f:
        for c, p in sites:
            f.write(f"{c}\t{p}\n")
        pos_file = f.name
    try:
        version = subprocess.run([a.samtools, "--version"], capture_output=True, text=True,
                                 check=True).stdout.splitlines()[0]
        cmd = [a.samtools, "mpileup", "-a", "-B", "-d", "0", "-q", str(a.min_mapq),
               "-Q", str(a.min_baseq), "-f", a.fasta, "-l", pos_file, a.bam]
        res = subprocess.run(cmd, capture_output=True, text=True)
        if res.returncode != 0:
            sys.exit(f"samtools mpileup: {res.stderr}")
    finally:
        os.unlink(pos_file)

    wanted = set(sites)
    got = {}
    for line in res.stdout.splitlines():
        f = line.split("\t")
        key = (f[0], int(f[1]))
        if key in wanted:
            got[key] = count_bases(f[2], f[4] if len(f) > 4 else "")
    w = sys.stdout
    w.write(f"# {version}; mpileup -a -B -d 0 -q {a.min_mapq} -Q {a.min_baseq}\n")
    w.write(f"# bam={os.path.basename(a.bam)} fasta={os.path.basename(a.fasta)}\n")
    w.write("contig\tposition\tA\tC\tG\tT\n")
    for c, p in sites:
        x = got.get((c, p), {b: 0 for b in BASES})
        w.write(f"{c}\t{p}\t{x['A']}\t{x['C']}\t{x['G']}\t{x['T']}\n")


if __name__ == "__main__":
    main()
