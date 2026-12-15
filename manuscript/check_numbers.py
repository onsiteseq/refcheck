#!/usr/bin/env python3
"""Сторож чисел статьи: каждое число из таблиц сверяется с отчётами refcheck/results.

Статья не генерируется автоматически (её читают люди), поэтому числа в тексте могут разойтись
с расчётами. Этот скрипт берёт summary.json каждого прогона и проверяет, что ровно эти числа
стоят в обеих версиях статьи.

  python3 -I manuscript/check_numbers.py            # из каталога refcheck/
Код возврата 1, если хоть одно число не найдено или не совпало.
"""
import json
import pathlib
import re
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
ARTICLES = [("manuscript/article-ru.md", "manuscript/supplement-ru.md"),
            ("manuscript/article-en.md", "manuscript/supplement-en.md")]


def load(path):
    return json.loads((ROOT / path).read_text())


def kinds(summary):
    return {(c["kind"], c["status"]): int(c["n"]) for c in summary["counts"]}


def main():
    who = load("results/who2023_h37rv/summary.json")
    rice = load("results/rice_markers/summary.json")
    bc_m = load("results/tb_barcode/mtbca_summary.json")
    bc_h = load("results/tb_barcode/h37rv_summary.json")
    diff_h = load("results/tb_diff/h37rv_summary.json")
    diff_m = load("results/tb_diff/mtbca_summary.json")
    kw, km, kh = kinds(who), kinds(bc_m), kinds(bc_h)
    ea = load("results/bact_amr_claims/summary.json")
    pv = load("results/panel_vs_db/summary.json")
    tm = load("results/timing.json")
    # Четвёртый случай: свидетельство повторённых downstream-шлюзов и переносимый пример.
    caps150 = load("docs/field-notes/caps-150-evidence.json")
    gates = [p["rerun_report"] for p in caps150["packs"].values()]
    partial_excluded = {len(p["partial_cds_excluded_from_protein_checks"]) for p in caps150["packs"].values()}
    gate_ok = {g["positive"]["n_ok"] for g in gates}
    gate_records = {g["positive"]["n_records"] for g in gates}
    gate_residues = {g["positive"]["counts"]["ref_residue"] for g in gates}

    # (описание, ожидаемое число) — число обязано встречаться в тексте статьи
    facts = [
        ("ВОЗ: всего проверок", who["n_ok"]),
        ("ВОЗ: эталонные остатки", kw[("ref_residue", "ok")]),
        ("ВОЗ: эталонные основания", kw[("ref_bases", "ok")]),
        ("ВОЗ: VCF для p.", kw[("vcf_protein", "ok")]),
        ("ВОЗ: VCF для c./n.", kw[("vcf_base", "ok")]),
        ("ВОЗ: целостность CDS", kw[("cds_integrity", "ok")]),
        ("ВОЗ: без позиционного утверждения", kw[("unparsed", "unsupported")]),
        ("ВОЗ: инделы в VCF", kw[("vcf", "unsupported")]),
        ("баркод: оснований сошлось на MTBCA", km[("genome_base", "ok")]),
        ("баркод: остатков сошлось", km[("ref_residue", "ok")]),
        ("баркод: не разрешённых имён генов", km[("ref_residue", "not_found")]),
        ("баркод: расхождений на H37Rv", kh[("genome_base", "mismatch")]),
        ("таблица отличий: строк", diff_h["n_ok"]),
        ("рис: проверок сошлось", rice["n_ok"]),
        ("движок А: утверждений сошлось", ea["claims"]),
        ("движок А: организмов", ea["organisms"]),
        ("движок А: не проверено строк", ea["skipped"]),
        ("движок А: строк со сдвигом номера", ea["shifted"]),
        ("движок А: всего строк в таблице мутаций", ea["db_rows"]),
        ("панель: сравнено позиций", pv["compared_positions"]),
        ("панель: совпало", pv["matched"]),
        ("панель: различается", pv["differs"]),
        ("панель: эталон несёт alt каталога", pv["panel_carries_catalogue_alt"]),
        ("панель: наборов знаний с расхождениями", pv["packs_with_differences"]),
        ("движок А: многоостаточных строк", ea["multi_residue_rows"]),
        ("движок А: утверждений из них", ea["multi_residue_claims"]),
        ("ложная мучнистая роса: проверок на пакет", gate_ok.pop() if len(gate_ok) == 1 else -1),
        ("ложная мучнистая роса: записей в общей панели", gate_records.pop() if len(gate_records) == 1 else -1),
        ("ложная мучнистая роса: белковых проверок", gate_residues.pop() if len(gate_residues) == 1 else -1),
        ("ложная мучнистая роса: исключено частичных CDS", partial_excluded.pop() if len(partial_excluded) == 1 else -1),
    ] + [(f"время: {r['set']}", r["seconds"]) for r in tm["runs"] if r["seconds"] >= 0.3]
    if any(n == -1 for _, n in facts):
        print("РАСХОЖДЕНИЕ: пакеты CAPS-150 дали разные числа — в статье они описаны как одна панель")
        sys.exit(1)
    for pack, data in caps150["packs"].items():
        control = data["rerun_report"]["negative_control"]
        if control["exit_code"] != 1 or control["verdict"] != "MISMATCH" or "genome_base" not in control["mismatch_kinds"]:
            print("РАСХОЖДЕНИЕ: отрицательный контроль", pack, control)
            sys.exit(1)
    if ea["skipped"]:
        print("РАСХОЖДЕНИЕ: движок А — непроверенных строк", ea["skipped"], "а в статье заявлено, что их нет")
        sys.exit(1)
    if ea["verdicts"] != {"PASS": ea["organisms"]}:
        print("РАСХОЖДЕНИЕ: движок А — вердикты", ea["verdicts"])
        sys.exit(1)
    verdicts = [("ВОЗ", who, "PASS"), ("баркод/MTBCA", bc_m, "INCOMPLETE"),
                ("баркод/H37Rv", bc_h, "MISMATCH"), ("отличия/H37Rv", diff_h, "PASS"),
                ("отличия/MTBCA", diff_m, "PASS"), ("рис", rice, "INCOMPLETE")]

    bad = []
    for name, s, want in verdicts:
        if s["verdict"] != want:
            bad.append(f"{name}: вердикт {s['verdict']}, в статье заявлен {want}")
    # Also verify the new introductory data against actual recorded reports.
    for case, expected in {"correct": ("PASS", 9, 0, 0),
                           "wrong_number": ("MISMATCH", 8, 1, 0),
                           "missing_annotation": ("INCOMPLETE", 0, 0, 2)}.items():
        s = load(f"examples/alternaria/recorded/reports/{case}/summary.json")
        got = (s["verdict"], s["n_ok"], s["n_mismatch"], s["n_not_found"])
        if got != expected or any(c["status"] == "unsupported" and c["n"] for c in s["counts"]):
            bad.append(f"Alternaria/{case}: {got}, expected {expected}, no unsupported")
    for case, expected in {"botrytis": ("PASS", 117, 0),
                           "phytophthora": ("PASS", 32, 0),
                           "botrytis_injected": ("MISMATCH", 115, 2)}.items():
        s = load(f"results/agro_publication_20261204/{case}/summary.json")
        got = (s["verdict"], s["n_ok"], s["n_mismatch"])
        if got != expected:
            bad.append(f"Agro/{case}: {got}, expected {expected}")
    # Четвёртый случай: переносимый пример частичной CDS.
    for case, expected in {"supported_residue": ("PASS", 2, 0),
                           "partial_base_only": ("PASS", 1, 0),
                           "partial_protein_diagnostic": ("MISMATCH", 1, 1),
                           "wrong_base_control": ("MISMATCH", 0, 1)}.items():
        s = load(f"examples/partial_cds/recorded/reports/{case}/summary.json")
        got = (s["verdict"], s["n_ok"], s["n_mismatch"])
        if got != expected or any(c["status"] == "unsupported" and c["n"] for c in s["counts"]):
            bad.append(f"partial_cds/{case}: {got}, expected {expected}, no unsupported")
    diagnostic = load("examples/partial_cds/recorded/evidence.json")["cases"]["partial_protein_diagnostic"]
    if diagnostic["mismatch_cause"] != ["ref_residue", "Asn1", "Lys1"]:
        bad.append(f"partial_cds: причина расхождения {diagnostic['mismatch_cause']}, в статье заявлено Asn1/Lys1")
    for article, supplement in ARTICLES:
        art = f"{article} + {supplement}"
        paths = [ROOT / article, ROOT / supplement]
        if not all(p.exists() for p in paths):
            bad.append(f"{art}: файла нет")
            continue
        # Narrative and supplement jointly carry the historical numerical detail.
        text = re.sub(r"(?<=\d)[\s  ,](?=\d{3}(?:\D|$))", "", "\n".join(p.read_text() for p in paths))
        text = re.sub(r"(?<=\d)[\s  ](?=\d)", "", text)
        for what, n in facts:
            variants = {str(n)} if isinstance(n, int) else {str(n), str(n).replace(".", ",")}
            if not any(re.search(rf"(?<![\d.,]){re.escape(v)}(?![\d])", text) for v in variants):
                bad.append(f"{art}: нет числа {n} ({what})")
    for b in bad:
        print("РАСХОЖДЕНИЕ:", b)
    print(f"сверено {len(facts)} чисел и {len(verdicts)} вердиктов в {len(ARTICLES)} версиях статьи; "
          f"расхождений {len(bad)}")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
