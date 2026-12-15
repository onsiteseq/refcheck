#!/usr/bin/env python3
"""Run three real SdhB examples offline with the compiled Lean checker.

From refcheck/: python3 -I examples/alternaria/run.py --out out/alternaria-demo
Requires only Python 3 and a built .lake/build/bin/refcheck; not the source Agro repo.
"""
import argparse
import csv
import hashlib
import io
import json
import shutil
import subprocess
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
CASES = {
    "correct": (0, "PASS", 9, 0, 0),
    "wrong_number": (1, "MISMATCH", 8, 1, 0),
    "missing_annotation": (3, "INCOMPLETE", 0, 0, 2),
}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify_fixture():
    doc = json.loads((HERE / "fixture/provenance.json").read_text())
    for name, expected in doc["fixture_sha256"].items():
        if sha(HERE / "fixture" / name) != expected:
            raise ValueError(f"Fixture checksum mismatch: {name}")
    return doc


def marker_rows(path):
    with path.open() as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        return reader.fieldnames, list(reader)


def wrong_marker(path):
    fields, rows = marker_rows(path)
    if len(rows) != 1 or rows[0]["marker"] != "H277Y":
        raise ValueError("Expected the single H277Y claim")
    rows[0]["marker"] = "H278Y"  # the ONLY changed field; no sequence or coordinate edit
    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=fields, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    path.write_text(buf.getvalue())


def prepare(out):
    verify_fixture()
    out.mkdir(parents=True, exist_ok=False)  # never overwrite a user's results
    for case in CASES:
        dst = out / "cases" / case
        dst.mkdir(parents=True)
        for name in ("reference.fasta", "annotation.gff", "markers.tsv"):
            shutil.copyfile(HERE / "fixture" / name, dst / name)
    wrong_marker(out / "cases/wrong_number/markers.tsv")
    (out / "cases/missing_annotation/annotation.gff").write_text("##gff-version 3\n")


def command(case):
    prefix = f"cases/{case}"
    return ["markers", "--fasta", f"{prefix}/reference.fasta", "--gff", f"{prefix}/annotation.gff",
            "--markers", f"{prefix}/markers.tsv", "--table", "1", "--out", f"reports/{case}"]


def inspect_case(out, case, returncode):
    expected_exit, verdict, ok, mismatch, missing = CASES[case]
    report = out / "reports" / case
    summary = json.loads((report / "summary.json").read_text())
    got = (returncode, summary["verdict"], summary["n_ok"], summary["n_mismatch"], summary["n_not_found"])
    want = (expected_exit, verdict, ok, mismatch, missing)
    if got != want:
        raise ValueError(f"{case}: expected {want}, observed {got}")
    unsupported = sum(row["n"] for row in summary["counts"] if row["status"] == "unsupported")
    if unsupported:
        raise ValueError(f"{case}: unsupported checks must not be hidden by the demo: {unsupported}")
    with (report / "findings.tsv").open() as handle:
        findings = list(csv.DictReader(handle, delimiter="\t"))
    if case == "wrong_number":
        errors = [row for row in findings if row["status"] == "mismatch"]
        if len(errors) != 1 or (errors[0]["kind"], errors[0]["expected"], errors[0]["observed"]) != (
                "marker_number", "278", "277"):
            raise ValueError(f"Unexpected cause of mismatch: {errors}")
    return {"exit_code": returncode, "verdict": verdict, "checks_ok": ok, "checks_mismatch": mismatch,
            "checks_not_found": missing, "checks_unsupported": unsupported,
            "scope": "One SdhB marker in one annotated reference window; not phenotype or the whole Agro pack",
            "command": ["refcheck"] + command(case),
            "inputs_sha256": {name: sha(out / "cases" / case / name)
                              for name in ("reference.fasta", "annotation.gff", "markers.tsv")},
            "reports_sha256": {name: sha(report / name) for name in ("summary.json", "findings.tsv", "loci.tsv")}}


def run_example(out, binary):
    binary = binary.resolve()
    if not binary.is_file():
        raise ValueError("Build the checker first: cd refcheck && lake build")
    prepare(out)
    evidence = {"schema": "refcheck-alternaria-example/1", "cases": {},
                "checker_binary_sha256": sha(binary), "toolchain": (ROOT / "lean-toolchain").read_text().strip(),
                "fixture_provenance_sha256": sha(HERE / "fixture/provenance.json"),
                "checker_sources_sha256": {str(p.relative_to(ROOT)): sha(p)
                                           for p in sorted([ROOT / "Main.lean", * (ROOT / "RefCheck").glob("*.lean")])},
                "runner_sha256": sha(Path(__file__)),
                "not_checked": ["Clinical or fungicide-resistance phenotype", "Literature evidence quality",
                                "Independent correctness of miniprot annotation or cross-reference alignment",
                                "Read mapping, allele detection, organism identity, mixture thresholds",
                                "Other markers or references not supplied to this example"],
                "coverage_caveat": "Current CLI can emit PASS with unsupported findings in other modes. This runner explicitly rejects unsupported findings; do not generalise its scope to all catalogs.",
                "evidence_categories": {
                    "observed_reference_difference": "Source pack records H277 in NL03003 vs literature H278. Correct H277Y is consistent with supplied sequence and annotation; not a claim that the literature is wrong.",
                    "injected_error": "wrong_number changes only the marker name H277Y -> H278Y, deliberately mixing numbering systems.",
                    "adapter_failure": "No new adapter failure is claimed. Fixture extraction is outside the proven core and is protected by source/output hashes and reconstruction tests.",
                    "missing_annotation": "missing_annotation deliberately removes CDS/GFF; it is a demonstration of incomplete evidence, not a real missing CDS in this pack."
                }}
    for case in CASES:
        proc = subprocess.run([str(binary)] + command(case), cwd=out, capture_output=True, text=True,
                              timeout=60)
        log = out / "reports" / case
        log.mkdir(parents=True, exist_ok=True)
        (log / "stdout.txt").write_text(proc.stdout)
        (log / "stderr.txt").write_text(proc.stderr)
        result = inspect_case(out, case, proc.returncode)
        evidence["cases"][case] = result
        print(f"{case}: {result['verdict']} (exit {result['exit_code']}), "
              f"ok={result['checks_ok']}, mismatch={result['checks_mismatch']}, not_found={result['checks_not_found']}")
    (out / "evidence.json").write_text(json.dumps(evidence, ensure_ascii=False, indent=2, sort_keys=True) + "\n")
    note = ("Alternaria / SdhB: reference–catalogue consistency\n\n"
            "Correct H277Y: PASS (9 checks).\n"
            "Change only H277Y to H278Y: MISMATCH; expected 278, observed 277.\n"
            "Remove CDS annotation: INCOMPLETE; the marker cannot be checked.\n\n"
            "PASS means consistency of this one marker with the supplied reference and annotation.\n"
            "It does not establish a fungicide-resistance phenotype or validate the whole pipeline.\n"
            "See evidence.json and reports/*/findings.tsv for exact scope and provenance.\n")
    (out / "EXPLANATION.txt").write_text(note)
    return evidence


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", type=Path, required=True, help="New, nonexistent output directory")
    ap.add_argument("--binary", type=Path, default=ROOT / ".lake/build/bin/refcheck")
    args = ap.parse_args()
    try:
        run_example(args.out.resolve(), args.binary)
    except (ValueError, OSError, subprocess.SubprocessError) as exc:
        raise SystemExit(f"Example failed: {exc}")


if __name__ == "__main__":
    main()
