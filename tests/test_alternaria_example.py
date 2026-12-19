"""Regression tests for the introductory example (run after lake build).

python3 -I -m unittest discover -s tests -p test_alternaria_example.py -v
Only Python's standard library and the compiled checker are required.
"""
import importlib.util
import json
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
EXAMPLE = ROOT / "examples/alternaria"
BINARY = ROOT / ".lake/build/bin/refcheck"


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


demo = load("alternaria_demo", EXAMPLE / "run.py")


class AlternariaExample(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        if not BINARY.is_file():
            raise RuntimeError("Build RefCheck first: lake build")

    def setUp(self):
        (ROOT / ".lake").mkdir(exist_ok=True)
        self.tmp = tempfile.TemporaryDirectory(prefix="example-test-", dir=ROOT / ".lake")
        self.root = Path(self.tmp.name)

    def tearDown(self):
        self.tmp.cleanup()

    def test_three_cases_are_real_checker_results(self):
        result = demo.run_example(self.root / "run", BINARY)
        self.assertEqual({k: x["verdict"] for k, x in result["cases"].items()},
                         {"correct": "PASS", "wrong_number": "MISMATCH", "missing_annotation": "INCOMPLETE"})
        self.assertTrue(all(x["checks_unsupported"] == 0 for x in result["cases"].values()))

    def test_recorded_reports_match_a_fresh_run(self):
        # recorded/ is evidence: it must be what the current checker produces, byte for byte,
        # apart from the binary hash, which depends on the build.
        demo.run_example(self.root / "run", BINARY)
        fresh, recorded = self.root / "run", EXAMPLE / "recorded"
        names = sorted(p.relative_to(recorded) for p in recorded.rglob("*") if p.is_file())
        self.assertEqual(names, sorted(p.relative_to(fresh) for p in fresh.rglob("*") if p.is_file()))
        for name in names:
            if name.name == "evidence.json":
                continue
            self.assertEqual((fresh / name).read_bytes(), (recorded / name).read_bytes(), str(name))
        drop = {"checker_binary_sha256"}
        a = json.loads((fresh / "evidence.json").read_text())
        b = json.loads((recorded / "evidence.json").read_text())
        self.assertEqual({k: v for k, v in a.items() if k not in drop}, {k: v for k, v in b.items() if k not in drop})

    def test_only_one_marker_field_changes(self):
        out = self.root / "case"
        demo.prepare(out)
        for filename in ("reference.fasta", "annotation.gff"):
            self.assertEqual((out / "cases/correct" / filename).read_bytes(),
                             (out / "cases/wrong_number" / filename).read_bytes())
        _, before = demo.marker_rows(out / "cases/correct/markers.tsv")
        _, after = demo.marker_rows(out / "cases/wrong_number/markers.tsv")
        self.assertEqual([k for k in before[0] if before[0][k] != after[0][k]], ["marker"])
        self.assertEqual(after[0]["marker"], "H278Y")

    def test_no_overwrite(self):
        out = self.root / "occupied"
        out.mkdir()
        (out / "keep.txt").write_text("preserve")
        with self.assertRaises(FileExistsError):
            demo.prepare(out)
        self.assertEqual((out / "keep.txt").read_text(), "preserve")

    def test_reference_has_introns_and_minus_strand(self):
        sequence = "".join(line for line in (EXAMPLE / "fixture/reference.fasta").read_text().splitlines()
                           if not line.startswith(">"))
        cds = [line.split("\t") for line in (EXAMPLE / "fixture/annotation.gff").read_text().splitlines()
               if not line.startswith("#") and line.split("\t")[2] == "CDS"]
        self.assertEqual(len(sequence), 1083)
        self.assertEqual(len(cds), 4)
        self.assertTrue(all(row[6] == "-" for row in cds))
        self.assertEqual(sum(int(row[4]) - int(row[3]) + 1 for row in cds), 921)

    def test_repeated_runs_identical(self):
        a, b = self.root / "a", self.root / "b"
        demo.run_example(a, BINARY)
        demo.run_example(b, BINARY)
        files = [p.relative_to(a) for p in a.rglob("*") if p.is_file()]
        self.assertEqual(set(files), {p.relative_to(b) for p in b.rglob("*") if p.is_file()})
        for name in files:
            self.assertEqual((a / name).read_bytes(), (b / name).read_bytes(), str(name))

    def test_checker_does_not_depend_on_species_or_locus_name(self):
        # Same data, arbitrary locus and contig IDs: no special Alternaria branch in the checker.
        out = self.root / "generic"
        out.mkdir()
        for name in ("reference.fasta", "annotation.gff", "markers.tsv"):
            text = (EXAMPLE / "fixture" / name).read_text()
            text = text.replace("AsSdhB", "TargetA").replace("CP022030.1_window_1345474_1346556", "ReferenceA")
            (out / name).write_text(text)
        p = subprocess.run([str(BINARY), "markers", "--fasta", "reference.fasta", "--gff", "annotation.gff",
                            "--markers", "markers.tsv", "--table", "1", "--out", "report"],
                           cwd=out, capture_output=True, text=True, timeout=60)
        self.assertEqual(p.returncode, 0, p.stderr)
        summary = json.loads((out / "report/summary.json").read_text())
        self.assertEqual((summary["verdict"], summary["n_ok"]), ("PASS", 9))

    def test_fixture_hash_failure_is_not_a_biological_mismatch(self):
        copied = self.root / "copy"
        shutil.copytree(EXAMPLE, copied)
        (copied / "fixture/markers.tsv").write_text("tampered\n")
        proc = subprocess.run(["python3", "-I", str(copied / "run.py"), "--binary", str(BINARY),
                               "--out", str(self.root / "bad")], capture_output=True, text=True)
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("Fixture checksum mismatch", proc.stderr)
        self.assertFalse((self.root / "bad").exists())


if __name__ == "__main__":
    unittest.main()
