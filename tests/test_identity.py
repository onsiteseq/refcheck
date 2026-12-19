"""Режим identity: правило на синтетических счётчиках и разбор столбца mpileup.

Каждый случай — известный ответ, построенный руками: позитивный, намеренно неверное
утверждение, пустой и непокрытый отпечаток, смесь, ошибки входа. Бинарь берётся из
сборки lake (`.lake/build/bin/refcheck`).
"""
import json
import subprocess
import sys
from pathlib import Path

import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
BIN = ROOT / ".lake" / "build" / "bin" / "refcheck"
sys.path.insert(0, str(ROOT / "tools"))
from pileup_counts import count_bases  # noqa: E402
from tb_barcode_to_fingerprints import fingerprints  # noqa: E402

RULE = ["--min-depth", "10", "--min-support-pct", "80", "--max-support-pct", "20",
        "--min-defining", "2", "--max-discordant", "1", "--max-ambiguous", "1"]

# Две линии, A и B: у каждой по три определяющих маркера, у другой — фон.
FP = """fingerprint\tmarker\tcontig\tposition\tbase\trole
A\ta1\tchr\t10\tT\tdefining
A\ta2\tchr\t20\tG\tdefining
A\ta3\tchr\t30\tA\tdefining
A\tb1\tchr\t40\tC\tbackground
A\tb2\tchr\t50\tT\tbackground
A\tb3\tchr\t60\tG\tbackground
B\tb1\tchr\t40\tA\tdefining
B\tb2\tchr\t50\tC\tdefining
B\tb3\tchr\t60\tA\tdefining
B\ta1\tchr\t10\tC\tbackground
B\ta2\tchr\t20\tA\tbackground
B\ta3\tchr\t30\tG\tbackground
"""


def counts(rows):
    head = "contig\tposition\tA\tC\tG\tT\n"
    return head + "".join(f"chr\t{p}\t{a}\t{c}\t{g}\t{t}\n" for p, a, c, g, t in rows)


# Образец линии A, 30× на каждом маркере, одна ошибочная база кое-где.
SAMPLE_A = [(10, 0, 1, 0, 29), (20, 0, 0, 30, 0), (30, 30, 0, 0, 0),
            (40, 0, 30, 0, 0), (50, 1, 0, 0, 29), (60, 0, 0, 30, 0)]


def run(tmp, fp_text, counts_text, claim, extra=None):
    fp = tmp / "fp.tsv"
    ct = tmp / "counts.tsv"
    out = tmp / "out"
    fp.write_text(fp_text)
    ct.write_text(counts_text)
    args = [str(BIN), "identity", "--fingerprints", str(fp), "--counts", str(ct),
            "--claim", claim, "--out", str(out)] + (RULE if extra is None else extra)
    p = subprocess.run(args, capture_output=True, text=True)
    summary = json.loads((out / "summary.json").read_text()) if (out / "summary.json").exists() else None
    return p.returncode, summary, p


@unittest.skipUnless(BIN.exists(), "нет сборки refcheck (lake build)")
class RuleTests(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.tmp = Path(self._tmp.name)

    def tearDown(self):
        self._tmp.cleanup()

    def fresh(self):
        d = Path(tempfile.mkdtemp(dir=self.tmp))
        return d

    def test_positive_match(self):
        rc, s, _ = run(self.fresh(), FP, counts(SAMPLE_A), "A")
        self.assertEqual((rc, s["verdict"]), (0, "MATCH"))
        self.assertEqual((s["tally"]["defining_concordant"], s["tally"]["discordant"]), (3, 0))
        self.assertEqual(s["also_match"], [])

    def test_wrong_claim_is_mismatch(self):
        rc, s, _ = run(self.fresh(), FP, counts(SAMPLE_A), "B")
        self.assertEqual((rc, s["verdict"], s["tally"]["discordant"]), (1, "MISMATCH", 6))

    def test_alternatives_are_scored_with_the_same_rule(self):
        d = self.fresh()
        run(d, FP, counts(SAMPLE_A), "B")
        rows = (d / "out" / "fingerprints.tsv").read_text().splitlines()
        verdicts = {r.split("\t")[0]: r.split("\t")[-1] for r in rows[1:]}
        self.assertEqual(verdicts, {"A": "MATCH", "B": "MISMATCH"})

    def test_unknown_fingerprint_is_incomplete(self):
        rc, s, _ = run(self.fresh(), FP, counts(SAMPLE_A), "C")
        self.assertEqual((rc, s["verdict"]), (3, "INCOMPLETE"))
        self.assertIn("fingerprint_not_found", s["reasons"])

    def test_no_reads_is_incomplete_not_match(self):
        rc, s, _ = run(self.fresh(), FP, counts([]), "A")
        self.assertEqual((rc, s["tally"]["uncovered"]), (3, 6))
        self.assertIn("too_few_defining_concordant", s["reasons"])

    def test_background_alone_never_matches(self):
        """Фон совпал, определяющие маркеры не покрыты: образец «не из B» ещё не «из A»."""
        rows = [r for r in SAMPLE_A if r[0] >= 40]
        rc, s, _ = run(self.fresh(), FP, counts(rows), "A")
        self.assertEqual((rc, s["tally"]["concordant"], s["tally"]["defining_concordant"]), (3, 3, 0))

    def test_zero_depth_is_uncovered_even_with_min_depth_zero(self):
        rule = list(RULE)
        rule[1] = "0"
        rc, s, _ = run(self.fresh(), FP, counts([(10, 0, 0, 0, 0)]), "A", rule)
        self.assertEqual((rc, s["tally"]["uncovered"]), (3, 6))

    def test_mixture_is_incomplete(self):
        """Смесь A и B поровну: маркеры смешаны, ни совпадения, ни расхождения."""
        mix = [(10, 0, 15, 0, 15), (20, 15, 0, 15, 0), (30, 15, 0, 15, 0),
               (40, 15, 15, 0, 0), (50, 0, 15, 0, 15), (60, 15, 0, 15, 0)]
        for claim in ("A", "B"):
            with self.subTest(claim=claim):
                rc, s, _ = run(self.fresh(), FP, counts(mix), claim)
                self.assertEqual(rc, 3)
                self.assertIn("mixed_signal", s["reasons"])
                self.assertEqual(s["tally"]["ambiguous"], 6)

    def test_reference_inversion_is_caught(self):
        """Отпечаток, записанный основанием референса вместо основания линии, расходится."""
        inverted = FP.replace("A\ta1\tchr\t10\tT", "A\ta1\tchr\t10\tC").replace(
            "A\ta2\tchr\t20\tG", "A\ta2\tchr\t20\tA")
        rc, s, _ = run(self.fresh(), inverted, counts(SAMPLE_A), "A")
        self.assertEqual((rc, s["tally"]["discordant"]), (1, 2))

    def test_invalid_rule_is_input_error(self):
        for bad in (["--min-support-pct", "20", "--max-support-pct", "20"],
                    ["--min-support-pct", "120", "--max-support-pct", "20"]):
            with self.subTest(bad=bad):
                rule = list(RULE)
                for k, v in zip(bad[::2], bad[1::2]):
                    rule[rule.index(k) + 1] = v
                rc, s, _ = run(self.fresh(), FP, counts(SAMPLE_A), "A", rule)
                self.assertEqual((rc, s), (2, None))

    def test_missing_threshold_is_input_error(self):
        rc, _, p = run(self.fresh(), FP, counts(SAMPLE_A), "A", RULE[:-2])
        self.assertEqual(rc, 2)
        self.assertIn("--max-ambiguous", p.stderr)

    def test_duplicate_position_is_input_error(self):
        rc, _, _ = run(self.fresh(), FP + "A\ta1bis\tchr\t10\tA\tdefining\n", counts(SAMPLE_A), "A")
        self.assertEqual(rc, 2)
        rc, _, _ = run(self.fresh(), FP, counts(SAMPLE_A + [(10, 0, 0, 0, 30)]), "A")
        self.assertEqual(rc, 2)

    def test_bad_base_and_role_are_input_errors(self):
        self.assertEqual(run(self.fresh(), FP.replace("\tT\tdefining", "\tN\tdefining", 1), counts(SAMPLE_A), "A")[0], 2)
        self.assertEqual(run(self.fresh(), FP.replace("\tdefining", "\tdefines", 1), counts(SAMPLE_A), "A")[0], 2)


class PileupTests(unittest.TestCase):
    """Разбор столбца оснований mpileup."""

    CASES = [
        ("A", "..,,", {"A": 4}),
        ("A", "^].C$", {"A": 1, "C": 1}),              # начало прочтения с MAPQ ']' и конец
        ("G", ".+2AC,-3TTT.", {"G": 3}),                # вставки и делеции после основания не считаются
        ("T", "*#tT", {"T": 2}),                        # делеции не основания
        ("C", "a+12ACGTACGTACGTg", {"A": 1, "G": 1}),   # длина из двух цифр
        ("C", "", {}),
        ("N", ".,A", {"A": 1}),                         # референс N: точки не дают основания
        ("C", "^+.", {"C": 1}),                         # символ MAPQ может быть '+'
    ]

    def test_count_bases(self):
        for ref, col, want in self.CASES:
            with self.subTest(col=col):
                got = count_bases(ref, col)
                self.assertEqual({k: v for k, v in got.items() if v}, want)

    def test_count_bases_rejects_unknown_symbol(self):
        with self.assertRaises(ValueError):
            count_bases("A", ".?.")


class BarcodeTests(unittest.TestCase):
    def test_barcode_hierarchy(self):
        rows = [{"lineage": l, "position": p, "ref": "A", "alt": "G"}
                for l, p in [("4", "1"), ("4.9", "2"), ("4.9.1", "3"), ("4.1", "4"), ("2", "5")]]
        fp = {(r[0], r[1]): (r[4], r[5]) for r in fingerprints(rows, "c")}
        self.assertEqual(fp[("4.9", "lineage4.9:2")], ("G", "defining"))
        self.assertEqual(fp[("4.9", "lineage4:1")], ("G", "background"))      # предок: основание линии
        self.assertNotIn(("4.9", "lineage4.9.1:3"), fp)                        # потомок: не ограничен
        self.assertEqual(fp[("4.9", "lineage4.1:4")], ("A", "background"))    # сестра: предковое
        self.assertEqual(fp[("4.9", "lineage2:5")], ("A", "background"))
        self.assertEqual(fp[("4.1", "lineage4.9:2")], ("A", "background"))

    def test_barcode_lineage_prefix_is_by_component(self):
        """4.1 не предок 4.10: сравнение по компонентам имени, а не по строке."""
        rows = [{"lineage": "4.1", "position": "1", "ref": "A", "alt": "G"},
                {"lineage": "4.10", "position": "2", "ref": "C", "alt": "T"}]
        fp = {(r[0], r[1]): (r[4], r[5]) for r in fingerprints(rows, "c")}
        self.assertEqual(fp[("4.10", "lineage4.1:1")], ("A", "background"))


if __name__ == "__main__":
    unittest.main()
