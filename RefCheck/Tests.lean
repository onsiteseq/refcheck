/-
Тесты разборщиков (недоказанная часть) — выполняются при сборке (`#guard`).
-/
import RefCheck.Run

namespace RefCheck.Tests
open RefCheck

def showH : Hgvs → String
  | .pSub r k a e => s!"pSub {r.code3} {k} {a.code3} {e}"
  | .pClaims cs kind => s!"pClaims {cs.map fun (a, k) => a.code3 ++ toString k} {kind}"
  | .nSub c r a => s!"nSub {c} {r.toChar} {a.toChar}"
  | .nRefSeq c1 c2 bs kind => s!"nRefSeq {c1} {c2} {nucsToString bs} {kind}"
  | .unsupported _ => "unsupported"

#guard showH (parseHgvs "p.Ser450Leu") == "pSub Ser 450 Leu false"
#guard showH (parseHgvs "p.Tyr145*") == "pSub Tyr 145 Ter false"
#guard showH (parseHgvs "p.Ter741Argext*?") == "pSub Ter 741 Arg true"
#guard showH (parseHgvs "p.Ter839ext*?") == "pClaims [Ter839] ext"
#guard showH (parseHgvs "p.Ala368fs") == "pClaims [Ala368] fs"
#guard showH (parseHgvs "p.Phe425_Gly426del") == "pClaims [Phe425, Gly426] del"
#guard showH (parseHgvs "p.Ser431_Gln432insHis") == "pClaims [Ser431, Gln432] ins"
#guard showH (parseHgvs "p.Leu443_Lys446delinsProGln") == "pClaims [Leu443, Lys446] delins"
#guard showH (parseHgvs "p.Met1?") == "pClaims [Met1] start_lost"
#guard showH (parseHgvs "p.TrpLeu266*") == "unsupported"
#guard showH (parseHgvs "c.-15C>T") == "nSub -15 C T"
#guard showH (parseHgvs "c.102G>A") == "nSub 102 G A"
#guard showH (parseHgvs "n.1401A>G") == "nSub 1401 A G"
#guard showH (parseHgvs "c.-340delC") == "nRefSeq -340 -340 C del"
#guard showH (parseHgvs "c.-102_-97delTCGGGGinsC") == "nRefSeq -102 -97 TCGGGG delins"
#guard showH (parseHgvs "n.1326dupA") == "nRefSeq 1326 1326 A dup"
#guard showH (parseHgvs "c.-264_-263insTT") == "unsupported"
#guard showH (parseHgvs "LoF") == "unsupported"
#guard showH (parseHgvs "deletion") == "unsupported"

-- координаты c. без нуля
#guard cRange (-2) 2 == [-2, -1, 1, 2]

-- GenBank-локации: (5'-частичная, 3'-частичная) в направлении гена
#guard (parseLocation "complement(2153889..2156111)").map (fun (s, st, p5, p3) => (s.map (·.start), st == .minus, p5, p3))
  == some ([2153889], true, false, false)
#guard (parseLocation "join(1..10,20..30)").map (fun (s, _, _, _) => s.map fun x => (x.start, x.len))
  == some [(1, 10), (20, 11)]
#guard (parseLocation "<1..>300").map (fun (_, _, p5, p3) => (p5, p3)) == some (true, true)
#guard (parseLocation "<1..300").map (fun (_, _, p5, p3) => (p5, p3)) == some (true, false)
#guard (parseLocation "1..>300").map (fun (_, _, p5, p3) => (p5, p3)) == some (false, true)
-- на «−» 5'-конец — верхняя координата: `>` открывает 5', `<` — 3'
#guard (parseLocation "complement(<1..300)").map (fun (_, _, p5, p3) => (p5, p3)) == some (false, true)
#guard (parseLocation "complement(1..>300)").map (fun (_, _, p5, p3) => (p5, p3)) == some (true, false)

-- GenBank: /codon_start, многострочная /translation, исключения трансляции
private def gbText : String :=
  "LOCUS       X1                        12 bp    DNA     linear   INV 01-JAN-2026\n" ++
  "FEATURES             Location/Qualifiers\n" ++
  "     CDS             <1..>12\n" ++
  "                     /gene=\"cox1\"\n" ++
  "                     /codon_start=2\n" ++
  "                     /translation=\"NH\n" ++
  "                     KD\"\n" ++
  "     CDS             1..9\n" ++
  "                     /gene=\"selX\"\n" ++
  "                     /codon_start=4\n" ++
  "                     /transl_except=(pos:4..6,aa:Sec)\n" ++
  "ORIGIN\n"
#guard (parseGenBank gbText).2.map (fun f => (f.gene, f.frame, f.partial5, f.partial3, f.translation, f.translExcept))
  == [("cox1", 1, true, true, some "NHKD", false), ("selX", 3, false, false, none, true)]

-- имена записи для привязки к контигу FASTA; две записи в файле — видно по счётчику
#guard genBankNames gbText == (1, ["X1"])
#guard genBankNames ("LOCUS       NC_000962  4411532 bp\nACCESSION   NC_000962\nVERSION     NC_000962.3\n")
  == (1, ["NC_000962", "NC_000962.3"])
#guard (genBankNames (gbText ++ gbText)).1 == 2

/-! Рамка частичной CDS: те же три основания читаются по-разному. -/

-- AAATCAGTG: в рамке 0 — Lys Ser Val, в рамке 1 (codon_start=2) — Asn Gln
private def gFrame : Genome := fun i => (nucsOfString "AAATCAGTGG")[i - 1]?.getD .N
private def lFull : Locus := { name := "x", segs := [⟨1, 9⟩], strand := .plus, table := table11 }
private def lShift : Locus := { lFull with segs := [⟨1, 10⟩], frame := 1, partial5 := true, partial3 := true }
#guard lFull.residueAt gFrame 0 == some .Lys
#guard lShift.residueAt gFrame 0 == some .Asn
#guard lShift.residueAt gFrame 1 == some .Gln
#guard lShift.residueAt gFrame 2 == some .Trp   -- GTGG → TGG
#guard checkAnnotatedTranslation gFrame lShift [.Asn, .Gln, .Trp] == true
#guard checkAnnotatedTranslation gFrame lShift [.Lys, .Ser, .Val] == false

-- GTG первым полным кодоном: у полной CDS это старт (Met), у 5'-частичной — Val
private def gStart : Genome := fun i => (nucsOfString "GTGGCTTAA")[i - 1]?.getD .N
private def lStart : Locus := { name := "s", segs := [⟨1, 9⟩], strand := .plus, table := table11 }
#guard lStart.residueAt gStart 0 == some .Met
#guard { lStart with partial5 := true }.residueAt gStart 0 == some .Val
#guard (cdsIntegrity gStart lStart).startOk == true
-- у 5'-частичной старт не проверяется (не выдаётся за проверку: см. loci.tsv)
#guard (cdsIntegrity gStart { lStart with partial5 := true }).startOk == true

-- фазы GFF при объявленной первой фазе 2: экзон 10 = 2 + 8 оснований, 8 = 2 кодона + 2,
-- второму экзону остаётся 1 основание до конца кодона → фаза 1
#guard expectedPhasesFrom 0 [10, 8] == expectedPhases [10, 8]
#guard expectedPhasesFrom 2 [10, 8] == [2, 1]

-- порядок сегментов — из записи, без сортировки: ген через начало кольца (CAPS-348)
private def segsOf (loc : String) : Option (List (Nat × Nat)) :=
  (parseLocation loc).map fun (s, _, _, _) => s.map fun x => (x.start, x.len)
#guard segsOf "join(10..12,1..6)" == some [(10, 3), (1, 6)]
-- «−»: обе формы INSDC дают один и тот же порядок вдоль «+»-цепи
#guard segsOf "complement(join(10..12,1..6))" == some [(10, 3), (1, 6)]
#guard segsOf "join(complement(1..6),complement(10..12))" == some [(10, 3), (1, 6)]
#guard segsOf "complement(join(1..3,7..9))" == some [(1, 3), (7, 3)]
#guard segsOf "join(complement(7..9),complement(1..3))" == some [(1, 3), (7, 3)]
#guard wrapsOrigin [⟨10, 3⟩, ⟨1, 6⟩] == true
#guard wrapsOrigin [⟨1, 3⟩, ⟨7, 3⟩] == false

-- кольцевой геном из 12 п.н.: ген «+» 10..12 + 1..6 = ATG AAA CCC → Met Lys Pro
private def gCirc : Genome := fun i => (nucsOfString "AAACCCGGGATG")[i - 1]?.getD .N
private def lWrap : Locus := { name := "w", segs := [⟨10, 3⟩, ⟨1, 6⟩], strand := .plus, table := table11, circLen := some 12 }
#guard lWrap.residueAt gCirc 0 == some .Met
#guard lWrap.residueAt gCirc 1 == some .Lys
#guard lWrap.residueAt gCirc 2 == some .Pro
-- сортировка дала бы AAA CCC ATG → Lys Pro Met
#guard { lWrap with segs := [⟨1, 6⟩, ⟨10, 3⟩] }.residueAt gCirc 0 == some .Lys
#guard lWrap.wrapsOnLinear == false
#guard { lWrap with circLen := none }.wrapsOnLinear == true

-- имя маркера
#guard parseMarkerName "G143A" == some ('G', 143, 'A')


/-! Проверка оснований по координате генома (режим genome): геном 1-базный. -/

private def gTest : Genome := fun i => [Nuc.A, .C, .G, .T].getD (i - 1) .N

#guard checkGenomeBases gTest 1 (nucsOfString "ACGT") == true
#guard checkGenomeBases gTest 2 (nucsOfString "CG") == true
#guard checkGenomeBases gTest 2 (nucsOfString "AC") == false   -- сдвиг на одну позицию
#guard checkGenomeBases gTest 1 (nucsOfString "") == true       -- пустое утверждение ничего не проверяет
#guard checkGenomeBases gTest 4 (nucsOfString "TA") == false    -- за концом последовательности

end RefCheck.Tests
