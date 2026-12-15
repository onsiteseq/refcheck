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

-- GenBank-локации
#guard (parseLocation "complement(2153889..2156111)").map (fun (s, st, p) => (s.map (·.start), st == .minus, p))
  == some ([2153889], true, false)
#guard (parseLocation "join(1..10,20..30)").map (fun (s, _, _) => s.map fun x => (x.start, x.len))
  == some [(1, 10), (20, 11)]
#guard (parseLocation "<1..>300").map (fun (_, _, p) => p) == some true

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
