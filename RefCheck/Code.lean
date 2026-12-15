/-
RefCheck.Code — аминокислоты, таблицы генетического кода NCBI, трансляция.

Таблицы записаны в порядке NCBI (первое/второе/третье основание: T, C, A, G).
Опечатки в таблицах ловятся теоремами ниже, которые проверяются `decide`:
число стоп-кодонов, вырожденность, точное отличие таблицы 4 от таблицы 1.
-/
import RefCheck.Nuc

set_option linter.deprecated false

namespace RefCheck

inductive AA
  | Ala | Arg | Asn | Asp | Cys | Gln | Glu | Gly | His | Ile
  | Leu | Lys | Met | Phe | Pro | Ser | Thr | Trp | Tyr | Val
  | Ter  -- стоп
  | Xaa  -- неизвестно (кодон с N или вне последовательности)
  deriving DecidableEq, Repr, Inhabited, BEq

namespace AA

def all : List AA :=
  [Ala, Arg, Asn, Asp, Cys, Gln, Glu, Gly, His, Ile,
   Leu, Lys, Met, Phe, Pro, Ser, Thr, Trp, Tyr, Val, Ter, Xaa]

def code3 : AA → String
  | Ala => "Ala" | Arg => "Arg" | Asn => "Asn" | Asp => "Asp" | Cys => "Cys"
  | Gln => "Gln" | Glu => "Glu" | Gly => "Gly" | His => "His" | Ile => "Ile"
  | Leu => "Leu" | Lys => "Lys" | Met => "Met" | Phe => "Phe" | Pro => "Pro"
  | Ser => "Ser" | Thr => "Thr" | Trp => "Trp" | Tyr => "Tyr" | Val => "Val"
  | Ter => "Ter" | Xaa => "Xaa"

def code1 : AA → Char
  | Ala => 'A' | Arg => 'R' | Asn => 'N' | Asp => 'D' | Cys => 'C'
  | Gln => 'Q' | Glu => 'E' | Gly => 'G' | His => 'H' | Ile => 'I'
  | Leu => 'L' | Lys => 'K' | Met => 'M' | Phe => 'F' | Pro => 'P'
  | Ser => 'S' | Thr => 'T' | Trp => 'W' | Tyr => 'Y' | Val => 'V'
  | Ter => '*' | Xaa => 'X'

def ofCode3? (s : String) : Option AA :=
  if s == "*" then some Ter else all.find? (fun a => a.code3 == s)

def ofCode1? (c : Char) : Option AA := all.find? (fun a => a.code1 == c)

end AA

structure CodonTable where
  id : Nat
  /-- 64 аминокислоты в порядке NCBI. -/
  aas : List AA
  /-- индексы кодонов, допустимых как старт. -/
  starts : List Nat

def codonIndex (a b c : Nuc) : Option Nat :=
  match a.ncbiIdx, b.ncbiIdx, c.ncbiIdx with
  | some i, some j, some k => some (16 * i + 4 * j + k)
  | _, _, _ => none

namespace CodonTable

def trans (t : CodonTable) (a b c : Nuc) : AA :=
  match codonIndex a b c with
  | some i => t.aas.getD i .Xaa
  | none => .Xaa

def isStart (t : CodonTable) (a b c : Nuc) : Bool :=
  match codonIndex a b c with
  | some i => t.starts.contains i
  | none => false

/-- Остаток кодона номер `k` (с нуля) белка: первый кодон, если он
стартовый для этой таблицы, транслируется как Met (GTG/TTG у бактерий). -/
def residue (t : CodonTable) (k : Nat) (a b c : Nuc) : AA :=
  if k = 0 ∧ t.isStart a b c = true then .Met else t.trans a b c

end CodonTable

open AA in
/-- NCBI transl_table=1 (стандартный код). -/
def table1 : CodonTable where
  id := 1
  aas := [Phe, Phe, Leu, Leu, Ser, Ser, Ser, Ser, Tyr, Tyr, Ter, Ter, Cys, Cys, Ter, Trp,
          Leu, Leu, Leu, Leu, Pro, Pro, Pro, Pro, His, His, Gln, Gln, Arg, Arg, Arg, Arg,
          Ile, Ile, Ile, Met, Thr, Thr, Thr, Thr, Asn, Asn, Lys, Lys, Ser, Ser, Arg, Arg,
          Val, Val, Val, Val, Ala, Ala, Ala, Ala, Asp, Asp, Glu, Glu, Gly, Gly, Gly, Gly]
  starts := [3, 19, 35]                    -- TTG CTG ATG

/-- NCBI transl_table=11 (бактерии, археи, пластиды): аминокислоты как в 1,
другие старты. -/
def table11 : CodonTable where
  id := 11
  aas := table1.aas
  starts := [3, 19, 32, 33, 34, 35, 51]    -- TTG CTG ATT ATC ATA ATG GTG

open AA in
/-- NCBI transl_table=4 (митохондрии плесневых грибов и др.): TGA = Trp. -/
def table4 : CodonTable where
  id := 4
  aas := [Phe, Phe, Leu, Leu, Ser, Ser, Ser, Ser, Tyr, Tyr, Ter, Ter, Cys, Cys, Trp, Trp,
          Leu, Leu, Leu, Leu, Pro, Pro, Pro, Pro, His, His, Gln, Gln, Arg, Arg, Arg, Arg,
          Ile, Ile, Ile, Met, Thr, Thr, Thr, Thr, Asn, Asn, Lys, Lys, Ser, Ser, Arg, Arg,
          Val, Val, Val, Val, Ala, Ala, Ala, Ala, Asp, Asp, Glu, Glu, Gly, Gly, Gly, Gly]
  starts := [2, 3, 19, 32, 33, 34, 35, 51] -- TTA TTG CTG ATT ATC ATA ATG GTG

def tableById? : Nat → Option CodonTable
  | 1 => some table1 | 4 => some table4 | 11 => some table11 | _ => none

/-! ### Проверка самих таблиц (защита от опечаток) -/

def countAA (t : CodonTable) (a : AA) : Nat := (t.aas.filter (· == a)).length

theorem table1_length : table1.aas.length = 64 := by decide
theorem table4_length : table4.aas.length = 64 := by decide

open AA in
/-- Вырожденность стандартного кода по учебнику: Leu/Ser/Arg — 6, Met/Trp — 1,
три стопа; всего 64. -/
theorem table1_degeneracy :
    [Ala, Arg, Asn, Asp, Cys, Gln, Glu, Gly, His, Ile,
     Leu, Lys, Met, Phe, Pro, Ser, Thr, Trp, Tyr, Val, Ter].map (countAA table1)
      = [4, 6, 2, 2, 2, 2, 2, 4, 2, 3, 6, 2, 1, 2, 4, 6, 4, 1, 2, 4, 3] := by
  decide

/-- Стоп-кодоны стандартного кода — ровно TAA, TAG, TGA. -/
theorem table1_stops :
    (List.range 64).filter (fun i => table1.aas.getD i .Xaa == .Ter) = [10, 11, 14] := by
  decide

/-- Таблица 4 отличается от стандартной ровно в одном кодоне — TGA (индекс 14),
где стоп заменён на Trp. Именно это различие snpEff игнорировал для cyt_b. -/
theorem table4_vs_table1 :
    (List.range 64).filter (fun i => table4.aas.getD i .Xaa != table1.aas.getD i .Xaa) = [14]
    ∧ table4.aas.getD 14 .Xaa = .Trp ∧ table1.aas.getD 14 .Xaa = .Ter := by
  decide

/-! ### Трансляция -/

/-- Трансляция с номера кодона `k`; хвост короче кодона отбрасывается. -/
def translateFrom (t : CodonTable) : Nat → List Nuc → List AA
  | k, a :: b :: c :: rest => t.residue k a b c :: translateFrom t (k + 1) rest
  | _, _ => []

def translate (t : CodonTable) (s : List Nuc) : List AA := translateFrom t 0 s

theorem getElem?_translateFrom (t : CodonTable) :
    ∀ (k j : Nat) (s : List Nuc),
    (translateFrom t j s)[k]? =
      if h : 3 * k + 2 < s.length then
        some (t.residue (j + k) (s[3 * k]'(by omega)) (s[3 * k + 1]'(by omega)) s[3 * k + 2])
      else none := by
  intro k
  induction k with
  | zero =>
    intro j s
    match s with
    | [] => simp [translateFrom]
    | [_] => simp [translateFrom]
    | [_, _] => simp [translateFrom]
    | a :: b :: c :: rest => simp [translateFrom]
  | succ k ih =>
    intro j s
    match s with
    | [] => simp [translateFrom]
    | [_] => simp [translateFrom]
    | [_, _] => simp [translateFrom]
    | a :: b :: c :: rest =>
      simp only [translateFrom, List.getElem?_cons_succ, ih (j + 1) rest, List.length_cons]
      have e1 : 3 * (k + 1) = 3 * k + 3 := by omega
      have e2 : j + 1 + k = j + (k + 1) := by omega
      by_cases h : 3 * k + 2 < rest.length
      · have h' : 3 * (k + 1) + 2 < rest.length + 1 + 1 + 1 := by omega
        rw [dif_pos h, dif_pos h']
        simp only [e1, e2]
        rfl
      · have h' : ¬ 3 * (k + 1) + 2 < rest.length + 1 + 1 + 1 := by omega
        rw [dif_neg h, dif_neg h']

/-- Главная лемма трансляции: остаток `k` транслята — это остаток кодона,
составленного из оснований `3k, 3k+1, 3k+2`. На ней держится корректность
быстрой проверки, которая не транслирует ген целиком. -/
theorem getElem?_translate (t : CodonTable) (k : Nat) (s : List Nuc) :
    (translate t s)[k]? =
      if h : 3 * k + 2 < s.length then
        some (t.residue k (s[3 * k]'(by omega)) (s[3 * k + 1]'(by omega)) s[3 * k + 2])
      else none := by
  simpa [translate] using getElem?_translateFrom t k 0 s

end RefCheck
