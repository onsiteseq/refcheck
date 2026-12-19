/-
RefCheck.Identity — тождество образца: «образец S — это линия L».

Каталог утверждает основание в позиции референса, а отпечаток линии — основание,
которое несёт сама линия: «в позиции P у линии L стоит B». Сравнение идёт по
основанию, а не по «ref/alt»: референс сам может нести вариант (H37Rv — линия 4.9),
и формулировка через ref/alt перевернула бы вызов.

Доказано здесь только решающее правило: как из счётчиков прочтений по маркерам
получается классификация маркера и вердикт. Вызов оснований (выравнивание,
pileup) и правильность самого отпечатка — доверенная база, и отчёт это пишет.

Маркер бывает двух ролей:
* `defining` — основание, которое отличает линию (у неё оно есть, у остальных нет);
* `background` — основание, которое линия НЕ должна нести (маркеры чужих линий).
Совпадения на фоновых маркерах почти ничего не говорят: их даёт любой образец
другой ветви. Поэтому MATCH требует совпадений именно на определяющих маркерах.
-/
import RefCheck.Nuc

set_option linter.deprecated false
-- Одна тактика на четыре теоремы классификации: не каждой нужны все леммы списка.
set_option linter.unusedSimpArgs false

namespace RefCheck.Identity

open RefCheck

/-- Прочтения в позиции маркера по четырём основаниям. -/
structure Counts where
  a : Nat
  c : Nat
  g : Nat
  t : Nat
  deriving DecidableEq, Repr, Inhabited

def Counts.depth (x : Counts) : Nat := x.a + x.c + x.g + x.t

/-- Сколько прочтений несёт основание `b`; для `N` — ноль. -/
def Counts.support (x : Counts) : Nuc → Nat
  | .A => x.a | .C => x.c | .G => x.g | .T => x.t | .N => 0

/-- Объявленное правило. Ни одно значение не подставляется по умолчанию. -/
structure Rule where
  /-- Минимальная глубина, при которой маркер считается покрытым. -/
  minDepth : Nat
  /-- Доля ожидаемого основания (в процентах), начиная с которой маркер совпадает. -/
  minSupportPct : Nat
  /-- Доля ожидаемого основания (в процентах), до которой включительно маркер расходится. -/
  maxSupportPct : Nat
  /-- Сколько определяющих маркеров должно совпасть для MATCH (не меньше одного). -/
  minDefining : Nat
  /-- Сколько расходящихся маркеров ещё допускается (ошибки секвенирования, гомоплазия). -/
  maxDiscordant : Nat
  /-- Сколько смешанных маркеров ещё допускается (смесь, загрязнение). -/
  maxAmbiguous : Nat
  deriving Repr

/-- Правило осмысленно: пороги доли не пересекаются и не больше 100 %. -/
def Rule.valid (r : Rule) : Bool :=
  r.maxSupportPct < r.minSupportPct && r.minSupportPct ≤ 100

inductive Call | uncovered | concordant | discordant | ambiguous
  deriving DecidableEq, Repr, Inhabited

def Call.label : Call → String
  | .uncovered => "uncovered" | .concordant => "concordant"
  | .discordant => "discordant" | .ambiguous => "ambiguous"

/-- Покрыт: есть хотя бы одно прочтение и не меньше объявленной глубины. -/
def Covered (r : Rule) (x : Counts) : Prop := 0 < x.depth ∧ r.minDepth ≤ x.depth

instance (r : Rule) (x : Counts) : Decidable (Covered r x) := by
  unfold Covered; exact inferInstance

/-- Классификация одного маркера. Нулевая глубина — всегда «не покрыт»,
даже при `minDepth = 0`: отсутствие прочтений не бывает совпадением. -/
def classify (r : Rule) (x : Counts) (b : Nuc) : Call :=
  if Covered r x then
    if r.minSupportPct * x.depth ≤ 100 * x.support b then .concordant
    else if 100 * x.support b ≤ r.maxSupportPct * x.depth then .discordant
    else .ambiguous
  else .uncovered

theorem classify_uncovered_iff (r : Rule) (x : Counts) (b : Nuc) :
    classify r x b = .uncovered ↔ ¬ Covered r x := by
  unfold classify
  by_cases hc : Covered r x <;>
  by_cases h2 : r.minSupportPct * x.depth ≤ 100 * x.support b <;>
  by_cases h3 : 100 * x.support b ≤ r.maxSupportPct * x.depth <;>
  simp only [hc, h2, h3, if_true, if_false, reduceCtorEq, true_and, not_true_eq_false,
    not_false_eq_true, and_true, and_false, false_and, iff_true, iff_false, true_iff, false_iff]

theorem classify_concordant_iff (r : Rule) (x : Counts) (b : Nuc) :
    classify r x b = .concordant ↔
      Covered r x ∧ r.minSupportPct * x.depth ≤ 100 * x.support b := by
  unfold classify
  by_cases hc : Covered r x <;>
  by_cases h2 : r.minSupportPct * x.depth ≤ 100 * x.support b <;>
  by_cases h3 : 100 * x.support b ≤ r.maxSupportPct * x.depth <;>
  simp only [hc, h2, h3, if_true, if_false, reduceCtorEq, true_and, not_true_eq_false,
    not_false_eq_true, and_true, and_false, false_and, iff_true, iff_false, true_iff, false_iff]

theorem classify_discordant_iff (r : Rule) (x : Counts) (b : Nuc) :
    classify r x b = .discordant ↔
      Covered r x ∧ ¬ r.minSupportPct * x.depth ≤ 100 * x.support b ∧
        100 * x.support b ≤ r.maxSupportPct * x.depth := by
  unfold classify
  by_cases hc : Covered r x <;>
  by_cases h2 : r.minSupportPct * x.depth ≤ 100 * x.support b <;>
  by_cases h3 : 100 * x.support b ≤ r.maxSupportPct * x.depth <;>
  simp only [hc, h2, h3, if_true, if_false, reduceCtorEq, true_and, not_true_eq_false,
    not_false_eq_true, and_true, and_false, false_and, iff_true, iff_false, true_iff, false_iff]

theorem classify_ambiguous_iff (r : Rule) (x : Counts) (b : Nuc) :
    classify r x b = .ambiguous ↔
      Covered r x ∧ ¬ r.minSupportPct * x.depth ≤ 100 * x.support b ∧
        ¬ 100 * x.support b ≤ r.maxSupportPct * x.depth := by
  unfold classify
  by_cases hc : Covered r x <;>
  by_cases h2 : r.minSupportPct * x.depth ≤ 100 * x.support b <;>
  by_cases h3 : 100 * x.support b ≤ r.maxSupportPct * x.depth <;>
  simp only [hc, h2, h3, if_true, if_false, reduceCtorEq, true_and, not_true_eq_false,
    not_false_eq_true, and_true, and_false, false_and, iff_true, iff_false, true_iff, false_iff]

/-- Маркер отпечатка с наблюдением: счётчики, ожидаемое основание, роль. -/
structure Obs where
  counts : Counts
  base : Nuc
  defining : Bool
  deriving Repr, Inhabited

def Obs.call (r : Rule) (o : Obs) : Call := classify r o.counts o.base

/-- Счётчики по классам. Спецификация — сами определения через `countP`:
отдельного «быстрого» подсчёта, который надо было бы сверять, нет. -/
structure Tally where
  definingConcordant : Nat
  concordant : Nat
  discordant : Nat
  ambiguous : Nat
  uncovered : Nat
  deriving Repr, DecidableEq

def tally (r : Rule) (os : List Obs) : Tally :=
  { definingConcordant := os.countP (fun o => o.defining && o.call r == .concordant)
    concordant := os.countP (fun o => o.call r == .concordant)
    discordant := os.countP (fun o => o.call r == .discordant)
    ambiguous := os.countP (fun o => o.call r == .ambiguous)
    uncovered := os.countP (fun o => o.call r == .uncovered) }

/-- Каждый маркер попадает ровно в один класс: сумма классов = число маркеров. -/
theorem tally_partition (r : Rule) (os : List Obs) :
    (tally r os).concordant + (tally r os).discordant + (tally r os).ambiguous +
      (tally r os).uncovered = os.length := by
  simp only [tally]
  induction os with
  | nil => rfl
  | cons o os ih =>
    simp only [List.countP_cons, List.length_cons]
    cases o.call r <;> simp <;> omega

inductive Verdict | match_ | mismatch | incomplete
  deriving DecidableEq, Repr, Inhabited

def Verdict.label : Verdict → String
  | .match_ => "MATCH" | .mismatch => "MISMATCH" | .incomplete => "INCOMPLETE"

/-- Решающее правило. Расхождения важнее всего: их больше допуска — MISMATCH,
сколько бы ни совпало. MATCH — только без лишних расхождений и смесей и при
совпадении хотя бы `max 1 minDefining` определяющих маркеров. Иначе INCOMPLETE. -/
def decideVerdict (r : Rule) (t : Tally) : Verdict :=
  if r.maxDiscordant < t.discordant then .mismatch
  else if t.ambiguous ≤ r.maxAmbiguous ∧ max 1 r.minDefining ≤ t.definingConcordant then .match_
  else .incomplete

def verdict (r : Rule) (os : List Obs) : Verdict := decideVerdict r (tally r os)

theorem verdict_mismatch_iff (r : Rule) (os : List Obs) :
    verdict r os = .mismatch ↔ r.maxDiscordant < (tally r os).discordant := by
  unfold verdict decideVerdict
  by_cases h : r.maxDiscordant < (tally r os).discordant
  · simp [h]
  · simp only [h, if_false, iff_false]; split <;> simp

theorem verdict_match_iff (r : Rule) (os : List Obs) :
    verdict r os = .match_ ↔
      (tally r os).discordant ≤ r.maxDiscordant ∧ (tally r os).ambiguous ≤ r.maxAmbiguous ∧
        max 1 r.minDefining ≤ (tally r os).definingConcordant := by
  unfold verdict decideVerdict
  by_cases h : r.maxDiscordant < (tally r os).discordant
  · simp only [h, if_true, reduceCtorEq, false_iff]; omega
  · have h' : (tally r os).discordant ≤ r.maxDiscordant := by omega
    simp only [h, if_false, h', true_and]
    split <;> simp_all

/-- MATCH никогда не выдаётся без данных: хотя бы один определяющий маркер
покрыт и совпал. Пустой отпечаток или непокрытые определяющие маркеры дают
INCOMPLETE при любом правиле. -/
theorem verdict_match_has_defining_evidence (r : Rule) (os : List Obs)
    (h : verdict r os = .match_) :
    ∃ o ∈ os, o.defining = true ∧ Covered r o.counts ∧
      r.minSupportPct * o.counts.depth ≤ 100 * o.counts.support o.base := by
  have hm := (verdict_match_iff r os).1 h
  have hpos : 0 < (tally r os).definingConcordant := by omega
  simp only [tally] at hpos
  obtain ⟨o, ho, hp⟩ := List.countP_pos_iff.1 hpos
  simp only [Bool.and_eq_true, beq_iff_eq] at hp
  exact ⟨o, ho, hp.1, (classify_concordant_iff r o.counts o.base).1 (by simpa [Obs.call] using hp.2)⟩

theorem verdict_empty (r : Rule) : verdict r [] = .incomplete := by
  have hd : (tally r []).discordant = 0 := rfl
  have hc : (tally r []).definingConcordant = 0 := rfl
  unfold verdict decideVerdict
  rw [if_neg (by rw [hd]; exact Nat.not_lt_zero _)]
  rw [if_neg (fun h => by have := h.2; rw [hc] at this; omega)]

/-- Маркер без прочтений не может сделать вердикт MISMATCH: добавление
непокрытого маркера не меняет счётчик расхождений. «Не видно» ≠ «нет». -/
theorem uncovered_never_discordant (r : Rule) (o : Obs) (h : ¬ Covered r o.counts) :
    o.call r ≠ .discordant := by
  intro hd
  exact h ((classify_discordant_iff r o.counts o.base).1 hd).1

end RefCheck.Identity
