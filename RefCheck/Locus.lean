/-
RefCheck.Locus — ген как набор экзонов на одной цепи; координаты.

Спецификация (как это понимает биолог):
  * кодирующие позиции «+»-гена — экзоны подряд по возрастанию;
  * кодирующие позиции «−»-гена — тот же список задом наперёд;
  * кодирующая последовательность — основания в этих позициях, для «−»
    комплементарные, т.е. обратный комплемент склеенных экзонов.

Реализация (`toGenomic`) не строит списков: идёт по экзонам с остатком
индекса. Теорема `toGenomic_eq` — что реализация совпадает со спецификацией.
Координаты генома 1-базные, как в GenBank/GFF/VCF.
-/
import RefCheck.Nuc
import RefCheck.Code

set_option linter.deprecated false

namespace RefCheck

/-- Экзон: `len` позиций начиная с `start` (1-базная). -/
structure Segment where
  start : Nat
  len : Nat
  deriving Repr, Inhabited, BEq, DecidableEq

def Segment.positions (s : Segment) : List Nat := List.range' s.start s.len

def Segment.last (s : Segment) : Nat := s.start + s.len - 1

structure Locus where
  name : String
  /-- экзоны в порядке прохода вдоль «+»-цепи: по возрастанию координат, а у гена,
  пересекающего начало кольцевой хромосомы, — с переходом через позицию 1
  (сначала конец записи, потом её начало). Доказательства ниже порядка не требуют. -/
  segs : List Segment
  strand : Strand
  table : CodonTable
  /-- длина кольцевой хромосомы (для координат выше старта гена у позиции 1) -/
  circLen : Option Nat := none
  /-- рамка: сколько оснований кодирующей последовательности стоит ДО первого
  полного кодона. GenBank `/codon_start=N` даёт `N - 1`, GFF — фаза первого
  CDS в порядке кодирования. У полной CDS это 0. -/
  frame : Nat := 0
  /-- 5'-конец CDS не определён (`<` на «+», `>` на «−», `start_range` в GFF):
  первый полный кодон — не инициирующий, а сама CDS — фрагмент. -/
  partial5 : Bool := false
  /-- 3'-конец CDS не определён: стоп-кодона в записи нет. -/
  partial3 : Bool := false
  /-- трансляция, объявленная аннотацией (`/translation=`), если есть. Это
  утверждение источника, а не вычисление: его сверяет `checkAnnotatedTranslation`. -/
  annotated : Option String := none

/-- Геном как тотальная функция 1-базной позиции. -/
abbrev Genome := Nat → Nuc

namespace Locus

def length (l : Locus) : Nat := (l.segs.map Segment.len).sum

/-- Спецификация: геномные позиции кодирующих оснований по порядку. -/
def positions (l : Locus) : List Nat :=
  match l.strand with
  | .plus => l.segs.flatMap Segment.positions
  | .minus => (l.segs.flatMap Segment.positions).reverse

/-- Спецификация: кодирующая последовательность (5'→3' по гену). -/
def seq (g : Genome) (l : Locus) : List Nuc := l.positions.map (fun p => orient l.strand (g p))

/-- Последовательность «+»-цепи на экзонах, склеенная по возрастанию координат. -/
def splicedPlus (g : Genome) (l : Locus) : List Nuc := (l.segs.flatMap Segment.positions).map g

/-- Ген на «−»-цепи читается как обратный комплемент склеенных экзонов. -/
theorem seq_minus (g : Genome) (l : Locus) (h : l.strand = .minus) :
    l.seq g = revcomp (l.splicedPlus g) := by
  simp [seq, positions, splicedPlus, revcomp, h, List.map_reverse, List.map_map, Function.comp_def]

theorem seq_plus (g : Genome) (l : Locus) (h : l.strand = .plus) :
    l.seq g = l.splicedPlus g := by
  simp [seq, positions, splicedPlus, h]

theorem length_positions (l : Locus) : l.positions.length = l.length := by
  have : ∀ segs : List Segment,
      (segs.flatMap Segment.positions).length = (segs.map Segment.len).sum := by
    intro segs; induction segs with
    | nil => rfl
    | cons s rest ih => simp [List.flatMap_cons, Segment.positions, ih]
  cases h : l.strand <;> simp [positions, h, this, length]

theorem length_seq (g : Genome) (l : Locus) : (l.seq g).length = l.length := by
  simp [seq, length_positions]

/-- Первый полный кодон — инициирующий: CDS не частичная с 5'-конца и рамка
нулевая. Только тогда стартовый кодон транслируется как Met (fMet). -/
def init (l : Locus) : Bool := !l.partial5 && l.frame == 0

/-- Номер, под которым первый полный кодон идёт в `CodonTable.residue`: 0, если
он инициирующий, иначе 1 — тогда правило «старт → Met» не применяется ни к
одному кодону, как в `/translation` NCBI для 5'-частичных CDS. -/
def codonBase (l : Locus) : Nat := if l.init then 0 else 1

/-- Спецификация: кодирующая последовательность от первого полного кодона. -/
def cds (g : Genome) (l : Locus) : List Nuc := (l.seq g).drop l.frame

/-- Спецификация: белок локуса — трансляция `cds` в его рамке. -/
def protein (g : Genome) (l : Locus) : List AA := translateFrom l.table l.codonBase (l.cds g)

/-- **Для полной CDS спецификация белка не изменилась**: при нулевой рамке и
определённом 5'-конце белок — это трансляция всей кодирующей последовательности,
ровно как в RefCheck 0.3.1. Учёт `codon_start` ничего не меняет для полных генов. -/
theorem protein_complete (g : Genome) (l : Locus) (h5 : l.partial5 = false) (hf : l.frame = 0) :
    l.protein g = translate l.table (l.seq g) := by
  -- без simp: он втягивает Classical.choice, а раскрытие аксиом в статье это запрещает
  have hi : l.init = true := by unfold init; rw [h5, hf]; rfl
  unfold protein codonBase cds translate
  rw [if_pos hi, hf, List.drop_zero]

end Locus

/-! ### Быстрое отображение кодирующего индекса в геномную позицию -/

def walkUp : List Segment → Nat → Option Nat
  | [], _ => none
  | s :: rest, i => if i < s.len then some (s.start + i) else walkUp rest (i - s.len)

def walkDown : List Segment → Nat → Option Nat
  | [], _ => none
  | s :: rest, i => if i < s.len then some (s.start + s.len - 1 - i) else walkDown rest (i - s.len)

theorem walkUp_eq : ∀ (segs : List Segment) (i : Nat),
    walkUp segs i = (segs.flatMap Segment.positions)[i]? := by
  intro segs
  induction segs with
  | nil => intro i; simp [walkUp]
  | cons s rest ih =>
    intro i
    simp only [walkUp, List.flatMap_cons]
    by_cases h : i < s.len
    · rw [if_pos h, List.getElem?_append_left (by simp [Segment.positions]; omega)]
      simp [Segment.positions, List.getElem?_range' h]
    · rw [if_neg h, List.getElem?_append_right (by simp [Segment.positions]; omega), ih]
      simp [Segment.positions]

theorem getElem?_rev_range' (st n i : Nat) :
    (List.range' st n).reverse[i]? = if i < n then some (st + n - 1 - i) else none := by
  by_cases h : i < n
  · rw [List.getElem?_reverse (by simp; omega), if_pos h]
    simp only [List.length_range']
    rw [List.getElem?_range' (by omega)]
    congr 1; omega
  · rw [if_neg h]; simp; omega

theorem walkDown_eq : ∀ (segs : List Segment) (i : Nat),
    walkDown segs i = (segs.flatMap (List.reverse ∘ Segment.positions))[i]? := by
  intro segs
  induction segs with
  | nil => intro i; simp [walkDown]
  | cons s rest ih =>
    intro i
    simp only [walkDown, List.flatMap_cons, Function.comp]
    by_cases h : i < s.len
    · rw [if_pos h, List.getElem?_append_left (by simp [Segment.positions]; omega)]
      simp only [Segment.positions]; rw [getElem?_rev_range', if_pos h]
    · rw [if_neg h, List.getElem?_append_right (by simp [Segment.positions]; omega), ih]
      simp [Segment.positions, Function.comp_def]

namespace Locus

/-- Реализация: геномная позиция кодирующего основания `i` (с нуля). -/
def toGenomic (l : Locus) (i : Nat) : Option Nat :=
  match l.strand with
  | .plus => walkUp l.segs i
  | .minus => walkDown l.segs.reverse i

/-- **Теорема уточнения координат**: быстрый обход экзонов даёт ровно
позицию из спецификации — для обеих цепей и любого числа экзонов. -/
theorem toGenomic_eq (l : Locus) (i : Nat) : l.toGenomic i = l.positions[i]? := by
  cases h : l.strand with
  | plus => simp [toGenomic, positions, h, walkUp_eq]
  | minus => simp [toGenomic, positions, h, walkDown_eq, List.reverse_flatMap]

/-- Основание кодирующей цепи по индексу (быстро). -/
def baseAt (g : Genome) (l : Locus) (i : Nat) : Option Nuc :=
  (l.toGenomic i).map (fun p => orient l.strand (g p))

theorem baseAt_eq (g : Genome) (l : Locus) (i : Nat) : l.baseAt g i = (l.seq g)[i]? := by
  simp [baseAt, seq, toGenomic_eq, List.getElem?_map]

/-- Индекс в кодирующей последовательности основания `j` кодона `k` (с нуля):
кодоны отсчитываются от первого полного, то есть после `frame` оснований. -/
def codonIdx (l : Locus) (k j : Nat) : Nat := l.frame + 3 * k + j

/-- Остаток белка номер `k` (с нуля), вычисленный по трём основаниям без
трансляции гена целиком. -/
def residueAt (g : Genome) (l : Locus) (k : Nat) : Option AA :=
  match l.baseAt g (l.codonIdx k 0), l.baseAt g (l.codonIdx k 1), l.baseAt g (l.codonIdx k 2) with
  | some a, some b, some c => some (l.table.residue (l.codonBase + k) a b c)
  | _, _, _ => none

/-- Основание `j` кодона `k` — это элемент `3k + j` последовательности от первого
полного кодона (`cds`). -/
theorem baseAt_codonIdx (g : Genome) (l : Locus) (k j : Nat) :
    l.baseAt g (l.codonIdx k j) = (l.cds g)[3 * k + j]? := by
  rw [baseAt_eq, codonIdx, cds, List.getElem?_drop, Nat.add_assoc]

/-- **Корректность быстрой проверки остатка**: `residueAt` равен `k`-му
остатку белка локуса — трансляции кодирующей последовательности в рамке
`frame` (`protein`). Для полной CDS это трансляция всего гена (`protein_complete`). -/
theorem residueAt_eq (g : Genome) (l : Locus) (k : Nat) :
    l.residueAt g k = (l.protein g)[k]? := by
  rw [protein, getElem?_translateFrom]
  simp only [residueAt, baseAt_codonIdx, Nat.add_zero]
  by_cases h : 3 * k + 2 < (l.cds g).length
  · rw [dif_pos h, List.getElem?_eq_getElem (by omega), List.getElem?_eq_getElem (by omega),
      List.getElem?_eq_getElem h]
  · rw [dif_neg h]
    have : (l.cds g)[3 * k + 2]? = none := by simp; omega
    rw [this]
    split <;> simp_all

/-! ### Координаты HGVS c./n. (с учётом области выше старта) -/

/-- Геномная позиция первого кодирующего основания (c.1). -/
def firstPos (l : Locus) : Option Nat := l.toGenomic 0

/-- Геномная позиция HGVS-координаты `c`: `c > 0` — внутри гена,
`c < 0` — выше старта (c.-1 — соседнее с c.1 основание с 5'-стороны);
`c = 0` в HGVS не существует. -/
def cToGenomic (l : Locus) (c : Int) : Option Nat :=
  if c > 0 then l.toGenomic (c.toNat - 1)
  else if c < 0 then
    let n := (-c).toNat
    match l.strand, l.firstPos, l.circLen with
    | .plus, some p, none => if n < p then some (p - n) else none
    | .plus, some p, some L => if n < p then some (p - n) else if n - p < L then some (L - (n - p)) else none
    | .minus, some p, none => some (p + n)
    | .minus, some p, some L => if p + n ≤ L then some (p + n) else if p + n - L ≤ L then some (p + n - L) else none
    | _, none, _ => none
  else none

def baseAtC (g : Genome) (l : Locus) (c : Int) : Option Nuc :=
  (l.cToGenomic c).map (fun p => orient l.strand (g p))

/-- Для положительных координат `c.n` — это `n`-е основание кодирующей
последовательности (спецификация), а не что-то своё. -/
theorem baseAtC_pos (g : Genome) (l : Locus) (n : Nat) :
    l.baseAtC g ((n : Int) + 1) = (l.seq g)[n]? := by
  have h1 : (n : Int) + 1 > 0 := by omega
  simp only [baseAtC, cToGenomic, if_pos h1]
  have : ((n : Int) + 1).toNat - 1 = n := by omega
  rw [this]
  exact baseAt_eq g l n

/-- c.-1 примыкает к c.1 с 5'-стороны: на «+» это позиция левее, на «−» — правее. -/
theorem cMinusOne_adjacent (l : Locus) (p : Nat) (hp : l.firstPos = some p) :
    (l.strand = .plus → 1 < p → l.cToGenomic (-1) = some (p - 1)) ∧
    (l.strand = .minus → l.circLen = none → l.cToGenomic (-1) = some (p + 1)) := by
  constructor
  · intro hs h1
    cases hc : l.circLen <;> simp [cToGenomic, hs, hp, hc, h1]
  · intro hs hc
    simp [cToGenomic, hs, hp, hc]

/-- Кольцевая хромосома: для гена на «+», начинающегося в позиции 1 (dnaA у
H37Rv), c.-n — это позиция L - n + 1, т.е. конец записи генома. -/
theorem cToGenomic_wrap (l : Locus) (L n : Nat) (hs : l.strand = .plus)
    (hp : l.firstPos = some 1) (hc : l.circLen = some L) (hn : 1 ≤ n) (hnL : n ≤ L) :
    l.cToGenomic (-(n : Int)) = some (L - n + 1) := by
  have h1 : ¬ ((-(n : Int)) > 0) := by omega
  have h2 : (-(n : Int)) < 0 := by omega
  have h3 : (-(-(n : Int))).toNat = n := by omega
  simp only [cToGenomic, if_neg h1, if_pos h2, h3, hs, hp, hc]
  rw [if_neg (by omega), if_pos (by omega)]
  congr 1; omega

/-- Индекс кодирующего основания по геномной позиции — кандидат вычисляется
арифметикой, затем ПРОВЕРЯЕТСЯ прямым отображением (поэтому корректность
не зависит от правильности арифметики). -/
def invUp : List Segment → Nat → Nat → Option Nat
  | [], _, _ => none
  | s :: rest, p, acc => if s.start ≤ p ∧ p < s.start + s.len then some (acc + (p - s.start))
                         else invUp rest p (acc + s.len)

def invDown : List Segment → Nat → Nat → Option Nat
  | [], _, _ => none
  | s :: rest, p, acc => if s.start ≤ p ∧ p < s.start + s.len then some (acc + (s.start + s.len - 1 - p))
                         else invDown rest p (acc + s.len)

def invCand (l : Locus) (p : Nat) : Option Nat :=
  match l.strand with
  | .plus => invUp l.segs p 0
  | .minus => invDown l.segs.reverse p 0

def ofGenomicFast (l : Locus) (p : Nat) : Option Nat :=
  match l.invCand p with
  | some i => if l.toGenomic i = some p then some i else none
  | none => none

theorem ofGenomicFast_sound (l : Locus) (p i : Nat) (h : l.ofGenomicFast p = some i) :
    l.toGenomic i = some p := by
  unfold ofGenomicFast at h
  cases hc : l.invCand p with
  | none => simp [hc] at h
  | some j =>
    simp only [hc] at h
    by_cases ht : l.toGenomic j = some p
    · rw [if_pos ht] at h; cases h; exact ht
    · rw [if_neg ht] at h; cases h

end Locus

/-! ### Правка генома вариантом VCF (замена REF→ALT одинаковой длины) -/

def applyEdit (g : Genome) (pos : Nat) (alt : List Nuc) : Genome :=
  fun i => if pos ≤ i ∧ i < pos + alt.length then alt.getD (i - pos) .N else g i

/-- Правка не трогает позиции вне `[pos, pos + |alt|)`. -/
theorem applyEdit_outside (g : Genome) (pos : Nat) (alt : List Nuc) (i : Nat)
    (h : i < pos ∨ pos + alt.length ≤ i) : applyEdit g pos alt i = g i := by
  simp only [applyEdit]
  rw [if_neg (by omega)]

/-- Если правка не задевает три позиции кодона `k`, остаток не меняется:
вариант «про кодон k» не может испортить соседний вызов. -/
theorem residueAt_applyEdit_outside (g : Genome) (l : Locus) (k pos : Nat) (alt : List Nuc)
    (hout : ∀ j, j < 3 → ∀ p, l.toGenomic (l.codonIdx k j) = some p →
      p < pos ∨ pos + alt.length ≤ p) :
    l.residueAt (applyEdit g pos alt) k = l.residueAt g k := by
  have hb : ∀ j, j < 3 → l.baseAt (applyEdit g pos alt) (l.codonIdx k j) = l.baseAt g (l.codonIdx k j) := by
    intro j hj
    simp only [Locus.baseAt]
    cases hp : l.toGenomic (l.codonIdx k j) with
    | none => rfl
    | some p => simp [applyEdit_outside g pos alt p (hout j hj p hp)]
  have h0 := hb 0 (by omega); have h1 := hb 1 (by omega); have h2 := hb 2 (by omega)
  simp only [Locus.residueAt, h0, h1, h2]

end RefCheck
