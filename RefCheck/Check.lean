/-
RefCheck.Check — утверждения каталога и проверки с доказанной корректностью.

Каждая проверка — булева функция, для которой доказано «true ⇔ спецификация»,
где спецификация сформулирована через полную трансляцию гена
(`translate`, `Locus.seq`), а не через быстрые функции. Отчёт «ok» значит
ровно то, что написано в спецификации; «mismatch» — что она ложна.
-/
import RefCheck.Locus

set_option linter.deprecated false

namespace RefCheck

/-! ### 1. Эталонный остаток белка (p.Ser450…) -/

/-- Спецификация: в референсе остаток белка номер `k` (1-базный) равен `aa`.
Белок — `Locus.protein`: трансляция от первого полного кодона (рамка `frame`).
Для полной CDS это трансляция всего гена (`Locus.protein_complete`); для
5'-частичной нумерация идёт от первого полного кодона записи — так же, как в
её `/translation` и в белке, на который ссылается аннотация. -/
def RefResidue (g : Genome) (l : Locus) (k : Nat) (aa : AA) : Prop :=
  1 ≤ k ∧ (l.protein g)[k - 1]? = some aa

def checkRefResidue (g : Genome) (l : Locus) (k : Nat) (aa : AA) : Bool :=
  decide (1 ≤ k ∧ l.residueAt g (k - 1) = some aa)

theorem checkRefResidue_iff (g : Genome) (l : Locus) (k : Nat) (aa : AA) :
    checkRefResidue g l k aa = true ↔ RefResidue g l k aa := by
  simp [checkRefResidue, RefResidue, Locus.residueAt_eq]

/-! ### 2. Эталонные основания по координатам c./n. -/

/-- Координаты HGVS от `c1` до `c2` включительно; нуля в HGVS нет (c.-1 → c.1). -/
def cRange (c1 c2 : Int) : List Int :=
  ((List.range ((c2 - c1).toNat + 1)).map (fun (i : Nat) => c1 + (i : Int))).filter (· != 0)

/-- Спецификация: в референсе на координатах `cs` стоят основания `bs`
(для c.>0 это основания кодирующей последовательности — см. `baseAtC_pos`). -/
def RefBases (g : Genome) (l : Locus) (cs : List Int) (bs : List Nuc) : Prop :=
  cs.map (l.baseAtC g) = bs.map some

def checkRefBases (g : Genome) (l : Locus) (cs : List Int) (bs : List Nuc) : Bool :=
  decide (cs.map (l.baseAtC g) = bs.map some)

theorem checkRefBases_iff (g : Genome) (l : Locus) (cs : List Int) (bs : List Nuc) :
    checkRefBases g l cs bs = true ↔ RefBases g l cs bs := by
  simp [checkRefBases, RefBases]

/-! ### 3. Согласованность записи VCF с названием варианта -/

/-- REF записи VCF совпадает с геномом. -/
def VcfRefMatches (g : Genome) (pos : Nat) (ref : List Nuc) : Prop :=
  (List.range ref.length).map (fun j => g (pos + j)) = ref

/-- Спецификация белкового варианта `p.{ref}{k}{alt}` в кодировке VCF:
REF совпадает с геномом, до правки остаток `k` равен `ref`, после
правки — `alt`. -/
def VcfProtein (g : Genome) (l : Locus) (k : Nat) (ref alt : AA)
    (pos : Nat) (vref valt : List Nuc) : Prop :=
  VcfRefMatches g pos vref ∧ RefResidue g l k ref ∧ RefResidue (applyEdit g pos valt) l k alt

def checkVcfProtein (g : Genome) (l : Locus) (k : Nat) (ref alt : AA)
    (pos : Nat) (vref valt : List Nuc) : Bool :=
  decide ((List.range vref.length).map (fun j => g (pos + j)) = vref)
    && checkRefResidue g l k ref && checkRefResidue (applyEdit g pos valt) l k alt

theorem checkVcfProtein_iff (g : Genome) (l : Locus) (k : Nat) (ref alt : AA)
    (pos : Nat) (vref valt : List Nuc) :
    checkVcfProtein g l k ref alt pos vref valt = true ↔ VcfProtein g l k ref alt pos vref valt := by
  simp only [checkVcfProtein, VcfProtein, VcfRefMatches, Bool.and_eq_true, decide_eq_true_eq,
    checkRefResidue_iff, and_assoc]

/-- Спецификация нуклеотидного варианта `c.{c}{ref}>{alt}` в кодировке VCF. -/
def VcfBase (g : Genome) (l : Locus) (c : Int) (ref alt : Nuc)
    (pos : Nat) (vref valt : List Nuc) : Prop :=
  VcfRefMatches g pos vref ∧ RefBases g l [c] [ref] ∧ RefBases (applyEdit g pos valt) l [c] [alt]

def checkVcfBase (g : Genome) (l : Locus) (c : Int) (ref alt : Nuc)
    (pos : Nat) (vref valt : List Nuc) : Bool :=
  decide ((List.range vref.length).map (fun j => g (pos + j)) = vref)
    && checkRefBases g l [c] [ref] && checkRefBases (applyEdit g pos valt) l [c] [alt]

theorem checkVcfBase_iff (g : Genome) (l : Locus) (c : Int) (ref alt : Nuc)
    (pos : Nat) (vref valt : List Nuc) :
    checkVcfBase g l c ref alt pos vref valt = true ↔ VcfBase g l c ref alt pos vref valt := by
  simp only [checkVcfBase, VcfBase, VcfRefMatches, Bool.and_eq_true, decide_eq_true_eq,
    checkRefBases_iff, and_assoc]

/-- Позиции, где правка реально меняет основание. -/
def changedPositions (pos : Nat) (vref valt : List Nuc) : List Nat :=
  ((List.range valt.length).filter (fun j => vref.getD j .N != valt.getD j .N)).map (pos + ·)

/-- Все изменённые позиции лежат в кодоне `k` (1-базный). -/
def editConfinedToCodon (l : Locus) (k : Nat) (pos : Nat) (vref valt : List Nuc) : Bool :=
  let codon := [l.codonIdx (k - 1) 0, l.codonIdx (k - 1) 1, l.codonIdx (k - 1) 2].filterMap l.toGenomic
  (changedPositions pos vref valt).all (codon.contains ·)

/-- Правка, названная как вариант одного кодона `k`, не должна менять другие
остатки белка (синонимичные замены соседних кодонов допустимы — HGVS их не
называет). Для стоп-приобретения и потери стопа не важны кодоны после `k`
и позиции после конца CDS. Остатки сравниваются через `residueAt`, т.е. по
полной трансляции (`residueAt_eq`). -/
def otherResiduesUnchanged (g : Genome) (l : Locus) (k : Nat) (alt : AA) (ext : Bool)
    (pos : Nat) (vref valt : List Nuc) : Bool :=
  let g' := applyEdit g pos valt
  let tailFree := alt == .Ter || ext
  (changedPositions pos vref valt).all fun p =>
    match l.ofGenomicFast p with
    | none => tailFree
    | some i =>
      -- основания до первого полного кодона (рамка частичной CDS) ни в один остаток не входят
      if i < l.frame then true else
      let j := (i - l.frame) / 3
      j == k - 1 || (tailFree && j > k - 1) || decide (l.residueAt g' j = l.residueAt g j)

/-! ### 4. Целостность аннотации гена -/

structure CdsIntegrity where
  lengthMod3 : Bool
  startOk : Bool
  stopOk : Bool
  internalStops : List Nat   -- 1-базные номера кодонов
  hasN : Bool
  deriving Repr

/-- Спецификация считается прямо по полной трансляции (гены короткие).
Для частичной CDS то, чего в записи нет по объявлению, не проверяется: у
5'-частичной нет старт-кодона, у 3'-частичной — стопа и кратности трём. Это
отмечается в `loci.tsv` (столбцы `frame`, `partial`), а не выдаётся за проверку. -/
def cdsIntegrity (g : Genome) (l : Locus) : CdsIntegrity :=
  let s := l.cds g
  let p := l.protein g
  { lengthMod3 := l.partial3 || s.length % 3 == 0
    startOk := !l.init || match s with
      | a :: b :: c :: _ => l.table.isStart a b c
      | _ => false
    stopOk := l.partial3 || p.getLast? == some .Ter
    internalStops :=
      ((List.range (p.length - 1)).filter (fun i => p.getD i .Xaa == .Ter)).map (· + 1)
    hasN := s.contains .N }

/-- Фаза GFF для экзона: сколько оснований пропустить до первого целого кодона.
Ожидаемая фаза i-го экзона определяется суммарной длиной предыдущих. -/
def expectedPhases (lens : List Nat) : List Nat :=
  let rec go : Nat → List Nat → List Nat
    | _, [] => []
    | acc, n :: rest => ((3 - acc % 3) % 3) :: go (acc + n) rest
  go 0 lens

/-- Спецификация фазы: экзон с фазой φ начинается с φ «хвостовых» оснований
незавершённого кодона, т.е. (φ + накопленная длина) ≡ 0 (mod 3). -/
theorem expectedPhases_spec : ∀ (acc : Nat) (lens : List Nat) (i : Nat) (φ : Nat),
    (expectedPhases.go acc lens)[i]? = some φ →
    (φ + acc + (lens.take i).sum) % 3 = 0 := by
  intro acc lens
  induction lens generalizing acc with
  | nil => intro i φ h; simp [expectedPhases.go] at h
  | cons n rest ih =>
    intro i φ h
    cases i with
    | zero =>
      simp [expectedPhases.go] at h
      subst h; simp; omega
    | succ i =>
      simp only [expectedPhases.go, List.getElem?_cons_succ] at h
      have := ih (acc + n) i φ h
      simp only [List.take_succ_cons, List.sum_cons]
      omega

/-- Ожидаемые фазы, когда фаза первого экзона объявлена (`φ0`): у 5'-частичной
CDS первый экзон начинается внутри кодона. При `φ0 = 0` — то же, что `expectedPhases`. -/
def expectedPhasesFrom (φ0 : Nat) (lens : List Nat) : List Nat :=
  expectedPhases.go ((3 - φ0 % 3) % 3) lens

theorem expectedPhasesFrom_zero (lens : List Nat) : expectedPhasesFrom 0 lens = expectedPhases lens := rfl

/-- Первая ожидаемая фаза — объявленная; проверяются остальные (`expectedPhases_spec`). -/
theorem expectedPhasesFrom_head (φ0 n : Nat) (rest : List Nat) (h : φ0 < 3) :
    (expectedPhasesFrom φ0 (n :: rest)).head? = some φ0 := by
  simp only [expectedPhasesFrom, expectedPhases.go, List.head?_cons, Option.some.injEq]
  omega

/-! ### 5. Эталонные основания по координате генома

Для каталогов, которые называют позицию в геноме напрямую, без координат гена:
баркоды линий (Napier 2020), таблицы отличий между эталонами. Отдельный вид
утверждения нужен потому, что переводить такую позицию в координату c./n.
пришлось бы в недоказанном адаптере. -/

/-- Спецификация: в референсе начиная с позиции `pos` (1-базной) стоят основания `bs`. -/
def GenomeBases (g : Genome) (pos : Nat) (bs : List Nuc) : Prop := VcfRefMatches g pos bs

def checkGenomeBases (g : Genome) (pos : Nat) (bs : List Nuc) : Bool :=
  decide ((List.range bs.length).map (fun j => g (pos + j)) = bs)

theorem checkGenomeBases_iff (g : Genome) (pos : Nat) (bs : List Nuc) :
    checkGenomeBases g pos bs = true ↔ GenomeBases g pos bs := by
  simp [checkGenomeBases, GenomeBases, VcfRefMatches]

/-! ### 6. Трансляция, объявленная аннотацией (`/translation=`)

Независимая сверка рамки: если `codon_start`, цепь, экзоны или таблица кода
разобраны неверно, белок не совпадёт с тем, что записал сам источник. -/

/-- Белок без завершающего стопа — так NCBI записывает `/translation`. -/
def dropTerminalStop (p : List AA) : List AA :=
  if p.getLast? = some .Ter then p.dropLast else p

/-- Остаток по неполному последнему кодону 3'-частичной CDS. NCBI транслирует его,
когда двух оснований хватает: все четыре достройки кодона дают один остаток
(`CC?` — всегда Pro). Одно основание или неоднозначная пара — остатка нет. -/
def tailResidue (g : Genome) (l : Locus) : Option AA :=
  let s := l.cds g
  if l.partial3 ∧ s.length % 3 = 2 then
    match s.drop (s.length - 2) with
    | [a, b] =>
      let r := l.table.trans a b .A
      if [Nuc.C, .G, .T].all (fun c => l.table.trans a b c == r) then some r else none
    | _ => none
  else none

/-- Спецификация: белок локуса (без завершающего стопа) равен объявленному `aas`,
либо — у 3'-частичной CDS — равен ему вместе с однозначным остатком неполного
последнего кодона (`tailResidue`). -/
def AnnotatedTranslation (g : Genome) (l : Locus) (aas : List AA) : Prop :=
  dropTerminalStop (l.protein g) = aas ∨ (∃ x, tailResidue g l = some x ∧ l.protein g ++ [x] = aas)

def checkAnnotatedTranslation (g : Genome) (l : Locus) (aas : List AA) : Bool :=
  decide (dropTerminalStop (l.protein g) = aas) ||
    match tailResidue g l with
    | some x => decide (l.protein g ++ [x] = aas)
    | none => false

theorem checkAnnotatedTranslation_iff (g : Genome) (l : Locus) (aas : List AA) :
    checkAnnotatedTranslation g l aas = true ↔ AnnotatedTranslation g l aas := by
  unfold checkAnnotatedTranslation AnnotatedTranslation
  cases ht : tailResidue g l with
  | none => simp
  | some x => simp

/-- Совпадение с объявленной трансляцией переносится на каждый остаток из полных
кодонов: ok по `/translation` значит, что любой такой остаток (кроме завершающего
стопа) совпадает с белком, который записал источник. -/
theorem annotated_residue (g : Genome) (l : Locus) (aas : List AA) (k : Nat)
    (h : AnnotatedTranslation g l aas) (hk : k < (dropTerminalStop (l.protein g)).length) :
    l.residueAt g k = aas[k]? := by
  rw [Locus.residueAt_eq]
  rcases h with h | ⟨x, _, h⟩
  · rw [← h]
    unfold dropTerminalStop at hk ⊢
    split
    · rename_i hs
      rw [if_pos hs] at hk
      rw [List.getElem?_dropLast, if_pos (by simpa using hk)]
    · rfl
  · rw [← h, List.getElem?_append_left]
    unfold dropTerminalStop at hk
    split at hk
    · simp at hk; omega
    · exact hk

end RefCheck
