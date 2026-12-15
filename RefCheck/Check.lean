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

/-- Спецификация: в референсе остаток белка номер `k` (1-базный) равен `aa`. -/
def RefResidue (g : Genome) (l : Locus) (k : Nat) (aa : AA) : Prop :=
  1 ≤ k ∧ (translate l.table (l.seq g))[k - 1]? = some aa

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
  let codon := [3 * (k - 1), 3 * (k - 1) + 1, 3 * (k - 1) + 2].filterMap l.toGenomic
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
      let j := i / 3
      j == k - 1 || (tailFree && j > k - 1) || decide (l.residueAt g' j = l.residueAt g j)

/-! ### 4. Целостность аннотации гена -/

structure CdsIntegrity where
  lengthMod3 : Bool
  startOk : Bool
  stopOk : Bool
  internalStops : List Nat   -- 1-базные номера кодонов
  hasN : Bool
  deriving Repr

/-- Спецификация считается прямо по полной трансляции (гены короткие). -/
def cdsIntegrity (g : Genome) (l : Locus) : CdsIntegrity :=
  let s := l.seq g
  let p := translate l.table s
  { lengthMod3 := s.length % 3 == 0
    startOk := match s with
      | a :: b :: c :: _ => l.table.isStart a b c
      | _ => false
    stopOk := p.getLast? == some .Ter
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

end RefCheck
