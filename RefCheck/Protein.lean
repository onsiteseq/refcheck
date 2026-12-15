namespace RefCheck.Protein

inductive Verdict where
  | matched | mismatch | unresolved
  deriving DecidableEq, Repr

def Verdict.label : Verdict → String
  | .matched => "MATCH"
  | .mismatch => "MISMATCH"
  | .unresolved => "UNRESOLVED"

/-- Interpret the supplied position as 1-based. Zero, out of range, and
unknown `X` provide no observation. The bundle validator checks the alphabet. -/
def observedAt (sequence : Array Char) (position : Nat) : Option Char :=
  if position = 0 then none
  else match sequence[position - 1]? with
    | some actual => if actual = 'X' then none else some actual
    | none => none

def check (sequence : Array Char) (position : Nat) (expected : Char) : Verdict :=
  match observedAt sequence position with
  | none => .unresolved
  | some actual => if actual = expected then .matched else .mismatch

theorem matched_iff (sequence : Array Char) (position : Nat) (expected : Char) :
    check sequence position expected = .matched ↔
      position ≠ 0 ∧ sequence[position - 1]? = some expected ∧ expected ≠ 'X' := by
  unfold check observedAt
  by_cases hp : position = 0
  · simp [hp]
  · cases sequence[position - 1]? with
    | none => simp [hp]
    | some a =>
      by_cases ha : a = 'X'
      · subst a
        simp [hp, eq_comm]
      · by_cases he : a = expected
        · subst expected
          simp [hp, ha]
        · simp [hp, ha, he]

theorem mismatch_iff (sequence : Array Char) (position : Nat) (expected : Char) :
    check sequence position expected = .mismatch ↔
      ∃ actual, position ≠ 0 ∧ sequence[position - 1]? = some actual ∧
        actual ≠ 'X' ∧ actual ≠ expected := by
  unfold check observedAt
  by_cases hp : position = 0
  · simp [hp]
  · cases sequence[position - 1]? with
    | none => simp [hp]
    | some a =>
      by_cases ha : a = 'X'
      · subst a
        simp [hp, eq_comm]
      · by_cases he : a = expected
        · subst expected
          simp [hp, ha]
        · simp [hp, ha, he]

theorem unresolved_iff (sequence : Array Char) (position : Nat) (expected : Char) :
    check sequence position expected = .unresolved ↔
      position = 0 ∨ sequence[position - 1]? = none ∨ sequence[position - 1]? = some 'X' := by
  unfold check observedAt
  by_cases hp : position = 0
  · simp [hp]
  · cases sequence[position - 1]? with
    | none => simp [hp]
    | some a =>
      by_cases ha : a = 'X'
      · subst a
        simp [hp]
      · by_cases he : a = expected
        · subst expected
          simp [hp, ha]
        · simp [hp, ha, he]

end RefCheck.Protein
