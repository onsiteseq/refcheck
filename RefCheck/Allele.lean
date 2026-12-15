import Lean.Data.Json

namespace RefCheck.Allele

structure Key where
  assembly : String
  accession : String
  position : Nat
  ref : String
  alt : String
  deriving DecidableEq, Lean.FromJson

inductive Verdict where
  | same | different | unresolved
  deriving DecidableEq, Repr

def Verdict.label : Verdict → String
  | .same => "SAME"
  | .different => "DIFFERENT"
  | .unresolved => "UNRESOLVED"

def base (s : String) : Bool := ["A", "C", "G", "T"].contains s

def Key.valid (k : Key) : Bool :=
  (k.assembly == "GRCh37" || k.assembly == "GRCh38") &&
    !k.accession.isEmpty && k.position > 0 && base k.ref && base k.alt && k.ref != k.alt

/-- Only validated forward-strand SNV keys; no normalization or liftover. -/
def checkKeys (q c : Key) : Verdict :=
  if q.valid = true ∧ c.valid = true ∧ q.assembly = c.assembly then
    if q = c then .same else .different
  else .unresolved

def check (q c : Option Key) : Verdict :=
  match q, c with
  | some a, some b => checkKeys a b
  | _, _ => .unresolved

theorem same_iff (q c : Option Key) : check q c = .same ↔
    ∃ k, q = some k ∧ c = some k ∧ k.valid = true := by
  cases q with
  | none => simp [check]
  | some q =>
    cases c with
    | none => simp [check]
    | some c =>
      by_cases h : q = c
      · subst c; simp [check, checkKeys]
      · have hc : c ≠ q := Ne.symm h
        by_cases hv : q.valid = true ∧ c.valid = true ∧ q.assembly = c.assembly
        · simp [check, checkKeys, hv, h, hc]
        · simp [check, checkKeys, hv, hc]

end RefCheck.Allele
