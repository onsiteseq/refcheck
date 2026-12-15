import Lean.Data.Json
import RefCheck.Protein

open Lean

private def checkGroup (g : Json) : Except String (Array String) := do
  let sequence ← g.getObjValAs? String "sequence"
  let reference := sequence.toList.toArray
  let claims ← g.getObjValAs? (Array (Nat × String)) "claims"
  claims.mapM fun (pos, expected) =>
    match expected.toList with
    | [c] => .ok (RefCheck.Protein.check reference pos c).label
    | _ => .error "expected exactly one residue"

def main : IO UInt32 := do
  let input ← (← IO.getStdin).getLine
  let result := do
    let groups ← (← Json.parse input).getArr?
    groups.mapM checkGroup
  match result with
  | .ok labels => IO.println (toJson labels).compress; return 0
  | .error reason => IO.eprintln reason; return 1
