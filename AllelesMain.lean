import RefCheck.Allele
open Lean RefCheck.Allele

def main : IO UInt32 := do
  let input ← (← IO.getStdin).getLine
  let result : Except String (Array String) := do
    let pairs : Array (Option Key × Option Key) ← fromJson? (← Json.parse input)
    return pairs.map fun (q, c) => (check q c).label
  match result with
  | .ok labels => IO.println (toJson labels).compress; return 0
  | .error reason => IO.eprintln reason; return 1
