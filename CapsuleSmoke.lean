import RefCheck.Check

open RefCheck

-- Invented sequence and coordinates; no biological source.
private def g : Genome := fun i => (nucsOfString "ATGTCCAACAT")[i - 1]?.getD .N
private def splitCDS : Locus := { name := "example", segs := [⟨1, 4⟩, ⟨7, 2⟩], strand := .plus, table := table1 }
private def reverseCDS : Locus := { name := "example", segs := [⟨9, 3⟩], strand := .minus, table := table1 }

/-- The same executable predicates as the RefCheck core. -/
def main : IO UInt32 := do
  let coordinate := splitCDS.toGenomic 4 == some 7 && reverseCDS.toGenomic 0 == some 11
  let refOk := checkRefResidue g splitCDS 1 .Met && checkRefResidue g splitCDS 2 .Ter
  let wrong := !checkRefResidue g splitCDS 2 .Trp
  let reversed := checkRefResidue g reverseCDS 1 .Met
  return if coordinate && refOk && wrong && reversed then 0 else 1
