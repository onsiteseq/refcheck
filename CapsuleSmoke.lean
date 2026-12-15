import RefCheck.Check

open RefCheck

-- Invented sequence and coordinates; no biological source.
private def g : Genome := fun i => (nucsOfString "ATGTCCAACAT")[i - 1]?.getD .N
private def splitCDS : Locus := ⟨"example", [⟨1, 4⟩, ⟨7, 2⟩], .plus, table1, none⟩
private def reverseCDS : Locus := ⟨"example", [⟨9, 3⟩], .minus, table1, none⟩

/-- The same executable predicates as the RefCheck core. -/
def main : IO UInt32 := do
  let coordinate := splitCDS.toGenomic 4 == some 7 && reverseCDS.toGenomic 0 == some 11
  let refOk := checkRefResidue g splitCDS 1 .Met && checkRefResidue g splitCDS 2 .Ter
  let wrong := !checkRefResidue g splitCDS 2 .Trp
  let reversed := checkRefResidue g reverseCDS 1 .Met
  return if coordinate && refOk && wrong && reversed then 0 else 1
