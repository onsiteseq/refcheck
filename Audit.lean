import RefCheck
import RefCheck.Protein
import RefCheck.Allele
-- Аудит аксиом: допустимы только propext, Quot.sound, Classical.choice.
-- sorryAx или Lean.ofReduceBool (native_decide) = провал.
#print axioms RefCheck.Locus.toGenomic_eq
#print axioms RefCheck.Locus.seq_minus
#print axioms RefCheck.Locus.residueAt_eq
#print axioms RefCheck.Locus.baseAtC_pos
#print axioms RefCheck.Locus.cMinusOne_adjacent
#print axioms RefCheck.Locus.cToGenomic_wrap
#print axioms RefCheck.Locus.ofGenomicFast_sound
#print axioms RefCheck.checkRefResidue_iff
#print axioms RefCheck.checkRefBases_iff
#print axioms RefCheck.checkVcfProtein_iff
#print axioms RefCheck.checkVcfBase_iff
#print axioms RefCheck.checkGenomeBases_iff
#print axioms RefCheck.residueAt_applyEdit_outside
#print axioms RefCheck.expectedPhases_spec
#print axioms RefCheck.table4_vs_table1
#print axioms RefCheck.table1_degeneracy
#print axioms RefCheck.table1_stops
#print axioms RefCheck.getElem?_translate
#print axioms RefCheck.Protein.matched_iff
#print axioms RefCheck.Protein.mismatch_iff
#print axioms RefCheck.Protein.unresolved_iff
#print axioms RefCheck.Allele.same_iff
