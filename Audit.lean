import RefCheck
import RefCheck.Protein
import RefCheck.Allele
import RefCheck.Identity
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
#print axioms RefCheck.Locus.protein_complete
#print axioms RefCheck.Locus.baseAt_codonIdx
#print axioms RefCheck.expectedPhasesFrom_head
#print axioms RefCheck.checkAnnotatedTranslation_iff
#print axioms RefCheck.annotated_residue
#print axioms RefCheck.table4_vs_table1
#print axioms RefCheck.table1_degeneracy
#print axioms RefCheck.table1_stops
#print axioms RefCheck.getElem?_translate
#print axioms RefCheck.Protein.matched_iff
#print axioms RefCheck.Protein.mismatch_iff
#print axioms RefCheck.Protein.unresolved_iff
#print axioms RefCheck.Allele.same_iff
#print axioms RefCheck.Identity.classify_concordant_iff
#print axioms RefCheck.Identity.classify_discordant_iff
#print axioms RefCheck.Identity.classify_ambiguous_iff
#print axioms RefCheck.Identity.classify_uncovered_iff
#print axioms RefCheck.Identity.tally_partition
#print axioms RefCheck.Identity.verdict_mismatch_iff
#print axioms RefCheck.Identity.verdict_match_iff
#print axioms RefCheck.Identity.verdict_match_has_defining_evidence
#print axioms RefCheck.Identity.verdict_empty
#print axioms RefCheck.Identity.uncovered_never_discordant
