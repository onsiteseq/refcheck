/-
RefCheck.Report — находки, TSV/JSON-вывод.
-/
import RefCheck.Parse
import Std.Data.HashMap
import Std.Data.HashSet

set_option linter.deprecated false

namespace RefCheck

inductive Status | ok | mismatch | unsupported | notFound
  deriving DecidableEq, Repr, Inhabited, BEq

def Status.str : Status → String
  | .ok => "ok" | .mismatch => "mismatch" | .unsupported => "unsupported" | .notFound => "not_found"

structure Finding where
  source : String      -- catalogue | vcf | marker | locus
  item : String        -- вариант / маркер / локус
  gene : String
  kind : String        -- ref_residue | ref_bases | vcf_protein | vcf_base | ...
  status : Status
  expected : String := ""
  observed : String := ""
  note : String := ""
  extra : String := ""  -- группы ВОЗ и т.п.
  /-- Машиночитаемая причина статуса там, где текста заметки мало: в частности
  `gene_absent_from_annotation`, `annotation_lacks_gene_qualifier`, `no_annotation_supplied`
  и `matched_by_product`. Пусто — причина не уточнена. -/
  reason : String := ""
  deriving Inhabited

def tsvEscape (s : String) : String := (s.replace "\t" " ").replace "\n" " "

def findingsHeader : String :=
  "source\titem\tgene\tkind\tstatus\texpected\tobserved\tnote\textra\treason"

def Finding.tsv (f : Finding) : String :=
  "\t".intercalate ([f.source, f.item, f.gene, f.kind, f.status.str, f.expected, f.observed,
    f.note, f.extra, f.reason].map tsvEscape)

def jsonStr (s : String) : String := Id.run do
  let mut out := "\""
  for c in s.toList do
    if c == '"' then out := out ++ "\\\""
    else if c == '\\' then out := out ++ "\\\\"
    else if c == '\n' then out := out ++ "\\n"
    else if c == '\t' then out := out ++ "\\t"
    else if c.toNat < 0x20 then out := out ++ " "
    else out := out.push c
  return out ++ "\""

def jsonObj (kvs : List (String × String)) : String :=
  "{" ++ ", ".intercalate (kvs.map fun (k, v) => jsonStr k ++ ": " ++ v) ++ "}"

def jsonArr (xs : List String) : String := "[" ++ ", ".intercalate xs ++ "]"

def Finding.json (f : Finding) : String :=
  jsonObj [("source", jsonStr f.source), ("item", jsonStr f.item), ("gene", jsonStr f.gene),
    ("kind", jsonStr f.kind), ("status", jsonStr f.status.str), ("expected", jsonStr f.expected),
    ("observed", jsonStr f.observed), ("note", jsonStr f.note), ("extra", jsonStr f.extra),
    ("reason", jsonStr f.reason)]

/-- Счётчики (kind, status) → n. -/
def countBy (fs : List Finding) : List (String × String × Nat) := Id.run do
  let mut m : Std.HashMap (String × String) Nat := {}
  for f in fs do
    m := m.insert (f.kind, f.status.str) (m.getD (f.kind, f.status.str) 0 + 1)
  let arr := m.toArray.qsort (fun a b => a.1.1 < b.1.1 || (a.1.1 == b.1.1 && a.1.2 < b.1.2))
  return arr.toList.map fun ((k, s), n) => (k, s, n)

def countsJson (fs : List Finding) : String :=
  jsonArr ((countBy fs).map fun (k, s, n) =>
    jsonObj [("kind", jsonStr k), ("status", jsonStr s), ("n", toString n)])

/-- Что именно доказано (имена теорем в исходниках) — попадает в summary.json,
чтобы отчёт говорил, на чём держится «ok». -/
def verifiedProperties : List (String × String) :=
  [("RefCheck.Locus.toGenomic_eq",
      "быстрый обход экзонов = позиции спецификации (обе цепи, любое число экзонов)"),
   ("RefCheck.Locus.seq_minus",
      "ген на минус-цепи = обратный комплемент склеенных экзонов"),
   ("RefCheck.Locus.residueAt_eq",
      "остаток по трём основаниям = k-й остаток трансляции всей CDS"),
   ("RefCheck.Locus.baseAtC_pos", "c.n (n>0) = n-е основание кодирующей последовательности"),
   ("RefCheck.Locus.cMinusOne_adjacent", "c.-1 примыкает к c.1 с 5'-стороны на обеих цепях"),
   ("RefCheck.Locus.cToGenomic_wrap", "кольцевая хромосома: c.-n гена в позиции 1 = L-n+1"),
   ("RefCheck.Locus.ofGenomicFast_sound", "обратное отображение позиция→индекс проверено прямым"),
   ("RefCheck.checkRefResidue_iff", "проверка эталонного остатка ⇔ спецификация"),
   ("RefCheck.checkRefBases_iff", "проверка эталонных оснований ⇔ спецификация"),
   ("RefCheck.checkVcfProtein_iff", "проверка записи VCF для p. ⇔ спецификация"),
   ("RefCheck.checkVcfBase_iff", "проверка записи VCF для c./n. ⇔ спецификация"),
   ("RefCheck.checkGenomeBases_iff", "проверка оснований по координате генома ⇔ спецификация"),
   ("RefCheck.residueAt_applyEdit_outside", "правка вне кодона не меняет его остаток"),
   ("RefCheck.expectedPhases_spec", "ожидаемая фаза GFF выравнивает экзон по кодонам"),
   ("RefCheck.table4_vs_table1", "таблица 4 отличается от 1 ровно кодоном TGA (Trp вместо стопа)"),
   ("RefCheck.table1_degeneracy", "вырожденность таблицы 1 совпадает с учебной"),
   ("RefCheck.table1_stops", "стопы таблицы 1 — ровно TAA, TAG, TGA")]

def trustedBase : String :=
  "Доказано: всё в RefCheck.{Nuc,Code,Locus,Check}. Не доказано (доверенная база): " ++
  "разбор форматов RefCheck.Parse (HGVS, GenBank, GFF3, FASTA, VCF, TSV; покрыт тестами), " ++
  "ядро и компилятор Lean, распаковка gzip внешней утилитой."

end RefCheck
