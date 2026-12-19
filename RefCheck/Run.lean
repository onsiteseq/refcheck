/-
RefCheck.Run — применение доказанных проверок к разобранным входам.
Статус `ok`/`mismatch` выставляется ТОЛЬКО по результату функций
`check*` из RefCheck.Check (для них доказано «true ⇔ спецификация»).
-/
import RefCheck.Report

set_option linter.deprecated false

namespace RefCheck

def showResidue (g : Genome) (l : Locus) (k : Nat) : String :=
  if k = 0 then "k=0" else
  match l.residueAt g (k - 1) with
  | some a => a.code3 ++ toString k
  | none => "вне CDS (длина " ++ toString ((l.length - l.frame) / 3) ++ " кодонов)"

/-! ### Частичные CDS: что проверяется и в какой нумерации

`/codon_start` (GenBank) и фаза первого CDS (GFF) задают рамку `Locus.frame`.
Остатки считаются в этой рамке — это доказано (`residueAt_eq`, `protein_complete`).
Три вещи остаются за адаптером и выдаются явно, машиночитаемой причиной:
неверная рамка, отсутствие `c.1` у 5'-частичной CDS и нумерация остатков от
первого полного кодона записи. -/

/-- Рамка допустима: `/codon_start` 1..3 или фаза GFF 0..2. -/
def Locus.frameOk (l : Locus) : Bool := l.frame < 3

/-- Хоть один конец CDS не определён или рамка ненулевая. -/
def Locus.isPartial (l : Locus) : Bool := l.partial5 || l.partial3 || l.frame != 0

def reasonInvalidFrame : String := "invalid_codon_start"
def noteInvalidFrame : String := "codon_start вне 1..3 (или фаза GFF вне 0..2): рамка не определена"

def reasonNoC1 : String := "partial_cds_coordinate_origin"
def noteNoC1 : String :=
  "5'-частичная CDS: по HGVS c.1 — первое основание старт-кодона, а его в записи нет; " ++
  "начало отсчёта c./n. не определено"

def reasonPartialNumbering : String := "partial_cds_numbering"

/-- Ген через начало кольца на молекуле, не объявленной кольцевой: запись противоречит
сама себе (или топологию забыли указать), и проверки по такому гену не выдаются за ответ. -/
def Locus.wrapsOnLinear (l : Locus) : Bool := wrapsOrigin l.segs && l.circLen.isNone

def reasonWrapLinear : String := "origin_spanning_on_linear"
def noteWrapLinear : String :=
  "локация гена переходит через позицию 1, а молекула не объявлена кольцевой (--circular)"

/-- Пометка к остатку 5'-частичной CDS: номер — от первого полного кодона записи. -/
def markPartial (l : Locus) (f : Finding) : Finding :=
  if (l.partial5 || l.frame != 0) && f.reason == "" then
    { f with reason := reasonPartialNumbering,
             note := (if f.note == "" then "" else f.note ++ "; ") ++
               "5'-частичная CDS: остаток считается от первого полного кодона записи (рамка " ++
               toString l.frame ++ "), как в её /translation, а не от начала полного белка" }
  else f

def showBases (g : Genome) (l : Locus) (cs : List Int) : String :=
  String.ofList (cs.map fun c => match l.baseAtC g c with
    | some b => b.toChar
    | none => '-')

def nucsStr (bs : List Nuc) : String := nucsToString bs

/-- Проверки утверждений об эталоне из названия варианта. -/
def checkClaims (g : Genome) (l : Locus) (isCoding : Bool) (h : Hgvs) (item gene extra : String) :
    List Finding :=
  let mk (kind : String) (st : Status) (exp obs note : String) : Finding :=
    { source := "catalogue", item, gene, kind, status := st, expected := exp, observed := obs,
      note, extra }
  let residue (aa : AA) (k : Nat) : Finding :=
    if !isCoding then mk "ref_residue" .mismatch (aa.code3 ++ toString k) "" "p. на некодирующем гене"
    else if l.wrapsOnLinear then
      { mk "ref_residue" .unsupported (aa.code3 ++ toString k) "" noteWrapLinear with reason := reasonWrapLinear }
    else if !l.frameOk then
      { mk "ref_residue" .unsupported (aa.code3 ++ toString k) "" noteInvalidFrame with reason := reasonInvalidFrame }
    else markPartial l <|
      if checkRefResidue g l k aa then mk "ref_residue" .ok (aa.code3 ++ toString k) "" ""
      else mk "ref_residue" .mismatch (aa.code3 ++ toString k) (showResidue g l k) ""
  match h with
  | .pSub ref k _ _ => [residue ref k]
  | .pClaims claims kind => claims.map fun (aa, k) =>
      let f := residue aa k
      { f with note := (if f.note == "" then kind else f.note ++ "; " ++ kind) }
  | .nSub c ref _ =>
    let exp := toString c ++ String.singleton ref.toChar
    if l.wrapsOnLinear then [{ mk "ref_bases" .unsupported exp "" noteWrapLinear with reason := reasonWrapLinear }]
    else if !l.init then [{ mk "ref_bases" .unsupported exp "" noteNoC1 with reason := reasonNoC1 }]
    else if checkRefBases g l [c] [ref] then [mk "ref_bases" .ok exp "" ""]
    else [mk "ref_bases" .mismatch exp (toString c ++ showBases g l [c]) ""]
  | .nRefSeq c1 c2 bases kind =>
    let cs := cRange c1 c2
    let exp := toString c1 ++ "_" ++ toString c2 ++ kind ++ nucsStr bases
    if l.wrapsOnLinear then [{ mk "ref_bases" .unsupported exp "" noteWrapLinear with reason := reasonWrapLinear }]
    else if !l.init then [{ mk "ref_bases" .unsupported exp "" noteNoC1 with reason := reasonNoC1 }]
    else if cs.length != bases.length then
      [mk "ref_bases" .mismatch exp ("диапазон " ++ toString cs.length ++ " п.н.")
        ("длина названной последовательности " ++ toString bases.length ++ " ≠ длине диапазона")]
    else if checkRefBases g l cs bases then [mk "ref_bases" .ok exp "" kind]
    else [mk "ref_bases" .mismatch exp (showBases g l cs) kind]
  | .unsupported why => [mk "unparsed" .unsupported "" "" why]

/-- Проверка одной записи VCF против названия варианта. -/
def checkVcfRecord (g : Genome) (l : Locus) (isCoding : Bool) (h : Hgvs) (r : VcfRec) (item gene : String) :
    Finding :=
  let enc := toString r.pos ++ " " ++ nucsStr r.ref ++ ">" ++ nucsStr r.alt
  let mk (kind : String) (st : Status) (exp obs note : String) : Finding :=
    { source := "vcf", item, gene, kind, status := st, expected := exp, observed := obs, note, extra := enc }
  if r.ref.length != r.alt.length then mk "vcf" .unsupported "" "" "индел в VCF — не проверяется в 0.1"
  else match h with
  | .pSub ref k alt ext =>
    let exp := ref.code3 ++ toString k ++ alt.code3
    if !isCoding then mk "vcf_protein" .mismatch exp "" "p. на некодирующем гене"
    else if l.wrapsOnLinear then { mk "vcf_protein" .unsupported exp "" noteWrapLinear with reason := reasonWrapLinear }
    else if !l.frameOk then { mk "vcf_protein" .unsupported exp "" noteInvalidFrame with reason := reasonInvalidFrame }
    else markPartial l <| if checkVcfProtein g l k ref alt r.pos r.ref r.alt then
      if editConfinedToCodon l k r.pos r.ref r.alt then mk "vcf_protein" .ok exp "" ""
      else if otherResiduesUnchanged g l k alt ext r.pos r.ref r.alt then
        mk "vcf_protein" .ok exp "" "MNV: соседние кодоны меняются синонимично"
      else mk "vcf_protein" .mismatch exp ""
        ("правка меняет и другие остатки белка, кроме " ++ toString k)
    else
      let refOk := decide ((List.range r.ref.length).map (fun j => g (r.pos + j)) = r.ref)
      let obs := showResidue g l k ++ "→" ++ showResidue (applyEdit g r.pos r.alt) l k
      mk "vcf_protein" .mismatch exp obs (if refOk then "" else "REF записи не совпадает с геномом")
  | .nSub c ref alt =>
    let exp := toString c ++ String.singleton ref.toChar ++ ">" ++ String.singleton alt.toChar
    if l.wrapsOnLinear then { mk "vcf_base" .unsupported exp "" noteWrapLinear with reason := reasonWrapLinear }
    else if !l.init then { mk "vcf_base" .unsupported exp "" noteNoC1 with reason := reasonNoC1 }
    else if checkVcfBase g l c ref alt r.pos r.ref r.alt then mk "vcf_base" .ok exp "" ""
    else mk "vcf_base" .mismatch exp
      (showBases g l [c] ++ ">" ++ showBases (applyEdit g r.pos r.alt) l [c]) ""
  | _ => mk "vcf" .unsupported "" "" "тип варианта не проверяется по VCF в 0.1"

def integrityFinding (source : String) (g : Genome) (l : Locus) : Finding × String :=
  let ci := cdsIntegrity g l
  let problems :=
    (if ci.lengthMod3 then [] else ["длина CDS " ++ toString l.length ++ " не кратна 3"]) ++
    (if ci.startOk then [] else ["первый кодон не стартовый для таблицы " ++ toString l.table.id]) ++
    (if ci.stopOk then [] else ["нет стоп-кодона в конце"]) ++
    (if ci.internalStops.isEmpty then []
     else ["внутренние стопы в кодонах " ++ ", ".intercalate ((ci.internalStops.take 10).map toString)]) ++
    (if ci.hasN then ["в CDS есть N"] else []) ++
    (if l.frameOk then [] else [noteInvalidFrame])
  -- не проверено по объявлению записи — пишется отдельно, а не выдаётся за проверку
  let skipped :=
    (if l.init then [] else ["5'-частичная CDS (рамка " ++ toString l.frame ++ "): старт не проверяется"]) ++
    (if l.partial3 then ["3'-частичная CDS: стоп и кратность трём не проверяются"] else [])
  let strand := if l.strand == .plus then "+" else "-"
  let segs := ",".intercalate (l.segs.map fun s => toString s.start ++ ".." ++ toString s.last)
  let ends := match l.partial5, l.partial3 with
    | true, true => "5',3'" | true, false => "5'" | false, true => "3'" | false, false => "none"
  let row := "\t".intercalate [l.name, strand, segs, toString l.length, toString l.table.id,
    toString ci.lengthMod3, toString ci.startOk, toString ci.stopOk,
    toString ci.internalStops.length, toString ci.hasN, toString l.frame, ends]
  ({ source, item := l.name, gene := l.name, kind := "cds_integrity",
     status := if l.wrapsOnLinear then .unsupported else if problems.isEmpty then .ok else .mismatch,
     note := "; ".intercalate (problems ++ skipped ++ (if l.wrapsOnLinear then [noteWrapLinear] else [])),
     extra := strand ++ " " ++ segs,
     reason := if l.wrapsOnLinear then reasonWrapLinear else if l.frameOk then "" else reasonInvalidFrame }, row)

def lociHeader : String :=
  "locus\tstrand\tsegments\tlength\ttable\tlength_mod3\tstart_ok\tstop_ok\tinternal_stops\thas_N\tframe\tpartial"

/-- Первый номер, где списки расходятся (с нуля), или длина общего начала. -/
def firstDiff {α} [BEq α] : List α → List α → Nat
  | a :: as, b :: bs => if a == b then firstDiff as bs + 1 else 0
  | _, _ => 0

/-- Сверка белка локуса с `/translation` аннотации (`checkAnnotatedTranslation`).
`none` — аннотация трансляцию не объявила. -/
def translationFinding (source : String) (g : Genome) (l : Locus) : Option Finding :=
  l.annotated.map fun txt =>
    let mk (st : Status) (exp obs note reason : String) : Finding :=
      { source, item := l.name, gene := l.name, kind := "annotated_translation", status := st,
        expected := exp, observed := obs, note, reason,
        extra := "рамка " ++ toString l.frame }
    let parsed := txt.toList.map AA.ofCode1?
    if l.wrapsOnLinear then mk .unsupported "" "" noteWrapLinear reasonWrapLinear
    else if !l.frameOk then mk .unsupported "" "" noteInvalidFrame reasonInvalidFrame
    else if parsed.any (·.isNone) then
      mk .unsupported (toString txt.length ++ " aa") "" "в /translation буква вне 20 аминокислот (U, O…)" ""
    else
      let want := parsed.filterMap id
      if checkAnnotatedTranslation g l want then
        mk .ok (toString want.length ++ " aa") "" "белок в рамке записи совпал с её /translation" ""
      else
        let got := dropTerminalStop (l.protein g)
        let i := firstDiff want got
        let at_ (xs : List AA) : String := match xs[i]? with | some a => a.code3 | none => "конец"
        mk .mismatch (toString want.length ++ " aa") (toString got.length ++ " aa; остаток " ++ toString (i + 1) ++
          ": в /translation " ++ at_ want ++ ", в трансляции " ++ at_ got) "" ""

/-! ### Маркеры (YAML риса → TSV) -/

def parseMarkerName (s : String) : Option (Char × Nat × Char) :=
  match s.toList with
  | r :: rest =>
    match takeNat rest with
    | some (n, [a]) => some (r, n, a)
    | _ => none
  | [] => none

def checkMarker (g : Genome) (l : Locus) (locusName marker : String) (codonStart posNt : Nat)
    (refCodon altCodon : List Nuc) (refAA altAA : Char) : List Finding :=
  let mk (kind : String) (ok : Bool) (exp obs note : String) : Finding :=
    { source := "marker", item := locusName ++ ":" ++ marker, gene := l.name, kind,
      status := if ok then .ok else .mismatch, expected := exp, observed := obs, note }
  if !l.frameOk then
    [{ source := "marker", item := locusName ++ ":" ++ marker, gene := l.name, kind := "marker_frame",
       status := .unsupported, note := noteInvalidFrame, reason := reasonInvalidFrame }] else
  match l.ofGenomicFast codonStart with
  | none => [mk "marker_frame" false ("кодон в CDS с позиции " ++ toString codonStart) "позиция вне CDS" ""]
  | some i =>
    if i < l.frame then
      [mk "marker_frame" false "codon_start_nt в полном кодоне"
        "позиция до первого полного кодона частичной CDS" ("индекс в CDS " ++ toString i)]
    else if (i - l.frame) % 3 != 0 then
      [mk "marker_frame" false "codon_start_nt на границе кодона"
        ("сдвиг рамки " ++ toString ((i - l.frame) % 3)) ("индекс в CDS " ++ toString i)]
    else
      let k := (i - l.frame) / 3 + 1
      let cs : List Int := [(i : Int) + 1, (i : Int) + 2, (i : Int) + 3]
      let nameF := match parseMarkerName marker with
        | none => [mk "marker_name" false "имя вида G143A" marker ""]
        | some (r, n, a) =>
          [mk "marker_number" (n == k) (toString n) (toString k) "номер в имени vs номер кодона по аннотации",
           mk "marker_name_ref" (r == refAA) (String.singleton r) (String.singleton refAA) "буква в имени vs ref_aa",
           mk "marker_name_alt" (a == altAA) (String.singleton a) (String.singleton altAA) "буква в имени vs alt_aa"]
      let codonF := mk "marker_ref_codon" (checkRefBases g l cs refCodon) (nucsStr refCodon)
        (showBases g l cs) "ref_codon vs референс"
      let refAAF := match AA.ofCode1? refAA with
        | none => mk "marker_ref_aa" false (String.singleton refAA) "" "неизвестная буква"
        | some aa => mk "marker_ref_aa" (checkRefResidue g l k aa) (aa.code3 ++ toString k)
            (showResidue g l k) ("ref_aa vs трансляция референса, таблица " ++ toString l.table.id)
      let altAAF := match altCodon with
        | [a, b, c] =>
          let got := l.table.residue (l.codonBase + (k - 1)) a b c
          match AA.ofCode1? altAA with
          | some aa => mk "marker_alt_aa" (got == aa) aa.code3 got.code3
              ("трансляция alt_codon, таблица " ++ toString l.table.id)
          | none => mk "marker_alt_aa" false (String.singleton altAA) got.code3 "неизвестная буква"
        | _ => mk "marker_alt_aa" false "alt_codon из 3 оснований" (nucsStr altCodon) ""
      let diffs := (List.range 3).filter fun j => refCodon.getD j .N != altCodon.getD j .N
      let posF := match l.ofGenomicFast posNt with
        | some j =>
          mk "marker_position" (l.frame ≤ j && (j - l.frame) / 3 == (i - l.frame) / 3 && diffs == [j - i])
            ("position_nt = единственное отличие ref/alt кодона")
            ("позиция в кодоне " ++ toString (j % 3 + 1) ++ ", отличия ref/alt: " ++
              toString (diffs.map (· + 1))) ""
        | none => mk "marker_position" false "position_nt в CDS" "вне CDS" ""
      nameF ++ [codonF, refAAF, altAAF, posF]

/-! ### Утверждения о позициях генома (баркоды линий, таблицы отличий эталонов)

Строка каталога называет позицию в геноме и основание эталона в ней; необязательно —
ген, номер кодона и остаток. Адаптер только перекладывает поля: ни координаты, ни
трансляцию он не считает. -/

/-- Чем кончился поиск названного гена в аннотации.

`«гена нет»` и `«ген негде искать»` — разные утверждения, и смешивать их нельзя: на этом
различии держится вся осторожность вокруг делеционных конструкций. Поэтому причина
приезжает из адаптера явно, а не выводится из того, что `locus?` пуст. -/
structure GeneMatch where
  locus? : Option Locus := none
  /-- `gene_absent_from_annotation`, `annotation_lacks_gene_qualifier`, `no_annotation_supplied`,
  `matched_by_product` или пусто, когда ген назван в `/gene=` или `/locus_tag`. -/
  reason : String := ""
  deriving Inhabited

/-- Текст заметки под машиночитаемую причину. Отсутствие локуса никогда не называется
отсутствием гена. -/
def GeneMatch.note (m : GeneMatch) (gene : String) : String :=
  match m.reason with
  | "gene_absent_from_annotation" => "гена " ++ gene ++ " нет среди /gene= и /locus_tag аннотации"
  | "annotation_lacks_gene_qualifier" =>
      "в аннотации нет ни одного /gene= или /locus_tag: по имени сопоставить не с чем, " ++
      "это не отсутствие гена"
  | "no_annotation_supplied" => "аннотация не передана (--genbank), ген искать негде"
  | "matched_by_product" => "сопоставлено по /product=, а не по /gene=: имя продукта — не имя гена"
  | "annotation_not_for_contig" =>
      "аннотация GenBank относится к другому контигу: ген этого контига искать негде"
  | _ => ""

def checkGenomeClaim (g : Genome) (match? : GeneMatch) (item gene : String) (pos : Nat)
    (ref alt : List Nuc) (codon : Nat) (residue : String) (extra : String) : List Finding :=
  let locus? := match?.locus?
  let mk (kind : String) (st : Status) (exp obs note : String) : Finding :=
    { source := "claim", item, gene, kind, status := st, expected := exp, observed := obs,
      note, extra := toString pos ++ (if extra == "" then "" else " " ++ extra) }
  let seen := nucsStr ((List.range (max ref.length 1)).map (fun j => g (pos + j)))
  let baseF :=
    if ref.isEmpty then mk "genome_base" .unsupported "" "" "нет эталонного основания в строке"
    else if checkGenomeBases g pos ref then mk "genome_base" .ok (nucsStr ref) "" ""
    else
      -- различаем «не та позиция» и «референс сам несёт названный маркер»
      let carries := !alt.isEmpty && checkGenomeBases g pos alt
      mk "genome_base" .mismatch (nucsStr ref) seen
        (if carries then "в этой позиции референс несёт alt — маркер назван не от того эталона" else "")
  let residueF :=
    if codon == 0 || residue == "" then []
    else match locus? with
      | none => [{ mk "ref_residue" .notFound (residue ++ toString codon) ""
          (match?.note gene) with reason := match?.reason }]
      | some l =>
        let tag (f : Finding) : Finding :=
          if match?.reason == "" then markPartial l f
          else { f with reason := match?.reason, note := match?.note gene }
        if l.wrapsOnLinear then
          [{ mk "ref_residue" .unsupported (residue ++ toString codon) "" noteWrapLinear with
             reason := reasonWrapLinear }] else
        if !l.frameOk then
          [{ mk "ref_residue" .unsupported (residue ++ toString codon) "" noteInvalidFrame with
             reason := reasonInvalidFrame }] else
        match residue.toList with
        | [ch] =>
          match AA.ofCode1? ch with
          | some aa =>
            if checkRefResidue g l codon aa then
              [tag (mk "ref_residue" .ok (aa.code3 ++ toString codon) "" "")]
            else [tag (mk "ref_residue" .mismatch (aa.code3 ++ toString codon) (showResidue g l codon) "")]
          | none => [mk "ref_residue" .unsupported residue "" "неизвестная буква остатка"]
        | _ => [mk "ref_residue" .unsupported residue "" "ожидается одна буква остатка"]
  baseF :: residueF

end RefCheck
