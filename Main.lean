import RefCheck.Run
import RefCheck.Identity

set_option linter.deprecated false

open RefCheck

def version : String := "0.4.0-dev0"

def usage : String :=
"refcheck " ++ version ++ " — проверка каталогов мутаций против референса (ядро доказано в Lean 4)

  refcheck who --fasta REF.fasta --genbank REF.gbk --catalogue catalogue_master.tsv
               [--vcf genomic_coordinates.vcf[.gz]] [--table 11] [--circular] --out DIR
  refcheck markers --fasta targets.fasta --gff targets.gff --markers markers.tsv
               [--table 1] [--locus-table cyt_b=4,...] --out DIR
  refcheck genome --fasta REF.fasta --claims claims.tsv [--genbank REF.gbk]
               [--table 11] [--circular] [--match-product] --out DIR
               claims.tsv: item, position, ref и необязательные alt, gene, codon, residue, note
               --match-product: если имени нет в /gene= и /locus_tag, искать его среди
               /product=. Имя продукта — не имя гена, поэтому по умолчанию выключено,
               а при совпадении находка помечается reason=matched_by_product.

  refcheck identity --fingerprints fp.tsv --counts counts.tsv --claim LINEAGE [--sample NAME]
               --min-depth N --min-support-pct P --max-support-pct Q --min-defining K
               --max-discordant D --max-ambiguous M --out DIR
               fp.tsv: fingerprint, marker, contig, position, base, role (defining|background)
               counts.tsv: contig, position, A, C, G, T — прочтения по основаниям
               Порогов по умолчанию нет. Выход: findings.tsv, fingerprints.tsv, summary.json;
               код 0 — MATCH, 1 — MISMATCH, 3 — INCOMPLETE.

Выход: DIR/findings.tsv, DIR/loci.tsv, DIR/summary.json.
Колонка reason отличает «гена нет в аннотации» от «в аннотации нет /gene=»
и от «аннотация не передана»: отсутствие локуса не равно отсутствию гена.
Код возврата: 0 — PASS, 1 — MISMATCH, 2 — ошибка входа,\n3 — INCOMPLETE (ничего не проверено или локус/ген не найден)."

def getArg (args : List String) (key : String) : Option String :=
  match args.dropWhile (· != key) with
  | _ :: v :: _ => some v
  | _ => none

def readMaybeGz (path : String) : IO String := do
  if path.endsWith ".gz" then
    let out ← IO.Process.output { cmd := "gzip", args := #["-dc", path] }
    if out.exitCode != 0 then throw (IO.userError s!"gzip -dc {path}: {out.stderr}")
    return out.stdout
  else IO.FS.readFile path

def require (args : List String) (key : String) : IO String :=
  match getArg args key with
  | some v => pure v
  | none => throw (IO.userError s!"нужен аргумент {key}\n\n{usage}")

def writeOutputs (out : String) (mode : String) (inputs : List (String × String))
    (findings : List Finding) (tsvFindings : List Finding) (lociRows : List String)
    (extra : List (String × String)) : IO UInt32 := do
  IO.FS.createDirAll out
  IO.FS.writeFile (out ++ "/findings.tsv")
    (findingsHeader ++ "\n" ++ String.join (tsvFindings.map (·.tsv ++ "\n")))
  IO.FS.writeFile (out ++ "/loci.tsv") (lociHeader ++ "\n" ++ String.join (lociRows.map (· ++ "\n")))
  let mism := findings.filter (·.status == .mismatch)
  let nOk := (findings.filter (·.status == .ok)).length
  let nNotFound := (findings.filter (·.status == .notFound)).length
  -- PASS только если что-то реально проверено и всё найдено
  let verdict := if !mism.isEmpty then "MISMATCH"
    else if nOk == 0 || nNotFound > 0 then "INCOMPLETE" else "PASS"
  let summary := jsonObj ([
    ("tool", jsonStr "refcheck"), ("version", jsonStr version), ("mode", jsonStr mode),
    ("lean", jsonStr Lean.versionString),
    ("verdict", jsonStr verdict),
    ("inputs", jsonObj (inputs.map fun (k, v) => (k, jsonStr v))),
    ("counts", countsJson findings),
    ("n_ok", toString nOk), ("n_mismatch", toString mism.length), ("n_not_found", toString nNotFound)] ++ extra ++ [
    ("mismatches", jsonArr ((mism.take 1000).map (·.json))),
    ("verified_properties", jsonArr (verifiedProperties.map fun (n, d) =>
        jsonObj [("theorem", jsonStr n), ("meaning", jsonStr d)])),
    ("trusted_base", jsonStr trustedBase)])
  IO.FS.writeFile (out ++ "/summary.json") (summary ++ "\n")
  IO.println s!"{mode}: {verdict}, ok {nOk}, mismatch {mism.length}, not_found {nNotFound}"
  for (k, s, n) in countBy findings do IO.println s!"  {k}\t{s}\t{n}"
  return if verdict == "PASS" then 0 else if verdict == "MISMATCH" then 1 else 3

/-! ### Контиги: позиция имеет смысл только вместе с именем последовательности -/

/-- Контиги FASTA по имени; повтор имени — ошибка входа (иначе неясно, с чем сверять). -/
def contigIndex (contigs : List Contig) : IO (Std.HashMap String Contig) := do
  let mut m : Std.HashMap String Contig := {}
  for c in contigs do
    if m.contains c.name then throw (IO.userError s!"FASTA: имя контига {c.name} повторяется")
    m := m.insert c.name c
  return m

def someNames (contigs : List Contig) : String :=
  ", ".intercalate ((contigs.take 3).map (·.name)) ++ (if contigs.length > 3 then ", …" else "")

/-- Контиг, к которому относится запись GenBank. Один контиг — он (длина сверяется
отдельно, как в 0.3.1); несколько — только по совпадению имени с `LOCUS` или `VERSION`,
иначе ошибка входа: первый контиг молча не берётся. Файл из нескольких записей GenBank
не поддерживается — читалась бы только первая. -/
def contigForGenBank (contigs : List Contig) (gbText gbPath : String) : IO Contig := do
  let (nRec, names) := genBankNames gbText
  if nRec > 1 then
    throw (IO.userError s!"{gbPath}: записей GenBank в файле — {nRec}; поддерживается одна запись на файл")
  match contigs with
  | [] => throw (IO.userError "пустой FASTA")
  | [c] => return c
  | cs =>
    match cs.filter (fun c => names.contains c.name) with
    | [c] => return c
    | [] => throw (IO.userError s!"в FASTA несколько контигов ({cs.length}: {someNames cs}), и ни один не назван как запись GenBank ({", ".intercalate names}): с каким сверять аннотацию, не определено")
    | _ => throw (IO.userError s!"запись GenBank ({", ".intercalate names}) совпадает по имени с несколькими контигами FASTA")

/-! ### Режим who: каталог ВОЗ 2023 против H37Rv -/

def runWho (args : List String) : IO UInt32 := do
  let fastaP ← require args "--fasta"
  let gbkP ← require args "--genbank"
  let catP ← require args "--catalogue"
  let out ← require args "--out"
  let tableId := ((getArg args "--table").bind String.toNat?).getD 11
  let some table := tableById? tableId | throw (IO.userError s!"нет таблицы кода {tableId}")
  let contigs := parseFasta (← readMaybeGz fastaP)
  let _ ← contigIndex contigs
  let gbText ← IO.FS.readFile gbkP
  let contig ← contigForGenBank contigs gbText gbkP
  let g := contig.genome
  let (gbLen, feats) := parseGenBank gbText
  if gbLen != contig.len then
    throw (IO.userError s!"длина GenBank {gbLen} ≠ длине FASTA {contig.len}")
  -- имя гена/локус-тег → (Locus, кодирующий?)
  let mut idx : Std.HashMap String (Locus × Bool) := {}
  for f in feats.reverse do   -- первый в файле побеждает
    let tbl := (f.translTable.bind tableById?).getD table
    let circ := if args.contains "--circular" then some contig.len else none
    let mkL (n : String) : Locus :=
      { name := n, segs := f.segs, strand := f.strand, table := tbl, circLen := circ,
        frame := f.frame, partial5 := f.partial5, partial3 := f.partial3,
        annotated := if f.translExcept then none else f.translation }
    let isCds := f.kind == "CDS"
    for n in [f.gene, f.locusTag] do
      if n != "" then
        match idx.get? n with
        | some (_, true) => if isCds then idx := idx.insert n (mkL n, isCds)
        | _ => idx := idx.insert n (mkL n, isCds)
  -- каталог: уникальные варианты + группы ВОЗ
  let (hdr, rows) := readTsv (← IO.FS.readFile catP)
  let mut groups : Std.HashMap String (List String) := {}
  let mut order : Array (String × String × String) := #[]
  for r in rows do
    let v := column hdr r "variant"
    if v == "" then continue
    let grp := column hdr r "drug" ++ ":" ++ column hdr r "group"
    match groups.get? v with
    | some gs => groups := groups.insert v (if gs.contains grp then gs else gs ++ [grp])
    | none =>
      groups := groups.insert v [grp]
      order := order.push (v, column hdr r "gene", column hdr r "mutation")
  let mut findings : Array Finding := #[]
  let mut genesSeen : Std.HashSet String := {}
  for (v, gene, mut_) in order do
    let extra := ",".intercalate (groups.getD v [])
    match idx.get? gene with
    | none =>
      findings := findings.push { source := "catalogue", item := v, gene, kind := "gene", status := .notFound, note := "гена нет в GenBank", extra }
    | some (l, isCds) =>
      genesSeen := genesSeen.insert gene
      for f in checkClaims g l isCds (parseHgvs mut_) v gene extra do
        findings := findings.push f
  -- целостность аннотации генов каталога
  let mut lociRows : Array String := #[]
  let genesSorted := genesSeen.toArray.qsort (· < ·)
  for gene in genesSorted do
    if let some (l, true) := idx.get? gene then
      let (f, row) := integrityFinding "locus" g l
      findings := findings.push f
      lociRows := lociRows.push row
      -- рамку частичной CDS сверяем с трансляцией, которую объявил сам источник
      if l.isPartial then
        if let some tf := translationFinding "locus" g l then findings := findings.push tf
  -- VCF
  let mut vcfFindings : Array Finding := #[]
  let mut nVcf := 0
  if let some vcfP := getArg args "--vcf" then
    for r in parseVcf (← readMaybeGz vcfP) do
      let some gv := infoValue r.info "graded_variant" | continue
      nVcf := nVcf + 1
      match gv.splitOn "_" with
      | gene :: rest =>
        let m := "_".intercalate rest
        match idx.get? gene with
        | some (l, isCds) => vcfFindings := vcfFindings.push (checkVcfRecord g l isCds (parseHgvs m) r gv gene)
        | none => vcfFindings := vcfFindings.push { source := "vcf", item := gv, gene, kind := "gene", status := .notFound }
      | [] => pure ()
  let all := findings.toList ++ vcfFindings.toList
  let tsvRows := findings.toList ++ vcfFindings.toList.filter (·.status != .ok)
  let nVar := order.size
  writeOutputs out "who" [("fasta", fastaP), ("genbank", gbkP), ("catalogue", catP),
      ("vcf", (getArg args "--vcf").getD ""), ("circular", toString (args.contains "--circular"))]
    all tsvRows lociRows.toList
    [("n_catalogue_variants", toString nVar), ("n_vcf_records", toString nVcf),
     ("n_genbank_features", toString feats.length), ("genome_length", toString contig.len)]

/-! ### Режим markers: ампликоны + GFF + таблица маркеров -/

def parseLocusTables (s : String) : List (String × Nat) :=
  (s.splitOn ",").filterMap fun kv => match kv.splitOn "=" with
    | [k, v] => v.toNat?.map (k, ·)
    | _ => none

def runMarkers (args : List String) : IO UInt32 := do
  let fastaP ← require args "--fasta"
  let gffP ← require args "--gff"
  let markersP ← require args "--markers"
  let out ← require args "--out"
  let defTable := ((getArg args "--table").bind String.toNat?).getD 1
  let lt := parseLocusTables ((getArg args "--locus-table").getD "")
  let contigs := parseFasta (← IO.FS.readFile fastaP)
  let (genes, cds) := parseGff (← IO.FS.readFile gffP)
  let mut findings : Array Finding := #[]
  let mut lociRows : Array String := #[]
  let mut loci : Array (String × Locus × Genome) := #[]   -- (seqid, locus, genome)
  let mut beyondEnd : Array String := #[]   -- локусы, которые сверять нельзя (CDS за концом контига)
  let parents := (cds.map (·.parent)).eraseDups
  for p in parents do
    let parts := cds.filter (·.parent == p)
    let some first := parts.head? | continue
    let some contig := contigs.find? (·.name == first.seqid)
      | findings := findings.push { source := "locus", item := p, gene := p, kind := "annotation", status := .notFound, note := s!"контига {first.seqid} нет в FASTA" }
    let name := ((genes.find? (·.id == p)).map (·.name)).getD p
    -- GFF3 записывает ген через начало кольца концом больше длины контига; читать это как N нельзя
    if parts.any (·.stop > contig.len) then
      let f : Finding :=
        { source := "locus", item := name, gene := name, kind := "annotation", status := .unsupported,
          note := s!"CDS выходит за конец контига {contig.name} ({contig.len} п.н.): ген через начало кольца в GFF3 не поддерживается",
          reason := "cds_beyond_contig_end" }
      findings := findings.push f
      beyondEnd := beyondEnd.push name |>.push p
      continue
    let tid := ((lt.find? (fun (k, _) => k == name || k == first.seqid)).map (·.2)).getD defTable
    let some tbl := tableById? tid | throw (IO.userError s!"нет таблицы кода {tid}")
    let sorted := parts.toArray.qsort (fun a b => a.start < b.start) |>.toList
    -- рамка частичной CDS — фаза первого CDS в порядке кодирования; концы — start_range/end_range
    let codingOrder := if first.strand == .plus then sorted else sorted.reverse
    let frame := (codingOrder.head?.map (·.phase)).getD 0
    let lowOpen := (sorted.head?.map (·.lowOpen)).getD false
    let highOpen := (sorted.getLast?.map (·.highOpen)).getD false
    let (p5, p3) := if first.strand == .plus then (lowOpen, highOpen) else (highOpen, lowOpen)
    let l : Locus := { name, segs := sorted.map (fun c => ⟨c.start, c.stop - c.start + 1⟩),
                       strand := first.strand, table := tbl,
                       frame, partial5 := p5 || frame != 0, partial3 := p3 }
    let g := contig.genome
    let (f, row) := integrityFinding "locus" g l
    findings := findings.push f
    lociRows := lociRows.push row
    -- фазы GFF в порядке кодирования
    let coding := if l.strand == .plus then sorted else sorted.reverse
    let want := expectedPhasesFrom l.frame (coding.map (fun c => c.stop - c.start + 1))
    let got := coding.map (·.phase)
    findings := findings.push { source := "locus", item := name, gene := name, kind := "gff_phase", status := if want == got then .ok else .mismatch, expected := toString want, observed := toString got }
    loci := loci.push (first.seqid, l, g)
  for c in contigs do
    if !(cds.any (·.seqid == c.name)) then
      findings := findings.push { source := "locus", item := c.name, gene := c.name, kind := "annotation", status := .notFound, note := "в GFF нет CDS для этого контига" }
  let (hdr, rows) := readTsv (← IO.FS.readFile markersP)
  for r in rows do
    let loc := column hdr r "locus"
    let mk := column hdr r "marker"
    match loci.find? (fun (s, l, _) => s == loc || l.name == loc) with
    | none =>
      if beyondEnd.contains loc then
        let f : Finding :=
          { source := "marker", item := loc ++ ":" ++ mk, gene := loc, kind := "marker_locus", status := .unsupported,
            note := "CDS локуса выходит за конец контига: ген через начало кольца в GFF3 не поддерживается",
            reason := "cds_beyond_contig_end" }
        findings := findings.push f
      else
        findings := findings.push { source := "marker", item := loc ++ ":" ++ mk, gene := loc, kind := "marker_locus", status := .notFound, note := "локус маркера не найден в GFF" }
    | some (_, l, g) =>
      let cs := (column hdr r "codon_start_nt").toNat?.getD 0
      let ps := (column hdr r "position_nt").toNat?.getD 0
      let ra := (column hdr r "ref_aa").toList.headD '?'
      let aa := (column hdr r "alt_aa").toList.headD '?'
      for f in checkMarker g l loc mk cs ps (nucsOfString (column hdr r "ref_codon"))
          (nucsOfString (column hdr r "alt_codon")) ra aa do
        findings := findings.push f
  writeOutputs out "markers" [("fasta", fastaP), ("gff", gffP), ("markers", markersP)]
    findings.toList findings.toList lociRows.toList [("n_markers", toString rows.length)]

/-! ### Режим genome: утверждения о позициях генома (баркоды линий, таблицы отличий) -/

def runGenome (args : List String) : IO UInt32 := do
  let fastaP ← require args "--fasta"
  let claimsP ← require args "--claims"
  let out ← require args "--out"
  let tableId := ((getArg args "--table").bind String.toNat?).getD 11
  let some table := tableById? tableId | throw (IO.userError s!"нет таблицы кода {tableId}")
  let contigs := parseFasta (← readMaybeGz fastaP)
  let byName ← contigIndex contigs
  let some contig := contigs.head? | throw (IO.userError "пустой FASTA")
  let (hdr, rows) := readTsv (← readMaybeGz claimsP)
  -- Позиция без имени контига однозначна только при одном контиге. При нескольких
  -- (хромосома + плазмиды) утверждение обязано назвать свой контиг.
  let hasContigCol := hdr.contains "contig"
  if contigs.length > 1 && !hasContigCol then
    throw (IO.userError s!"в FASTA несколько контигов ({contigs.length}: {someNames contigs}); в утверждениях нужен столбец contig — иначе позиция одного контига сверялась бы с другим")
  -- аннотация нужна только для утверждений об остатке белка
  let gbkP := getArg args "--genbank"
  let mut idx : Std.HashMap String Locus := {}
  -- Имена из /product= держим отдельно: имя продукта — не имя гена, и сопоставление по нему
  -- идёт только по явной просьбе --match-product и всегда отмечается в находке.
  let mut productIdx : Std.HashMap String Locus := {}
  let mut nFeats := 0
  let mut nNamed := 0
  let matchProduct := args.contains "--match-product"
  -- контиг, к которому относится аннотация (при одном контиге — он)
  let mut annContig := contig
  if let some gp := gbkP then
    let gbText ← IO.FS.readFile gp
    annContig ← contigForGenBank contigs gbText gp
    let (gbLen, feats) := parseGenBank gbText
    if gbLen != annContig.len then
      throw (IO.userError s!"длина GenBank {gbLen} ≠ длине FASTA {annContig.len} ({annContig.name})")
    nFeats := feats.length
    let circ := if args.contains "--circular" then some annContig.len else none
    for f in feats.reverse do
      if f.kind == "CDS" then
        let tbl := (f.translTable.bind tableById?).getD table
        let mkL (n : String) : Locus :=
          { name := n, segs := f.segs, strand := f.strand, table := tbl, circLen := circ,
            frame := f.frame, partial5 := f.partial5, partial3 := f.partial3,
            annotated := if f.translExcept then none else f.translation }
        for n in [f.gene, f.locusTag] do
          if n != "" then
            idx := idx.insert n (mkL n)
        if f.gene != "" || f.locusTag != "" then nNamed := nNamed + 1
        if f.product != "" then
          productIdx := productIdx.insert f.product (mkL f.product)
  let genomes : Std.HashMap String Genome := contigs.foldl (fun m c => m.insert c.name c.genome) {}
  let mut findings : Array Finding := #[]
  -- частичные CDS, по которым есть утверждения об остатках: их рамку сверяем с /translation
  let mut partialLoci : Array Locus := #[]
  for r in rows do
    let gene := column hdr r "gene"
    let itemCol := column hdr r "item"
    let item := if itemCol == "" then column hdr r "position" else itemCol
    -- какой контиг: названный в строке, либо единственный
    let named := (column hdr r "contig").trimAscii.toString
    let target : Option String :=
      if named != "" then some named else if contigs.length == 1 then some contig.name else none
    match target with
    | none =>
      let f : Finding :=
        { source := "claim", item, gene, kind := "contig", status := .unsupported,
          note := "контиг не назван, а в FASTA их несколько", reason := "contig_not_declared" }
      findings := findings.push f
    | some cname =>
    match genomes.get? cname with
    | none =>
      let f : Finding :=
        { source := "claim", item, gene, kind := "contig", status := .notFound,
          expected := cname, note := s!"контига {cname} нет в FASTA ({someNames contigs})",
          reason := "contig_absent_from_fasta" }
      findings := findings.push f
    | some g =>
    let onAnnotated := cname == annContig.name
    match (column hdr r "position").toNat? with
    | none => findings := findings.push { source := "claim", item, gene, kind := "position", status := .unsupported, observed := column hdr r "position", note := "позиция не разобрана" }
    | some pos =>
      let codon := ((column hdr r "codon").toNat?).getD 0
      -- Почему ген не найден, решает адаптер: «гена нет», «негде искать» и «нет аннотации»
      -- различимы машинно, а не только по тексту заметки.
      let lookup : GeneMatch :=
        if gene == "" then {}
        else if gbkP.isSome && !onAnnotated then { reason := "annotation_not_for_contig" }
        else match idx.get? gene with
        | some l => { locus? := some l }
        | none =>
          let byProduct := if matchProduct then productIdx.get? gene else none
          match byProduct with
          | some l => { locus? := some l, reason := "matched_by_product" }
          | none =>
            if gbkP.isNone then { reason := "no_annotation_supplied" }
            else if nNamed == 0 then { reason := "annotation_lacks_gene_qualifier" }
            else { reason := "gene_absent_from_annotation" }
      for f in checkGenomeClaim g lookup item gene pos (nucsOfString (column hdr r "ref"))
          (nucsOfString (column hdr r "alt")) codon (column hdr r "residue")
          (column hdr r "note") do
        findings := findings.push f
      if let some l := lookup.locus? then
        if codon != 0 && column hdr r "residue" != "" && l.isPartial &&
            !(partialLoci.any (·.name == l.name)) then
          partialLoci := partialLoci.push l
  for l in partialLoci do
    if let some tf := translationFinding "locus" annContig.genome l then findings := findings.push tf
  writeOutputs out "genome" [("fasta", fastaP), ("genbank", gbkP.getD ""), ("claims", claimsP),
      ("circular", toString (args.contains "--circular")),
      ("match_product", toString matchProduct)]
    findings.toList findings.toList []
    [("n_claims", toString rows.length), ("n_genbank_features", toString nFeats),
     ("n_named_cds", toString nNamed), ("genome_length", toString contig.len),
     ("n_contigs", toString contigs.length)]

/-! ### Режим identity: «образец S — это линия L» по отпечатку линии -/

def identityVerified : List (String × String) :=
  [("RefCheck.Identity.classify_concordant_iff",
      "маркер совпал ⇔ покрыт и доля ожидаемого основания не ниже объявленной"),
   ("RefCheck.Identity.classify_discordant_iff",
      "маркер расходится ⇔ покрыт и доля ожидаемого основания не выше объявленной"),
   ("RefCheck.Identity.classify_ambiguous_iff", "маркер смешан ⇔ покрыт и доля между порогами"),
   ("RefCheck.Identity.classify_uncovered_iff", "маркер не покрыт ⇔ нет прочтений или глубина ниже объявленной"),
   ("RefCheck.Identity.tally_partition", "каждый маркер попадает ровно в один класс"),
   ("RefCheck.Identity.verdict_mismatch_iff", "MISMATCH ⇔ расхождений больше объявленного допуска"),
   ("RefCheck.Identity.verdict_match_iff",
      "MATCH ⇔ расхождения и смеси в допуске и совпало не меньше max(1, min_defining) определяющих маркеров"),
   ("RefCheck.Identity.verdict_match_has_defining_evidence",
      "MATCH всегда опирается хотя бы на один покрытый и совпавший определяющий маркер"),
   ("RefCheck.Identity.verdict_empty", "пустой отпечаток — INCOMPLETE"),
   ("RefCheck.Identity.uncovered_never_discordant", "непокрытый маркер не бывает расхождением: «не видно» ≠ «нет»")]

def identityTrustedBase : String :=
  "Доказано: классификация маркера и вердикт по счётчикам (RefCheck.Identity). Не доказано " ++
  "(доверенная база): счётчики оснований (выравнивание и pileup делает внешний адаптер), " ++
  "правильность и происхождение отпечатка линии, разбор TSV, ядро и компилятор Lean. " ++
  "MATCH означает согласие данных с объявленным отпечатком при объявленном правиле, " ++
  "а не доказательство происхождения образца."

def strictNuc (s : String) : Option Nuc :=
  match s.trimAscii.toString with
  | "A" => some .A | "C" => some .C | "G" => some .G | "T" => some .T | _ => none

structure FpMarker where
  marker : String
  contig : String
  position : Nat
  base : Nuc
  defining : Bool

def runIdentity (args : List String) : IO UInt32 := do
  let fpP ← require args "--fingerprints"
  let cntP ← require args "--counts"
  let claim ← require args "--claim"
  let out ← require args "--out"
  let sample := (getArg args "--sample").getD ""
  let num (k : String) : IO Nat := do
    match (← require args k).toNat? with
    | some n => pure n
    | none => throw (IO.userError s!"{k}: нужно целое неотрицательное число")
  -- Порог не подставляется по умолчанию: каждое значение объявляет тот, кто проверяет.
  let rule : Identity.Rule :=
    { minDepth := ← num "--min-depth", minSupportPct := ← num "--min-support-pct",
      maxSupportPct := ← num "--max-support-pct", minDefining := ← num "--min-defining",
      maxDiscordant := ← num "--max-discordant", maxAmbiguous := ← num "--max-ambiguous" }
  unless rule.valid do
    throw (IO.userError "нужно --max-support-pct < --min-support-pct ≤ 100")
  -- счётчики оснований
  let (ch, crows) := readTsv (← readMaybeGz cntP)
  for col in ["contig", "position", "A", "C", "G", "T"] do
    unless ch.contains col do throw (IO.userError s!"{cntP}: нет столбца {col}")
  let mut counts : Std.HashMap (String × Nat) Identity.Counts := {}
  for r in crows do
    let cell (k : String) : IO Nat := do
      match (column ch r k).trimAscii.toString.toNat? with
      | some n => pure n
      | none => throw (IO.userError s!"{cntP}: {k}={column ch r k} не число")
    let key := ((column ch r "contig").trimAscii.toString, ← cell "position")
    if counts.contains key then
      throw (IO.userError s!"{cntP}: позиция {key.1}:{key.2} повторяется")
    counts := counts.insert key { a := ← cell "A", c := ← cell "C", g := ← cell "G", t := ← cell "T" }
  -- отпечатки
  let (fh, frows) := readTsv (← readMaybeGz fpP)
  for col in ["fingerprint", "marker", "contig", "position", "base", "role"] do
    unless fh.contains col do throw (IO.userError s!"{fpP}: нет столбца {col}")
  let mut order : Array String := #[]
  let mut byFp : Std.HashMap String (Array FpMarker) := {}
  let mut seen : Std.HashSet (String × String × Nat) := {}
  for r in frows do
    let fp := (column fh r "fingerprint").trimAscii.toString
    let contig := (column fh r "contig").trimAscii.toString
    let some pos := (column fh r "position").trimAscii.toString.toNat?
      | throw (IO.userError s!"{fpP}: позиция {column fh r "position"} не число")
    let some base := strictNuc (column fh r "base")
      | throw (IO.userError s!"{fpP}: основание {column fh r "base"} не A/C/G/T")
    let defining ← match (column fh r "role").trimAscii.toString with
      | "defining" => pure true
      | "background" => pure false
      | other => throw (IO.userError s!"{fpP}: роль {other} — нужно defining или background")
    if seen.contains (fp, contig, pos) then
      throw (IO.userError s!"{fpP}: в отпечатке {fp} позиция {contig}:{pos} повторяется")
    seen := seen.insert (fp, contig, pos)
    unless byFp.contains fp do order := order.push fp
    byFp := byFp.insert fp ((byFp.getD fp #[]).push
      { marker := (column fh r "marker").trimAscii.toString, contig, position := pos, base, defining })
  let zero : Identity.Counts := { a := 0, c := 0, g := 0, t := 0 }
  let obsOf (m : FpMarker) : Identity.Obs :=
    { counts := counts.getD (m.contig, m.position) zero, base := m.base, defining := m.defining }
  -- каждый отпечаток считается тем же доказанным правилом
  let mut altRows : Array String := #[]
  let mut alsoMatch : Array String := #[]
  for fp in order do
    let ms := (byFp.getD fp #[]).toList
    let t := Identity.tally rule (ms.map obsOf)
    let v := Identity.verdict rule (ms.map obsOf)
    if v == .match_ && fp != claim then alsoMatch := alsoMatch.push fp
    altRows := altRows.push ("\t".intercalate [fp, toString ms.length,
      toString (ms.filter (·.defining)).length, toString t.definingConcordant, toString t.concordant,
      toString t.discordant, toString t.ambiguous, toString t.uncovered, v.label])
  IO.FS.createDirAll out
  IO.FS.writeFile (out ++ "/fingerprints.tsv")
    ("fingerprint\tn_markers\tn_defining\tdefining_concordant\tconcordant\tdiscordant\tambiguous\tuncovered\tverdict\n"
      ++ String.join (altRows.toList.map (· ++ "\n")))
  let claimed := (byFp.getD claim #[]).toList
  let t := Identity.tally rule (claimed.map obsOf)
  let v := Identity.verdict rule (claimed.map obsOf)
  let mut reasons : Array String := #[]
  if claimed.isEmpty then reasons := reasons.push "fingerprint_not_found"
  if v == .incomplete then
    if rule.maxAmbiguous < t.ambiguous then reasons := reasons.push "mixed_signal"
    if t.definingConcordant < max 1 rule.minDefining then
      reasons := reasons.push "too_few_defining_concordant"
  let rows := claimed.map fun m =>
    let o := obsOf m
    let note := if counts.contains (m.contig, m.position) then "" else "no_observation"
    "\t".intercalate [m.marker, m.contig, toString m.position, if m.defining then "defining" else "background",
      toString m.base.toChar, toString o.counts.a, toString o.counts.c, toString o.counts.g,
      toString o.counts.t, toString o.counts.depth, (o.call rule).label, note]
  IO.FS.writeFile (out ++ "/findings.tsv")
    ("marker\tcontig\tposition\trole\texpected_base\tA\tC\tG\tT\tdepth\tcall\tnote\n" ++
      String.join (rows.map (· ++ "\n")))
  let ruleJson := jsonObj [("min_depth", toString rule.minDepth),
    ("min_support_pct", toString rule.minSupportPct), ("max_support_pct", toString rule.maxSupportPct),
    ("min_defining", toString rule.minDefining), ("max_discordant", toString rule.maxDiscordant),
    ("max_ambiguous", toString rule.maxAmbiguous)]
  let summary := jsonObj [
    ("tool", jsonStr "refcheck"), ("version", jsonStr version), ("mode", jsonStr "identity"),
    ("lean", jsonStr Lean.versionString),
    ("claim", jsonObj [("sample", jsonStr sample), ("fingerprint", jsonStr claim)]),
    ("verdict", jsonStr v.label),
    ("reasons", jsonArr (reasons.toList.map jsonStr)),
    ("inputs", jsonObj [("fingerprints", jsonStr fpP), ("counts", jsonStr cntP)]),
    ("rule", ruleJson),
    ("tally", jsonObj [("n_markers", toString claimed.length),
      ("n_defining", toString (claimed.filter (·.defining)).length),
      ("defining_concordant", toString t.definingConcordant), ("concordant", toString t.concordant),
      ("discordant", toString t.discordant), ("ambiguous", toString t.ambiguous),
      ("uncovered", toString t.uncovered)]),
    ("n_fingerprints", toString order.size),
    ("also_match", jsonArr (alsoMatch.toList.map jsonStr)),
    ("verified_properties", jsonArr (identityVerified.map fun (n, d) =>
        jsonObj [("theorem", jsonStr n), ("meaning", jsonStr d)])),
    ("trusted_base", jsonStr identityTrustedBase)]
  IO.FS.writeFile (out ++ "/summary.json") (summary ++ "\n")
  IO.println s!"identity {sample} = {claim}: {v.label}, defining_concordant {t.definingConcordant}, concordant {t.concordant}, discordant {t.discordant}, ambiguous {t.ambiguous}, uncovered {t.uncovered}"
  unless reasons.isEmpty do IO.println s!"  reasons: {", ".intercalate reasons.toList}"
  unless alsoMatch.isEmpty do IO.println s!"  also_match: {", ".intercalate alsoMatch.toList}"
  return match v with | .match_ => 0 | .mismatch => 1 | .incomplete => 3

def main (args : List String) : IO UInt32 := do
  try
    match args with
    | "who" :: rest => runWho rest
    | "markers" :: rest => runMarkers rest
    | "genome" :: rest => runGenome rest
    | "identity" :: rest => runIdentity rest
    | _ => IO.println usage; return 2
  catch e =>
    IO.eprintln s!"ошибка: {e}"
    return 2
