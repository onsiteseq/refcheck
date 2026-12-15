import RefCheck.Run

set_option linter.deprecated false

open RefCheck

def version : String := "0.3.1"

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

/-! ### Режим who: каталог ВОЗ 2023 против H37Rv -/

def runWho (args : List String) : IO UInt32 := do
  let fastaP ← require args "--fasta"
  let gbkP ← require args "--genbank"
  let catP ← require args "--catalogue"
  let out ← require args "--out"
  let tableId := ((getArg args "--table").bind String.toNat?).getD 11
  let some table := tableById? tableId | throw (IO.userError s!"нет таблицы кода {tableId}")
  let contigs := parseFasta (← readMaybeGz fastaP)
  let some contig := contigs.head? | throw (IO.userError "пустой FASTA")
  let g := contig.genome
  let (gbLen, feats) := parseGenBank (← IO.FS.readFile gbkP)
  if gbLen != contig.len then
    throw (IO.userError s!"длина GenBank {gbLen} ≠ длине FASTA {contig.len}")
  -- имя гена/локус-тег → (Locus, кодирующий?)
  let mut idx : Std.HashMap String (Locus × Bool) := {}
  for f in feats.reverse do   -- первый в файле побеждает
    let tbl := (f.translTable.bind tableById?).getD table
    let circ := if args.contains "--circular" then some contig.len else none
    let mkL (n : String) : Locus := { name := n, segs := f.segs, strand := f.strand, table := tbl, circLen := circ }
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
  let parents := (cds.map (·.parent)).eraseDups
  for p in parents do
    let parts := cds.filter (·.parent == p)
    let some first := parts.head? | continue
    let some contig := contigs.find? (·.name == first.seqid)
      | findings := findings.push { source := "locus", item := p, gene := p, kind := "annotation", status := .notFound, note := s!"контига {first.seqid} нет в FASTA" }
    let name := ((genes.find? (·.id == p)).map (·.name)).getD p
    let tid := ((lt.find? (fun (k, _) => k == name || k == first.seqid)).map (·.2)).getD defTable
    let some tbl := tableById? tid | throw (IO.userError s!"нет таблицы кода {tid}")
    let sorted := parts.toArray.qsort (fun a b => a.start < b.start) |>.toList
    let l : Locus := { name, segs := sorted.map (fun c => ⟨c.start, c.stop - c.start + 1⟩),
                       strand := first.strand, table := tbl }
    let g := contig.genome
    let (f, row) := integrityFinding "locus" g l
    findings := findings.push f
    lociRows := lociRows.push row
    -- фазы GFF в порядке кодирования
    let coding := if l.strand == .plus then sorted else sorted.reverse
    let want := expectedPhases (coding.map (fun c => c.stop - c.start + 1))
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
    | none => findings := findings.push { source := "marker", item := loc ++ ":" ++ mk, gene := loc, kind := "marker_locus", status := .notFound, note := "локус маркера не найден в GFF" }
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
  let some contig := contigs.head? | throw (IO.userError "пустой FASTA")
  let g := contig.genome
  -- аннотация нужна только для утверждений об остатке белка
  let gbkP := getArg args "--genbank"
  let mut idx : Std.HashMap String Locus := {}
  -- Имена из /product= держим отдельно: имя продукта — не имя гена, и сопоставление по нему
  -- идёт только по явной просьбе --match-product и всегда отмечается в находке.
  let mut productIdx : Std.HashMap String Locus := {}
  let mut nFeats := 0
  let mut nNamed := 0
  let matchProduct := args.contains "--match-product"
  if let some gp := gbkP then
    let (gbLen, feats) := parseGenBank (← IO.FS.readFile gp)
    if gbLen != contig.len then
      throw (IO.userError s!"длина GenBank {gbLen} ≠ длине FASTA {contig.len}")
    nFeats := feats.length
    let circ := if args.contains "--circular" then some contig.len else none
    for f in feats.reverse do
      if f.kind == "CDS" then
        let tbl := (f.translTable.bind tableById?).getD table
        let mkL (n : String) : Locus :=
          { name := n, segs := f.segs, strand := f.strand, table := tbl, circLen := circ }
        for n in [f.gene, f.locusTag] do
          if n != "" then
            idx := idx.insert n (mkL n)
        if f.gene != "" || f.locusTag != "" then nNamed := nNamed + 1
        if f.product != "" then
          productIdx := productIdx.insert f.product (mkL f.product)
  let (hdr, rows) := readTsv (← readMaybeGz claimsP)
  let mut findings : Array Finding := #[]
  for r in rows do
    let gene := column hdr r "gene"
    let itemCol := column hdr r "item"
    let item := if itemCol == "" then column hdr r "position" else itemCol
    match (column hdr r "position").toNat? with
    | none => findings := findings.push { source := "claim", item, gene, kind := "position", status := .unsupported, observed := column hdr r "position", note := "позиция не разобрана" }
    | some pos =>
      let codon := ((column hdr r "codon").toNat?).getD 0
      -- Почему ген не найден, решает адаптер: «гена нет», «негде искать» и «нет аннотации»
      -- различимы машинно, а не только по тексту заметки.
      let lookup : GeneMatch :=
        if gene == "" then {}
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
  writeOutputs out "genome" [("fasta", fastaP), ("genbank", gbkP.getD ""), ("claims", claimsP),
      ("circular", toString (args.contains "--circular")),
      ("match_product", toString matchProduct)]
    findings.toList findings.toList []
    [("n_claims", toString rows.length), ("n_genbank_features", toString nFeats),
     ("n_named_cds", toString nNamed), ("genome_length", toString contig.len)]

def main (args : List String) : IO UInt32 := do
  try
    match args with
    | "who" :: rest => runWho rest
    | "markers" :: rest => runMarkers rest
    | "genome" :: rest => runGenome rest
    | _ => IO.println usage; return 2
  catch e =>
    IO.eprintln s!"ошибка: {e}"
    return 2
