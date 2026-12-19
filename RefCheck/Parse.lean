/-
RefCheck.Parse — разбор входных форматов. Это НЕ доказанная часть
(доверенная база): HGVS, GenBank, GFF3, FASTA, VCF, TSV. Разборщики
намеренно простые и покрыты тестами в `Tests.lean`; всё, что они не узнают,
уходит в статус `unsupported`, а не угадывается.
-/
import RefCheck.Check

set_option linter.deprecated false

namespace RefCheck

/-! ### Мелочи для List Char -/

def isDigit (c : Char) : Bool := '0' ≤ c && c ≤ '9'

def takeNat (cs : List Char) : Option (Nat × List Char) :=
  let ds := cs.takeWhile isDigit
  if ds.isEmpty then none
  else some (ds.foldl (fun n d => 10 * n + (d.toNat - '0'.toNat)) 0, cs.drop ds.length)

def takeInt (cs : List Char) : Option (Int × List Char) :=
  match cs with
  | '-' :: rest => (takeNat rest).map fun (n, r) => (-(n : Int), r)
  | _ => (takeNat cs).map fun (n, r) => ((n : Int), r)

def takeAA3 (cs : List Char) : Option (AA × List Char) :=
  match cs with
  | a :: b :: c :: rest =>
    match AA.ofCode3? (String.ofList [a, b, c]) with
    | some aa => if aa == .Xaa then none else some (aa, rest)
    | none => none
  | _ => none

def isNucChar (c : Char) : Bool := c == 'A' || c == 'C' || c == 'G' || c == 'T'

def startsWithL (cs pre : List Char) : Bool := cs.take pre.length == pre

/-! ### HGVS (подмножество, встречающееся в каталоге ВОЗ) -/

inductive Hgvs
  /-- p.Ser450Leu, p.Tyr145*, p.Ter741Argext*? -/
  | pSub (ref : AA) (k : Nat) (alt : AA) (ext : Bool)
  /-- утверждения об эталонных остатках без проверяемой замены:
      p.Ala368fs, p.Phe425_Gly426del, p.Met1?, p.Ser431_Gln432insHis -/
  | pClaims (claims : List (AA × Nat)) (kind : String)
  /-- c.-15C>T, c.102G>A, n.1401A>G -/
  | nSub (c : Int) (ref alt : Nuc)
  /-- c.-340delC, n.1326dupA, c.-102_-97delTCGGGGinsC: удаляемые/дублируемые
      основания названы явно -/
  | nRefSeq (c1 c2 : Int) (bases : List Nuc) (kind : String)
  | unsupported (why : String)
  deriving Repr, Inhabited

def classifySuffix (s : String) : String :=
  if s == "fs" then "fs"
  else if s.startsWith "delins" then "delins"
  else if s.startsWith "del" then "del"
  else if s.startsWith "dup" then "dup"
  else if s.startsWith "ins" then "ins"
  else if s.startsWith "ext" then "ext"
  else if s == "?" then "start_lost"
  else "other:" ++ s

def parseP (cs : List Char) : Hgvs :=
  match takeAA3 cs with
  | none => .unsupported "p.: не начинается с трёхбуквенного остатка"
  | some (a1, r1) =>
    match takeNat r1 with
    | none => .unsupported "p.: нет номера после первого остатка"
    | some (n1, r2) =>
      let (claims, r3) : List (AA × Nat) × List Char :=
        match r2 with
        | '_' :: r =>
          match takeAA3 r with
          | some (a2, r') =>
            match takeNat r' with
            | some (n2, r'') => ([(a1, n1), (a2, n2)], r'')
            | none => ([(a1, n1)], r2)
          | none => ([(a1, n1)], r2)
        | _ => ([(a1, n1)], r2)
      let suffix := String.ofList r3
      if claims.length == 1 then
        if suffix == "*" then .pSub a1 n1 .Ter false
        else match takeAA3 r3 with
          | some (a2, []) => .pSub a1 n1 a2 false
          | some (a2, rest) =>
            if String.ofList rest == "ext*?" then .pSub a1 n1 a2 true
            else .pClaims claims (classifySuffix suffix)
          | none => .pClaims claims (classifySuffix suffix)
      else .pClaims claims (classifySuffix suffix)

def parseN (cs : List Char) : Hgvs :=
  match takeInt cs with
  | none => .unsupported "c./n.: координата не число (возможно c.*N — 3'-область)"
  | some (c1, r1) =>
    let (c2, r2) : Int × List Char :=
      match r1 with
      | '_' :: r => match takeInt r with
        | some (c2, r') => (c2, r')
        | none => (c1, r1)
      | _ => (c1, r1)
    match r2 with
    | [x, '>', y] =>
      if c1 == c2 && isNucChar x && isNucChar y then .nSub c1 (Nuc.ofChar x) (Nuc.ofChar y)
      else .unsupported "c./n.: замена на диапазоне"
    | _ =>
      let s := String.ofList r2
      let afterKw (kw : String) : List Char := r2.drop kw.length
      if s.startsWith "del" then
        let bases := (afterKw "del").takeWhile isNucChar
        let rest := (afterKw "del").drop bases.length
        let kind := if startsWithL rest "ins".toList then "delins" else "del"
        if bases.isEmpty then .unsupported ("c./n.: " ++ kind ++ " без указания удаляемых оснований")
        else .nRefSeq c1 c2 (bases.map Nuc.ofChar) kind
      else if s.startsWith "dup" then
        let bases := (afterKw "dup").takeWhile isNucChar
        if bases.isEmpty then .unsupported "c./n.: dup без оснований"
        else .nRefSeq c1 c2 (bases.map Nuc.ofChar) "dup"
      else if s.startsWith "ins" then
        .unsupported "c./n.: вставка — эталонных оснований не названо"
      else .unsupported ("c./n.: не распознано: " ++ s)

def parseHgvs (m : String) : Hgvs :=
  let cs := m.toList
  match cs with
  | 'p' :: '.' :: rest => parseP rest
  | 'c' :: '.' :: rest => parseN rest
  | 'n' :: '.' :: rest => parseN rest
  | _ => .unsupported ("нет позиционного утверждения: " ++ m)

/-! ### FASTA -/

structure Contig where
  name : String
  bytes : ByteArray

def Contig.genome (c : Contig) : Genome := fun i =>
  if 1 ≤ i ∧ i ≤ c.bytes.size then Nuc.ofChar (Char.ofUInt8 (c.bytes.get! (i - 1))) else .N

def Contig.len (c : Contig) : Nat := c.bytes.size

def parseFasta (text : String) : List Contig := Id.run do
  let mut out : Array Contig := #[]
  let mut name : Option String := none
  let mut buf : ByteArray := ByteArray.empty
  for line in text.splitOn "\n" do
    let line := line.replace "\r" ""
    if line.startsWith ">" then
      if let some n := name then out := out.push ⟨n, buf⟩
      name := some (String.ofList ((line.toList.drop 1).takeWhile (fun c => c != ' ' && c != '\t')))
      buf := ByteArray.empty
    else
      buf := buf ++ line.toUTF8
  if let some n := name then out := out.push ⟨n, buf⟩
  return out.toList

/-! ### GenBank: признаки CDS/rRNA -/

structure Feature where
  kind : String
  gene : String := ""
  locusTag : String := ""
  /-- `/product=`: описательное имя продукта. Это НЕ имя гена; сопоставление по нему
  возможно только по явной просьбе и отмечается в находке. -/
  product : String := ""
  segs : List Segment := []
  strand : Strand := .plus
  isPartial : Bool := false
  /-- 5'-конец CDS не определён: `<` у начала на «+», `>` у конца на «−». -/
  partial5 : Bool := false
  /-- 3'-конец CDS не определён: `>` на «+», `<` на «−». -/
  partial3 : Bool := false
  /-- `/codon_start=` как записано (1, 2 или 3; иначе — неверная запись). -/
  codonStart : Option Nat := none
  /-- `/translation=`, склеенная из всех строк. -/
  translation : Option String := none
  /-- аннотация объявляет исключение трансляции (`/transl_except`, `/exception`,
  `/ribosomal_slippage`): объявленный белок не выводится из рамки и таблицы. -/
  translExcept : Bool := false
  pseudo : Bool := false
  translTable : Option Nat := none
  rawLoc : String := ""
  deriving Inhabited

/-- Рамка по `/codon_start`: 1 → 0, 2 → 1, 3 → 2. Нет квалификатора — 0. Любое
другое значение — 3: такая рамка недопустима, и проверки остатков по ней
выдаются как unsupported, а не угадываются. -/
def Feature.frame (f : Feature) : Nat :=
  match f.codonStart with
  | none => 0 | some 1 => 0 | some 2 => 1 | some 3 => 2 | some _ => 3

def dropChars (bad : Char → Bool) (s : String) : String := String.ofList (s.toList.filter (! bad ·))

/-- Разбор локации GenBank: сегменты в порядке прохода вдоль «+»-цепи, цепь и
частичность концов (5', 3') в направлении гена.

Порядок сегментов берётся из записи, а НЕ сортируется по координате: у гена,
пересекающего начало кольцевой хромосомы, `join(4411000..4411532,1..100)` — это
сначала хвост записи, потом её начало, и сортировка собрала бы ген задом наперёд.
У гена на «−» INSDC допускает две формы: в `complement(join(a,b))` сегменты записаны
по «+»-цепи, а в `join(complement(b),complement(a))` — в порядке транскрипции, то есть
обратно; вторая форма разворачивается. `<` в GenBank стоит только у нижней координаты,
`>` — только у верхней; у гена на «−» 5'-конец — верхняя координата. -/
def parseLocation (loc : String) : Option (List Segment × Strand × Bool × Bool) :=
  let minus := (loc.splitOn "complement").length > 1
  let compact := dropChars (· == ' ') loc
  let transcriptionOrder := minus &&
    (compact.startsWith "join(complement(" || compact.startsWith "order(complement(")
  let lowOpen := loc.contains '<'
  let highOpen := loc.contains '>'
  let core := ((loc.replace "complement" "").replace "join" "").replace "order" ""
  let core := dropChars (fun c => c == '(' || c == ')' || c == '<' || c == '>' || c == ' ') core
  let parts := core.splitOn ","
  let segs := parts.filterMap fun p =>
    match p.splitOn ".." with
    | [a] => a.toNat?.map fun x => (⟨x, 1⟩ : Segment)
    | [a, b] => match a.toNat?, b.toNat? with
      | some x, some y => if x ≤ y then some ⟨x, y - x + 1⟩ else none
      | _, _ => none
    | _ => none
  if segs.length != parts.length || segs.isEmpty then none
  else
    let plusOrder := if transcriptionOrder then segs.reverse else segs
    if minus then some (plusOrder, .minus, highOpen, lowOpen)
    else some (plusOrder, .plus, lowOpen, highOpen)

/-- Сегменты идут по возрастанию, кроме одного перехода через начало: так выглядит ген,
пересекающий позицию 1 кольцевой хромосомы. -/
def wrapsOrigin (segs : List Segment) : Bool :=
  (segs.zip (segs.drop 1)).any fun (a, b) => b.start < a.start

def qualValue (line : String) (key : String) : Option String :=
  let t := line.trimAscii.toString
  let pre := "/" ++ key ++ "="
  if t.startsWith pre then some (dropChars (· == '"') (t.drop pre.length).toString) else none

/-- Число записей GenBank в файле (строк `LOCUS`) и имена первой записи: имя из
`LOCUS` и `accession.version` из `VERSION`. По ним запись привязывается к контигу
FASTA, а не берётся «первым попавшимся». -/
def genBankNames (text : String) : Nat × List String := Id.run do
  let mut n := 0
  let mut names : Array String := #[]
  for line in text.splitOn "\n" do
    let ws := ((line.replace "\r" "").splitOn " ").filter (· != "")
    if line.startsWith "LOCUS" then
      n := n + 1
      if n == 1 then names := names.push (ws.getD 1 "")
    else if line.startsWith "VERSION" && n == 1 then
      names := names.push (ws.getD 1 "")
  return (n, names.toList.filter (· != ""))

def parseGenBank (text : String) : Nat × List Feature := Id.run do
  let mut feats : Array Feature := #[]
  let mut cur : Option Feature := none
  let mut inLoc := false
  let mut inTrans := false
  let mut locusLen := 0
  for line in text.splitOn "\n" do
    if line.startsWith "LOCUS" then
      let ws := (line.splitOn " ").filter (· != "")
      locusLen := (ws.getD 2 "0").toNat?.getD 0
    if line.startsWith "ORIGIN" then break
    let cs := line.toList
    let isKey := cs.length > 21 && startsWithL cs "     ".toList && cs.getD 5 ' ' != ' '
    if isKey then
      if let some f := cur then feats := feats.push f
      let key := String.ofList ((cs.drop 5).takeWhile (· != ' '))
      if key == "CDS" || key == "rRNA" then
        cur := some { kind := key, rawLoc := String.ofList (cs.drop 21) }
        inLoc := true
      else
        cur := none; inLoc := false
    else if let some f := cur then
      let t := String.ofList (cs.drop 21)
      if inTrans then
        -- продолжение /translation="…": до закрывающей кавычки
        let piece := dropChars (fun c => c == '"' || c == ' ' || c == '\r') t
        cur := some { f with translation := some ((f.translation.getD "") ++ piece) }
        if t.contains '"' then inTrans := false
      else if inLoc && !t.startsWith "/" && startsWithL cs (List.replicate 21 ' ') then
        cur := some { f with rawLoc := f.rawLoc ++ t }
      else
        inLoc := false
        let f := match qualValue line "gene" with
          | some v => { f with gene := v } | none => f
        let f := match qualValue line "locus_tag" with
          | some v => { f with locusTag := v } | none => f
        let f := match qualValue line "product" with
          | some v => if f.product == "" then { f with product := v } else f | none => f
        let f := match qualValue line "transl_table" with
          | some v => { f with translTable := v.toNat? } | none => f
        let f := match qualValue line "codon_start" with
          | some v => { f with codonStart := some (v.trimAscii.toString.toNat?.getD 0) } | none => f
        let q := line.trimAscii.toString
        let f := if q.startsWith "/transl_except=" || q.startsWith "/exception=" ||
            q == "/ribosomal_slippage" then { f with translExcept := true } else f
        let tpre := "/translation=\""
        let trest := (q.drop tpre.length).toString
        let f := if q.startsWith tpre then
            { f with translation := some (dropChars (fun c => c == '"' || c == ' ' || c == '\r') trest) }
          else f
        if q.startsWith tpre then inTrans := !trest.contains '"'
        let f := if line.trimAscii.toString == "/pseudo" then { f with pseudo := true } else f
        cur := some f
  if let some f := cur then feats := feats.push f
  let parsed := feats.toList.filterMap fun f =>
    match parseLocation f.rawLoc with
    | some (segs, strand, p5, p3) =>
      some { f with segs, strand, isPartial := p5 || p3, partial5 := p5, partial3 := p3 }
    | none => none
  return (locusLen, parsed)

/-! ### TSV / GFF3 -/

def splitTab (line : String) : List String := (line.replace "\r" "").splitOn "\t"

def readTsv (text : String) : List String × List (List String) :=
  let lines := (text.splitOn "\n").filter (fun l => l != "" && !l.startsWith "#")
  match lines with
  | [] => ([], [])
  | h :: rest => (splitTab h, rest.map splitTab)

def column (header : List String) (row : List String) (name : String) : String :=
  match header.findIdx? (· == name) with
  | some i => row.getD i ""
  | none => ""

structure GffCds where
  seqid : String
  parent : String
  start : Nat
  stop : Nat
  strand : Strand
  phase : Nat
  /-- NCBI GFF3: `start_range=.,N` — нижняя координата не определена (частичная). -/
  lowOpen : Bool := false
  /-- `end_range=N,.` — верхняя координата не определена. -/
  highOpen : Bool := false

structure GffGene where
  seqid : String
  id : String
  name : String

def gffAttr (attrs : String) (key : String) : Option String :=
  (attrs.splitOn ";").findSome? fun kv =>
    match kv.splitOn "=" with
    | [k, v] => if k.trimAscii.toString == key then some v else none
    | _ => none

def parseGff (text : String) : List GffGene × List GffCds := Id.run do
  let mut genes : Array GffGene := #[]
  let mut cds : Array GffCds := #[]
  for line in text.splitOn "\n" do
    if line.startsWith "#" || line.trimAscii.isEmpty then continue
    let f := splitTab line
    if f.length < 9 then continue
    let strand : Strand := if f.getD 6 "+" == "-" then .minus else .plus
    match f.getD 2 "" with
    | "gene" =>
      let attrs := f.getD 8 ""
      let id := (gffAttr attrs "ID").getD ""
      genes := genes.push ⟨f.getD 0 "", id, (gffAttr attrs "Name").getD id⟩
    | "CDS" =>
      let attrs := f.getD 8 ""
      cds := cds.push
        { seqid := f.getD 0 "", parent := (gffAttr attrs "Parent").getD "",
          start := (f.getD 3 "0").toNat?.getD 0, stop := (f.getD 4 "0").toNat?.getD 0,
          strand, phase := (f.getD 7 "0").toNat?.getD 0,
          lowOpen := (gffAttr attrs "start_range").isSome,
          highOpen := (gffAttr attrs "end_range").isSome }
    | _ => pure ()
  return (genes.toList, cds.toList)

/-! ### VCF -/

structure VcfRec where
  chrom : String
  pos : Nat
  ref : List Nuc
  alt : List Nuc
  info : String

def parseVcf (text : String) : List VcfRec :=
  (text.splitOn "\n").filterMap fun line =>
    if line.startsWith "#" || line.isEmpty then none
    else
      let f := splitTab line
      match (f.getD 1 "").toNat? with
      | some pos => some ⟨f.getD 0 "", pos, nucsOfString (f.getD 3 ""), nucsOfString (f.getD 4 ""), f.getD 7 ""⟩
      | none => none

def infoValue (info key : String) : Option String :=
  (info.splitOn ";").findSome? fun kv =>
    match kv.splitOn "=" with
    | [k, v] => if k == key then some v else none
    | _ => none

end RefCheck
