#!/usr/bin/env bash
# Негативные контроли: в корректные входы вносятся известные ошибки,
# refcheck обязан их найти (код 1 и нужный kind в findings.tsv).
# Использование: tests/negative_controls.sh TUB_REFERENCES_DIR RICE_UTILS_DIR
set -euo pipefail
here=$(cd "$(dirname "$0")/.." && pwd)
bin="$here/.lake/build/bin/refcheck"
R=${1:?references onsiteseq_tub}; U=${2:?utils onsiteseq_rice}
w=$(mktemp -d); trap 'rm -rf "$w"' EXIT
pass=0; fail=0

expect() {  # name expected_exit grep_pattern outdir
  local name=$1 want=$2 pat=$3 out=$4 got=$5
  if [[ $got == "$want" ]] && { [[ -z $pat ]] || grep -qP "$pat" "$out/findings.tsv"; }; then
    echo "ok   $name"; pass=$((pass+1))
  else
    echo "FAIL $name (exit $got, want $want, pattern '$pat')"; fail=$((fail+1))
  fi
}

who() {  # outdir catalogue [extra args]
  local out=$1 cat=$2; shift 2
  set +e; "$bin" who --fasta "$R/NC_000962.3.fasta" --genbank "${GBK:-$R/NC_000962.3.gbk}" \
    --catalogue "$cat" --out "$out" "$@" > /dev/null; local rc=$?; set -e; echo $rc
}

hdr=$(head -1 "$R/who_catalogue_2023/catalogue_master.tsv")
mkcat() { { echo "$hdr"; printf '%s\n' "$@"; } > "$w/cat.tsv"; }
row() { printf 'Rifampicin\t%s\t%s\t%s_%s\t1\tmissense_variant\t\t1) Assoc w R\t1' "$1" "$2" "$1" "$2"; }

# пустой каталог — не PASS
mkcat
rc=$(who "$w/oe" "$w/cat.tsv" --circular); expect "empty catalogue is INCOMPLETE, not PASS" 3 "" "$w/oe" "$rc"

# 0. позитивный контроль на тех же строках
mkcat "$(row rpoB "p.Ser450Leu")" "$(row katG "p.Ser315Thr")" "$(row fabG1 "c.-15C>T")" "$(row rrs "n.1401A>G")" "$(row embB "p.Met306Val")"
rc=$(who "$w/o0" "$w/cat.tsv" --circular); expect "positive: rpoB S450L, katG S315T, fabG1 c.-15C>T, rrs n.1401A>G" 0 "" "$w/o0" "$rc"

# 1. нумерация E. coli вместо M. tuberculosis (rpoB S531L ≡ S450L)
mkcat "$(row rpoB "p.Ser531Leu")"
rc=$(who "$w/o1" "$w/cat.tsv" --circular); expect "rpoB E. coli numbering S531L" 1 'ref_residue\tmismatch' "$w/o1" "$rc"

# 2. неверный эталонный остаток
mkcat "$(row katG "p.Thr315Ser")"
rc=$(who "$w/o2" "$w/cat.tsv" --circular); expect "katG wild type swapped T315S" 1 'ref_residue\tmismatch' "$w/o2" "$rc"

# 3. неверное эталонное основание в промоторе
mkcat "$(row fabG1 "c.-15T>C")"
rc=$(who "$w/o3" "$w/cat.tsv" --circular); expect "fabG1 promoter ref base swapped" 1 'ref_bases\tmismatch' "$w/o3" "$rc"

# 4. без --circular промотор dnaA (ген в позиции 1) не находится
mkcat "$(row dnaA "c.-104A>C")"
rc=$(who "$w/o4" "$w/cat.tsv"); expect "dnaA upstream without --circular" 1 'ref_bases\tmismatch' "$w/o4" "$rc"
rc=$(who "$w/o4b" "$w/cat.tsv" --circular); expect "dnaA upstream with --circular" 0 "" "$w/o4b" "$rc"

# 5. ген на минус-цепи объявлен плюсовым (katG = complement(2153889..2156111))
sed 's/^     CDS             complement(2153889..2156111)/     CDS             2153889..2156111/' "$R/NC_000962.3.gbk" > "$w/strand.gbk"
mkcat "$(row katG "p.Ser315Thr")"
rc=$(GBK="$w/strand.gbk" who "$w/o5" "$w/cat.tsv" --circular); expect "katG strand flipped in GenBank" 1 'mismatch' "$w/o5" "$rc"

# 6. стандартный код вместо бактериального: у Rv0678 старт GTG, Met1 только по таблице 11
mkcat "$(row Rv0678 "p.Met1?")"
sed '/transl_table=/d' "$R/NC_000962.3.gbk" > "$w/notable.gbk"   # иначе /transl_table=11 из GenBank важнее --table
rc=$(GBK="$w/notable.gbk" who "$w/o6" "$w/cat.tsv" --circular --table 1); expect "table 1 vs 11 (Rv0678 GTG start)" 1 'ref_residue\tmismatch' "$w/o6" "$rc"
rc=$(who "$w/o6b" "$w/cat.tsv" --circular --table 11); expect "table 11 (Rv0678 GTG start)" 0 "" "$w/o6b" "$rc"

# 7. VCF: ALT записи не даёт заявленного остатка
printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nNC_000962.3\t761155\t.\tC\tG\t100\tPASS\tgraded_variant=rpoB_p.Ser450Leu\n' > "$w/bad.vcf"
mkcat "$(row rpoB "p.Ser450Leu")"
rc=$(who "$w/o7" "$w/cat.tsv" --circular --vcf "$w/bad.vcf"); expect "VCF ALT gives Ser450Trp, not Leu" 1 'vcf_protein\tmismatch' "$w/o7" "$rc"
printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nNC_000962.3\t761155\t.\tC\tT\t100\tPASS\tgraded_variant=rpoB_p.Ser450Leu\n' > "$w/good.vcf"
rc=$(who "$w/o7b" "$w/cat.tsv" --circular --vcf "$w/good.vcf"); expect "VCF ALT gives Ser450Leu" 0 "" "$w/o7b" "$rc"

# --- маркеры риса ---
markers() {  # out markers.tsv gff [args]
  local out=$1 m=$2 gff=$3; shift 3
  set +e; "$bin" markers --fasta "$U/refs/all_targets.fasta" --gff "$gff" --markers "$m" --out "$out" "$@" >/dev/null
  local rc=$?; set -e; echo $rc
}
mh=$'locus\tmarker\tcodon_start_nt\tposition_nt\tref_codon\talt_codon\tref_aa\talt_aa'
printf '%s\ncyt_b\tG143A\t737\t738\tGGT\tGCT\tG\tA\n' "$mh" > "$w/m_ok.tsv"
rc=$(markers "$w/r0" "$w/m_ok.tsv" "$U/refs/all_targets.gff" --locus-table cyt_b=4); expect "rice positive: cyt_b G143A, table 4 (AVR_Co39 без CDS -> INCOMPLETE)" 3 'annotation\tnot_found' "$w/r0" "$rc"
grep -qP 'mismatch' "$w/r0/findings.tsv" && { echo "FAIL rice positive has mismatch"; fail=$((fail+1)); } || true

# 8. митохондриальный ген с таблицей 1 (ошибка snpEff): TGA становится внутренним стопом
rc=$(markers "$w/r1" "$w/m_ok.tsv" "$U/refs/all_targets.gff" --table 1); expect "cyt_b with standard code -> internal stops" 1 'cds_integrity\tmismatch\t\t\t[^\t]*внутренние стопы' "$w/r1" "$rc"

# 9. маркер сдвинут на кодон (кодон 142 вместо 143)
printf '%s\ncyt_b\tG143A\t734\t735\tGGT\tGCT\tG\tA\n' "$mh" > "$w/m_shift.tsv"
rc=$(markers "$w/r2" "$w/m_shift.tsv" "$U/refs/all_targets.gff" --locus-table cyt_b=4); expect "marker shifted by one codon" 1 'marker_number\tmismatch' "$w/r2" "$rc"

# 10. маркер вне рамки (+1 нуклеотид)
printf '%s\ncyt_b\tG143A\t738\t738\tGGT\tGCT\tG\tA\n' "$mh" > "$w/m_frame.tsv"
rc=$(markers "$w/r3" "$w/m_frame.tsv" "$U/refs/all_targets.gff" --locus-table cyt_b=4); expect "marker out of frame" 1 'marker_frame\tmismatch' "$w/r3" "$rc"

# 11. референс уже несёт мутантный аллель (случай B05.10/E198A): заявлен ref A143
printf '%s\ncyt_b\tA143G\t737\t738\tGCT\tGGT\tA\tG\n' "$mh" > "$w/m_inv.tsv"
rc=$(markers "$w/r4" "$w/m_inv.tsv" "$U/refs/all_targets.gff" --locus-table cyt_b=4); expect "marker with inverted ref/alt" 1 'marker_ref_aa\tmismatch' "$w/r4" "$rc"

# 12. неверная фаза GFF у второго экзона Bos1
sed 's/^\(Bos1\tbuild_refs\tCDS\t1707\t2566\t.\t+\t\)2/\10/' "$U/refs/all_targets.gff" > "$w/phase.gff"
rc=$(markers "$w/r5" "$w/m_ok.tsv" "$w/phase.gff" --locus-table cyt_b=4); expect "Bos1 exon 2 wrong GFF phase" 1 'gff_phase\tmismatch' "$w/r5" "$rc"

# --- режим genome: баркод линий и таблица отличий эталонов ---
genome() {  # outdir claims.tsv fasta [args]
  local out=$1 cl=$2 fa=$3; shift 3
  set +e; "$bin" genome --fasta "$fa" --claims "$cl" --out "$out" "$@" > /dev/null; local rc=$?; set -e; echo $rc
}
gh=$(printf 'item\tposition\tref\talt\tgene\tcodon\tresidue')

# 13. баркод, сверенный не с тем эталоном: ref взят от предка MTBCA, проверяем на H37Rv.
#     H37Rv сам относится к линии 4.9, поэтому в 6 позициях несёт alt. Остаток при этом
#     совпадает (замены синонимичные) — проверка только по белку такую ошибку НЕ поймала бы.
python3 "$here/tools/tb_barcode_to_claims.py" "$R/napier2020_barcode.tsv" > "$w/bc.tsv"
rc=$(genome "$w/g0" "$w/bc.tsv" "$R/NC_000962.3.fasta" --genbank "$R/NC_000962.3.gbk" --circular)
expect "lineage barcode checked against H37Rv instead of MTBCA" 1 'genome_base\tmismatch[^\n]*несёт alt' "$w/g0" "$rc"

# 14. тот же баркод против эталона капсулы MTBCA: оснований 421/421, но 5 имён генов
#     не разрешаются в аннотации -> INCOMPLETE, не PASS
rc=$(genome "$w/g1" "$w/bc.tsv" "$R/MTBCA.fasta" --genbank "$R/NC_000962.3.gbk" --circular)
expect "lineage barcode vs MTBCA: bases ok, 5 gene names unresolved -> INCOMPLETE" 3 'ref_residue\tnot_found' "$w/g1" "$rc"
grep -qP 'genome_base\tmismatch' "$w/g1/findings.tsv" && { echo "FAIL barcode vs MTBCA has base mismatch"; fail=$((fail+1)); } || true

# 15. таблица отличий эталонов: колонка h37rv против MTBCA — все 1338 строк должны разойтись
python3 "$here/tools/tb_diff_to_claims.py" "$R/mtbca_h37rv_diff.tsv" --column h37rv > "$w/dh.tsv"
rc=$(genome "$w/g2" "$w/dh.tsv" "$R/MTBCA.fasta")
expect "reference difference table checked against the wrong reference" 1 'genome_base\tmismatch' "$w/g2" "$rc"

# 16. позиция сдвинута на 1 (классическая ошибка 0/1-базности)
awk -F'\t' 'BEGIN{OFS="\t"} NR==1{print; next} {$2=$2+1; print}' "$w/dh.tsv" > "$w/dh_shift.tsv"
rc=$(genome "$w/g3" "$w/dh_shift.tsv" "$R/NC_000962.3.fasta")
expect "genome claims shifted by one base" 1 'genome_base\tmismatch' "$w/g3" "$rc"

# 17. пустой каталог утверждений: INCOMPLETE, не PASS
printf '%s\n' "$gh" > "$w/empty.tsv"
rc=$(genome "$w/g4" "$w/empty.tsv" "$R/NC_000962.3.fasta")
expect "empty genome claims -> INCOMPLETE" 3 '' "$w/g4" "$rc"

# --- режим identity: «образец — это линия» на реальных счётчиках (results/identity_tb) ---
# Счётчики посчитаны из прочтений ENA (inputs.sha256 рядом); отпечатки строятся здесь же
# из баркода референсов капсулы ТБ. Пороги объявлены явно — по умолчанию их нет.
IR="--min-depth 10 --min-support-pct 80 --max-support-pct 20 --min-defining 2 --max-discordant 1 --max-ambiguous 2"
IC="$here/results/identity_tb"
identity() {  # outdir fingerprints counts claim [extra args]
  local out=$1 fp=$2 ct=$3 cl=$4; shift 4
  set +e; "$bin" identity --fingerprints "$fp" --counts "$ct" --claim "$cl" --out "$out" "$@" > /dev/null; local rc=$?; set -e; echo $rc
}
python3 "$here/tools/tb_barcode_to_fingerprints.py" "$R/napier2020_barcode.tsv" NC_000962.3 > "$w/fp.tsv"
cmp -s "$w/fp.tsv" "$IC/fingerprints_napier2020.tsv" || { echo "FAIL fingerprints differ from the recorded ones"; fail=$((fail+1)); }
H="$IC/SRR33906923.counts.tsv"; L2="$IC/SRR33884383.counts.tsv"

# 18. позитивные: H37Rv — 4.9, клинический изолят — 2.2.1.1
rc=$(identity "$w/i0" "$w/fp.tsv" "$H" 4.9 $IR); expect "identity: H37Rv as 4.9" 0 '' "$w/i0" "$rc"
rc=$(identity "$w/i1" "$w/fp.tsv" "$L2" 2.2.1.1 $IR); expect "identity: SRR33884383 as 2.2.1.1" 0 '' "$w/i1" "$rc"

# 19. подмена линии в обе стороны: «контрольный штамм» не тот
rc=$(identity "$w/i2" "$w/fp.tsv" "$H" 2.2.1.1 $IR); expect "identity: H37Rv claimed as 2.2.1.1" 1 '\tdiscordant\t' "$w/i2" "$rc"
rc=$(identity "$w/i3" "$w/fp.tsv" "$L2" 4.9 $IR); expect "identity: Beijing isolate claimed as H37Rv 4.9" 1 '\tdiscordant\t' "$w/i3" "$rc"

# 20. ближайшая сестра: 4.9.1 отличается от 4.9 тремя маркерами — правило их видит
rc=$(identity "$w/i4" "$w/fp.tsv" "$H" 4.9.1 $IR); expect "identity: H37Rv claimed as sister 4.9.1" 1 'lineage4\.9\.1:[^\n]*\tdiscordant\t' "$w/i4" "$rc"

# 21. маркер от референса, а не от линии: в отпечатке 4.9 у маркеров 4 и 4.9 записано
#     предковое основание (как если бы «ref» баркода был основанием линии) — MISMATCH
awk -F'\t' 'BEGIN{OFS="\t"} NR==1{print; next} ($1=="4" || $1=="4.9"){t=$3; $3=$4; $4=t} {print}' \
  "$R/napier2020_barcode.tsv" > "$w/bc_swapped.tsv"
python3 "$here/tools/tb_barcode_to_fingerprints.py" "$w/bc_swapped.tsv" NC_000962.3 > "$w/fp_ref.tsv"
rc=$(identity "$w/i5" "$w/fp_ref.tsv" "$H" 4.9 $IR); expect "identity: lineage marker written as reference base" 1 '\tdefining\t[^\n]*\tdiscordant\t' "$w/i5" "$rc"

# 22. смесь двух реальных образцов (счётчики сложены, ~1:2): ни MATCH, ни MISMATCH
awk -F'\t' 'BEGIN{OFS="\t"} /^#/ {next} FNR==1 && NR==1 {print; next} FNR==1 {next}
  {k=$1 FS $2; if (k in a) {split(a[k], x, FS); print $1, $2, $3+x[1], $4+x[2], $5+x[3], $6+x[4]} else a[k]=$3 FS $4 FS $5 FS $6}' \
  <(grep -v '^#' "$H") <(grep -v '^#' "$L2") > "$w/mix.tsv"
rc=$(identity "$w/i6" "$w/fp.tsv" "$w/mix.tsv" 4.9 $IR); expect "identity: real-read mixture claimed as 4.9 -> INCOMPLETE" 3 '\tambiguous\t' "$w/i6" "$rc"
grep -q mixed_signal "$w/i6/summary.json" || { echo "FAIL mixture without mixed_signal reason"; fail=$((fail+1)); }
rc=$(identity "$w/i7" "$w/fp.tsv" "$w/mix.tsv" 2.2.1.1 $IR); expect "identity: real-read mixture claimed as 2.2.1.1 -> INCOMPLETE" 3 '\tambiguous\t' "$w/i7" "$rc"

# 23. бедное покрытие (глубина /10): «не видно» — INCOMPLETE, а не MISMATCH и не MATCH
awk -F'\t' 'BEGIN{OFS="\t"} /^#/ || $1=="contig" {print; next} {print $1, $2, int($3/10), int($4/10), int($5/10), int($6/10)}' "$H" > "$w/shallow.tsv"
rc=$(identity "$w/i8" "$w/fp.tsv" "$w/shallow.tsv" 4.9 $IR); expect "identity: shallow coverage -> INCOMPLETE" 3 '\tuncovered\t' "$w/i8" "$rc"

# 24. счётчики с другим именем контига (chr вместо NC_000962.3): ни одной позиции не найдено
sed 's/^NC_000962\.3\t/chr\t/' "$H" > "$w/renamed.tsv"
rc=$(identity "$w/i9" "$w/fp.tsv" "$w/renamed.tsv" 4.9 $IR); expect "identity: contig name mismatch -> INCOMPLETE" 3 'no_observation' "$w/i9" "$rc"

# 25. порог не объявлен — ошибка входа, а не тихий default
rc=$(identity "$w/i10" "$w/fp.tsv" "$H" 4.9 --min-depth 10 --min-support-pct 80 --max-support-pct 20 --min-defining 2 --max-discordant 1 2>/dev/null)
[[ $rc == 2 ]] && { echo "ok   identity: undeclared threshold is an input error"; pass=$((pass+1)); } || { echo "FAIL identity undeclared threshold (exit $rc)"; fail=$((fail+1)); }

# --- частичные CDS: /codon_start и фаза GFF (0.4) ---
# Публичные записи NCBI из examples/partial_cds: KJ654046.1 — <1..>660, codon_start=2,
# первый полный кодон AAT (Asn) в основаниях 2–4; от основания 1 читается AAA (Lys).
P="$here/examples/partial_cds/fixture"
genome_kj() {  # outdir claims [genbank]
  local out=$1 claims=$2 gb=${3:-$P/KJ654046.1.gb}
  set +e; "$bin" genome --fasta "$P/KJ654046.1.fasta" --genbank "$gb" --claims "$claims" \
    --table 1 --out "$out" > /dev/null; local rc=$?; set -e; echo $rc
}
who_kj() {  # outdir catalogue
  set +e; "$bin" who --fasta "$P/KJ654046.1.fasta" --genbank "$P/KJ654046.1.gb" \
    --catalogue "$2" --table 1 --out "$1" > /dev/null; local rc=$?; set -e; echo $rc
}

# 26. остаток в рамке записи: Asn1 и вся /translation (220 aa) совпадают, нумерация помечена
rc=$(genome_kj "$w/p0" "$P/claims/partial_residue.tsv")
expect "partial CDS, codon_start=2 applied: Asn1 ok" 0 'ref_residue\tok\tAsn1.*partial_cds_numbering' "$w/p0" "$rc"
expect "partial CDS: full annotated translation agrees" 0 'annotated_translation\tok\t220 aa' "$w/p0" "$rc"

# 27. рамка проигнорирована: заявлен Lys1 (основания 1–3) — MISMATCH
rc=$(genome_kj "$w/p1" "$P/claims/wrong_frame_residue.tsv")
expect "partial CDS: residue read from base 1 (Lys1) rejected" 1 'ref_residue\tmismatch\tLys1\tAsn1' "$w/p1" "$rc"

# 28. запись испорчена: codon_start=2 -> 1. Ловит и остаток, и собственная /translation записи
sed 's|/codon_start=2|/codon_start=1|' "$P/KJ654046.1.gb" > "$w/kj_cs1.gb"
rc=$(genome_kj "$w/p2" "$P/claims/partial_residue.tsv" "$w/kj_cs1.gb")
expect "codon_start rewritten to 1: /translation disagrees" 1 'annotated_translation\tmismatch' "$w/p2" "$rc"

# 29. codon_start вне 1..3: рамки нет — unsupported с причиной, а не угаданный остаток
sed 's|/codon_start=2|/codon_start=7|' "$P/KJ654046.1.gb" > "$w/kj_cs7.gb"
rc=$(genome_kj "$w/p3" "$P/claims/partial_residue.tsv" "$w/kj_cs7.gb")
expect "codon_start=7: residue unsupported (invalid_codon_start)" "$rc" 'ref_residue\tunsupported.*invalid_codon_start' "$w/p3" "$rc"
grep -qP 'ref_residue\t(ok|mismatch)' "$w/p3/findings.tsv" && { echo "FAIL codon_start=7 produced a residue verdict"; fail=$((fail+1)); } || { echo "ok   codon_start=7 gives no residue verdict"; pass=$((pass+1)); }

# 30. who: c. на 5'-частичной CDS — c.1 не определён (нет старт-кодона): unsupported, не сравнение
#     p. в той же записи проверяется в её рамке
printf 'drug\tgene\tmutation\tvariant\tgroup\nX\tcox1\tc.4A>G\tcox1_c.4A>G\t1\nX\tcox1\tp.Asn1Lys\tcox1_p.Asn1Lys\t1\n' > "$w/cat_kj.tsv"
rc=$(who_kj "$w/p4" "$w/cat_kj.tsv")
expect "who: c.4 on 5'-partial CDS unsupported (partial_cds_coordinate_origin)" "$rc" 'ref_bases\tunsupported.*partial_cds_coordinate_origin' "$w/p4" "$rc"
expect "who: p.Asn1 on the same partial CDS ok in its frame" "$rc" 'ref_residue\tok\tAsn1' "$w/p4" "$rc"
expect "who: partial CDS integrity does not invent start/stop failures" "$rc" 'cds_integrity\tok' "$w/p4" "$rc"

# 31. markers + GFF: фаза первого CDS = рамка. Синтетика: AAATCAGTGG, CDS 1..10, фаза 1,
#     оба конца открыты; кодон N1 = AAT в 2–4
printf '>ctg\nAAATCAGTGG\n' > "$w/m.fa"
gffp() { printf '##gff-version 3\nctg\tt\tgene\t1\t10\t.\t+\t.\tID=g1;Name=g1\nctg\tt\tCDS\t1\t10\t.\t+\t%s\tParent=g1%s\n' "$1" "$2" > "$w/m.gff"; }
printf 'locus\tmarker\tcodon_start_nt\tposition_nt\tref_codon\talt_codon\tref_aa\talt_aa\ng1\tN1K\t2\t4\tAAT\tAAG\tN\tK\n' > "$w/m.tsv"
markers_m() { set +e; "$bin" markers --fasta "$w/m.fa" --gff "$w/m.gff" --markers "$w/m.tsv" --table 1 --out "$1" > /dev/null; local rc=$?; set -e; echo $rc; }
gffp 1 ';start_range=.,1;end_range=10,.'
rc=$(markers_m "$w/p5"); expect "markers: GFF phase 1 is the frame, N1K ok" 0 'marker_ref_aa\tok\tAsn1' "$w/p5" "$rc"

# 32. та же разметка с фазой 0: кодон с основания 2 — сдвиг рамки, MISMATCH
gffp 0 ''
rc=$(markers_m "$w/p6"); expect "markers: same marker with phase 0 is off-frame" 1 'marker_frame\tmismatch' "$w/p6" "$rc"

# --- несколько контигов (CAPS-347): позиция имеет смысл только с именем последовательности ---
printf '>chr\nACGTACGTAC\n>plasmid\nTTTTTTTTTT\n' > "$w/two.fa"
gen2() { set +e; "$bin" genome --fasta "$w/two.fa" --claims "$2" --out "$1" > /dev/null 2>"$1.err"; local rc=$?; set -e; echo $rc; }

# 33. хромосома + плазмида, столбца contig нет: раньше позиция плазмиды молча сверялась
#     с хромосомой; теперь это ошибка входа
printf 'item\tposition\tref\nplasmid_pos3\t3\tT\n' > "$w/c_nocol.tsv"
rc=$(gen2 "$w/c0" "$w/c_nocol.tsv")
if [[ $rc == 2 ]] && grep -q 'столбец contig' "$w/c0.err"; then echo "ok   several contigs without contig column is an input error"; pass=$((pass+1)); else echo "FAIL several contigs without contig column (exit $rc)"; fail=$((fail+1)); fi

# 34. с именами контигов каждая позиция сверяется со своим контигом
printf 'item\tcontig\tposition\tref\nplasmid_pos3\tplasmid\t3\tT\nchr_pos3\tchr\t3\tG\n' > "$w/c_ok.tsv"
rc=$(gen2 "$w/c1" "$w/c_ok.tsv"); expect "contig column: plasmid and chromosome each checked on their own" 0 'plasmid_pos3\t\tgenome_base\tok' "$w/c1" "$rc"

# 35. то же основание плазмиды, заявленное на хромосоме — MISMATCH (позиция 3 хромосомы = G)
printf 'item\tcontig\tposition\tref\nplasmid_pos3\tchr\t3\tT\n' > "$w/c_swap.tsv"
rc=$(gen2 "$w/c2" "$w/c_swap.tsv"); expect "plasmid base claimed on the chromosome" 1 'genome_base\tmismatch\tT\tG' "$w/c2" "$rc"

# 36. контига нет в FASTA (другое имя) — not_found с причиной, INCOMPLETE, а не сверка с первым
printf 'item\tcontig\tposition\tref\nx\tpUC19\t3\tT\n' > "$w/c_abs.tsv"
rc=$(gen2 "$w/c3" "$w/c_abs.tsv"); expect "unknown contig name -> not_found contig_absent_from_fasta" 3 'contig\tnot_found.*contig_absent_from_fasta' "$w/c3" "$rc"

# 37. аннотация привязана к своему контигу по VERSION; остаток на другом контиге аннотацией не проверяется
{ cat "$P/KJ654046.1.fasta"; printf '>pX\nAAAA\n'; } > "$w/kj2.fa"
printf 'item\tcontig\tposition\tref\tgene\tcodon\tresidue\nkj\tKJ654046.1\t1\tA\tcox1\t1\tN\npx\tpX\t1\tA\tcox1\t1\tN\n' > "$w/kj2.tsv"
set +e; "$bin" genome --fasta "$w/kj2.fa" --genbank "$P/KJ654046.1.gb" --claims "$w/kj2.tsv" --table 1 --out "$w/c4" > /dev/null; rc=$?; set -e
expect "GenBank bound to its contig: residue on another contig not_found" 3 'px\tcox1\tref_residue\tnot_found.*annotation_not_for_contig' "$w/c4" "$rc"
expect "GenBank bound to its contig: residue on its own contig ok" 3 'kj\tcox1\tref_residue\tok' "$w/c4" "$rc"

# 38. несколько записей GenBank в одном файле — ошибка входа, а не чтение первой
cat "$P/KJ654046.1.gb" "$P/QB299683.1.gb" > "$w/two.gb"
set +e; "$bin" genome --fasta "$P/KJ654046.1.fasta" --genbank "$w/two.gb" --claims "$P/claims/partial_residue.tsv" --table 1 --out "$w/c5" > /dev/null 2>&1; rc=$?; set -e
if [[ $rc == 2 ]]; then echo "ok   multi-record GenBank is an input error"; pass=$((pass+1)); else echo "FAIL multi-record GenBank (exit $rc)"; fail=$((fail+1)); fi

# 39. who: FASTA из двух контигов, GenBank называет H37Rv — выбирается NC_000962.3, а не первый
{ printf '>decoy\nACGT\n'; cat "$R/NC_000962.3.fasta"; } > "$w/tb2.fa"
mkcat "$(row rpoB "p.Ser450Leu")"
set +e; "$bin" who --fasta "$w/tb2.fa" --genbank "$R/NC_000962.3.gbk" --catalogue "$w/cat.tsv" --circular --out "$w/c6" > /dev/null; rc=$?; set -e
expect "who: GenBank picks its contig by name, not the first one" 0 'ref_residue\tok\tSer450' "$w/c6" "$rc"

# 40–46. ген через начало кольцевой хромосомы (CAPS-348). Раньше сегменты сортировались по
#        координате: join(25..30,1..6) собирался как 1..6 + 25..30, и белок начинался не с Met.
printf '>circ1\nCCCTAAGGGGGGTTTTTTGGGGGGATGAAA\n' > "$w/circ.fa"
cat > "$w/circ.gb" <<'GB'
LOCUS       circ1                     30 bp    DNA     circular BCT 19-DEC-2026
ACCESSION   circ1
VERSION     circ1
FEATURES             Location/Qualifiers
     source          1..30
     CDS             join(25..30,1..6)
                     /gene="wrapA"
                     /transl_table=11
ORIGIN
        1 ccctaagggg ggttttttgg ggggatgaaa
//
GB
printf 'item\tposition\tref\tgene\tcodon\tresidue\nw1\t25\tA\twrapA\t1\tM\nw3\t1\tC\twrapA\t3\tP\n' > "$w/circ_ok.tsv"
set +e; "$bin" genome --fasta "$w/circ.fa" --genbank "$w/circ.gb" --claims "$w/circ_ok.tsv" --circular --out "$w/o1" > /dev/null; rc=$?; set -e
expect "origin-spanning gene, --circular: codon 1 is Met (end of record first)" 0 'w1\twrapA\tref_residue\tok\tMet1' "$w/o1" "$rc"
expect "origin-spanning gene, --circular: codon 3 read from the start of the record" 0 'w3\twrapA\tref_residue\tok\tPro3' "$w/o1" "$rc"

# 42. тот же ген без --circular: остаток не сверяется, причина названа
set +e; "$bin" genome --fasta "$w/circ.fa" --genbank "$w/circ.gb" --claims "$w/circ_ok.tsv" --out "$w/o2" > /dev/null; rc=$?; set -e
expect "origin-spanning gene on a linear molecule -> unsupported" 0 'ref_residue\tunsupported.*origin_spanning_on_linear' "$w/o2" "$rc"

# 43. порядок по координатам дал бы Lys в первом кодоне — такое утверждение теперь MISMATCH
printf 'item\tposition\tref\tgene\tcodon\tresidue\nw1\t25\tA\twrapA\t1\tK\n' > "$w/circ_bad.tsv"
set +e; "$bin" genome --fasta "$w/circ.fa" --genbank "$w/circ.gb" --claims "$w/circ_bad.tsv" --circular --out "$w/o3" > /dev/null; rc=$?; set -e
expect "residue of the coordinate-sorted gene is a mismatch" 1 'ref_residue\tmismatch\tLys1\tMet1' "$w/o3" "$rc"

# 44–45. «−»-ген через начало: обе формы записи INSDC дают ATG GAA TAA
for form in 'complement(join(28..30,1..6))' 'join(complement(1..6),complement(28..30))'; do
  printf '>circ2\nTTCCATGGGGGGGGGGGGGGGGGGGGGTTA\n' > "$w/circm.fa"
  printf 'LOCUS       circ2                     30 bp    DNA     circular BCT 19-DEC-2026\nACCESSION   circ2\nVERSION     circ2\nFEATURES             Location/Qualifiers\n     source          1..30\n     CDS             %s\n                     /gene="wrapB"\nORIGIN\n        1 ttccatgggg gggggggggg gggggggtta\n//\n' "$form" > "$w/circm.gb"
  printf 'item\tposition\tref\tgene\tcodon\tresidue\nb2\t4\tC\twrapB\t2\tE\n' > "$w/circm.tsv"
  set +e; "$bin" genome --fasta "$w/circm.fa" --genbank "$w/circm.gb" --claims "$w/circm.tsv" --circular --out "$w/o4" > /dev/null; rc=$?; set -e
  expect "minus-strand origin-spanning gene, $form" 0 'b2\twrapB\tref_residue\tok\tGlu2' "$w/o4" "$rc"
done

# 46. GFF3 пишет такой ген концом за длиной контига: unsupported, а не сверка с N
printf '##gff-version 3\ncirc1\tt\tgene\t25\t36\t.\t+\t.\tID=g1;Name=wrapA\ncirc1\tt\tCDS\t25\t36\t.\t+\t0\tID=c1;Parent=g1\n' > "$w/circ.gff"
printf 'locus\tmarker\tcodon_start_nt\tposition_nt\tref_codon\talt_codon\tref_aa\talt_aa\nwrapA\tP3L\t7\t8\tCCC\tCTC\tP\tL\n' > "$w/circ_mk.tsv"
set +e; "$bin" markers --fasta "$w/circ.fa" --gff "$w/circ.gff" --markers "$w/circ_mk.tsv" --table 11 --out "$w/o5" > /dev/null; rc=$?; set -e
expect "GFF CDS beyond the contig end -> unsupported, INCOMPLETE" 3 'marker_locus\tunsupported.*cds_beyond_contig_end' "$w/o5" "$rc"

echo "--- $pass ok, $fail FAIL"
[[ $fail == 0 ]]
