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

echo "--- $pass ok, $fail FAIL"
[[ $fail == 0 ]]
