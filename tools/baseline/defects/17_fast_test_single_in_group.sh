#!/usr/bin/env bash
# 17_fast_test_single_in_group.sh: region (SKAT-O, the default --r.corr=0) runs with --is_fastTest=TRUE
# --is_single_in_groupTest=TRUE against the installed dev build (castie_dev.sh install first), each in a fresh
# process, compared with the same run with the fast test off.
#   The fast test computes each marker with the null variance ratio and recomputes it in full only if its p-value
#   is below the cutoff, so a row may differ from fast-off in its statistics only if its fast p-value is >= the
#   cutoff. Every row must be there, in the same order, with the same CHR..MissingRate and N columns.
#   A cutoff >= 1 turns the fast path off: .singleAssoc.txt and the region file must then match byte for byte.
#   No *_temp file may remain.
#   gene_1: the tutorial group file (one gene). genes4: the same 200 markers split into 4 genes of 50.
set -uo pipefail
B=$(cd "$(dirname "$0")/.." && pwd); D=$B/tut/data; tmp=$(mktemp -d); bad=0
awk '{n=(NF-2)/4; for(g=0;g<4;g++){printf "gene_%d %s", g+1, $2; for(k=3+g*n;k<3+(g+1)*n;k++) printf " %s",$k; print ""}}' \
  "$D/gene_1_group.txt" | sort -s -k1,1 > "$tmp/genes4.txt"
s2=(--chrom=1 --minMAF=0 --minMAC=1 --LOCO=FALSE --GMMATmodelFile="$B/tut/ref/gene_1.rda" --SPAcutoff=2
  --pval_cutoff_for_gxe=1 --varianceRatioFile="$B/tut/ref/gene_1.varianceRatio.txt" --markers_per_chunk=1000
  --rangestoIncludeFile="$D/gene_1_region.tsv" --output_format=txt --annotation_in_groupTest=lof
  --maxMAF_in_groupTest=0.5 --is_single_in_groupTest=TRUE --bedFile="$D/genotypes.bed" --bimFile="$D/genotypes.bim"
  --famFile="$D/genotypes.fam")
run() { "$B/castie_dev.sh" run "$tmp" step2_tests_qtl.R "${s2[@]}" --SAIGEOutputFile="$tmp/$1" "${@:2}" > "$tmp/$1.log" 2>&1; }
rows() { [[ -f $1 ]] && echo $(($(wc -l < "$1") - 1)) || echo missing; }
# diff_ <fast> <off> <cutoff>: rows whose CHR..MissingRate or N differ; rows that differ elsewhere; of those, p < cutoff
diff_() { awk -F'\t' -v c="$3" 'NR == FNR { off[FNR] = $0; next }
  { n = split(off[FNR], r, "\t"); k = ($NF != r[n]); for (i = 1; i <= 8; i++) k += ($i != r[i])
    if (k) key++; else if ($0 != off[FNR]) { d++; if ($13 + 0 < c) low++ } }
  END { printf "%d keys differ, %d rows differ in statistics (%d with p < cutoff)", key, d, low }' "$2" "$1"; }
# check <name> <group> <cutoff>
check() {
  local o=$1_$3 ref=$1_off res n m
  run "$o" --groupFile="$2" --is_fastTest=TRUE --pval_cutoff_for_fastTest="$3"
  n=$(rows "$tmp/$o.singleAssoc.txt"); m=$(rows "$tmp/$ref.singleAssoc.txt")
  res="single rows $n/$m, $(diff_ "$tmp/$o.singleAssoc.txt" "$tmp/$ref.singleAssoc.txt" "$3")"
  [[ $n == "$m" && $res == *", 0 keys differ"*"(0 with p < cutoff)" ]] || res="$res BAD"
  if awk -v c="$3" 'BEGIN { exit !(c >= 1) }'; then
    cmp -s "$tmp/$o.singleAssoc.txt" "$tmp/$ref.singleAssoc.txt" || res="$res, singleAssoc differs BAD"
    cmp -s "$tmp/$o" "$tmp/$ref" || res="$res, region file differs BAD"
  fi
  ls "$tmp/$o"*_temp > /dev/null 2>&1 && res="$res, temp file left BAD"
  if [[ $res != *BAD* ]]; then s=ok; else s=FAIL; bad=1; fi
  printf '%-4s %-7s cutoff=%-7s %s\n' "$s" "$1" "$3" "${res// BAD/}"
}
run gene_1_off --groupFile="$D/gene_1_group.txt"
run genes4_off --groupFile="$tmp/genes4.txt"
check gene_1 "$D/gene_1_group.txt" 0.05
check gene_1 "$D/gene_1_group.txt" 1
check genes4 "$tmp/genes4.txt" 1e-300
check genes4 "$tmp/genes4.txt" 0.05
check genes4 "$tmp/genes4.txt" 0.5
check genes4 "$tmp/genes4.txt" 1
[[ -n ${KEEP:-} ]] && echo "kept $tmp" || rm -rf "$tmp"
echo "commit $(cat "${DEV:-$B/dev}/COMMIT"): $( ((bad)) && echo FAIL || echo all ok )"
exit $bad
