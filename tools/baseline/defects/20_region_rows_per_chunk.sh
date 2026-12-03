#!/usr/bin/env bash
# 20_region_rows_per_chunk.sh: PLINK region runs (tut/run.sh region settings, tutorial model in tut/ref) against the
# installed dev build (castie_dev.sh install first), on fixtures/20/genes4.txt (the 200 tutorial markers split into 4
# genes). Each case runs once with the default --groups_per_chunk (all 4 genes in one chunk) and once with 1.
# Expected: both runs exit 0, the region file has a header plus the case's row count, and both runs' outputs are equal.
#   skato:  the tut/run.sh region run (SKAT-O), one row per gene.
#   burden: --r.corr=1 (BURDEN; region rows written from C++), two rows per gene.
set -uo pipefail
B=$(cd "$(dirname "$0")/.." && pwd); D=$B/tut/data; tmp=$(mktemp -d); bad=0
s2=(--chrom=1 --minMAF=0 --minMAC=1 --LOCO=FALSE --GMMATmodelFile="$B/tut/ref/gene_1.rda" --SPAcutoff=2
  --pval_cutoff_for_gxe=1 --varianceRatioFile="$B/tut/ref/gene_1.varianceRatio.txt" --markers_per_chunk=1000
  --rangestoIncludeFile="$D/gene_1_region.tsv" --output_format=txt --groupFile="$B/defects/fixtures/20/genes4.txt"
  --annotation_in_groupTest=lof --maxMAF_in_groupTest=0.5 --is_single_in_groupTest=TRUE
  --bedFile="$D/genotypes.bed" --bimFile="$D/genotypes.bim" --famFile="$D/genotypes.fam")
# run <case> <expected rows> [extra step 2 args]
run() {
  local name=$1 d=$tmp/$1 n=$2 msg="" o rc f; shift 2; mkdir -p "$d"
  for o in all one; do
    "$B/castie_dev.sh" run "$d" step2_tests_qtl.R "${s2[@]}" --SAIGEOutputFile=$o "$@" \
      $( [[ $o == one ]] && echo --groups_per_chunk=1 ) > "$d/$o.log" 2>&1; rc=$?
    msg+="$o: exit=$rc rows=$( [[ -f $d/$o ]] && echo $(( $(wc -l < "$d/$o") - 1 )) || echo missing) "
    [[ $rc == 0 ]] || msg+="($(grep -m1 -i 'error' "$d/$o.log" | cut -c1-60)) "
  done
  for f in "" .singleAssoc.txt; do cmp -s "$d/all$f" "$d/one$f" || msg+="; all$f differs from one$f"; done
  if [[ $msg == *"exit=0 rows=$n "*"exit=0 rows=$n "* && $msg != *";"* ]]; then s=ok; else s=FAIL; bad=1; fi
  printf '%-4s %-7s %s\n' "$s" "$name" "$msg"
}
run skato 4
run burden 8 --r.corr=1
rm -rf "$tmp"
echo "commit $(cat "${DEV:-$B/dev}/COMMIT"): $( ((bad)) && echo FAIL || echo all ok )"
exit $bad
