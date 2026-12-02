#!/usr/bin/env bash
# 06_cct.sh: CCT p-value combination against the installed dev build (castie_dev.sh install first). Each case
# runs in a fresh R process.
#   direct: CASTIE:::CCT_cpp(x) inside tryCatch. Invalid p-values must give an R error matching the pattern and
#     leave R alive; an empty vector must return NA_real_ (not NaN); valid vectors must print, with %.17g, exactly
#     the value e7c076d gives (check.sh never reaches the direct call or the burden CCT).
#   burden: step2_tests_qtl.R --r.corr=1 on the tutorial region (tut/run.sh settings). Its "Cauchy" row combines
#     the burden p-values in C++. These runs end in an R error after writing ("subscript out of bounds" in
#     SAIGE.Region, also on e7c076d), so they are judged by the output file only.
set -uo pipefail
B=$(cd "$(dirname "$0")/.." && pwd); D=$B/tut/data; tmp=$(mktemp -d); bad=0
r='x <- eval(parse(text = commandArgs(TRUE)[1]))
res <- tryCatch({ v <- CASTIE:::CCT_cpp(x)
  if (is.na(v) && !is.nan(v)) "NA" else if (is.nan(v)) "NaN" else sprintf("%.17g", v) },
  error = function(e) paste("R error:", conditionMessage(e)))
cat("\nRESULT", res, "\n"); cat("\nALIVE\n")'
line() { if [[ $1 == ok ]]; then s=ok; else s=FAIL; bad=1; fi; printf '%-4s %-13s %-34s %s\n' "$s" "$2" "$3" "${4:0:100}"; }
# direct <case> <R vector> <expected: exact value, NA, or a pattern of the R error>
direct() {
  local out rc res msg
  out=$("$B/castie_dev.sh" run "$tmp" Rscript -e "$r" "$2" 2>&1); rc=$?
  res=$(grep '^RESULT' <<<"$out" | sed 's/^RESULT //; s/ *$//')
  msg=$(grep -v '^$' <<<"$out" | tail -1)
  [[ -z $res ]] && res="R died (exit $rc): ${msg:-no message}"
  grep -q '^ALIVE' <<<"$out" || res="$res; R not alive"
  if ((rc == 0)) && grep -q '^ALIVE' <<<"$out" && { [[ $res == "$3" ]] || [[ $res =~ ^R\ error:.*$3 ]]; }
  then line ok "$1" "$2" "$res"; else line FAIL "$1" "$2" "$res"; fi
}
s2=(--chrom=1 --minMAF=0 --minMAC=1 --LOCO=FALSE --GMMATmodelFile="$B/tut/ref/gene_1.rda" --SPAcutoff=2
  --pval_cutoff_for_gxe=1 --varianceRatioFile="$B/tut/ref/gene_1.varianceRatio.txt" --markers_per_chunk=1000
  --rangestoIncludeFile="$D/gene_1_region.tsv" --output_format=txt --groupFile="$D/gene_1_group.txt"
  --annotation_in_groupTest=lof --maxMAF_in_groupTest=0.5 --bedFile="$D/genotypes.bed" --bimFile="$D/genotypes.bim"
  --famFile="$D/genotypes.fam" --r.corr=1)
# burden <case> <expected Cauchy row> [extra step 2 args]
burden() {
  local name=$1 want=$2 o=$tmp/$1 res; shift 2
  "$B/castie_dev.sh" run "$tmp" step2_tests_qtl.R "${s2[@]}" --SAIGEOutputFile="$o" "$@" > "$o.log" 2>&1
  res=$(awk -F'\t' '$2 == "Cauchy"' "$o" 2>/dev/null | tr '\t' ' ')
  [[ -z $res ]] && res="no Cauchy row: $(grep -m1 'Error' "$o.log")"
  if [[ $res == "$want" ]]; then line ok "$name" "--r.corr=1 $*" "$res"; else line FAIL "$name" "--r.corr=1 $*" "$res"; fi
}
direct nan          'c(0.1, NaN)'        'NAs in the p-values'
direct na           'c(0.1, NA)'         'NAs in the p-values'
direct negative     'c(0.1, -0.1)'       'between 0 and 1'
direct above_one    'c(0.1, 1.5)'        'between 0 and 1'
direct inf          'c(0.1, Inf)'        'between 0 and 1'
direct empty        'numeric(0)'         NA
direct valid        'c(0.1, 0.2, 0.3)'   0.16707992263433846
direct valid_high   'c(0.9, 0.95, 0.99)' 0.97686961560629593
direct valid_small  'c(1e-20, 0.3)'      1.9999999999999999e-20
direct valid_tiny   '1e-300'             9.9999999999999936e-301
direct valid_zero   'c(0, 0.5)'          0
direct valid_zero1  'c(0, 1)'            0
direct valid_one    'c(1, 0.5)'          1
direct valid_single '0.5'                0.5
burden burden_valid 'gene_1 Cauchy NA 0.418625 NA NA NA NA NA'
burden burden_empty 'gene_1 Cauchy NA NA NA NA NA NA NA' --minGroupMAC_in_BurdenTest=1e9
rm -rf "$tmp"
echo "commit $(cat "${DEV:-$B/dev}/COMMIT"): $( ((bad)) && echo FAIL || echo all ok )"
exit $bad
