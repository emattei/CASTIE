#!/usr/bin/env bash
# 16_region_streams.sh: two region (group-test) runs in one R process against the installed dev build
# (castie_dev.sh install first). Each case sources step2_tests_qtl.R twice (tut/run.sh region settings, tutorial
# model in tut/ref), with output prefixes A then B, and records each file's line count in-process right after
# each run. Expected: every run writes only its own files and they are complete when the run returns (in-process
# count = final count), and B's files equal A's.
#   skato:  the tut/run.sh region run (SKAT-O, single-variant file from C++). A and B must also equal tut/ref.
#   burden: --r.corr=1, group file from C++. These runs end in an R error after writing ("subscript out of
#           bounds" in SAIGE.Region, also on e7c076d), so this case covers the close on failure.
set -uo pipefail
B=$(cd "$(dirname "$0")/.." && pwd); D=$B/tut/data; R=$B/tut/ref/gene_1_region_plink; tmp=$(mktemp -d); bad=0
r='local({ a <- commandArgs(TRUE)
  for (o in c("A", "B")) {
    options(CASTIE.args = c(a, paste0("--SAIGEOutputFile=", o)))
    res <- tryCatch({ source(Sys.which("step2_tests_qtl.R")); "no error" }, error = function(e) paste("R error:", conditionMessage(e)))
    for (f in paste0(o, c("", ".singleAssoc.txt"))) cat("\nLINES", f, if (file.exists(f)) length(readLines(f, warn = FALSE)) else "missing", "\n")
    cat("\nRESULT", o, gsub("\n", " ", res), "\n") } })'
s2=(--chrom=1 --minMAF=0 --minMAC=1 --LOCO=FALSE --GMMATmodelFile="$B/tut/ref/gene_1.rda" --SPAcutoff=2
  --pval_cutoff_for_gxe=1 --varianceRatioFile="$B/tut/ref/gene_1.varianceRatio.txt" --markers_per_chunk=1000
  --rangestoIncludeFile="$D/gene_1_region.tsv" --output_format=txt --groupFile="$D/gene_1_group.txt"
  --annotation_in_groupTest=lof --maxMAF_in_groupTest=0.5 --is_single_in_groupTest=TRUE
  --bedFile="$D/genotypes.bed" --bimFile="$D/genotypes.bim" --famFile="$D/genotypes.fam")
# run <case> [extra step 2 args]
run() {
  local name=$1 d=$tmp/$1 out msg="" f n final; shift; mkdir -p "$d"
  out=$("$B/castie_dev.sh" run "$d" Rscript -e "$r" "${s2[@]}" "$@" 2>&1)
  [[ $(grep -c '^RESULT' <<<"$out") == 2 ]] || msg="R died before both runs ended; "
  while read -r _ f n; do  # in-process count right after the run, then the count once R has exited
    final=$( [[ -f $d/$f ]] && wc -l < "$d/$f" | tr -d ' ' || echo missing)
    msg+="$f=$n"; [[ $n == "$final" ]] || msg+="(then $final)"; msg+=" "
  done < <(grep '^LINES' <<<"$out")
  for f in "" .singleAssoc.txt; do
    cmp -s "$d/A$f" "$d/B$f" || msg+="; B$f differs from A$f"
    [[ $name == skato ]] && { cmp -s "$d/A$f" "$R$f" || msg+="; A$f differs from ref"; }
  done
  if [[ $msg == *"(then"* || $msg == *";"* ]]; then s=FAIL; bad=1; else s=ok; fi
  printf '%-4s %-7s %s| %s\n' "$s" "$name" "$msg" "$(grep '^RESULT B' <<<"$out" | cut -c8-80)"
}
run skato
run burden --r.corr=1
rm -rf "$tmp"
echo "commit $(cat "${DEV:-$B/dev}/COMMIT"): $( ((bad)) && echo FAIL || echo all ok )"
exit $bad
