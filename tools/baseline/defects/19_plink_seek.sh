#!/usr/bin/env bash
# 19_plink_seek.sh: one PLINK region run (tut/run.sh region settings, tutorial model in tut/ref) against the installed
# dev build (castie_dev.sh install first), on a group file with three genes over the same 200 markers:
#   gene_1 as in the tutorial, gene_2 a copy (its first marker, .bim marker 0, is read after gene_1 ended at EOF),
#   gene_3 with the markers in reverse order (decreasing .bim indices).
# One gene per chunk, so ticket 20 (only the last region of a chunk written) does not mask it.
# Expected: the run succeeds and gene_2 and gene_3 give gene_1's results (gene_3 within 1e-8, as sums reorder).
set -uo pipefail
B=$(cd "$(dirname "$0")/.." && pwd); D=$B/tut/data; tmp=$(mktemp -d); G=$D/gene_1_group.txt
{ cat "$G"; sed 's/^gene_1/gene_2/' "$G"
  awk '{printf "gene_3 %s", $2; for (i = NF; i > 2; i--) printf " %s", $i; print ""}' "$G"; } > "$tmp/three.txt"
out=$("$B/castie_dev.sh" run "$tmp" step2_tests_qtl.R --SAIGEOutputFile=O --chrom=1 --minMAF=0 --minMAC=1 --LOCO=FALSE \
  --GMMATmodelFile="$B/tut/ref/gene_1.rda" --SPAcutoff=2 --pval_cutoff_for_gxe=1 \
  --varianceRatioFile="$B/tut/ref/gene_1.varianceRatio.txt" --rangestoIncludeFile="$D/gene_1_region.tsv" \
  --markers_per_chunk=1000 --groups_per_chunk=1 --output_format=txt --groupFile="$tmp/three.txt" --annotation_in_groupTest=lof \
  --maxMAF_in_groupTest=0.5 --is_single_in_groupTest=TRUE \
  --bedFile="$D/genotypes.bed" --bimFile="$D/genotypes.bim" --famFile="$D/genotypes.fam" 2>&1); rc=$?
if [[ $rc != 0 ]]; then msg="exit=$rc: $(grep -m1 -i 'error' <<<"$out" | cut -c1-120)"; bad=1
else
  msg=$("$B/castie_dev.sh" run "$tmp" Rscript -e 'x <- read.table("O", header = TRUE)
    num <- sapply(x, is.numeric); r <- split(x[num], x$Region)
    d <- function(g, tol) { m <- max(abs(unlist(r[[g]]) - unlist(r$gene_1)) / pmax(1e-300, abs(unlist(r$gene_1))), na.rm = TRUE)
      if (identical(is.na(unlist(r[[g]])), is.na(unlist(r$gene_1))) && m <= tol) paste(g, "ok") else paste(g, "differs (max rel", signif(m, 3), ")") }
    cat(nrow(x), "rows;", d("gene_2", 0), ";", d("gene_3", 1e-8), "\n")' 2>&1 | tail -1)
  [[ $msg == "3 rows; gene_2 ok ; gene_3 ok"* ]] && bad=0 || bad=1
fi
printf '%-4s %s\n' "$( ((bad)) && echo FAIL || echo ok)" "$msg"
rm -rf "$tmp"
echo "commit $(cat "${DEV:-$B/dev}/COMMIT"): $( ((bad)) && echo FAIL || echo all ok )"
exit $bad
