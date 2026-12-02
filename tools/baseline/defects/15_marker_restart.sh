#!/usr/bin/env bash
# 15_marker_restart.sh: resume interrupted marker runs (--is_overwrite_output=FALSE) against the installed dev build
# (castie_dev.sh install first), each run in a fresh process. Tutorial step 2 settings with --markers_per_chunk=50
# (200 markers, 4 chunks). An R hook stops the run when chunk k+1 starts, by an R error (fail) or SIGKILL (kill);
# the resumed run must run only the 4-k chunks left and equal an uninterrupted run byte for byte, output and
# .index. "all done": rerunning a finished run with --is_overwrite_output=FALSE must run no chunk, say it is
# finished and leave both files unchanged.
set -uo pipefail
B=$(cd "$(dirname "$0")/.." && pwd); D=$B/tut/data; tmp=$(mktemp -d); bad=0
s2=(--chrom=1 --minMAF=0 --minMAC=1 --LOCO=FALSE --GMMATmodelFile="$B/tut/ref/gene_1.rda" --SPAcutoff=2
  --pval_cutoff_for_gxe=1 --varianceRatioFile="$B/tut/ref/gene_1.varianceRatio.txt" --markers_per_chunk=50
  --rangestoIncludeFile="$D/gene_1_region.tsv" --output_format=txt)
geno() { case $1 in
  plink) echo "--bedFile=$D/genotypes.bed --bimFile=$D/genotypes.bim --famFile=$D/genotypes.fam" ;;
  bgen) echo "--bgenFile=$D/genotypes.bgen --bgenFileIndex=$D/genotypes.bgen.bgi --sampleFile=$D/genotypes.sample" ;;
  vcf) echo "--vcfFile=$D/genotypes.vcf.gz --vcfFileIndex=$D/genotypes.vcf.gz.csi --vcfField=GT" ;;
esac; }
# STOP_AT=<chunk> STOP_HOW=<fail|kill>: stop when mainMarkerInCPP is called for that chunk
hook='k <- as.integer(Sys.getenv("STOP_AT", "0")); n <- 0; orig <- CASTIE:::mainMarkerInCPP
assignInNamespace("mainMarkerInCPP", function(...) { n <<- n + 1
  if (n == k) { if (Sys.getenv("STOP_HOW") == "kill") tools::pskill(Sys.getpid(), 9); stop("injected stop at chunk ", n) }
  orig(...) }, "CASTIE")
source(Sys.which("step2_tests_qtl.R"))'
# run <out> <format> [extra args]
run() { local o=$1 f=$2; shift 2
  "$B/castie_dev.sh" run "$tmp" Rscript -e "library(CASTIE); $hook" "${s2[@]}" --SAIGEOutputFile="$tmp/$o" $(geno "$f") "$@" >> "$tmp/$o.log" 2>&1; }
chunks() { grep -c "Analyzing Chunk" "$tmp/$1.log"; }
rows() { [[ -f $1 ]] && echo $(($(wc -l < "$1") - 1)) || echo missing; }
# resume <format> <how> <k>: stop at chunk k+1, then resume
resume() {
  local f=$1 how=$2 k=$3 o=$1_$2_$3 ref=$1_ref res dup n0 n
  STOP_AT=$((k + 1)) STOP_HOW=$how run "$o" "$f"
  res="after stop $(rows "$tmp/$o") rows"
  n0=$(chunks "$o")
  run "$o" "$f" --is_overwrite_output=FALSE
  n=$(($(chunks "$o") - n0)); res="$res, resume ran $n chunks"; ((n == 4 - k)) || res="$res (not $((4 - k)): differs)"
  dup=$(tail -n +2 "$tmp/$o" | cut -f1-5 | sort | uniq -d | wc -l | tr -d ' ')
  res="$res, resumed $(rows "$tmp/$o")/$(rows "$tmp/$ref") rows, $dup duplicated"
  cmp -s "$tmp/$o" "$tmp/$ref" || res="$res, output differs"
  cmp -s "$tmp/$o.index" "$tmp/$ref.index" || res="$res, index differs"
  if [[ $res != *differs* ]]; then s=ok; else s=FAIL; bad=1; fi
  printf '%-4s %-6s %-5s k=%-2s %s\n' "$s" "$f" "$how" "$k" "$res"
}
done_() {
  local f=$1 o=$1_done ref=$1_ref res
  cp "$tmp/$ref" "$tmp/$o"; cp "$tmp/$ref.index" "$tmp/$o.index"
  run "$o" "$f" --is_overwrite_output=FALSE; rc=$?
  res="exit $rc, ran $(chunks "$o") chunks, $(rows "$tmp/$o")/$(rows "$tmp/$ref") rows"
  (($(chunks "$o") == 0)) || res="$res, chunks changed"
  cmp -s "$tmp/$o" "$tmp/$ref" || res="$res, output changed"
  cmp -s "$tmp/$o.index" "$tmp/$ref.index" || res="$res, index changed"
  grep -q "has been finished" "$tmp/$o.log" || res="$res, no 'finished' message"
  if ((rc == 0)) && [[ $res != *changed* && $res != *message* ]]; then s=ok; else s=FAIL; bad=1; fi
  printf '%-4s %-6s %-10s %s\n' "$s" "$f" "all done" "$res"
}
for f in plink bgen vcf; do
  run "${f}_ref" "$f"
  resume "$f" fail 1
  resume "$f" fail 3
  resume "$f" kill 2
  done_ "$f"
done
[[ -n ${KEEP:-} ]] && echo "kept $tmp" || rm -rf "$tmp"
echo "commit $(cat "${DEV:-$B/dev}/COMMIT"): $( ((bad)) && echo FAIL || echo all ok )"
exit $bad
