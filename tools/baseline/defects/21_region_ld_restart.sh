#!/usr/bin/env bash
# 21_region_ld_restart.sh: a region or LD-matrix run stopped partway and resumed with --is_overwrite_output=FALSE
# gives the same files, byte for byte, as an uninterrupted run; rerunning a finished run changes nothing.
# Runs against the installed dev build (${DEV:-dev}), each run in a fresh process, tutorial model in tut/ref.
# An R hook stops the run on the k-th call of STOP_FN, by an R error or (STOP_HOW=kill) SIGKILL.
#   region g<gpc> <how> k: SKAT-O, fixtures/20/genes4.txt (4 genes), --groups_per_chunk=<gpc>, stopped at the k-th
#                          mainRegionInCPP call, then resumed.
#   ld g<gpc> <how> k:     generate_LDMat_forMataRegion on the same 4 genes, groups_per_chunk=<gpc> (env GPC),
#                          stopped at the k-th LDmatRegionInCPP call, then resumed.
# A stop inside a chunk (gpc 2, call 2 or 4) leaves rows of the unfinished chunk that the resume must not repeat.
set -uo pipefail
B=$(cd "$(dirname "$0")/.." && pwd); D=$B/tut/data; tmp=$(mktemp -d); bad=0
G4=$B/defects/fixtures/20/genes4.txt
region=(--chrom=1 --minMAF=0 --minMAC=1 --LOCO=FALSE --GMMATmodelFile="$B/tut/ref/gene_1.rda" --SPAcutoff=2
  --pval_cutoff_for_gxe=1 --varianceRatioFile="$B/tut/ref/gene_1.varianceRatio.txt"
  --rangestoIncludeFile="$D/gene_1_region.tsv" --markers_per_chunk=1000 --groupFile="$G4"
  --annotation_in_groupTest=lof --maxMAF_in_groupTest=0.5 --is_single_in_groupTest=TRUE --output_format=txt
  --bedFile="$D/genotypes.bed" --bimFile="$D/genotypes.bim" --famFile="$D/genotypes.fam")
hook='k <- as.integer(Sys.getenv("STOP_AT", "0")); n <- 0
if (k > 0) { fn <- Sys.getenv("STOP_FN"); orig <- getFromNamespace(fn, "CASTIE")
  assignInNamespace(fn, function(...) { n <<- n + 1
    if (n == k) { if (Sys.getenv("STOP_HOW") == "kill") tools::pskill(Sys.getpid(), 9); stop("injected stop at call ", n) }
    orig(...) }, "CASTIE") }'
ld='a <- commandArgs(TRUE); g <- a[1]
  CASTIE:::generate_LDMat_forMataRegion(bedFile = paste0(g, ".bed"), bimFile = paste0(g, ".bim"),
    famFile = paste0(g, ".fam"), SAIGEOutputFile = "out", groupFile = a[2], annotation_in_groupTest = "lof",
    groups_per_chunk = as.integer(Sys.getenv("GPC", "1")), is_overwrite_output = !identical(a[3], "FALSE"))'
# run <dir> <kind> <overwrite TRUE|FALSE> [region args]: one fresh process in <dir>, log appended to <dir>.log;
# prints the exit code
run() { local d=$1 kind=$2 ow=$3; shift 3
  if [[ $kind == region ]]; then
    "$B/castie_dev.sh" run "$d" Rscript -e "library(CASTIE); $hook; source(Sys.which('step2_tests_qtl.R'))" \
      "${region[@]}" "$@" --is_overwrite_output=$ow --SAIGEOutputFile="$d/out" >> "$d.log" 2>&1
  else
    "$B/castie_dev.sh" run "$d" Rscript -e "$hook; $ld" "$D/genotypes" "$G4" $ow >> "$d.log" 2>&1
  fi
  echo $?; }
snap() { (cd "$1" && find . -type f | sort | xargs shasum 2>/dev/null); }
# same <run dir> <ref dir>: same file list, every file byte-equal
same() { local f m=""
  [[ $(cd "$1" && find . -type f | sort) == $(cd "$2" && find . -type f | sort) ]] ||
    m+=" files: $(cd "$1" && find . -type f | sort | tr '\n' ' ');"
  for f in $(cd "$2" && find . -type f | sort); do cmp -s "$1/$f" "$2/$f" || m+=" ${f#./} differs;"; done
  echo "$m"; }
report() { if [[ $2 == *";"* ]]; then s=FAIL; bad=1; else s=ok; fi; printf '%-4s %-18s %s\n' "$s" "$1" "$2"; }

# restart_case <name> <kind> <STOP_FN> <how> <k> <ref dir> [args]
restart_case() { local name=$1 kind=$2 fn=$3 how=$4 k=$5 ref=$6 d=$tmp/$1 msg="" rc b; shift 6; mkdir -p "$d"
  rc=$(STOP_FN=$fn STOP_AT=$k STOP_HOW=$how run "$d" "$kind" TRUE "$@")
  msg+="$how at call $k exit=$rc"; [[ $rc != 0 ]] || msg+=" (finished;)"
  rc=$(run "$d" "$kind" FALSE "$@")
  msg+=", resume exit=$rc"; [[ $rc == 0 ]] || msg+=";"
  msg+=$(same "$d" "$ref"); b=$(snap "$d")
  rc=$(run "$d" "$kind" FALSE "$@")
  msg+=", rerun exit=$rc"; [[ $rc == 0 ]] || msg+=";"
  [[ $(snap "$d") == "$b" ]] || msg+=" (rerun changed files;)"
  report "$name" "$msg"; }

for gpc in 1 2; do
  ref=$tmp/ref_g$gpc; mkdir -p "$ref"; run "$ref" region TRUE --groups_per_chunk=$gpc > /dev/null
  for k in 2 3 4; do restart_case "region_g${gpc}_fail$k" region mainRegionInCPP fail $k "$ref" --groups_per_chunk=$gpc; done
done
restart_case region_g1_kill3 region mainRegionInCPP kill 3 "$tmp/ref_g1" --groups_per_chunk=1
restart_case region_g2_kill4 region mainRegionInCPP kill 4 "$tmp/ref_g2" --groups_per_chunk=2
for gpc in 1 2; do
  ref=$tmp/ref_ld_g$gpc; mkdir -p "$ref"; GPC=$gpc run "$ref" ld TRUE > /dev/null
  for k in 1 2 4; do GPC=$gpc restart_case "ld_g${gpc}_fail$k" ld LDmatRegionInCPP fail $k "$ref"; done
  GPC=$gpc restart_case "ld_g${gpc}_kill3" ld LDmatRegionInCPP kill 3 "$ref"
done
[[ -n ${KEEP:-} ]] && echo "kept $tmp" || rm -rf "$tmp"
echo "commit $(cat "${DEV:-$B/dev}/COMMIT"): $( ((bad)) && echo FAIL || echo all ok )"
exit $bad
