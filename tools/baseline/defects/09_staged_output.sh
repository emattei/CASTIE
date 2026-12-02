#!/usr/bin/env bash
# 09_staged_output.sh: a failed step 2 run must leave the old results byte-identical, and a rerun with
# --is_overwrite_output=FALSE must resume to the bytes of an uninterrupted run, leaving no staging (*partial*) file.
# Runs against the installed dev build (castie_dev.sh install first), each run in a fresh process, tutorial model in
# tut/ref. "Old results" are the uninterrupted run's files with a line appended (junk bytes for Parquet), so a
# rewrite of the destination shows up even when it would give the same bytes. An R hook stops the run on the k-th
# call of a function (STOP_FN in STOP_NS) by an R error, or by SIGKILL with STOP_HOW=kill.
#   marker_fail: PLINK, 4 chunks of 50. Stop at chunk 3, then resume and stop again at chunk 4 (a resume appends to
#                its staged file; the destination must still be untouched), then resume to the end (1 chunk).
#   marker_kill: VCF, SIGKILL at chunk 3, then resume (2 chunks).
#   region:      SKAT-O, fixtures/20/genes4.txt with --groups_per_chunk=1 (4 chunks). Stop at the 3rd region (region
#                file, .singleAssoc.txt and .index must stay old), resume (its region count is only reported: region
#                restart loses regions on 470f964 too), then a fresh run must equal an uninterrupted one, and a rerun
#                with --is_overwrite_output=FALSE must change nothing (a finished run publishes no empty staged file).
#   parquet:     the same region run with the default --output_format=parquet. Stop at the 2nd write_parquet (both
#                .parquet files must stay old; the text results it converts are already published by then), then make the 2nd rename fail (its destination is a non-empty
#                directory: the error must name the file already published), then a clean run.
#   ld:          generate_LDMat_forMataRegion over old LD outputs (fixtures/18/a300796): a run that fails after
#                gene_1 must leave them unchanged, then a valid run must equal the fixture, and a rerun with
#                is_overwrite_output = FALSE must change nothing (it stops: LD restart is broken on 470f964 too).
#   write_fail:  PLINK marker run with a 32 KB file size limit (the output is 38 KB): must stop with an R error
#                naming the file instead of finishing with a truncated file; the old results stay.
set -uo pipefail
B=$(cd "$(dirname "$0")/.." && pwd); D=$B/tut/data; X=$B/defects/fixtures/18/a300796; tmp=$(mktemp -d); bad=0
common=(--chrom=1 --minMAF=0 --minMAC=1 --LOCO=FALSE --GMMATmodelFile="$B/tut/ref/gene_1.rda" --SPAcutoff=2
  --pval_cutoff_for_gxe=1 --varianceRatioFile="$B/tut/ref/gene_1.varianceRatio.txt"
  --rangestoIncludeFile="$D/gene_1_region.tsv")
plink=(--bedFile="$D/genotypes.bed" --bimFile="$D/genotypes.bim" --famFile="$D/genotypes.fam")
vcf=(--vcfFile="$D/genotypes.vcf.gz" --vcfFileIndex="$D/genotypes.vcf.gz.csi" --vcfField=GT)
marker=("${common[@]}" --markers_per_chunk=50 --output_format=txt)
region=("${common[@]}" --markers_per_chunk=1000 --groupFile="$B/defects/fixtures/20/genes4.txt" --groups_per_chunk=1
  --annotation_in_groupTest=lof --maxMAF_in_groupTest=0.5 --is_single_in_groupTest=TRUE "${plink[@]}")
hook='k <- as.integer(Sys.getenv("STOP_AT", "0")); n <- 0
if (k > 0) { fn <- Sys.getenv("STOP_FN"); ns <- Sys.getenv("STOP_NS", "CASTIE"); orig <- getFromNamespace(fn, ns)
  assignInNamespace(fn, function(...) { n <<- n + 1
    if (n == k) { if (Sys.getenv("STOP_HOW") == "kill") tools::pskill(Sys.getpid(), 9); stop("injected stop at call ", n) }
    orig(...) }, ns) }
source(Sys.which("step2_tests_qtl.R"))'
# s2 <dir> [args]: step 2 into <dir>/out, log appended to <dir>.log (outside <dir>: Parquet conversion would take
# any file named out*); prints the exit code
s2() { local d=$1; shift
  "$B/castie_dev.sh" run "$d" Rscript -e "library(CASTIE); $hook" "$@" --SAIGEOutputFile="$d/out" >> "$d.log" 2>&1
  echo $?; }
# snap <dir> [name glob]: checksums of the destination files (not staging files)
snap() { (cd "$1" && find . -type f -name "${2:-*}" ! -name '*partial*' | sort | xargs shasum 2>/dev/null); }
# same <run dir> <ref dir>: every ref file equal in run, and no staging, temp or chunk file left in run
same() { local f m=""
  for f in $(cd "$2" && find . -type f | sort); do cmp -s "$1/$f" "$2/$f" || m+=" ${f#./} differs;"; done
  f=$(cd "$1" && find . -name '*partial*' -o -name '*_temp' -o -name '*.bin' | tr '\n' ' '); [[ -z $f ]] || m+=" left: $f;"
  echo "$m"; }
chunks() { grep -c "Analyzing Chunk" "$1.log"; }
old() { local f; for f in "$1"/*; do echo old >> "$f"; done; }  # make every result file "old"
kept() { [[ $(snap "$1" "${3:-*}") == "$2" ]] || echo " (old results changed;)"; }
report() { if [[ $2 == *";"* ]]; then s=FAIL; bad=1; else s=ok; fi; printf '%-4s %-11s %s\n' "$s" "$1" "$2"; }

# marker_case <name> <how> <genotype args...>
marker_case() { local name=$1 how=$2 d=$tmp/$1 msg="" rc n0 b; shift 2; mkdir -p "$d/ref" "$d/run"
  s2 "$d/ref" "${marker[@]}" "$@" > /dev/null
  cp "$d"/ref/out "$d"/ref/out.index "$d/run/"; old "$d/run"; b=$(snap "$d/run")
  rc=$(STOP_FN=mainMarkerInCPP STOP_AT=3 STOP_HOW=$how s2 "$d/run" "${marker[@]}" "$@")
  msg+="$how at chunk 3 exit=$rc$(kept "$d/run" "$b")"
  if [[ $how == fail ]]; then
    rc=$(STOP_FN=mainMarkerInCPP STOP_AT=2 s2 "$d/run" "${marker[@]}" "$@" --is_overwrite_output=FALSE)
    msg+=", resume+fail at chunk 4 exit=$rc$(kept "$d/run" "$b")"
  fi
  n0=$(chunks "$d/run"); rc=$(s2 "$d/run" "${marker[@]}" "$@" --is_overwrite_output=FALSE)
  msg+=", resume exit=$rc ran $(($(chunks "$d/run") - n0)) chunks"; [[ $rc == 0 ]] || msg+=";"
  msg+=$(same "$d/run" "$d/ref"); report "$name" "$msg"; }

region_case() { local d=$tmp/region msg="" rc b; mkdir -p "$d/ref" "$d/run"
  s2 "$d/ref" "${region[@]}" --output_format=txt > /dev/null
  cp "$d"/ref/out "$d"/ref/out.index "$d"/ref/out.singleAssoc.txt "$d/run/"; old "$d/run"; b=$(snap "$d/run")
  rc=$(STOP_FN=mainRegionInCPP STOP_AT=3 s2 "$d/run" "${region[@]}" --output_format=txt)
  msg+="fail at region 3 exit=$rc$(kept "$d/run" "$b")"
  rc=$(s2 "$d/run" "${region[@]}" --output_format=txt --is_overwrite_output=FALSE)
  msg+=", resume exit=$rc with $(($(wc -l < "$d/run/out") - 1))/4 regions (not checked: region restart is broken on 470f964 too)"
  rc=$(s2 "$d/run" "${region[@]}" --output_format=txt)
  msg+=", fresh run exit=$rc"; [[ $rc == 0 ]] || msg+=";"
  msg+=$(same "$d/run" "$d/ref"); b=$(snap "$d/run")
  rc=$(s2 "$d/run" "${region[@]}" --output_format=txt --is_overwrite_output=FALSE)
  msg+=", finished rerun exit=$rc$(kept "$d/run" "$b")"; [[ $rc == 0 ]] || msg+=";"
  msg+=$(same "$d/run" "$d/ref"); report region "$msg"; }

parquet_case() { local d=$tmp/parquet msg="" rc b; mkdir -p "$d/ref" "$d/run"
  s2 "$d/ref" "${region[@]}" > /dev/null
  echo old > "$d/run/out.parquet"; echo old > "$d/run/out.singleAssoc.parquet"; b=$(snap "$d/run" '*.parquet')
  rc=$(STOP_NS=arrow STOP_FN=write_parquet STOP_AT=2 s2 "$d/run" "${region[@]}")
  msg+="fail at 2nd write exit=$rc$(kept "$d/run" "$b" '*.parquet')"
  rm "$d/run/out.singleAssoc.parquet"; mkdir -p "$d/run/out.singleAssoc.parquet/x"
  rc=$(s2 "$d/run" "${region[@]}")
  msg+=", 2nd rename fails exit=$rc"
  grep -q "Already published: .*out.parquet" "$d/run.log" || msg+=" (no error naming out.parquet as published;)"
  rm -r "$d/run/out.singleAssoc.parquet"
  rc=$(s2 "$d/run" "${region[@]}")
  msg+=", clean exit=$rc"; [[ $rc == 0 ]] || msg+=";"
  msg+=$(same "$d/run" "$d/ref"); report parquet "$msg"; }

ld_case() { local d=$tmp/ld msg="" b G=$D/gene_1_group.txt r out; mkdir -p "$d/run"
  { cat "$G"; awk '{$1 = "gene_2"; $3 = ""; print}' "$G"; } > "$d/two.txt"
  { cat "$G"; echo "gene_2 var 1:100000:G:A 1:100000:G:A"; echo "gene_2 anno lof lof"; } > "$d/bad.txt"
  cp "$X"/* "$d/run/"; old "$d/run"; b=$(snap "$d/run")
  r='a <- commandArgs(TRUE); g <- a[1]
    res <- tryCatch({ CASTIE:::generate_LDMat_forMataRegion(bedFile = paste0(g, ".bed"), bimFile = paste0(g, ".bim"),
      famFile = paste0(g, ".fam"), SAIGEOutputFile = "V", groupFile = a[2], annotation_in_groupTest = "lof",
      groups_per_chunk = 1, is_overwrite_output = !identical(a[3], "FALSE")); "no error" }, error = function(e) paste("R error:", conditionMessage(e)))
    cat("\nRESULT", gsub("\n", " ", res), "\n")'
  out=$("$B/castie_dev.sh" run "$d/run" Rscript -e "$r" "$D/genotypes" "$d/bad.txt" 2>&1)
  grep -q '^RESULT R error' <<<"$out" && msg+="bad run failed" || msg+="bad run did not fail;"
  msg+=$(kept "$d/run" "$b")
  out=$("$B/castie_dev.sh" run "$d/run" Rscript -e "$r" "$D/genotypes" "$d/two.txt" 2>&1)
  grep -q '^RESULT no error' <<<"$out" && msg+=", valid run ok" || msg+=", valid run failed;"
  b=$(snap "$d/run")
  out=$("$B/castie_dev.sh" run "$d/run" Rscript -e "$r" "$D/genotypes" "$d/two.txt" FALSE 2>&1)
  grep -q '^RESULT no error' <<<"$out" && msg+=", finished rerun ok" || msg+=", finished rerun stops (not checked: its .index header fails checkOutputFile on 470f964 too)"
  msg+=$(kept "$d/run" "$b")
  msg+=$(same "$d/run" "$X"); report ld "$msg"; }

write_fail_case() { local d=$tmp/write_fail msg="" rc b; mkdir -p "$d/ref" "$d/run"
  s2 "$d/ref" "${marker[@]}" "${plink[@]}" > /dev/null
  cp "$d"/ref/out "$d"/ref/out.index "$d/run/"; old "$d/run"; b=$(snap "$d/run")
  rc=$(trap '' XFSZ; ulimit -f 32; s2 "$d/run" "${marker[@]}" "${plink[@]}")  # bash counts 1 KB blocks
  msg+="exit=$rc"; [[ $rc != 0 ]] || msg+=" (finished;)"
  grep -q "Could not write.*out.partial" "$d/run.log" || msg+=" (no R error naming out.partial;)"
  msg+=$(kept "$d/run" "$b"); report write_fail "$msg"; }

marker_case marker_fail fail "${plink[@]}"
marker_case marker_kill kill "${vcf[@]}"
region_case; parquet_case; ld_case; write_fail_case
[[ -n ${KEEP:-} ]] && echo "kept $tmp" || rm -rf "$tmp"
echo "commit $(cat "${DEV:-$B/dev}/COMMIT"): $( ((bad)) && echo FAIL || echo all ok )"
exit $bad
