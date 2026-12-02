#!/usr/bin/env bash
# 18_ld_stream.sh: LD-matrix runs (generate_LDMat_forMataRegion, which no step 2 script calls) against the installed
# dev build (castie_dev.sh install first), on the tutorial PLINK genotypes with groups_per_chunk=1. Each case runs
# in a fresh R process and records each marker_info.txt line count in-process right after each run.
#   two.txt: gene_1 (all 200 markers) then gene_2 (markers 2-200; a later region holding the first .bim marker
#            fails as truncated, see ticket 18 follow-ups). bad.txt: gene_1 then gene_2 with a duplicated SNP,
#            an R error after gene_1 is written.
#   valid:           V on two.txt. Every V output must equal fixtures/18/a300796 (the old-build run).
#   fail_then_valid: F on bad.txt (must fail), then V on two.txt in the same process. F's marker_info.txt must be
#                    complete when F returns, and V's outputs must equal the fixture.
#   reset:           the C++ open/close exports called directly; a second open over a still-open stream must
#                    write the second file's header (checks the open reset without the R on.exit).
# REBASE=1 saves the valid case's outputs as the fixture (only on purpose, on the old build).
set -uo pipefail
B=$(cd "$(dirname "$0")/.." && pwd); D=$B/tut/data; X=$B/defects/fixtures/18/a300796; tmp=$(mktemp -d); bad=0
G=$D/gene_1_group.txt
{ cat "$G"; awk '{$1 = "gene_2"; $3 = ""; print}' "$G"; } > "$tmp/two.txt"
{ cat "$G"; echo "gene_2 var 1:100000:G:A 1:100000:G:A"; echo "gene_2 anno lof lof"; } > "$tmp/bad.txt"
r='local({ a <- commandArgs(TRUE); g <- a[1]
  for (i in seq(2, length(a), 2)) {
    o <- a[i]
    res <- tryCatch({
      CASTIE:::generate_LDMat_forMataRegion(bedFile = paste0(g, ".bed"), bimFile = paste0(g, ".bim"),
        famFile = paste0(g, ".fam"), SAIGEOutputFile = o, groupFile = a[i + 1], annotation_in_groupTest = "lof",
        groups_per_chunk = 1)
      "no error" }, error = function(e) paste("R error:", conditionMessage(e)))
    f <- paste0(o, ".marker_info.txt")
    if (!file.exists(f)) f <- paste0(o, ".partial.marker_info.txt")  # a failed run keeps its staged files (ticket 09)
    cat("\nLINES", f, if (file.exists(f)) length(readLines(f, warn = FALSE)) else "missing", "\n")
    cat("\nRESULT", o, gsub("\n", " ", res), "\n") } })'
# run <case> <out> <group> [<out> <group>]: the last run is the valid V one
run() {
  local name=$1 d=$tmp/$1 out msg="" f n final res; shift; mkdir -p "$d"
  out=$("$B/castie_dev.sh" run "$d" Rscript -e "$r" "$D/genotypes" "$@" 2>&1)
  [[ $(grep -c '^RESULT' <<<"$out") == $(($# / 2)) ]] || msg="R died before every run ended; "
  while read -r _ f n; do  # in-process count right after the run, then the count once R has exited
    final=$( [[ -f $d/$f ]] && wc -l < "$d/$f" | tr -d ' ' || echo missing)
    msg+="$f=$n"; [[ $n == "$final" ]] || msg+="(then $final)"; msg+=" "
  done < <(grep '^LINES' <<<"$out")
  grep -q '^RESULT F R error: .*duplicated SNPs' <<<"$out" || [[ $name != fail_then_valid ]] || msg+="; F did not fail as expected"
  grep -q '^RESULT V no error' <<<"$out" || msg+="; V failed"
  if [[ -n ${REBASE:-} && $name == valid ]]; then rm -rf "$X" && mkdir -p "$X" && cp "$d"/V* "$X/"; fi
  for f in "$X"/*; do cmp -s "$f" "$d/${f##*/}" || msg+="; ${f##*/} differs from fixture"; done
  [[ $(ls "$d" | grep -c '^V') == $(ls "$X" | wc -l | tr -d ' ') ]] || msg+="; V outputs are not the fixture's files"
  if [[ $msg == *"(then"* || $msg == *";"* ]]; then s=FAIL; bad=1; else s=ok; fi
  res=$(grep '^RESULT' <<<"$out" | cut -c8- | tr '\n' ' ')
  printf '%-4s %-15s %s| %s\n' "$s" "$name" "$msg" "${res:0:120}"
}
run valid           V "$tmp/two.txt"
run fail_then_valid F "$tmp/bad.txt" V "$tmp/two.txt"
# reset: the open alone (no on.exit) must replace a stream left open. Open P1, then P2 without closing P1.
mkdir -p "$tmp/reset"
r2='set <- function(o) CASTIE:::setGlobalVarsInCPP_LDmat("best_guess", 0.2, 10, 0.15, 0.5, 0, 0.5, 0, 100L, o)
set("P1"); CASTIE:::openOutfile_single_LDmat(FALSE); set("P2"); ok <- CASTIE:::openOutfile_single_LDmat(FALSE)
CASTIE:::closeOutfile_single_LDmat(); cat("\nRESULT open returned", ok, "\n")'
out=$("$B/castie_dev.sh" run "$tmp/reset" Rscript -e "$r2" 2>&1)
n=; [[ -f $tmp/reset/P2.marker_info.txt ]] && n=$(wc -l < "$tmp/reset/P2.marker_info.txt" | tr -d ' ')
if [[ ${n:-missing} == 1 ]]; then s=ok; else s=FAIL; bad=1; fi
printf '%-4s %-15s P2.marker_info.txt=%s (header only expected) | %s\n' "$s" reset "${n:-missing}" "$(grep '^RESULT' <<<"$out" | cut -c8-)"
rm -rf "$tmp"
echo "commit $(cat "${DEV:-$B/dev}/COMMIT"): $( ((bad)) && echo FAIL || echo all ok )"
exit $bad
