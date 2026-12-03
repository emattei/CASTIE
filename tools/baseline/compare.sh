#!/usr/bin/env bash
# compare.sh <run dir> <ref dir>: byte-compare every output file of a run with the baseline.
# Ignored: *.log, batch.tsv (inputs/logs). Normalised: step 1 reports (Date line dropped, run dir name masked)
# and step12 results (seconds column dropped). Reports files missing from either side. Exit 1 on any difference.
set -uo pipefail
o=${1%/} r=${2%/} bad=0
list() { (cd "$1" && find . -type f ! -name '*.log' ! -name batch.tsv | sort); }
while read -r f; do echo "ONLY IN $r: $f"; bad=1; done < <(comm -23 <(list "$r") <(list "$o"))
while read -r f; do echo "ONLY IN $o: $f"; bad=1; done < <(comm -13 <(list "$r") <(list "$o"))
norm() { case $2 in
  *report*) grep -v '^Date' "$1/$2" | sed "s|$(basename "$1")/|RUN/|g" ;;
  ./results) cut -f1,2,4 "$1/$2" ;;
  *) cat "$1/$2" ;; esac; }
n=0
while read -r f; do n=$((n + 1)); cmp -s <(norm "$r" "$f") <(norm "$o" "$f") || { echo "DIFF $f"; bad=1; }; done < <(comm -12 <(list "$r") <(list "$o"))
echo "$o vs $r: $n files compared, $( ((bad)) && echo DIFFERENT || echo identical )"
exit $bad
