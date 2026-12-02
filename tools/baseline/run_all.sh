#!/usr/bin/env bash
# run_all.sh <commit> <name>: check.sh, then every defect script (except 29, parked-code only) against dev<name>.
c=$1; n=$2; B=$(cd "$(dirname "$0")" && pwd); cd "$B"
DEV=$B/dev$n ./check.sh "$c" "$n"; echo "check exit $?"
for f in defects/[0-9]*.sh; do b=$(basename "$f" .sh); case $b in 28_*|29_*) continue;; esac
  echo "== $b"; DEV=$B/dev$n "$f" 2>&1 | grep -E '^(ok|FAIL|commit|.*asserts)' ; done
echo "== 28"; DEV=$B/dev$n defects/28_null_geno_paths.sh defects/28_out/$n; ./compare.sh defects/28_out/$n defects/28_out/base27
