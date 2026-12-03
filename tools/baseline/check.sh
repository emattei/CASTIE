#!/usr/bin/env bash
# check.sh <commit> [name] [repo]: clean-build <commit>, run the cases into tut/<name>, traits/<name> and chr22/<name>,
# and compare each with its ref. Exit 1 if anything differs. For uncommitted work: check.sh "$(git stash create)"
# (it prints nothing on a clean tree, so the commit is then missing and install stops).
set -uo pipefail
B=$(cd "$(dirname "$0")" && pwd); name=${2:-check}
"$B/castie_dev.sh" install "$1" "${3:-$HOME/GitHub/CASTIE}" || exit 1
"$B/tut/run.sh" "$name" || exit 1
"$B/traits/run.sh" "$name" || exit 1
"$B/chr22/run.sh" "$name" || exit 1
cd "$B" && bad=0
./compare.sh "tut/$name" tut/ref || bad=1
./compare.sh "traits/$name" traits/ref || bad=1
./compare.sh "chr22/$name" chr22/ref || bad=1
exit $bad
