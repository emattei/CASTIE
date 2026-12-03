#!/usr/bin/env bash
# 02_genotype_index.sh: malformed genotype indices against the installed dev build (castie_dev.sh install first).
# Each case runs LDmatRegionInCPP in a fresh R process and a fresh directory holding a file named "sentinel".
# LDmatRegionInCPP is the one exported entry that parses an index before touching any global state, so no reader
# or null model is needed. Expected: an "Invalid genotype index" R error, R still alive, sentinel still there.
# Before the fix, "1sentinel" deleted the sentinel (std::remove on the unparsed tail), then R crashed on the
# missing PLINK reader. Valid indices and placeholders are covered by check.sh (tutorial PLINK/VCF/BGEN) and by
# 02_genotype_index_test.cpp (standalone, against the build's src/genotype_index.hpp).
set -uo pipefail
B=$(cd "$(dirname "$0")/.." && pwd); tmp=$(mktemp -d); bad=0 n=0
r='idx <- commandArgs(TRUE)[1]
msg <- tryCatch({ CASTIE::LDmatRegionInCPP("plink", "0", idx, matrix(1), "out", 10L, FALSE, "lof", "r"); "no error" },
  error = function(e) conditionMessage(e))
cat("R alive:", msg, "\n")'
for idx in 1sentinel sentinel -1 +1 "" " " 1.5 "1 " 0x1 NA 18446744073709551616; do
  d=$tmp/case$((++n)); mkdir "$d" && touch "$d/sentinel"
  out=$("$B/castie_dev.sh" run "$d" Rscript -e "$r" "$idx" 2>&1 | grep -v '^q \|^nw ' | tail -1); rc=$?
  [[ -e $d/sentinel && $out == "R alive: Invalid genotype index"* ]] && s=ok || { s=FAIL; bad=1; }
  printf '%-4s %-24s sentinel=%-7s %s\n' "$s" "'$idx'" "$([[ -e $d/sentinel ]] && echo kept || echo DELETED)" "$out"
done
grep -rn 'std::remove(end' "${DEV:-$B/dev}/app/src" && { echo "FAIL std::remove on an index tail remains"; bad=1; }
c++ -std=c++14 -I "${DEV:-$B/dev}/app/src" "$B/defects/02_genotype_index_test.cpp" -o "$tmp/test" && "$tmp/test" ||
  { echo "FAIL standalone C++ test"; bad=1; }
rm -rf "$tmp"
echo "commit $(cat "${DEV:-$B/dev}/COMMIT"): $( ((bad)) && echo FAIL || echo all ok )"
exit $bad
