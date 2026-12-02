#!/usr/bin/env bash
# 29_null_plink_inputs.sh <out file>: how setgeno (the null model PLINK reader) handles bad inputs, against ${DEV:-dev}.
# Each case is a copy of tut/data/grm_variants with one defect, run in a fresh R process; prints the exit status, the
# last error line, and the marker/sample counts setgeno left behind.
set -uo pipefail
B=$(cd "$(dirname "$0")/.." && pwd); D=$B/tut/data/grm_variants
w=$(mktemp -d "${TMPDIR:-/tmp}/c29.XXXXXX"); trap 'rm -rf "$w"' EXIT
mk() { mkdir -p "$w/$1"; cp "$D".bed "$D".bim "$D".fam "$w/$1/"; echo "$w/$1/grm_variants"; }
p=$(mk ok)
p=$(mk no_fam); rm "$p.fam"
p=$(mk no_bim); rm "$p.bim"
p=$(mk no_bed); rm "$p.bed"
p=$(mk bad_magic); printf '\x6c\x1b\x00' | dd of="$p.bed" bs=1 count=3 conv=notrunc 2>/dev/null
p=$(mk truncated_bed); s=$(wc -c < "$p.bed"); head -c $((s - 5)) "$D.bed" > "$p.bed"
p=$(mk bim_blank_line); echo >> "$p.bim"
p=$(mk bim_space_runs); perl -pi -e 's/[ \t]+/  /g' "$p.bim"   # PLINK reads any whitespace run as one delimiter
p=$(mk bim_cm_na); perl -pi -e 's/^(\S+\s+\S+\s+)\S+/${1}NA/ if $. == 1' "$p.bim"
cat > "$w/case.R" <<'RS'
suppressMessages(library(CASTIE)); g <- commandArgs(TRUE)[1]
n <- 40L
setgenoNULL(); setminMAC_VarianceRatio(5, 20, FALSE); setminMAFforGRM(0.01); setmaxMissingRateforGRM(0.15)
r <- tryCatch({ setgeno(paste0(g, ".bed"), paste0(g, ".bim"), paste0(g, ".fam"), seq_len(n), rep(TRUE, n), 2, FALSE); "ok" },
  error = function(e) paste("ERROR:", conditionMessage(e)))
cat("RESULT", r, "| markers", gettotalMarker(), "| nnomissing", getNnomissingOut(), "| freq sum", sum(getAlleleFreqVec()), "\n")
RS
for c in ok no_fam no_bim no_bed bad_magic truncated_bed bim_blank_line bim_space_runs bim_cm_na; do
  out=$("$B/castie_dev.sh" run "$w" Rscript "$w/case.R" "$w/$c/grm_variants" 2>&1); ec=$?
  printf '%-16s exit=%-3s %s\n' "$c" "$ec" "$(echo "$out" | grep -E 'RESULT|Error|caught|Segmentation' | tail -1 | sed "s|$w|W|g" | cut -c1-170)"
done
echo "commit $(cat "${DEV:-$B/dev}/COMMIT")"
