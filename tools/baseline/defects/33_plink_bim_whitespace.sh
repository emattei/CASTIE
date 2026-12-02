#!/usr/bin/env bash
# 33_plink_bim_whitespace.sh: step 2 (PlinkClass) on tutorial PLINK copies whose .bim/.fam differ only in ways PLINK
# accepts, against ${DEV:-dev}. Each case runs the tut/run.sh PLINK step 2 with the tut/ref model; ok = output
# byte-identical to tut/ref/gene_1_cis_plink. Red on 8ce8fde (seen on 17206f0, the same tree), green on efb1369.
set -uo pipefail
B=$(cd "$(dirname "$0")/.." && pwd); T=$B/tut; D=$T/data/genotypes
w=$(mktemp -d "${TMPDIR:-/tmp}/c33.XXXXXX"); trap 'rm -rf "$w"' EXIT
mk() { mkdir -p "$w/$1"; cp "$D".bed "$D".bim "$D".fam "$w/$1/"; echo "$w/$1/genotypes"; }
p=$(mk ok)
p=$(mk bim_space_runs); perl -pi -e 's/[ \t]+/   /g' "$p.bim"
p=$(mk bim_leading_space); perl -pi -e 's/^/  /' "$p.bim"
p=$(mk bim_crlf); perl -pi -e 's/\n/\r\n/' "$p.bim"
p=$(mk bim_cm_na); perl -pi -e 's/^(\S+\s+\S+\s+)\S+/${1}NA/ if $. == 1' "$p.bim"
p=$(mk fam_space_runs); perl -pi -e 's/[ \t]+/  /g' "$p.fam"
bad=0
for c in ok bim_space_runs bim_leading_space bim_crlf bim_cm_na fam_space_runs; do
  "$B/castie_dev.sh" run "$T" step2_tests_qtl.R --SAIGEOutputFile="$w/$c/out" --chrom=1 --minMAF=0 --minMAC=1 --LOCO=FALSE \
    --GMMATmodelFile=ref/gene_1.rda --SPAcutoff=2 --pval_cutoff_for_gxe=1 --varianceRatioFile=ref/gene_1.varianceRatio.txt \
    --rangestoIncludeFile=data/gene_1_region.tsv --markers_per_chunk=1000 --output_format=txt \
    --bedFile="$w/$c/genotypes.bed" --bimFile="$w/$c/genotypes.bim" --famFile="$w/$c/genotypes.fam" > "$w/$c.log" 2>&1; ec=$?
  if cmp -s "$w/$c/out" "$T/ref/gene_1_cis_plink"; then r=ok; else r=FAIL; bad=1; fi
  printf '%-4s %-18s exit=%-3s %s\n' "$r" "$c" "$ec" "$( { grep -E 'Error|caught' "$w/$c.log" || true; } | tail -1 | cut -c1-120)"
done
echo "commit $(cat "${DEV:-$B/dev}/COMMIT"): $([[ $bad == 0 ]] && echo all ok || echo FAIL)"
