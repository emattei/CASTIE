#!/usr/bin/env bash
# 22_vcf_region_without_markers.sh: a VCF region or LD-matrix run with a gene whose markers are all absent from the
# VCF writes the same rows as the run without that gene, and its index records every gene.
# Runs against the installed dev build (${DEV:-dev}), tutorial model in tut/ref, genes from fixtures/20/genes4.txt.
#   region <where> g<gpc>: SKAT-O on VCF GT, gene_x (absent) added first, 2nd or last, --groups_per_chunk=<gpc>;
#                          the region file and .singleAssoc.txt must equal the genes4 run, the index must end at
#                          chunk 6.
#   ld <where> g<gpc>:     generate_LDMat_forMataRegion on the VCF; files must equal the genes4 run except the index,
#                          which must end at chunk 5.
set -uo pipefail
B=$(cd "$(dirname "$0")/.." && pwd); D=$B/tut/data; tmp=$(mktemp -d); bad=0
G4=$B/defects/fixtures/20/genes4.txt
vcf=(--vcfFile="$D/genotypes.vcf.gz" --vcfFileIndex="$D/genotypes.vcf.gz.csi" --vcfField=GT)
region=(--chrom=1 --minMAF=0 --minMAC=1 --LOCO=FALSE --GMMATmodelFile="$B/tut/ref/gene_1.rda" --SPAcutoff=2
  --pval_cutoff_for_gxe=1 --varianceRatioFile="$B/tut/ref/gene_1.varianceRatio.txt"
  --rangestoIncludeFile="$D/gene_1_region.tsv" --markers_per_chunk=1000 --annotation_in_groupTest=lof
  --maxMAF_in_groupTest=0.5 --is_single_in_groupTest=TRUE --output_format=txt "${vcf[@]}")
ld='a <- commandArgs(TRUE)
  CASTIE:::generate_LDMat_forMataRegion(vcfFile = a[1], vcfFileIndex = paste0(a[1], ".csi"), vcfField = "GT",
    chrom = "1", SAIGEOutputFile = "out", groupFile = a[2], annotation_in_groupTest = "lof",
    groups_per_chunk = as.integer(a[3]))'
absent=$'gene_x var 1:999001:G:A 1:999002:G:A\ngene_x anno lof lof'
{ cat "$G4"; echo "$absent"; } > "$tmp/last.txt"
{ head -2 "$G4"; echo "$absent"; tail -n +3 "$G4"; } > "$tmp/second.txt"
{ echo "$absent"; cat "$G4"; } > "$tmp/first.txt"
# run <dir> <kind> <group file> <gpc>: one fresh process in <dir>, log in <dir>.log; prints the exit code
run() { local d=$1 kind=$2 g=$3 gpc=$4; mkdir -p "$d"
  if [[ $kind == region ]]; then
    "$B/castie_dev.sh" run "$d" step2_tests_qtl.R "${region[@]}" --groupFile="$g" --groups_per_chunk="$gpc" \
      --SAIGEOutputFile="$d/out" > "$d.log" 2>&1
  else
    "$B/castie_dev.sh" run "$d" Rscript -e "$ld" "$D/genotypes.vcf.gz" "$g" "$gpc" > "$d.log" 2>&1
  fi
  echo $?; }
# same <run dir> <ref dir>: same file list, every file but the index byte-equal
same() { local f m=""
  [[ $(cd "$1" && find . -type f | sort) == $(cd "$2" && find . -type f | sort) ]] ||
    m+=" files: $(cd "$1" && find . -type f | sort | tr '\n' ' ');"
  for f in $(cd "$2" && find . -type f ! -name '*.index' | sort); do cmp -s "$1/$f" "$2/$f" || m+=" ${f#./} differs;"; done
  echo "$m"; }
report() { if [[ $2 == *";"* ]]; then s=FAIL; bad=1; else s=ok; fi; printf '%-4s %-17s %s\n' "$s" "$1" "$2"; }

for kind in region ld; do
  [[ $kind == region ]] && last="chunk 6" || last="chunk 5"
  for gpc in 1 2 5; do
    ref=$tmp/${kind}_ref_g$gpc; rc=$(run "$ref" $kind "$G4" "$gpc")
    [[ $rc == 0 ]] || { report "$kind ref g$gpc" "genes4 run exit=$rc;"; continue; }
    for where in first second last; do d=$tmp/${kind}_${where}_g$gpc; msg=""
      rc=$(run "$d" $kind "$tmp/$where.txt" "$gpc"); msg+="exit=$rc"; [[ $rc == 0 ]] || msg+=";"
      msg+=$(same "$d" "$ref")
      tail -1 "$d/out.index" 2>/dev/null | grep -q "$last\$" || msg+=" index ends '$(tail -1 "$d/out.index" 2>/dev/null)';"
      report "$kind $where g$gpc" "$msg"
    done
  done
done
[[ -n ${KEEP:-} ]] && echo "kept $tmp" || rm -rf "$tmp"
echo "commit $(cat "${DEV:-$B/dev}/COMMIT"): $( ((bad)) && echo FAIL || echo all ok )"
exit $bad
