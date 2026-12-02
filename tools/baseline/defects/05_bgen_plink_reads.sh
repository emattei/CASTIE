#!/usr/bin/env bash
# 05_bgen_plink_reads.sh: malformed, truncated and unsupported PLINK/BGEN inputs against the installed dev build
# (castie_dev.sh install first). Fixtures: defects/fixtures/05 (make_fixtures.py). Each case runs in a fresh R
# process: it must give an R error matching the case's pattern, and a valid setup of the same format in that
# process must then succeed. The two valid controls must write all 200 markers.
#   setup: set{PLINK,BGEN}objInCPP called as R/Geno.R calls them.
#   step2: step2_tests_qtl.R sourced inside tryCatch, on the tutorial model (tut/ref) and settings (tut/run.sh).
set -uo pipefail
B=$(cd "$(dirname "$0")/.." && pwd); F=$B/defects/fixtures/05; D=$B/tut/data; tmp=$(mktemp -d); bad=0
for e in bed bim fam bgen bgen.bgi sample; do cp "$D/genotypes.$e" "$tmp/unreadable.$e"; done
for e in bed bim fam; do cp "$D/genotypes.$e" "$tmp/unreadable_bim.$e"; cp "$D/genotypes.$e" "$tmp/unreadable_fam.$e"; done
chmod 000 "$tmp"/unreadable.bed "$tmp"/unreadable.bgen "$tmp"/unreadable_bim.bim "$tmp"/unreadable_fam.fam
r='a <- commandArgs(TRUE); fmt <- a[1]; how <- a[2]; g <- a[3]; valid <- a[4]; a <- a[-(1:4)]
v <- sub("[.](bed|bgen)$", "", valid)  # sample IDs always come from the valid files
setup <- function(g) { p <- sub("[.](bed|bgen)$", "", g)
  if (fmt == "plink") { ids <- read.table(paste0(v, ".fam"))[[2]]
    CASTIE:::setPLINKobjInCPP(paste0(p, ".bim"), paste0(p, ".fam"), g, ids, "alt-first")
  } else { ids <- read.table(paste0(v, ".sample"), skip = 2, colClasses = "character")[[2]]
    CASTIE:::setBGENobjInCPP(g, paste0(p, ".bgen.bgi"), t_SampleInBgen = ids, t_SampleInModel = ids, "alt-first") } }
res <- tryCatch({
  if (how == "setup") setup(g) else { options(CASTIE.args = a); source(Sys.which("step2_tests_qtl.R")) }
  "no error" }, error = function(e) paste("R error:", conditionMessage(e)))
cat("\nRESULT", gsub("\n", " ", res), "\n")
setup(valid); cat("\nALIVE\n")'
s2=(--chrom=1 --minMAF=0 --minMAC=1 --LOCO=FALSE --GMMATmodelFile="$B/tut/ref/gene_1.rda" --SPAcutoff=2
  --pval_cutoff_for_gxe=1 --varianceRatioFile="$B/tut/ref/gene_1.varianceRatio.txt" --markers_per_chunk=1000
  --rangestoIncludeFile="$D/gene_1_region.tsv" --output_format=txt)
# run <case> <setup|step2> <expected: 200 markers, or a pattern of the R error> <geno file (setup) or prefix (step2)>
run() {
  local name=$1 how=$2 want=$3 g=$4 fmt=${1%%_*} out res rc o=$tmp/$1/assoc geno=()
  mkdir -p "$tmp/$name"
  if [[ $how == step2 && $fmt == plink ]]; then geno=(--bedFile="$g.bed" --bimFile="$g.bim" --famFile="$g.fam")
  elif [[ $how == step2 ]]; then geno=(--bgenFile="$g.bgen" --bgenFileIndex="$g.bgen.bgi" --sampleFile="$g.sample"); fi
  [[ $fmt == plink ]] && valid=$D/genotypes.bed || valid=$D/genotypes.bgen
  out=$("$B/castie_dev.sh" run "$tmp" Rscript -e "$r" "$fmt" "$how" "$g" "$valid" \
    "${s2[@]}" --SAIGEOutputFile="$o" ${geno[@]+"${geno[@]}"} 2>&1)
  rc=$?
  res=$(grep '^RESULT' <<<"$out" | sed 's/^RESULT //; s/ *$//')
  if [[ -z $res ]]; then
    res="R died (exit $rc): $(grep -o 'Segmentation fault\|Abort trap\|Bus error\|segfault' <<<"$out" | head -1)$(grep '^ERROR' <<<"$out" | head -1)"
  elif [[ $res == "no error" && -f $o ]]; then
    res="no error: $(($(wc -l < "$o") - 1)) markers written"
  fi
  grep -q '^ALIVE' <<<"$out" || res="$res; then R died or valid setup failed"
  if ((rc == 0)) && grep -q '^ALIVE' <<<"$out" && {
     [[ $want == 200 && $res == "no error: 200 markers written" ]] || [[ $want != 200 && $res =~ ^R\ error:.*$want ]]; }
  then s=ok; else s=FAIL; bad=1; fi
  printf '%-4s %-22s %-5s %s\n' "$s" "$name" "$how" "${res:0:140}"
}
run plink_valid          step2 200                  "$D/genotypes"
run plink_trunc          step2 'truncated'          "$F/plink_trunc"
run plink_unreadable     setup 'Cannot open'        "$tmp/unreadable.bed"
run plink_unreadable_bim setup 'Cannot open'        "$tmp/unreadable_bim.bed"
run plink_unreadable_fam setup 'Cannot open'        "$tmp/unreadable_fam.bed"
run plink_short_bed      setup 'third magic number' "$F/plink_short_bed.bed"
run plink_short_bim      setup 'bim'                "$F/plink_short_bim.bed"
run plink_bim_4col       setup 'bim'                "$F/plink_bim_4col.bed"
run plink_fam_1col       setup 'fam'                "$F/plink_fam_1col.bed"
run plink_fam_blank      step2 'fam'                "$F/plink_fam_blank"
run bgen_valid           step2 200                  "$D/genotypes"
run bgen_trunc           step2 'truncated'          "$F/bgen_trunc"
run bgen_trunc_boundary  step2 'truncated'          "$F/bgen_trunc_boundary"
run bgen_unreadable      setup 'Cannot open'        "$tmp/unreadable.bgen"
run bgen_short_header    setup 'truncated'          "$F/bgen_short_header.bgen"
run bgen_sample_mismatch step2 'Number of samples'  "$F/bgen_sample_mismatch"
run bgen_layout1         step2 'layout'             "$F/bgen_layout1"
run bgen_uncompressed    step2 'compression'        "$F/bgen_uncompressed"
run bgen_bad_C           step2 'compressed length'  "$F/bgen_bad_C"
run bgen_bad_D           step2 'probability data length' "$F/bgen_bad_D"
run bgen_short_D         step2 'probability data length' "$F/bgen_short_D"
run bgen_long_allele     step2 'truncated'          "$F/bgen_long_allele"
run bgen_multiallelic    step2 'alleles'            "$F/bgen_multiallelic"
run bgen_haploid         step2 'ploidy'             "$F/bgen_haploid"
chmod 600 "$tmp"/unreadable*; rm -rf "$tmp"
echo "commit $(cat "${DEV:-$B/dev}/COMMIT"): $( ((bad)) && echo FAIL || echo all ok )"
exit $bad
