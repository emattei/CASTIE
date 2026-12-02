#!/usr/bin/env bash
# 04_vcf_reads.sh: unreadable and malformed VCFs against the installed dev build (castie_dev.sh install first).
# Fixtures: defects/fixtures/04 (make.sh; record 3 of 5, rs3 at 1:102000, is the malformed one). Each case runs in a
# fresh R process and catches the R error, so a crash shows as "R died". Expected: an R error, R alive, and
#   setup:  setVCFobjInCPP as R/Geno.R calls it, on a missing file, a non-VCF file and a vcfField not in the header;
#   step2:  step2_tests_qtl.R (tutorial null model, region 1:95000-305000) on a vcfField not in the
#           header, a record missing the requested FORMAT field (DS, GT), or a record with two ALT alleles
#           or none (ALT "."; savvy gives an empty ALT list, which the old build indexed out of bounds);
#           no output row for rs3 or later;
#   ids:    getOneMarkerID_VCF looped as R/SAIGE_makeGroupFile.R does, on the two-ALT record; no record repeated.
set -uo pipefail
B=$(cd "$(dirname "$0")/.." && pwd); tmp=$(mktemp -d); bad=0
D=$B/tut/data F=$B/defects/fixtures/04 M=$B/tut/ref
r='a <- commandArgs(TRUE); mode <- a[1]; vcf <- a[2]; field <- a[3]; out <- a[4]; D <- a[5]; M <- a[6]
ids <- read.table(file.path(D, "genotypes.fam"))[[2]]
res <- tryCatch({
  if (mode == "setup") CASTIE:::setVCFobjInCPP(vcf, paste0(vcf, ".csi"), field, t_SampleInModel = ids)
  if (mode == "step2") {
    options(CASTIE.args = c(paste0("--vcfFile=", vcf), paste0("--vcfFileIndex=", vcf, ".csi"), paste0("--vcfField=", field),
      paste0("--SAIGEOutputFile=", out), "--chrom=1", "--minMAF=0", "--minMAC=1", "--LOCO=FALSE",
      paste0("--GMMATmodelFile=", M, "/gene_1.rda"), "--SPAcutoff=2", "--pval_cutoff_for_gxe=1",
      paste0("--varianceRatioFile=", M, "/gene_1.varianceRatio.txt"),
      paste0("--rangestoIncludeFile=", D, "/gene_1_region.tsv"), "--markers_per_chunk=1000", "--output_format=txt"))
    source(Sys.which("step2_tests_qtl.R"))
  }
  if (mode == "ids") {
    CASTIE:::setVCFobjInCPP(vcf, paste0(vcf, ".csi"), field, t_SampleInModel = ids)
    CASTIE:::set_iterator_inVcf("", "1", 1L, 250000000L)
    l <- list(REF = "x", ALT = "x", ID = "x", POS = 0, CHROM = "1"); got <- NULL
    repeat {
      l <- CASTIE:::getOneMarkerID_VCF(l$REF, l$ALT, l$ID, l$POS, l$CHROM)
      if (!l$isReadVariant) break
      got <- c(got, paste(l$CHROM, l$POS, l$REF, l$ALT, sep = ":"))
    }
    cat("RECORDS", got, "\n")
  }
  "no error" }, error = function(e) paste("error:", conditionMessage(e)))
cat("RESULT", res, "\n")'
run() {  # run <name> <mode> <vcf> <field> <expected error regex>
  local d=$tmp/$1; mkdir "$d"
  out=$("$B/castie_dev.sh" run "$d" Rscript -e "$r" "$2" "$3" "$4" "$d/out" "$D" "$M" 2>&1); rc=$?
  res=$(grep '^RESULT' <<<"$out" | sed 's/^RESULT //; s/ *$//')
  [[ -z $res ]] && res="R died: $(grep -o 'Segmentation fault\|Abort trap\|Bus error\|Floating point exception\|Illegal instruction' <<<"$out" | head -1) (exit $rc)"
  rows=; [[ -f $d/out ]] && rows=" rows=$(awk 'NR>1{print $3":"$5}' "$d/out" | paste -sd, -)"
  recs=$(grep '^RECORDS' <<<"$out" | sed 's/^RECORDS //; s/ *$//'); [[ -n $recs ]] && rows=" records=${recs// /,}"
  [[ $res =~ ^error:\ .*$5 && $rows != *rs3* && $rows != *rs4* && $rows != *rs5* && $rows != *102000* ]] && s=ok || { s=FAIL; bad=1; }
  printf '%-4s %-22s %s%s\n' "$s" "$1" "$res" "$rows"
}
run setup_missing_file   setup "$tmp/no_such.vcf.gz"      GT 'Cannot open VCF'
run setup_not_vcf        setup "$F/unreadable.vcf.gz"     GT 'Cannot open VCF'
run setup_field_absent   setup "$D/genotypes.vcf.gz"      DS 'vcfField \(DS\) not present'
run step2_missing_ds     step2 "$F/missing_ds.vcf.gz"     DS '1:102000.*DS'
run step2_missing_gt     step2 "$F/missing_gt.vcf.gz"     GT '1:102000.*GT'
run step2_field_absent   step2 "$D/genotypes.vcf.gz"      DS 'vcfField \(DS\) not present'
run step2_multiallelic   step2 "$F/multiallelic.vcf.gz"   GT '1:102000.*2 ALT'
run step2_no_alt         step2 "$F/no_alt.vcf.gz"         GT '1:102000.*0 ALT'
run ids_multiallelic     ids   "$F/multiallelic.vcf.gz"   GT '1:102000.*2 ALT'
rm -rf "$tmp"
echo "commit $(cat "${DEV:-$B/dev}/COMMIT"): $( ((bad)) && echo FAIL || echo all ok )"
exit $bad
