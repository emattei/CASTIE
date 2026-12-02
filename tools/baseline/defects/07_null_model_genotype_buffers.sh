#!/usr/bin/env bash
# 07_null_model_genotype_buffers.sh: repeated null-model genotype buffer setup against the installed dev build
# (castie_dev.sh install first). Each case runs in a fresh R process and compares, after one warm-up round,
# macOS `leaks` (bytes no longer referenced), RSS and physical footprint before and after the rounds.
# Direct cases call the C++ functions in fitNULLGLMM_multiV's order on the chr22 GRM set:
#   fit:      setgenoNULL, settings, setgeno, closeGenoFile_plink; no GRM (the tutorial and chr22 settings). ROUNDS=200
#   fit_grm:  the same with useGRMtoFitNULL=TRUE, where closeGenoFile_plink freed only part of the buffers.
#   fail_grm: GRM, no closeGenoFile_plink, as when a fit stops after setgeno; the next setgenoNULL replaces it.
#   replace:  GRM, setgeno twice on one object (the dense-GRM fit does this), then a read of the last GRM marker
#             (the QC count - 1; gettotalMarker() counts every .bim marker, so its last slot never holds one). Until
#             fix/grm-repeated-measures the second call appended to the first (QC 99 -> 200 on the tutorial set) and
#             the read failed every round; now it must succeed (unexpected counts failures). Red on 8ce8fde (it
#             segfaults; seen on 17206f0, the same tree), green on efb1369.
# Step 1 cases source step1_fitNULLGLMM_qtl.R as step12_batch_qtl.R does:
#   tutorial: the tutorial step 1 (tut/run.sh arguments), FITS=20 times.   chr22: step 1 of the first 6 chr22 peaks.
# Expected: no new leaked bytes in any case, and RSS under +5 MB in the direct cases. Step 1 RSS is printed but not
# judged: on macOS it grows by about 2 MB per fit with or without the leak, while the R heap and the physical
# footprint stay flat, so it counts freed pages the allocator keeps, not live memory.
set -uo pipefail
B=$(cd "$(dirname "$0")/.." && pwd); tmp=$(mktemp -d); bad=0
G=$B/chr22/geno/pruned_random_3000
r='args <- commandArgs(TRUE); mode <- args[1]; pre <- args[2]; n <- as.integer(args[3]); T <- args[4]
lk <- function() { x <- suppressWarnings(system(paste("leaks", Sys.getpid()), intern = TRUE))
  fp <- sub(".* ", "", grep("^Physical footprint: ", x, value = TRUE))
  c(leaked = as.numeric(sub(" total leaked bytes.*", "", sub(".* for ", "", grep("total leaked bytes", x, value = TRUE)))),
    fp = as.numeric(sub("[KMG]$", "", fp)) * c(K = 1 / 1024, M = 1, G = 1024)[[substring(fp, nchar(fp))]]) }
rss <- function() { gc(); as.numeric(system(paste("ps -o rss= -p", Sys.getpid()), intern = TRUE)) / 1024 }
errs <- 0
if (mode %in% c("tutorial", "chr22")) {
  suppressPackageStartupMessages(library(CASTIE))
  options(CASTIE.gc = FALSE, CASTIE.cache = TRUE, CASTIE.fastGLM = TRUE, CASTIE.keepModels = TRUE)
  s1 <- unname(Sys.which("step1_fitNULLGLMM_qtl.R"))
  runs <- lapply(strsplit(readLines(pre), "\t", fixed = TRUE), function(f) strsplit(gsub("OUT/", T, f[4]), intToUtf8(31), fixed = TRUE)[[1]])
  runs <- if (mode == "tutorial") rep(runs, n + 1) else runs[seq_len(n + 1)]
  round1 <- function(a) { castie_clear_models(); options(CASTIE.args = a)
    sink("/dev/null"); sink(stdout(), type = "message"); on.exit({ sink(type = "message"); sink() })
    source(s1, local = new.env(parent = globalenv())) }
} else {
  N <- nrow(read.table(paste0(pre, ".fam"))); grm <- mode != "fit"
  sg <- function() CASTIE:::setgeno(paste0(pre, ".bed"), paste0(pre, ".bim"), paste0(pre, ".fam"), 1:N, rep(TRUE, N), 0.1, FALSE)
  runs <- rep(list(NULL), n + 1)
  round1 <- function(a) { sink("/dev/null"); on.exit(sink())
    CASTIE:::setgenoNULL(); CASTIE:::set_useGRMtoFitNULL(grm); CASTIE:::setminMAC_VarianceRatio(20, -1, TRUE)
    CASTIE:::setminMAFforGRM(0.01); CASTIE:::setmaxMissingRateforGRM(0.15); sg()
    if (mode == "replace") { sg()
      if (!tryCatch({ CASTIE:::Get_OneSNP_StdGeno(CASTIE:::getMsub_MAFge_minMAFtoConstructGRM() - 1); TRUE }, error = function(e) FALSE)) errs <<- errs + 1 }
    if (mode %in% c("fit", "fit_grm")) CASTIE:::closeGenoFile_plink() }
}
round1(runs[[1]]); l0 <- lk(); m0 <- rss()
for (a in runs[-1]) round1(a)
m1 <- rss(); l1 <- lk()
cat(sprintf("RESULT leaked %+.0f KB  rss %+.1f MB  footprint %+.1f MB  unexpected %d  (%d rounds)\n",
  (l1[["leaked"]] - l0[["leaked"]]) / 1024, m1 - m0, l1[["fp"]] - l0[["fp"]], errs, length(runs) - 1))'
a=$(printf '%s\x1f' --useSparseGRMtoFitNULL=FALSE --useGRMtoFitNULL=FALSE --phenoFile=data/phenotypes.tsv \
  --phenoCol=gene_1 --covarColList=X1,X2,pf1,pf2 --sampleCovarColList=X1,X2 --dynamicCovarColList=pf1,pf2 \
  --sampleIDColinphenoFile=IND_ID --traitType=count --outputPrefix=OUT/gene_1 --skipVarianceRatioEstimation=FALSE \
  --isRemoveZerosinPheno=FALSE --isCovariateOffset=FALSE --isCovariateTransform=TRUE --skipModelFitting=FALSE \
  --tol=0.00001 --plinkFile=data/grm_variants --IsOverwriteVarianceRatioFile=TRUE)
printf 'tutorial\t1\tlog\t%s\n' "${a%$'\x1f'}" > "$tmp/tut.tpl"
awk -F'\t' '$2 == 1' "$B/chr22/batch.tpl" > "$tmp/chr22.tpl"; mkdir -p "$tmp/step1"
for c in "fit $G ${ROUNDS:-200} $B/tut" "fit_grm $G ${ROUNDS:-200} $B/tut" "fail_grm $G ${ROUNDS:-200} $B/tut" \
         "replace $G ${ROUNDS:-200} $B/tut" "tutorial $tmp/tut.tpl ${FITS:-20} $B/tut" "chr22 $tmp/chr22.tpl 5 $B/chr22"; do
  set -- $c; mode=$1
  [[ -n ${CASES:-} && " $CASES " != *" $mode "* ]] && continue  # CASES="replace fit": run only those
  out=$("$B/castie_dev.sh" run "$4" Rscript -e "$r" "$mode" "$2" "$3" "$tmp/" 2>&1); rc=$?
  res=$(grep '^RESULT' <<<"$out" | sed 's/^RESULT //')
  [[ -z $res ]] && res="R died: $(grep -o 'Segmentation fault\|Abort trap\|Bus error\|Error.*' <<<"$out" | head -1)"
  ((rc)) && res="$res (exit $rc)"
  if ((rc == 0)) && [[ $res =~ leaked\ [-+]0\ KB\ +rss\ ([-+0-9.]+)\ MB.*unexpected\ 0 ]] &&
     { [[ $mode == tutorial || $mode == chr22 ]] || awk "BEGIN{exit !(${BASH_REMATCH[1]} < 5)}"; }; then s=ok; else s=FAIL; bad=1; fi
  printf '%-4s %-9s %s\n' "$s" "$mode" "$res"
done
rm -rf "$tmp"
echo "commit $(cat "${DEV:-$B/dev}/COMMIT"): $( ((bad)) && echo FAIL || echo all ok )"
exit $bad
