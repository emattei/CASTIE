#!/usr/bin/env bash
# 28_null_geno_paths.sh <out dir>: runs the null-model genotype paths the baseline skips, against ${DEV:-dev}, so a
# NullGenoClass refactor can be compared before and after (compare.sh <a> <b>). On the tutorial GRM set
# (tut/data/grm_variants: 100 markers, 40 donors), one thread:
#   direct.txt: the C++ exports called in R (setgeno with variance-ratio markers, MAF/MAC/QC getters, two pseudo-
#     chromosomes for set_Diagof_StdGeno_LOCO and setStartEndIndex, GRM diagonals, createSparseKin,
#     closeGenoFile_plink), each result written with dput(hexNumeric) so a last-bit change shows.
#   sparse*: createSparseGRM() (setSubMarkerIndex, Get_MultiMarkersBySample_StdGeno_Mat, the related-pair search,
#     refineKin), after setgenoNULL(): extdata/createSparseGRM.R segfaults without it (no null genotype object yet).
#   sparse_fit: step 1 with that sparse GRM.
# Not reachable: a dense-GRM fit (useGRMtoFitNULL) fails on the tutorial's repeated measures ("dot(): objects must
# have the same number of elements"), so LOCO runs only through the direct calls.
set -uo pipefail
B=$(cd "$(dirname "$0")/.." && pwd); D=$B/tut/data; mkdir -p "$(dirname "$1")"; o=$(cd "$(dirname "$1")" && pwd)/$(basename "$1")
rm -rf "$o" && mkdir -p "$o"
run() { local name=$1; shift; "$B/castie_dev.sh" run "$o" "$@" > "$o/$name.log" 2>&1; echo "$name exit=$?"; }
s1=(step1_fitNULLGLMM_qtl.R --phenoFile="$D/phenotypes.tsv" --phenoCol=gene_1 --covarColList=X1,X2,pf1,pf2
  --sampleCovarColList=X1,X2 --dynamicCovarColList=pf1,pf2 --sampleIDColinphenoFile=IND_ID --traitType=count
  --skipVarianceRatioEstimation=FALSE --isRemoveZerosinPheno=FALSE --isCovariateOffset=FALSE --isCovariateTransform=TRUE
  --skipModelFitting=FALSE --tol=0.00001 --plinkFile="$D/grm_variants" --IsOverwriteVarianceRatioFile=TRUE --nThreads=1)
cat > "$o/direct.R" <<'RS'
suppressMessages(library(CASTIE)); set.seed(1); RcppParallel::setThreadOptions(numThreads = 1)
D <- commandArgs(TRUE)[1]; g <- paste0(D, "/grm_variants"); out <- list()
st <- function(x) tryCatch(x, error = function(e) paste("ERROR:", conditionMessage(e)))  # an error is a result too
n <- nrow(read.table(paste0(g, ".fam")))
setgenoNULL(); setminMAC_VarianceRatio(5, 20, TRUE); setminMAFforGRM(0.01); setmaxMissingRateforGRM(0.15)
setgeno(paste0(g, ".bed"), paste0(g, ".bim"), paste0(g, ".fam"), seq_len(n), rep(TRUE, n), 2, FALSE)
out$m <- gettotalMarker(); out$af <- getAlleleFreqVec(); out$mac <- getMACVec(); out$qc <- getQCdMarkerIndex()
out$isvr <- getIsVarRatioGeno(); out$macvr <- getMACVec_forVarRatio(); out$idxvr <- getIndexVec_forVarRatio()
out$nno <- getNnomissingOut(); out$msub <- getMsub_MAFge_minMAFtoConstructGRM()
out$diag_kin <- st(get_DiagofKin()); out$diag_grm <- st(get_GRMdiagVec())
mq <- sum(out$qc); h <- mq %/% 2L  # LOCO indexes the markers that pass QC
setStartEndIndexVec(c(0L, h), c(h - 1L, mq - 1L)); out$loco <- st(set_Diagof_StdGeno_LOCO())
out$range <- st(setStartEndIndex(0L, h - 1L, 0L))
w <- rep(1, n); tau <- c(1, 0.5)
out$sigma_diag <- st(getDiagOfSigma_noV(w, tau, FALSE)); out$sigma_diag_loco <- st(getDiagOfSigma_noV(w, tau, TRUE))
set_useGRMtoFitNULL(TRUE); set_isSparseGRM(FALSE)  # dense-GRM branch reads the null geno diag and LOCO diag
out$sigma_multi <- st(getDiagOfSigma_multiV(w, tau, FALSE)); out$sigma_multi_loco <- st(getDiagOfSigma_multiV(w, tau, TRUE))
out$msub_chr <- st(getMsub_MAFge_minMAFtoConstructGRM_singleChr())  # set only by the LOCO diag getter; uninitialised before it
out$kin <- st(createSparseKin(as.numeric(0:(mq - 1L)), 0.05, w, tau))
closeGenoFile_plink()
dput(out, file = "direct.txt", control = c("keepNA", "keepInteger", "hexNumeric", "niceNames"))
RS
run direct Rscript direct.R "$D"
cat > "$o/sparse.R" <<'RS'
suppressMessages(library(CASTIE)); set.seed(1); g <- paste0(commandArgs(TRUE)[1], "/grm_variants")
setgenoNULL()
CASTIE:::createSparseGRM(bedFile = paste0(g, ".bed"), bimFile = paste0(g, ".bim"), famFile = paste0(g, ".fam"),
  outputPrefix = "sparse", numRandomMarkerforSparseKin = 50, relatednessCutoff = 0.05, nThreads = 1)
RS
run sparse Rscript sparse.R "$D"
sp=$(ls "$o"/sparse*.sparseGRM.mtx 2>/dev/null | head -1)
run sparse_fit "${s1[@]}" --useSparseGRMtoFitNULL=TRUE --sparseGRMFile="$sp" --sparseGRMSampleIDFile="$sp.sampleIDs.txt" \
  --outputPrefix=sparse_fit
