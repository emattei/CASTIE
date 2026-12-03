#!/usr/bin/env bash
# gaps.sh <out dir name>: the ticket 25 cases that cannot be baselined, each printing its exit code and first error line.
# Left: count_nb with dynamic covariates (ticket 31). When a defect is fixed, move its case into run.sh and rebuild ref.
set -uo pipefail
T=$(cd "$(dirname "$0")" && pwd); B=$T/..; D=$B/tut/data; o=$1
[[ $o == ref ]] && { echo "ref holds the baseline models: pick another name"; exit 1; }
cd "$T" && rm -rf "$o" && mkdir -p "$o"
show() { echo "$1 exit=$2: $(grep -m1 -A1 -E '^Error|caught segfault' "$o/$1.log" | tr -s '\n ' ' ')"; }
"$B/castie_dev.sh" run "$T" step1_fitNULLGLMM_qtl.R \
  --useSparseGRMtoFitNULL=FALSE --useGRMtoFitNULL=FALSE --phenoFile=data/phenotypes.tsv --phenoCol=gene_1 \
  --covarColList=X1,X2,pf1,pf2 --sampleCovarColList=X1,X2 --dynamicCovarColList=pf1,pf2 --sampleIDColinphenoFile=IND_ID \
  --traitType=count_nb --outputPrefix="$o/count_nb" --skipVarianceRatioEstimation=FALSE --isRemoveZerosinPheno=FALSE \
  --isCovariateOffset=FALSE --isCovariateTransform=TRUE --skipModelFitting=FALSE --tol=0.00001 \
  --plinkFile="$D/grm_variants" --IsOverwriteVarianceRatioFile=TRUE > "$o/count_nb.log" 2>&1
show count_nb $?
