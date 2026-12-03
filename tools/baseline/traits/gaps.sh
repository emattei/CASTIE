#!/usr/bin/env bash
# gaps.sh <out dir name>: the ticket 25 cases that cannot be baselined, each printing its exit code and first error line.
# Uses the traits/ref models. When a defect is fixed, move its case into run.sh and rebuild ref.
set -uo pipefail
T=$(cd "$(dirname "$0")" && pwd); B=$T/..; D=$B/tut/data; o=$1
[[ $o == ref ]] && { echo "ref holds the baseline models: pick another name"; exit 1; }
cd "$T" && rm -rf "$o" && mkdir -p "$o"
show() { echo "$1 exit=$2: $(grep -m1 -A1 -E '^Error|caught segfault' "$o/$1.log" | tr -s '\n ' ' ')"; }
s2() { local name=$1; shift; "$B/castie_dev.sh" run "$T" step2_tests_qtl.R --SAIGEOutputFile="$o/$name" --chrom=1 \
  --minMAF=0 --minMAC=1 --LOCO=FALSE --GMMATmodelFile=ref/binary.rda --SPAcutoff=2 --pval_cutoff_for_gxe=1 \
  --varianceRatioFile=ref/binary.varianceRatio.txt --rangestoIncludeFile="$D/gene_1_region.tsv" --markers_per_chunk=1000 \
  --output_format=txt --bedFile="$D/genotypes.bed" --bimFile="$D/genotypes.bim" --famFile="$D/genotypes.fam" "$@" \
  > "$o/$name.log" 2>&1; show "$name" $?; }
s2 binary
s2 binary_firth --is_Firth_beta=TRUE --pCutoffforFirth=1
"$B/castie_dev.sh" run "$T" step1_fitNULLGLMM_qtl.R \
  --useSparseGRMtoFitNULL=FALSE --useGRMtoFitNULL=FALSE --phenoFile=data/phenotypes.tsv --phenoCol=gene_1 \
  --covarColList=X1,X2,pf1,pf2 --sampleCovarColList=X1,X2 --dynamicCovarColList=pf1,pf2 --sampleIDColinphenoFile=IND_ID \
  --traitType=count_nb --outputPrefix="$o/count_nb" --skipVarianceRatioEstimation=FALSE --isRemoveZerosinPheno=FALSE \
  --isCovariateOffset=FALSE --isCovariateTransform=TRUE --skipModelFitting=FALSE --tol=0.00001 \
  --plinkFile="$D/grm_variants" --IsOverwriteVarianceRatioFile=TRUE > "$o/count_nb.log" 2>&1
show count_nb $?
