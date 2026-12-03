#!/usr/bin/env bash
# run.sh <out dir name>: the association paths tut/ skips (ticket 25). On the tutorial PLINK genotypes (phenotypes from
# make_pheno.sh): binary (plain and Firth), quantitative, and count conditioned on rs10 (tut/'s top marker), each
# step 1 + step 2, and count_nb on its own phenotype (make_pheno.sh). Settings follow tut/run.sh.
set -uo pipefail
T=$(cd "$(dirname "$0")" && pwd); B=$T/..; D=$B/tut/data; o=$1
[[ $o == ref && -z ${REBASE:-} ]] && { echo "ref is the baseline: set REBASE=1 to overwrite it"; exit 1; }
cd "$T" && rm -rf "$o" && mkdir -p "$o"
s1() { local trait=$1 col=$2; shift 2; local pheno=("$@")  # optional args replace the phenotype file and covariates
  (( $# )) || pheno=(--phenoFile=data/phenotypes.tsv --covarColList=X1,X2,pf1,pf2 --sampleCovarColList=X1,X2
    --dynamicCovarColList=pf1,pf2)
  "$B/castie_dev.sh" run "$T" step1_fitNULLGLMM_qtl.R \
  --useSparseGRMtoFitNULL=FALSE --useGRMtoFitNULL=FALSE "${pheno[@]}" --phenoCol="$col" --sampleIDColinphenoFile=IND_ID \
  --traitType="$trait" --outputPrefix="$o/$trait" --skipVarianceRatioEstimation=FALSE --isRemoveZerosinPheno=FALSE \
  --isCovariateOffset=FALSE --isCovariateTransform=TRUE --skipModelFitting=FALSE --tol=0.00001 \
  --plinkFile="$D/grm_variants" --IsOverwriteVarianceRatioFile=TRUE > "$o/step1_$trait.log" 2>&1
  echo "$o step1 $trait exit=$?"; }
s2() { local name=$1 model=$2; shift 2; "$B/castie_dev.sh" run "$T" step2_tests_qtl.R --SAIGEOutputFile="$o/$name" \
  --chrom=1 --minMAF=0 --minMAC=1 --LOCO=FALSE --GMMATmodelFile="$o/$model.rda" --SPAcutoff=2 --pval_cutoff_for_gxe=1 \
  --varianceRatioFile="$o/$model.varianceRatio.txt" --rangestoIncludeFile="$D/gene_1_region.tsv" --markers_per_chunk=1000 \
  --output_format=txt --bedFile="$D/genotypes.bed" --bimFile="$D/genotypes.bim" --famFile="$D/genotypes.fam" "$@" \
  > "$o/step2_$name.log" 2>&1; echo "$o step2 $name exit=$?"; }

s1 binary gene_1_bin;       s2 binary binary
s2 binary_firth binary --is_Firth_beta=TRUE --pCutoffforFirth=0.1
s1 quantitative gene_1_q;   s2 quantitative quantitative
s1 count gene_1;            s2 count_condition count --condition=rs10
# no dynamic covariates: with them count_nb segfaults (README "Gaps")
s1 count_nb gene_1_nb --phenoFile=data/phenotypes_nb.tsv --covarColList=X1,X2 --sampleCovarColList=X1,X2
s2 count_nb count_nb
rm -f "$o/count_nb.rda"  # holds the fit's whole frame, timings included, so its bytes change every run (ticket 37)
