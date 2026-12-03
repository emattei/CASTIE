#!/usr/bin/env bash
# run.sh <out dir name>: tutorial step 1 (PLINK GRM variants; step 1 reads no other format), then step 2 on the
# same genotypes as PLINK, VCF and BGEN. Settings follow tutorial/run_tutorial_in_container.sh.
set -uo pipefail
T=$(cd "$(dirname "$0")" && pwd); B=$T/..; o=$1
[[ $o == ref && -z ${REBASE:-} ]] && { echo "ref is the baseline: set REBASE=1 to overwrite it"; exit 1; }
cd "$T" && rm -rf "$o" && mkdir -p "$o"
s2_common=(--SAIGEOutputFile=X --chrom=1 --minMAF=0 --minMAC=1 --LOCO=FALSE --GMMATmodelFile="$o/gene_1.rda"
  --SPAcutoff=2 --pval_cutoff_for_gxe=1 --varianceRatioFile="$o/gene_1.varianceRatio.txt"
  --rangestoIncludeFile=data/gene_1_region.tsv --markers_per_chunk=1000 --output_format=txt)
s2() { local name=$1; shift; "$B/castie_dev.sh" run "$T" step2_tests_qtl.R "${s2_common[@]/X/$o/gene_1_cis_$name}" "$@" > "$o/step2_$name.log" 2>&1; echo "$o step2 $name exit=$?"; }

"$B/castie_dev.sh" run "$T" step1_fitNULLGLMM_qtl.R \
  --useSparseGRMtoFitNULL=FALSE --useGRMtoFitNULL=FALSE --phenoFile=data/phenotypes.tsv --phenoCol=gene_1 \
  --covarColList=X1,X2,pf1,pf2 --sampleCovarColList=X1,X2 --dynamicCovarColList=pf1,pf2 --sampleIDColinphenoFile=IND_ID \
  --traitType=count --outputPrefix="$o/gene_1" --skipVarianceRatioEstimation=FALSE --isRemoveZerosinPheno=FALSE \
  --isCovariateOffset=FALSE --isCovariateTransform=TRUE --skipModelFitting=FALSE --tol=0.00001 \
  --plinkFile=data/grm_variants --IsOverwriteVarianceRatioFile=TRUE > "$o/step1.log" 2>&1
echo "$o step1 exit=$?"
s2 plink --bedFile=data/genotypes.bed --bimFile=data/genotypes.bim --famFile=data/genotypes.fam
s2 vcf --vcfFile=data/genotypes.vcf.gz --vcfFileIndex=data/genotypes.vcf.gz.csi --vcfField=GT
s2 vcf_ds --vcfFile=data/genotypes_ds.vcf.gz --vcfFileIndex=data/genotypes_ds.vcf.gz.csi --vcfField=DS
s2 bgen --bgenFile=data/genotypes.bgen --bgenFileIndex=data/genotypes.bgen.bgi --sampleFile=data/genotypes.sample
# Region (group test) path: one gene, all 200 markers annotated lof. Same model; output to gene_1_region_plink*.
"$B/castie_dev.sh" run "$T" step2_tests_qtl.R "${s2_common[@]/X/$o/gene_1_region_plink}" --groupFile=data/gene_1_group.txt \
  --annotation_in_groupTest=lof --maxMAF_in_groupTest=0.5 --is_single_in_groupTest=TRUE \
  --bedFile=data/genotypes.bed --bimFile=data/genotypes.bim --famFile=data/genotypes.fam > "$o/step2_region_plink.log" 2>&1
echo "$o step2 region plink exit=$?"
