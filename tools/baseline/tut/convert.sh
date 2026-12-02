#!/usr/bin/env bash
# Make the tutorial inputs: PLINK genotypes as VCF (GT, and GT+DS; bgzip + csi) and BGEN 1.2 (8 bits + bgenix index),
# and a group file for the region path.
# plink2 and bgenix run from throwaway pixi environments; tabix comes from CASTIE's pixi environment (htslib).
set -euo pipefail
cd "$(dirname "$0")/data"
plink2() { pixi exec --spec plink2 --channel bioconda --channel conda-forge plink2 "$@"; }
plink2 --bfile genotypes --export vcf bgz id-paste=iid --out genotypes
plink2 --bfile genotypes --export vcf bgz vcf-dosage=DS-force id-paste=iid --out genotypes_ds  # step 2's default --vcfField=DS
plink2 --bfile genotypes --export bgen-1.2 bits=8 id-paste=iid --out genotypes
for f in genotypes.vcf.gz genotypes_ds.vcf.gz; do pixi run --manifest-path "${REPO:-$HOME/GitHub/CASTIE}/pixi.toml" --frozen tabix -f -C -p vcf $f; done
# bgenix has no osx-arm64 build; osx-64 runs under Rosetta
pixi exec --platform osx-64 --spec bgenix --channel bioconda --channel conda-forge bgenix -g genotypes.bgen -index -clobber
# group file for the region path: one gene, every marker (CHROM:POS:REF:ALT, bim col 6 is REF), all annotated lof
awk '{v=v" "$1":"$4":"$6":"$5; a=a" lof"} END{print "gene_1 var"v; print "gene_1 anno"a}' genotypes.bim > gene_1_group.txt
