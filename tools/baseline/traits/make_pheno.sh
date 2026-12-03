#!/usr/bin/env bash
# Derive the trait-type phenotypes from the tutorial's gene_1 counts (tut/data/phenotypes.tsv is tutorial/data's):
# gene_1_bin = gene_1 >= 3 (the median; 125 cases, 75 controls), gene_1_q = log(1 + gene_1). gene_1 stays for count_nb.
set -euo pipefail
cd "$(dirname "$0")"
awk -F'\t' -v OFS='\t' 'NR==1 {print $0, "gene_1_bin", "gene_1_q"; next} {print $0, ($6 >= 3), sprintf("%.6f", log(1 + $6))}' \
  "${REPO:-$HOME/GitHub/CASTIE}/tutorial/data/phenotypes.tsv" > data/phenotypes.tsv
