#!/usr/bin/env bash
# Derive the trait-type phenotypes from the tutorial's gene_1 counts (tut/data/phenotypes.tsv is tutorial/data's):
# gene_1_bin = gene_1 >= 3 (the median; 125 cases, 75 controls), gene_1_q = log(1 + gene_1). gene_1 is Poisson, so NB's theta is not identified: count_nb gets
# phenotypes_nb.tsv, gene_1_nb ~ NB(size 2) with a donor effect.
set -euo pipefail
cd "$(dirname "$0")"
R=${REPO:-$HOME/GitHub/CASTIE}
awk -F'\t' -v OFS='\t' 'NR==1 {print $0, "gene_1_bin", "gene_1_q"; next} {print $0, ($6 >= 3), sprintf("%.6f", log(1 + $6))}' \
  "$R/tutorial/data/phenotypes.tsv" > data/phenotypes.tsv
pixi run --manifest-path "$R/pixi.toml" --frozen -- env R_LIBS_USER=/nonexistent Rscript -e '
set.seed(31); d <- read.delim("data/phenotypes.tsv", colClasses = "character")[c("IND_ID", "X1", "X2")]
u <- rnorm(40, 0, 0.4)[match(d$IND_ID, unique(d$IND_ID))]
d$gene_1_nb <- rnbinom(nrow(d), size = 2, mu = exp(1 + 0.3 * as.numeric(d$X1) + u))
write.table(d, "data/phenotypes_nb.tsv", sep = "\t", quote = FALSE, row.names = FALSE)'
