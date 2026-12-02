#!/usr/bin/env bash
# Make the ticket 04 VCF fixtures from the first 5 records of tut/data/genotypes_ds.vcf.gz (GT:DS); the 3rd record
# (rs3, 1:102000) is the malformed one. bgzip + tabix -C from CASTIE's pixi environment (htslib), as tut/convert.sh.
set -euo pipefail
F=$(cd "$(dirname "$0")" && pwd); src=$F/../../../tut/data/genotypes_ds.vcf.gz
hts() { pixi run --manifest-path "${REPO:-$HOME/GitHub/CASTIE}/pixi.toml" --frozen "$@"; }
mk() {  # mk <name> <awk statements applied to the 3rd record>
  { gzip -dc "$src" | grep '^#'; gzip -dc "$src" | grep -v '^#' | head -5 | awk -F'\t' -v OFS='\t' "NR==3{$2}1"; } |
    hts bgzip > "$F/$1.vcf.gz"
  hts tabix -f -C -p vcf "$F/$1.vcf.gz"
}
mk missing_ds 'for(i=10;i<=NF;i++) sub(/:.*/,"",$i); $9="GT"'     # FORMAT lacks DS (the header still declares it)
mk missing_gt 'for(i=10;i<=NF;i++) sub(/^[^:]*:/,"",$i); $9="DS"'  # FORMAT lacks GT
mk multiallelic '$5="A,C"'                                         # two ALT alleles
mk no_alt '$5="."'                                                  # no ALT allele (ALT is .)
printf 'this is not a VCF file\n' > "$F/unreadable.vcf.gz"
