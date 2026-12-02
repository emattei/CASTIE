#!/usr/bin/env bash
# 03_genotype_reader_lifecycle.sh: repeated genotype-reader setup, close and failed setup against the installed dev
# build (castie_dev.sh install first). Each case runs in a fresh R process on the tutorial genotypes, calling the
# set*objInCPP functions as R/Geno.R does, and compares open file descriptors (/dev/fd) and RSS before and after
# 200 rounds (ROUNDS= to change; after one warm-up round). Expected: no descriptor growth, RSS growth under 5 MB, R still alive.
#   replace: setup 200 times, never close.   close: setup then closeGenoFile, 200 times.
#   fail: valid setup, then 200 failing setups (PLINK: bad .bed magic number; BGEN/VCF: a sample not in the file),
#         each caught as an R error, then one more valid setup and a second close.
set -uo pipefail
B=$(cd "$(dirname "$0")/.." && pwd); tmp=$(mktemp -d); bad=0
D=$B/tut/data
cp "$D"/genotypes.{bim,fam} "$tmp"/ && printf '\x6c\x1b\x00' > "$tmp/genotypes.bed"  # PLINK with a bad third magic byte
r='args <- commandArgs(TRUE); fmt <- args[1]; mode <- args[2]; D <- args[3]; T <- args[4]; n <- as.integer(args[5])
ids <- read.table(file.path(D, "genotypes.fam"))[[2]]
bgenIds <- read.table(file.path(D, "genotypes.sample"), skip = 2, colClasses = "character")[[2]]
setup <- function(samples = ids, bed = file.path(D, "genotypes.bed")) switch(fmt,
  plink = CASTIE:::setPLINKobjInCPP(file.path(D, "genotypes.bim"), file.path(D, "genotypes.fam"), bed, samples, "alt-first"),
  bgen = CASTIE:::setBGENobjInCPP(file.path(D, "genotypes.bgen"), file.path(D, "genotypes.bgen.bgi"),
    t_SampleInBgen = bgenIds, t_SampleInModel = samples, "alt-first"),
  vcf = CASTIE:::setVCFobjInCPP(file.path(D, "genotypes.vcf.gz"), file.path(D, "genotypes.vcf.gz.csi"), "GT",
    t_SampleInModel = samples))
fail <- function() tryCatch({
  if (fmt == "plink") setup(bed = file.path(T, "genotypes.bed")) else setup(c(ids, "not_a_sample")); "no error" },
  error = function(e) "error")
fds <- function() length(dir("/dev/fd"))
rss <- function() { gc(); as.numeric(system(paste("ps -o rss= -p", Sys.getpid()), intern = TRUE)) / 1024 }
round1 <- function() switch(mode, replace = setup(), close = { setup(); CASTIE:::closeGenoFile(fmt) }, fail = fail())
setup(); round1(); f0 <- fds(); m0 <- rss(); errs <- 0
for (i in 1:n) errs <- errs + tryCatch(identical(round1(), "no error"), error = function(e) TRUE)
f1 <- fds(); m1 <- rss()
if (mode == "fail") { setup(); CASTIE:::closeGenoFile(fmt); CASTIE:::closeGenoFile(fmt) }
cat(sprintf("RESULT fd %d -> %d  rss %+.1f MB  unexpected %d\n", f0, f1, m1 - m0, errs))'
for fmt in plink bgen vcf; do for mode in replace close fail; do
  out=$("$B/castie_dev.sh" run "$tmp" Rscript -e "$r" $fmt $mode "$D" "$tmp" "${ROUNDS:-200}" 2>&1); rc=$?
  res=$(grep '^RESULT' <<<"$out" | sed 's/^RESULT //')
  [[ -z $res ]] && res="R died: $(grep -o 'Segmentation fault\|Abort trap\|Bus error' <<<"$out" | head -1)"
  ((rc)) && res="$res (exit $rc)"
  if ((rc == 0)) && [[ $res =~ fd\ ([0-9]+)\ -\>\ ([0-9]+)\ +rss\ ([-+0-9.]+)\ MB\ +unexpected\ 0$ ]] &&
     (( BASH_REMATCH[1] == BASH_REMATCH[2] )) && awk "BEGIN{exit !(${BASH_REMATCH[3]} < 5)}"; then s=ok; else s=FAIL; bad=1; fi
  printf '%-4s %-6s %-8s %s\n' "$s" $fmt $mode "$res"
done; done
rm -rf "$tmp"
echo "commit $(cat "${DEV:-$B/dev}/COMMIT"): $( ((bad)) && echo FAIL || echo all ok )"
exit $bad
