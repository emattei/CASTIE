# Valid-input baseline (ticket 01)

Reference outputs from fork `main` at **2cb4775f55b20d363d15b96e3cb449b4ce0a539f** (merge of #23), built and
run natively (osx-arm64) in CASTIE's pixi environment, except `traits/` (ticket 25), whose `ref` is built
from the ticket 32 merge (#52), which added the Firth case (#53 added `count_nb` and no package code); 2cb4775 also misreads its conditional run (see that case). Every later
ticket in this feature checks that valid inputs still give these outputs.

The scripts live in `tools/baseline/`; inputs, `ref`s, builds and outputs live beside them in a git-ignored working
copy (`.scratch/cpp-safety-reorganization/baseline/`), where each script is a symlink to its tracked file. The
scripts find their data through `dirname "$0"`, so run them through the symlinks. On a fresh clone, make the inputs
(`tut/convert.sh`, `traits/make_pheno.sh`, the fixture generators) and the `ref`s (below) first.

## Check a change

```sh
./check.sh <commit> [name]            # clean build, run tut/, traits/ and chr22/ into <case>/<name>, compare with ref
./check.sh "$(git stash create)"      # uncommitted tracked changes
```

`check.sh` exits 1 on any difference and lists each differing, missing or extra file. It takes about 6 min (a
30 s build, 10 s of tutorial, 15 s of traits, about 5.5 min of chr22). A build that fails to compile stops it:
`castie_dev.sh install` exits 1, and `run` refuses an empty dev library instead of loading whatever CASTIE the
pixi environment has. `git stash create` prints nothing on a clean tree, so the commit is then missing.

**Proof the check works**: `./check.sh 2cb4775` (a fresh clean native build, compared with `ref`) gave
identical on all 13 tutorial and 111 chr22 files (`check_2cb4775.out`). It used 7 min of CPU but took 53 min of
wall time because the Mac was left unattended. `./check.sh 586109e` gave identical on the 13 tutorial, 10 traits
and 111 chr22 files (`check_25_586109e.out`). A commit before 59a96e4 (2cb4775 included) now reports
`DIFF ./count_condition` in traits: that is the ticket 19 bug, not a regression.

## Defect checks (`defects/`)

One script per safety ticket, run against the build `castie_dev.sh install` last made. To run checks in parallel,
give each its own build: `DEV=$PWD/dev04 ./check.sh <sha> <name>` then `DEV=$PWD/dev04 defects/<script>`. Every
script must use `${DEV:-$B/dev}`, never a hard-coded `dev/`. Each `<ticket>_*_<commit>.out` file
keeps a run as evidence.

**Red, then green.** A defect case counts only once it has gone red on a commit with the bug and green on the fix.
Its header names both commits, each on `main`.

- `02_genotype_index.sh`: malformed genotype indices give an R error and delete no file (ticket 02).
- `03_genotype_reader_lifecycle.sh`: 200 rounds of PLINK/BGEN/VCF reader setup, setup+close and failed setup keep
  open file descriptors flat, RSS under +5 MB and R alive (ticket 03).
- `04_vcf_reads.sh`: an unreadable VCF, a missing vcfField or FORMAT field, or a multiallelic or no-ALT
  record gives an R error, no stale or invented rows (ticket 04).
- `05_bgen_plink_reads.sh`: an unreadable, truncated or malformed PLINK/BGEN file, or an unsupported BGEN
  compression, layout or record (fixtures in `defects/fixtures/05`), gives an R error and leaves R usable (ticket 05).
- `06_cct.sh`: `CCT_cpp` gives an R error for NaN, NA or out-of-range p-values, NA for no p-values and the
  e7c076d value for valid ones; a burden-only region with no burden test writes an NA `Cauchy` row (ticket 06).
- `07_null_model_genotype_buffers.sh`: repeated null-model genotype setup (no GRM, GRM, a stopped fit, a second
  `setgeno`) and repeated tutorial and chr22 step 1 fits leave no leaked bytes (macOS `leaks`) (ticket 07).
- `09_staged_output.sh`: a step 2 run that fails, is killed or cannot write (marker PLINK/VCF, region, Parquet, LD)
  leaves the old results byte-identical; a resume with `--is_overwrite_output=FALSE` equals an uninterrupted run; no
  `*.partial`, `*_temp` or `.bin` file is left after success (ticket 09).
- `15_marker_restart.sh`: a PLINK/BGEN/VCF marker run stopped after k of 4 chunks (R error or SIGKILL) and
  resumed with `--is_overwrite_output=FALSE` runs only the chunks left and equals an uninterrupted run, output and
  `.index`; rerunning a finished run changes nothing (ticket 15).
- `16_region_streams.sh`: two region runs (SKAT-O, and BURDEN, which fails after writing) in one R process each
  write only their own files, complete when the run returns; SKAT-O equals `tut/ref` (ticket 16).
- `17_fast_test_single_in_group.sh`: SKAT-O region runs with `--is_fastTest=TRUE` write every single-variant row
  of fast-off, differing only where the fast p-value is at or above the cutoff; byte-equal at cutoff 1 (ticket 17).
- `18_ld_stream.sh`: after a failed LD-matrix run, a valid one in the same R process writes its own
  `marker_info.txt`; LD outputs equal the old-build run in `defects/fixtures/18/a300796`; a second open over a
  still-open stream writes its own file (ticket 18).
- `19_plink_seek.sh`: a PLINK region run whose later genes repeat the first `.bim` marker or list markers in
  decreasing order succeeds and gives the first gene's results (ticket 19).
- `20_region_rows_per_chunk.sh`: SKAT-O and BURDEN region runs with 4 genes in one chunk write every gene's rows,
  equal to a run with one gene per chunk (ticket 20).
- `21_region_ld_restart.sh`: SKAT-O region and LD-matrix runs (4 genes, 1 or 2 per chunk) stopped at a gene by an
  R error or SIGKILL, including inside a chunk, resume with `--is_overwrite_output=FALSE` to the bytes of an
  uninterrupted run; rerunning the finished run changes nothing (ticket 21).
- `22_vcf_region_without_markers.sh`: VCF region and LD-matrix runs with a gene absent from the VCF (first, 2nd or
  last; 1, 2 or 5 genes per chunk) write the same files as the run without it, and index every gene (ticket 22).

## How it is built and run

- **Environment**: the pixi environment of `~/GitHub/CASTIE` (`REPO=` to change). It needs `osx-arm64` in
  `pixi.toml`'s platforms (branch `chore/pixi-osx-arm64`) and `pixi install`. `castie_dev.sh` runs with
  `TZ=UTC`, `OMP_NUM_THREADS=1` and `R_LIBS_USER=/nonexistent`. That last one matters: a CRAN R 4.5 personal
  library (`~/Library/R/arm64/4.5/library`) otherwise comes first, and its Rcpp and other compiled packages crash
  pixi's R on load.
- **Build** (`castie_dev.sh install <commit>`): `git archive <commit>` of DESCRIPTION, NAMESPACE, R, src, man and
  extdata into an empty `dev/app`, then `R CMD INSTALL` into `dev/lib`. It is always a clean build, because
  `src/Makevars` tracks no header dependencies and stale objects can hide a header change.
- **Run** (`castie_dev.sh run <dir> <cmd>`): runs in `<dir>` with `R_LIBS=dev/lib`, and the commit's `extdata/`
  scripts come first on `PATH`.
- **Compare** (`compare.sh <run> <ref>`): byte comparison of every file, except `*.log` and `batch.tsv`. Step 1
  reports drop their `Date` line and mask the run directory name. The step12 `results` file drops its seconds
  column.
- **Rebuild the baseline** (only on purpose): `castie_dev.sh install 2cb4775`, then
  `REBASE=1 tut/run.sh ref` (and `chr22/run.sh` likewise); for `traits/`, `castie_dev.sh install "$(git log -1 --format=%h --grep='(#52)' main)"` then
  `REBASE=1 traits/run.sh ref`.

## Cases

### Tutorial (`tut/`)

The `tutorial/data` files (simulated, tracked in git) are copied to `tut/data`. `tut/convert.sh` regenerates the
derived inputs:

- plink2 runs from a throwaway pixi environment (`pixi exec --spec plink2 -c bioconda -c conda-forge`).
- `genotypes.vcf.gz`: `--export vcf bgz id-paste=iid`, which writes the GT field only.
- `genotypes_ds.vcf.gz`: the same export with `vcf-dosage=DS-force`, which adds the DS field. Step 2 reads DS by
  default.
- `genotypes.bgen`: `--export bgen-1.2 bits=8 id-paste=iid`, with an Oxford `.sample` file.
- The VCFs are indexed with `tabix -C` from the pixi environment (htslib). Step 2 rejects a `.tbi` index ("it must be ….csi").
- The BGEN is indexed with `bgenix`. It has no osx-arm64 build, so it runs as `pixi exec --platform osx-64`
  under Rosetta.
- `gene_1_group.txt` is the region-path group file: one gene, all 200 markers, annotation `lof`.

`tut/run.sh <name>` runs these steps, with the settings of `tutorial/run_tutorial_in_container.sh`:

| Output | Step | Input | Path |
|---|---|---|---|
| `gene_1.rda`, `gene_1.varianceRatio.txt` | 1 | PLINK (`grm_variants`) | null model |
| `gene_1_cis_plink` (+ `.index`) | 2 | PLINK | marker |
| `gene_1_cis_vcf` | 2 | VCF, `--vcfField=GT` | marker |
| `gene_1_cis_vcf_ds` | 2 | VCF, `--vcfField=DS` | marker |
| `gene_1_cis_bgen` | 2 | BGEN, `--sampleFile`, default `--AlleleOrder=alt-first` | marker |
| `gene_1_region_plink` (+ `.singleAssoc.txt`) | 2 | PLINK + `--groupFile`, `--is_single_in_groupTest=TRUE` | region |

The format results were sanity-checked against each other, not only for determinism. All four marker outputs
have 200 markers, and they agree on MarkerID, Allele2, AF, BETA, p, the GxE betas, the GxE p-values and the CCT
column. The VCF GT and DS outputs are byte-identical.

The BGEN case needs the default `alt-first`. With `ref-first`, every allele is swapped and every BETA changes
sign, because plink2 writes BGEN with REF last.

### Trait types and conditioning (`traits/`, ticket 25)

The tutorial PLINK genotypes (`tut/data`) with phenotypes derived from the tutorial's `gene_1` counts by
`traits/make_pheno.sh`: `gene_1_bin` = `gene_1 >= 3` (the median; 125 cases, 75 controls) and
`gene_1_q` = `log(1 + gene_1)`. `gene_1` is Poisson, so `count_nb` gets its own `phenotypes_nb.tsv`: `gene_1_nb`
drawn as NB(size 2) with a donor effect (seed 31). Step 1 and step 2 settings are those of `tut/run.sh`.

| Output | Step | Trait | Path, and how the output shows it |
|---|---|---|---|
| `binary.rda`, `binary.varianceRatio.txt` | 1 | `binary` (`gene_1_bin`) | binary null model; the log prints `traitType "binary"` |
| `binary` (+ `.index`) | 2 | binary | marker; `AF_case`, `AF_ctrl`, `N_case` (125) and `N_ctrl` (75) columns, over cells |
| `binary_firth` (+ `.index`) | 2 | binary, `--is_Firth_beta=TRUE --pCutoffforFirth=0.1` | Firth; equals `binary` except `BETA` and `SE` on the 19 rows with `p.value` <= 0.1. with the cutoff at 1, rs1's Firth beta matched `logistf` (ticket 32) |
| `quantitative.rda`, `.varianceRatio.txt` | 1 | `quantitative` (`gene_1_q`) | quantitative null model |
| `quantitative` (+ `.index`) | 2 | quantitative | marker; the header has no `p.value.NA` or `Is.SPA` column (count has both) |
| `count.rda`, `count.varianceRatio.txt` | 1 | `count` (`gene_1`) | same model as `tut/ref/gene_1.rda`, byte for byte |
| `count_condition` (+ `.index`) | 2 | count, `--condition=rs10` | conditional; `BETA_c` … `p.value.NA_c` columns, all 200 rows non-NA, and rs10 (tut's top marker, p = 2.2e-5) conditioned on itself has `p.value_c = 1`. rs10's own `Tstat_c`, `var_c` and `SE_c` are rounding noise (about 1e-14, so `SE_c` about 3e6): a DIFF only there is not a regression |
| `count_nb.rda`, `count_nb.varianceRatio.txt` | 1 | `count_nb` (`gene_1_nb`), covariates `X1,X2`, no dynamic covariates | NB null model; the theta loop converges at 2.26 (`fam$theta` in the log). Before ticket 37 the `.rda` kept the fit's frame, timings included, and was deleted after step 2 |
| `count_nb` (+ `.index`) | 2 | count_nb | marker; no `p.value.NA` or `Is.SPA` (the NB model is saved as `quantitative`) and no GxE columns (no dynamic covariates) |

`traits/gaps.sh <name>` runs the cases that cannot be stored (see "Gaps"); `gaps_586109e.out` is its output from
before ticket 30, so it still lists binary step 2.

**Why the `ref` is not from 2cb4775.** At 2cb4775 the conditional run's first row, rs1, carries rs11's genotypes
(AC 61, AF 0.7625 instead of 72, 0.9). Step 2 reads the conditioning marker rs10 first, and the PLINK reader then
read the next marker on instead of seeking back to marker 0. 59a96e4 (#35, ticket 19) fixes it: built at
`59a96e4^` the row is rs11's, at 59a96e4 it is rs1's and matches `tut/ref`. The other 9 files are identical at
2cb4775 and 586109e. The ref was rebuilt at the ticket 30 fix to add binary step 2 (`binary`, `binary.index`); the
other 10 files are byte-identical to the 586109e ref. It was rebuilt again at the ticket 32 fix (#52) to add
`binary_firth`, and at the ticket 31 baseline (#53) to add `count_nb`; each time the older files are byte-identical.

### chr22 (`chr22/`)

A 22-gene step 1 + step 2 task on private donor genotypes. Its scripts and inputs stay out of git; `check.sh`
expects it: without it, run `tut/run.sh` and `traits/run.sh` and their `compare.sh` lines by hand. Defect 07
also reads its GRM set.

## Analysis paths reached

- **Marker**: reached by every tutorial format.
- **Region (group test)**: reached by one tutorial run (PLINK, a single `lof` group, `--is_single_in_groupTest=TRUE`).
- **Trait types**: `count` everywhere in `tut/` and `chr22/`; `traits/` adds a `quantitative` step 1 and step 2,
  a `binary` step 1 and step 2 (marker), and a `count_nb` step 1 and step 2 (marker, no dynamic covariates).
  Binary region tests are a **gap**, and `count_nb` with dynamic covariates is refused (below).
- **Conditional analysis** (`--condition`): reached by `traits/count_condition` (PLINK, marker, one conditioning
  marker).
- **Firth correction**: reached by `traits/binary_firth` (marker test).
- **LD matrix**: **gap**. `generate_LDMat_forMataRegion()` (R/SAIGE_SPATest_Region_LDMat.R) has no caller in
  `extdata/`, so the step 2 script cannot reach it. It can only be called from R directly.

## Gaps (what this baseline does not cover)

- **LD matrix**: not reachable from step 2 (see above).
- **Binary region test**: fails on repeated measures at the first marker (`dot(): objects must have the same number
  of elements`): the region code mixes per-donor and per-cell vectors. Ticket 35.
- **Binary step 1 with one cell per donor**: writes an empty variance-ratio file ("Fit failed: argument is not a
  matrix"; a one-off probe on 586109e, not kept). Ticket 36.
- **`count_nb` with dynamic covariates**: step 1 stops before any fit ("does not support
  --dynamicCovarColList"). It used to segfault in `getAIScore_multiV`: `glmmkin.ai_PCG_Rcpp_multiV_NB` fits its
  Gaussian start with the plain multiV fit, while `tau` counts the dynamic-covariate components. `traits/gaps.sh`
  prints the stop. Ticket 31. Without dynamic covariates on the Poisson `gene_1`, theta is not identified: at
  `--tol=0.00001` the theta loop runs to `maxiter` (500 rounds, 26 min); hence `gene_1_nb`.
- **Conditioning**: one marker, PLINK, marker test only; not region tests or `--weights_for_condition`.
- **Step 1 genotype formats**: step 1 reads PLINK only (`--plinkFile`/`--bedFile`), so VCF and BGEN are step 2
  cases only. All formats share one null model.
- **Region path**: covered on PLINK only, with one gene, one annotation and SKAT-O off (`Pvalue_SKATO` is NA).
- **SAV format**: not covered. plink2 cannot export it.
- **Settings left at one value**: `--output_format=txt` (step 2 defaults to parquet), `--LOCO=FALSE`, no sparse
  GRM, the default GxE conditioning (`model`, engine `donor`), and BGEN with an Oxford `.sample` file rather than
  IDs read from the BGEN itself.
- **Hard calls only**: the tutorial genotypes are hard calls, so VCF DS and BGEN probabilities are whole numbers.
  Fractional dosages are not exercised.

## Determinism

Each case has been run more than once natively, and `compare.sh` found **no difference**. That includes the
null-model `.rda` files and the variance-ratio files, byte for byte.

- Tutorial: 13 files.
- traits: 18 files (4 `.rda`, 4 variance ratios, 5 step 2 outputs and their indexes), `count_nb.rda` run twice at the
  ticket 37 fix, the other 17 twice at the ticket 31 baseline; the 14 older files also twice at the ticket 32 fix, the 12 older files also twice at the ticket 30 fix, and the 10 oldest twice at 2cb4775 and at 586109e.
- chr22: 111 files (22 `.rda`, 22 variance ratios, 22 step 1 reports, 44 step 2 outputs and indexes, `results`).

The only fields that differ between runs are the ones `compare.sh` removes or skips: the `Date` line in step 1
reports, the seconds column in `results`, and the logs, which hold timings.
