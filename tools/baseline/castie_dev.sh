#!/usr/bin/env bash
# Build a CASTIE commit into a dev library and run commands against it in the repo's pixi environment (native).
#
#   castie_dev.sh install <commit> [repo]     # clean build: git archive <commit> into $DEV/app, R CMD INSTALL into $DEV/lib
#   castie_dev.sh run <dir> <cmd...>          # run cmd in <dir> with the dev package and that commit's extdata scripts
#
# Always a clean build: src/Makevars tracks no header dependencies, so stale objects could hide a header change.
# The pixi environment is the one of $REPO (default ~/GitHub/CASTIE), which must have run `pixi install`.
set -euo pipefail
DEV=${DEV:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/dev}
REPO=${REPO:-$HOME/GitHub/CASTIE}
# R_LIBS_USER also set here: a REPO checkout whose activate.sh predates that setting would load the personal library
px() { pixi run --manifest-path "$REPO/pixi.toml" --frozen -- env TZ=UTC OMP_NUM_THREADS=1 R_LIBS_USER=/nonexistent "$@"; }
mode=${1:?install|run}; shift

if [[ $mode == install ]]; then
  commit=${1:?commit}; src=${2:-$REPO}
  rm -rf "$DEV/app" "$DEV/lib"; mkdir -p "$DEV/app" "$DEV/lib"
  git -C "$src" archive "$commit" DESCRIPTION NAMESPACE R src man extdata | tar -x -C "$DEV/app"
  chmod +x "$DEV"/app/extdata/*.{R,py}  # the repo keeps them 644
  ln -sfn "$REPO/.pixi" "$DEV/app/.pixi"  # src/Makevars includes ../.pixi/envs/default/include
  (cd "$DEV/app" && MAKEFLAGS=-j8 px R CMD INSTALL --no-docs --no-multiarch -l "$DEV/lib" . 2>&1 | tail -3)
  [[ -d $DEV/lib/CASTIE ]] || { echo "install of $commit failed" >&2; exit 1; }
  git -C "$src" rev-parse "$commit" > "$DEV/COMMIT"
  echo "installed $(cat "$DEV/COMMIT") into $DEV/lib"
else
  dir=${1:?dir}; shift
  # without this, R would load whatever CASTIE the pixi environment has
  [[ -d $DEV/lib/CASTIE ]] || { echo "no dev build in $DEV/lib: run castie_dev.sh install first" >&2; exit 1; }
  # the dev extdata goes first on PATH, ahead of the repo extdata that pixi's activation adds
  cd "$dir" && px R_LIBS="$DEV/lib" bash -c 'export PATH="$0:$PATH"; exec "$@"' "$DEV/app/extdata" "$@"
fi
