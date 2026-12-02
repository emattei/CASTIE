# Coding standards

Read during review. Each rule is a judgement call; formatting and line length belong to the lint workflow
(`.github/workflows/lint.yaml`: styler, then lintr at 120 columns).

- **One concern per PR.** A fix, a refactor or a rename each gets its own PR, small enough to review in one sitting.
- **Minimal diff.** Change the fewest lines that fully fix the problem; leave neighbouring code as it is.
- **Match the surrounding style.** New code reads like the code around it: naming, layout, idioms, error handling.
- **One-line comments.** A comment states the why the code cannot show, in one line. Rationale, evidence and
  validation go in the PR description.
- **Stable R interface.** Exported Rcpp function names and parameters stay as they are (`R/RcppExports.R` and
  `src/RcppExports.cpp` unchanged), so existing R callers keep working.
- **Same results.** A change that is not meant to alter output leaves the valid-input baseline identical
  (`tools/baseline/`); one that is says which outputs change and why.
