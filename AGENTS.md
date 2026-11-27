# riskbench — agent rules (binding for Claude Code)

- Work only inside this folder (`riskbench/`). You may read the parent
  package (ucitsfolio) for style; never modify anything outside this
  folder.
- DESIGN.md is the specification. If code and DESIGN.md disagree,
  DESIGN.md wins; if DESIGN.md is ambiguous, stop and report — do not
  choose silently.
- Read-only: `DESIGN.md`, `AGENTS.md`, `tests/testthat/fixtures/`,
  `tools/`. Never edit, regenerate or “fix” fixtures to make a test
  pass.
- One milestone per task; stop at its DONE line. Do not start the next
  milestone.
- Never commit, push, add remotes or rewrite git history: Alberto
  commits after review.
- Imports: `stats` only (M4 adds `quadprog`). Suggests:
  `testthat (>= 3.0.0)`, `jsonlite` (M6 adds `knitr`, `rmarkdown` with
  the vignette). Nothing else.
- No network in code, tests, examples or vignettes. Synthetic data only.
- roxygen2 docs (markdown) with a runnable example for every export;
  snake_case; no global state; base R style like the parent package.
- Input validation: informative `stop(..., call. = FALSE)` messages;
  tests cover each error.
- Mutation check: record `shasum -a 256` of every file you will mutate;
  apply one mutant at a time; run the milestone’s tests; record
  KILLED/SURVIVED; restore; at the end verify the shasums equal the
  recorded ones.
- Before finishing:
  `_R_CHECK_SYSTEM_CLOCK_=0 Rscript -e 'devtools::document(); devtools::test(); devtools::check(document = FALSE, error_on = "warning")'`
- Final report (exact sections): FILES (`git status --porcelain`), TESTS
  (counts), CHECK (errors/warnings/notes, each note quoted), MUTANTS
  (table), SHASUMS (before/after), DECISIONS, NOT DONE. Max 40 lines.
