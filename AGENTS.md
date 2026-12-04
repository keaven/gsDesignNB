# AGENTS.md

## Project overview

`gsDesignNB` is an R package for designing and simulating clinical trials with negative binomial outcomes (recurrent events). It integrates with the `gsDesign` package to support group sequential designs.

## Architecture & key components

- **Core logic (`R/`)**:
  - `sample_size_nbinom.R`: Fixed design sample size calculations (`test_type = "wald"` or `"score"`).
  - `mutze_test.R`: Wald and score tests for NB treatment effect.
  - `sim_gs_nbinom.R`: Group sequential design simulations.
  - `nb_sim.R`: Underlying data generation for simulations.
- **Data handling**: Uses `data.table` for high-performance data manipulation in simulations.
- **Parallelism**: Use `future::multicore` (forking) on macOS/Linux for `devtools::load_all()` compatibility; `future::multisession` on Windows.
- **Integration**: Re-exports `gsDesign` functions (`reexport-gsDesign.R`) to extend its functionality seamlessly.

## Development workflow

- **Package management**: Standard R package structure.
- **Build & reload**: Use `devtools::load_all()` for interactive development.
- **Testing**: Run tests with `testit::test_pkg()` (or `Rscript tests/test-all.R`).
- **Documentation**: Generate documentation with `devtools::document()`. The site is built with `litedown::pkg_site()` into `site/`; use `xfun::serve_dir("site")` for a local preview.

## Vignettes

- Use litedown, not knitr or rmarkdown. Set `knit: litedown:::knit` in the YAML header and include `%\VignetteIndexEntry{...}`, `%\VignetteEngine{litedown::vignette}`, and `%\VignetteEncoding{UTF-8}` in `vignette`. Configure chunk defaults with `litedown::reactor()`.
- Add each new vignette's filename stem to an appropriate `site.articles` group in `site/_litedown.yml`.
- Inline R uses `` `{r} expression` ``, not knitr's `` `r expression` ``.
- Write display math with the delimiters adjacent to the expression, e.g. `$$x + y$$` or:

  ```
  $$x +
  y$$
  ```

  Do not put `$$` on separate lines. Avoid a continuation line starting with `+ `, `- `, or another Markdown list marker, which can break the math.
- Use `lt` or litedown's data-frame rendering for tables, not `knitr::kable()`. Leave `lt` tables as visible top-level expressions: `print()` inside a loop or conditional does not invoke litedown's table renderer. Split conditional tables into chunks with `eval=...`; use visible `litedown::raw_text()` expressions for conditional Markdown.
- Declare a bibliography in YAML when citations are used; omit a manual `References` heading because litedown adds it. Keep figure options such as `fig.width`, `fig.height`, and `fig.cap` in litedown chunks.

## Coding standards & patterns

- **Style**: Follows the [tidyverse style guide](https://style.tidyverse.org/).
- **Data manipulation**:
  - Prefer `data.table` syntax (`dt[i, j, by]`) inside internal functions for performance, especially in simulation loops.
  - Use `utils::globalVariables()` in `R/globals.R` to handle `data.table` non-standard evaluation warnings.
- **Documentation**: Use `roxygen2` with Markdown support.
  - Include `@examples` that are runnable.
  - Use `@importFrom` to manage dependencies explicitly.
- **Error handling**: Validate inputs early in exported functions (e.g., check for positive rates, valid probabilities).
- **NEWS.md**: The first section is always the dev version; add news items for dev changes there (do not create a new section or edit released sections). Write each news item as a single line. Do not hard-wrap items at a fixed column; no continuation lines. End each item with the issue or PR number it relates to, e.g. `(#53)`.

## Testing guidelines

- **Framework**: Uses `testit` (`assert()` with `()` checks, `has_error()`, `%==%`).
- **Structure**: Tests are located in `tests/testit/` and prefixed with `test-`.
- **Best practices**:
  - Test against known theoretical results (e.g., Poisson limit when dispersion is 0).
  - Verify S3 class structures and return types.
  - Use `has_error()` to verify input validation.
  - Example: See `tests/testit/test-sample_size_nbinom.R` for testing calculation logic.

## Common tasks

- **Adding a new simulation feature**:
  1. Update `nb_sim.R` or `nb_sim_seasonal.R` to generate the new data structure.
  2. Update `sim_gs_nbinom.R` to handle the new data in the simulation loop.
  3. Add a test case in `tests/testit/`.
- **Modifying sample size logic**:
  1. Edit `sample_size_nbinom.R`.
  2. Verify against published literature examples if possible (referenced in documentation).
