# Paper replication

Install the package from this checkout before running the replication script.
Both the script and the paper require the calendar calibration correction in
[#64](https://github.com/keaven/gsDesignNB/issues/64). From the package root, run

```sh
R CMD INSTALL .
Rscript data-raw/reproduce-paper.R
quarto render paper/gsDesignNB-paper.qmd --to quarto-journals/jss-pdf
```

The script writes the worked-design summary and boundaries, the Jensen-correction
table, and the two 50-replicate workflow examples to `paper/replication-output/`.
The SSR example is run after the group sequential example because it uses the
planning objects defined by that workflow. The script checks the two timing
constructors against each other and recomputes the cumulative probability of
efficacy under the null, ignoring nonbinding futility. It checks that the worked
design rounds to 326 participants and that the 4, 8 and 12 month workflow rounds
to 198 participants with a second efficacy boundary of 2.2307.

## Simulation results and calendar calibration

The standalone group sequential vignette uses 3,600 replicates at the corrected
N of 378. The 90-scenario SSR summary and the partial monitoring study in the
paper describe earlier plans. The SSR simulations used N = 312. The same
specification now gives N = 310. New runs evaluate the corrected plans and
will differ from the archived tables. The original summaries remain available
in [the historical revision](https://github.com/keaven/gsDesignNB/tree/5eab03e6d1d0fc0dd3aa3d53fb717b7194292806/inst/extdata).

Regenerate these studies separately from package checks. The production
commands can take hours and replace the corresponding summaries. Run the
standalone simulation before the strategy study because its design supplies
the futility scenario. The strategy checkpoints track the calendar code,
sample-size code and simulation archive as well as the monitoring code.

```sh
Rscript data-raw/generate_gs_simulation_data.R
Rscript data-raw/gs_strategy_study.R --production --workers=8
Rscript data-raw/summarize_paper_studies.R
GSDESIGNNB_PRODUCTION_SSR=true Rscript data-raw/generate_ssr_score_outputs.R
GSDESIGNNB_SAVE_SSR_OUTPUTS=true Rscript -e 'litedown::fuse("vignettes/ssr-simulation-study.Rmd", output = "vignettes/ssr-simulation-study.html")'
```

## Planned information study

The planned-calendar-time information validation study is separate from the
lightweight reproduction and routine tests. Run a small workflow check with:

```sh
Rscript data-raw/gs_validation_study.R --debug
```

Run the production study explicitly with:

```sh
Rscript data-raw/gs_validation_study.R --production
```

The production run uses 20,000 null and 5,000 alternative replicates per
scenario and timing method. At every planned analysis date it compares mean
simulated information with expected information under the generating rates,
dispersion, accrual, dropout, and follow-up. Under the design alternative,
this expectation equals the design's planned information; under null rates,
the expectation is recomputed rather than assuming the alternative's target.
All replicates contribute at every date, without boundary-based stopping.
The summary reports each ML and MoM estimator separately, Monte Carlo standard
errors and intervals for its mean, and counts of finite and failed estimates.
It does not assess boundary crossings, Type I error, or power.

The script writes `information-summary.csv`, `gs-information-validation.rds`,
and `session-info.txt` to `paper/gs-validation-results/` by default. Set
`--output-dir=/path/to/output` to choose another location. Each completed
scenario cell is saved under `cells/` in the output directory; rerunning the
same command reuses those cells and runs only the missing ones, so an
interrupted run can be resumed. Information-only cells use the prefix
`information-v2__` to exclude runs made with the earlier calendar sizing rule.

To use another output location:

```sh
Rscript data-raw/reproduce-paper.R --output-dir=/path/to/output
```

The manuscript's long Monte Carlo studies are supplied as versioned RDS caches
in `inst/extdata/`; the default script verifies their presence and records the
commands that regenerate them. Those commands are deliberately not run by
default because the production studies use up to 20,000 replicates per scenario.
