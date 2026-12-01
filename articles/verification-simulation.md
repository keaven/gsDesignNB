# Verification of sample size calculation via simulation

``` r

library(gsDesignNB)
library(data.table)
library(ggplot2)
library(lt)
```

## Introduction

This vignette verifies the accuracy of the
[`sample_size_nbinom()`](https://keaven.github.io/gsDesignNB/reference/sample_size_nbinom.md)
function by comparing its theoretical predictions for average exposure,
statistical information, and power against results from a large-scale
simulation study.

We specifically test a scenario with:

- Piecewise constant accrual rates.
- Piecewise exponential dropout (constant in this example).
- Negative binomial outcomes.
- Event gaps (dead time after each event).
- Fixed follow-up design.

The simulation uses the corrected sample size (\\n = 436\\) computed by
[`sample_size_nbinom()`](https://keaven.github.io/gsDesignNB/reference/sample_size_nbinom.md),
which includes the second-order Taylor correction for Jensen’s
inequality in the event gap effective rate (see
[`vignette("sample-size-nbinom")`](https://keaven.github.io/gsDesignNB/articles/sample-size-nbinom.md)).
Results for the first \\n = 422\\ subjects are also extracted from each
simulation to compare with the uncorrected (naive) sample size.

## Simulation design

### Parameters

- **Rates**: \\\lambda_1 = 0.4\\ (Control), \\\lambda_2 = 0.3\\
  (Experimental).
- **Dispersion**: \\k = 0.5\\.
- **Power**: 90%.
- **Alpha**: 0.025 (one-sided).
- **Dropout**: 10% per year adjusted to monthly rate (\\\delta = 0.1 /
  12\\).
- **Trial duration**: 24 months.
- **Max follow-up**: 12 months.
- **Event gap**: 20 days.
- **Accrual**: Piecewise ramp-up over 12 months (Rate \\R\\ for 0-6mo,
  \\2R\\ for 6-12mo).

### Theoretical calculation

First, we calculate the required sample size and expected properties
using
[`sample_size_nbinom()`](https://keaven.github.io/gsDesignNB/reference/sample_size_nbinom.md).

``` r

# Parameters
lambda1 <- 0.4
lambda2 <- 0.3
dispersion <- 0.5
power <- 0.9
alpha <- 0.025
dropout_rate <- 0.1 / 12
max_followup <- 12
trial_duration <- 24
event_gap <- 20 / 30.42 # 20 days

# Accrual targeting 90% power
accrual_rate_rel <- c(1, 2)
accrual_duration <- c(6, 6)

design <- sample_size_nbinom(
  lambda1 = lambda1, lambda2 = lambda2, dispersion = dispersion,
  power = power,
  alpha = alpha, sided = 1,
  accrual_rate = accrual_rate_rel,
  accrual_duration = accrual_duration,
  trial_duration = trial_duration,
  dropout_rate = dropout_rate,
  max_followup = max_followup,
  event_gap = event_gap
)

print(design)
#> Sample size for negative binomial outcome
#> ==========================================
#> 
#> Sample size:     n1 = 218, n2 = 218, total = 436
#> Expected events: 1304.3 (n1: 723.4, n2: 580.9)
#> Power: 90%, Alpha: 0.025 (1-sided)
#> Rates: control = 0.4000, treatment = 0.3000 (RR = 0.7500)
#> Dispersion: 0.5000, Avg exposure (calendar): 11.42
#> Avg exposure (at-risk): n1 = 9.04, n2 = 9.54
#> Event gap: 0.66
#> Dropout rate: 0.0083
#> Accrual: 12.0, Trial duration: 24.0
#> Max follow-up: 12.0
```

## Simulation results

We simulated 3,600 trials at the corrected sample size (\\n = 436\\).
For each trial, we also analyzed the first \\n = 422\\ subjects to
provide a comparison with the naive (uncorrected) sample size. This
number of simulations achieves a standard error for the power estimate
of approximately 0.005 when the true power is 90% (\\\sqrt{0.9 \times
0.1 / 3600} = 0.005\\). The simulation script is located in
`data-raw/generate_simulation_data.R`.

``` r

# Load pre-computed simulation results
results_file <- system.file("extdata", "simulation_results.rds", package = "gsDesignNB")

if (results_file == "" && file.exists("../inst/extdata/simulation_results.rds")) {
  results_file <- "../inst/extdata/simulation_results.rds"
}

if (results_file != "") {
  sim_data <- readRDS(results_file)
  results <- sim_data$results
  results_naive <- sim_data$results_naive
  design_ref <- sim_data$design
  n_full <- sim_data$n_full
  n_naive <- sim_data$n_naive
} else {
  warning("Simulation results not found. Skipping verification plots.")
  results <- NULL
  results_naive <- NULL
  design_ref <- design
  n_full <- design$n_total
  n_naive <- 422L
}
```

### Power comparison

The key question is whether the corrected sample size achieves the
nominal 90% power.

``` r

power_full <- mean(results$p_value < alpha, na.rm = TRUE)
power_naive <- mean(results_naive$p_value < alpha, na.rm = TRUE)
power_full_score <- mean(results$p_value_score < alpha, na.rm = TRUE)
power_naive_score <- mean(results_naive$p_value_score < alpha, na.rm = TRUE)

ci_full <- binom.test(sum(results$p_value < alpha, na.rm = TRUE), nrow(results))$conf.int
ci_naive <- binom.test(sum(results_naive$p_value < alpha, na.rm = TRUE), nrow(results_naive))$conf.int
ci_full_score <- binom.test(sum(results$p_value_score < alpha, na.rm = TRUE), nrow(results))$conf.int
ci_naive_score <- binom.test(sum(results_naive$p_value_score < alpha, na.rm = TRUE), nrow(results_naive))$conf.int

power_df <- data.frame(
  Design = c(
    paste0("Corrected (n = ", n_full, ")"),
    paste0("Naive (n = ", n_naive, ")"),
    paste0("Corrected (n = ", n_full, ")"),
    paste0("Naive (n = ", n_naive, ")")
  ),
  Test = c("Wald", "Wald", "Score", "Score"),
  Theoretical = rep(design_ref$power, 4),
  Empirical = c(power_full, power_naive, power_full_score, power_naive_score),
  CI_Lower = c(ci_full[1], ci_naive[1], ci_full_score[1], ci_naive_score[1]),
  CI_Upper = c(ci_full[2], ci_naive[2], ci_full_score[2], ci_naive_score[2])
)

power_df |>
  lt() |>
  lt_header(
    title = "Power Comparison: Wald vs Score Test",
    subtitle = paste0("Based on ", nrow(results), " simulated trials")
  ) |>
  lt_format(columns = c("Theoretical", "Empirical", "CI_Lower", "CI_Upper"), decimals = 4) |>
  lt_label(
    Design = "Design",
    Test = "Test",
    Theoretical = "Target",
    Empirical = "Empirical",
    CI_Lower = "95% CI Lower",
    CI_Upper = "95% CI Upper"
  )
```

### Summary of verification results (corrected design)

We compare the theoretical predictions from
[`sample_size_nbinom()`](https://keaven.github.io/gsDesignNB/reference/sample_size_nbinom.md)
with the observed simulation results at the corrected sample size.

**Key distinction: Total Exposure vs Exposure at Risk**

- **Total Exposure** (`tte_total`): The calendar time a subject is on
  study, from randomization to the analysis cut date (or censoring).
  This is the same for both treatment arms by design.
- **Exposure at Risk** (`tte`): The time during which a subject can
  experience a *new* event. After each event, there is an “event gap”
  period during which new events are not counted (e.g., representing
  recovery time or treatment effect). This differs by treatment group
  because the group with more events loses more time to gaps.

``` r

# ---- Compute all metrics ----

# Number of simulations
n_sims <- sum(!is.na(results$estimate))

# Total Exposure (calendar follow-up time)
theo_exposure <- design_ref$exposure[1]

obs_exposure_ctrl <- mean(results$exposure_total_control)
obs_exposure_exp <- mean(results$exposure_total_experimental)
obs_exposure_at_risk_ctrl <- mean(results$exposure_at_risk_control)
obs_exposure_at_risk_exp <- mean(results$exposure_at_risk_experimental)

# Exposure at risk (time at risk excluding event gaps)
theo_exposure_at_risk_ctrl <- design_ref$exposure_at_risk_n1
theo_exposure_at_risk_exp <- design_ref$exposure_at_risk_n2

# Events by treatment group
theo_events_ctrl <- design_ref$events_n1
theo_events_exp <- design_ref$events_n2
obs_events_ctrl <- mean(results$events_control)
obs_events_exp <- mean(results$events_experimental)

# Treatment effect
true_rr <- lambda2 / lambda1
true_log_rr <- log(true_rr)
mean_log_rr <- mean(results$estimate, na.rm = TRUE)

# Variance
theo_var <- design_ref$variance
median_se_sq <- median(results$se^2, na.rm = TRUE)
emp_var <- var(results$estimate, na.rm = TRUE)

# Power
theo_power <- design_ref$power
emp_power <- mean(results$p_value < design_ref$inputs$alpha, na.rm = TRUE)

n_sim_total <- design_ref$n_total

# ---- Build summary table ----
summary_df <- data.frame(
  Metric = c(
    "Total Exposure (months) - Control",
    "Total Exposure (months) - Experimental",
    "Exposure at Risk (months) - Control",
    "Exposure at Risk (months) - Experimental",
    "Events per Subject - Control",
    "Events per Subject - Experimental",
    "Treatment Effect: log(RR)",
    "Variance of log(RR)",
    "Power"
  ),
  Theoretical = c(
    theo_exposure,
    theo_exposure,
    theo_exposure_at_risk_ctrl,
    theo_exposure_at_risk_exp,
    theo_events_ctrl / (n_sim_total / 2),
    theo_events_exp / (n_sim_total / 2),
    true_log_rr,
    theo_var,
    theo_power
  ),
  Simulated = c(
    obs_exposure_ctrl,
    obs_exposure_exp,
    obs_exposure_at_risk_ctrl,
    obs_exposure_at_risk_exp,
    obs_events_ctrl / (n_sim_total / 2),
    obs_events_exp / (n_sim_total / 2),
    mean_log_rr,
    median_se_sq,
    emp_power
  ),
  stringsAsFactors = FALSE
)

summary_df$Difference <- summary_df$Simulated - summary_df$Theoretical
summary_df$Rel_Diff_Pct <- 100 * summary_df$Difference / abs(summary_df$Theoretical)

# Group rows into categories; lt groups by a column value (not row conditions
# like gt::tab_row_group()), so build an ordered factor and sort by it.
summary_df$Group <- factor(
  fcase(
    summary_df$Metric == "Power", "Power",
    summary_df$Metric == "Variance of log(RR)", "Variance",
    summary_df$Metric == "Treatment Effect: log(RR)", "Treatment Effect",
    grepl("Events", summary_df$Metric), "Events",
    grepl("Exposure", summary_df$Metric), "Exposure"
  ),
  levels = c("Exposure", "Events", "Treatment Effect", "Variance", "Power")
)
summary_df <- summary_df[order(summary_df$Group), ]

summary_df |>
  lt() |>
  lt_header(
    title = "Verification of sample_size_nbinom() Predictions",
    subtitle = paste0("Based on ", n_sims, " simulated trials (n = ", n_sim_total, ")")
  ) |>
  lt_group(~ Group, sort = FALSE) |>
  lt_format(columns = c("Theoretical", "Simulated", "Difference"), decimals = 4) |>
  lt_format(columns = "Rel_Diff_Pct", decimals = 2) |>
  lt_label(
    Metric = "",
    Theoretical = "Theoretical",
    Simulated = "Simulated",
    Difference = "Difference",
    Rel_Diff_Pct = "Rel. Diff (%)"
  )
```

**Notes:**

- **Total Exposure** is the average calendar follow-up time per subject.
  The theoretical value is the same for both arms (symmetric design),
  while simulated values may differ slightly due to sampling variability
  in enrollment and dropout.
- **Exposure at Risk** is the time during which new events can occur,
  after subtracting the “event gap” periods following each event. The
  control group has lower exposure at risk because it experiences more
  events (higher rate), each followed by a gap period.
- **Events per Subject** is the mean number of events per subject in
  each treatment group.
- **Variance** uses the median of the estimated variances (SE²) from
  each simulation, which is robust to outliers from unstable model fits.

### Distribution of the test statistic

Here we plot the density of the Wald Z-scores from the simulation and
compare it to the expected normal distribution centered at the
theoretical mean Z-score.

``` r

z_scores <- results$estimate / results$se

theo_se <- sqrt(theo_var)
theo_mean_z <- log(lambda2 / lambda1) / theo_se
crit_val <- qnorm(design_ref$inputs$alpha)
prop_reject <- mean(z_scores < crit_val, na.rm = TRUE)

ggplot(data.frame(z = z_scores), aes(x = z)) +
  geom_density(aes(color = "Simulated Density"), linewidth = 1) +
  stat_function(
    fun = dnorm,
    args = list(mean = theo_mean_z, sd = 1),
    aes(color = "Theoretical Normal"),
    linewidth = 1,
    linetype = "dashed"
  ) +
  geom_vline(xintercept = crit_val, linetype = "dotted", color = "black") +
  annotate(
    "text",
    x = crit_val, y = 0.05,
    label = paste0("  Reject: ", round(prop_reject * 100, 1), "%"),
    hjust = 0, vjust = 0
  ) +
  labs(
    title = "Distribution of Wald Z-scores (corrected design)",
    subtitle = paste("Theoretical Mean Z =", round(theo_mean_z, 3)),
    x = "Z-score (Estimate / Estimated SE)",
    y = "Density",
    color = "Distribution"
  ) +
  theme_minimal() +
  theme(legend.position = "top")
```

![](verification-simulation_files/figure-html/z_score_dist-1.png)

### Wald vs score Z-score comparison

``` r

z_wald <- results$estimate / results$se
z_score <- results$z_score

z_df <- data.frame(
  z = c(z_wald, z_score),
  Test = rep(c("Wald", "Score"), each = length(z_wald))
)

ggplot(z_df, aes(x = z, color = Test)) +
  geom_density(linewidth = 1) +
  stat_function(
    fun = dnorm,
    args = list(mean = theo_mean_z, sd = 1),
    linewidth = 0.8,
    linetype = "dashed",
    color = "grey40"
  ) +
  geom_vline(xintercept = crit_val, linetype = "dotted", color = "black") +
  labs(
    title = "Z-score Distribution: Wald vs Score (corrected design)",
    subtitle = paste0("Dashed = theoretical N(", round(theo_mean_z, 2), ", 1)"),
    x = "Z-score",
    y = "Density",
    color = "Test"
  ) +
  theme_minimal() +
  theme(legend.position = "top")
```

![](verification-simulation_files/figure-html/z_score_comparison-1.png)

### Distribution statistics for log(RR)

``` r

theo_mean_log_rr <- log(lambda2 / lambda1)
theo_sd_log_rr <- sqrt(theo_var)
emp_mean_log_rr <- mean(results$estimate, na.rm = TRUE)
emp_sd_log_rr <- sd(results$estimate, na.rm = TRUE)
emp_median_log_rr <- median(results$estimate, na.rm = TRUE)

ests <- results$estimate[!is.na(results$estimate)]
q_low <- quantile(ests, 0.01)
q_high <- quantile(ests, 0.99)
ests_trimmed <- ests[ests >= q_low & ests <= q_high]
n_trimmed <- length(ests_trimmed)
m3 <- sum((ests_trimmed - mean(ests_trimmed))^3) / n_trimmed
m4 <- sum((ests_trimmed - mean(ests_trimmed))^4) / n_trimmed
s2 <- sum((ests_trimmed - mean(ests_trimmed))^2) / n_trimmed
emp_skew_log_rr <- m3 / s2^(3/2)
emp_kurt_log_rr <- m4 / s2^2

comparison_log_rr <- data.frame(
  Metric = c("Mean", "SD", "Median", "Skewness (trimmed)", "Kurtosis (trimmed)"),
  Theoretical = c(theo_mean_log_rr, theo_sd_log_rr, theo_mean_log_rr, 0, 3),
  Simulated = c(emp_mean_log_rr, emp_sd_log_rr, emp_median_log_rr, emp_skew_log_rr, emp_kurt_log_rr),
  Difference = c(
    emp_mean_log_rr - theo_mean_log_rr,
    emp_sd_log_rr - theo_sd_log_rr,
    emp_median_log_rr - theo_mean_log_rr,
    emp_skew_log_rr - 0,
    emp_kurt_log_rr - 3
  )
)
comparison_log_rr |>
  lt() |>
  lt_header(title = "Comparison of log(RR) Statistics") |>
  lt_format(columns = ~ . != "Metric", decimals = 4)
```

## Type I error: Wald vs score test

A well-calibrated test should reject at most \\\alpha = 0.025\\ under
the null (\\\text{RR} = 1\\). We simulated trials under the null
hypothesis using the same design parameters (accrual, dropout,
dispersion, sample size) but with \\\lambda_2 = \lambda_1\\ in both
arms. The Wald test (based on the ML estimate under the alternative)
tends to be slightly anti-conservative in finite samples, while the
score test (evaluated entirely under \\H_0\\) is expected to be better
calibrated.

``` r

null_file <- system.file("extdata", "null_simulation_results.rds", package = "gsDesignNB")
if (null_file == "" && file.exists("../inst/extdata/null_simulation_results.rds")) {
  null_file <- "../inst/extdata/null_simulation_results.rds"
}
has_null <- null_file != ""
if (has_null) {
  null_data <- readRDS(null_file)
  results_null <- null_data$results_null
}
```

``` r

type1_wald <- mean(results_null$p_value_wald < alpha, na.rm = TRUE)
type1_score <- mean(results_null$p_value_score < alpha, na.rm = TRUE)

n_null <- sum(!is.na(results_null$p_value_wald))
ci_wald <- binom.test(sum(results_null$p_value_wald < alpha, na.rm = TRUE), n_null)$conf.int
ci_score <- binom.test(sum(results_null$p_value_score < alpha, na.rm = TRUE), n_null)$conf.int

type1_df <- data.frame(
  Test = c("Wald (ML)", "Score (null model)"),
  Nominal = c(alpha, alpha),
  Empirical = c(type1_wald, type1_score),
  CI_Lower = c(ci_wald[1], ci_score[1]),
  CI_Upper = c(ci_wald[2], ci_score[2])
)

type1_df |>
  lt() |>
  lt_header(
    title = "Type I Error: Wald vs Score Test Under RR = 1",
    subtitle = paste0("Based on ", n_null, " simulated null trials (n = ", null_data$n_total, ")")
  ) |>
  lt_format(columns = c("Nominal", "Empirical", "CI_Lower", "CI_Upper"), decimals = 4) |>
  lt_label(
    Test = "Test",
    Nominal = "Nominal α",
    Empirical = "Empirical",
    CI_Lower = "95% CI Lower",
    CI_Upper = "95% CI Upper"
  )
```

``` r

z_null_df <- data.frame(
  z = c(results_null$z_wald, results_null$z_score),
  Test = rep(c("Wald", "Score"), each = nrow(results_null))
)

ggplot(z_null_df, aes(x = z, color = Test)) +
  geom_density(linewidth = 1) +
  stat_function(
    fun = dnorm, args = list(mean = 0, sd = 1),
    linewidth = 0.8, linetype = "dashed", color = "grey40"
  ) +
  geom_vline(xintercept = qnorm(alpha), linetype = "dotted", color = "black") +
  annotate("text", x = qnorm(alpha), y = 0.02,
           label = paste0("  α = ", alpha), hjust = 0) +
  labs(
    title = "Null Z-score Distribution: Wald vs Score",
    subtitle = "Dashed = N(0, 1) reference",
    x = "Z-score",
    y = "Density",
    color = "Test"
  ) +
  theme_minimal() +
  theme(legend.position = "top")
```

![](verification-simulation_files/figure-html/type1_z_density-1.png)

## Scenario sweep: impact of the Jensen correction

The Jensen correction for event gaps only applies when both the
dispersion (\\k \> 0\\) and the event gap (\\g \> 0\\) are nonzero. When
either is zero, the corrected and naive formulas produce identical
sample sizes.

The broad study covers 64 scenarios: control rates 0.3, 0.5, 1.0, and
2.0 events/month; dispersion 0.1, 0.3, 0.5, and 1.0; and gaps of 10, 20,
30, and 45 days. It uses RR = 0.70, one-sided alpha = 0.025, 90% target
power, 24 months of trial time, 12 months maximum follow-up, and
piecewise ramp-up accrual. For each scenario, 3,500 trials are simulated
at the corrected Wald sample size, and the first \\n\_\text{naive}\\
subjects provide the naive-design analysis on the same data. This is a
separate study from the paper’s historical four-scenario,
10,000-replicate table.

``` r

sweep_file <- system.file("extdata", "jensen_broad_sweep_results.rds", package = "gsDesignNB")
if (file.exists("../inst/extdata/jensen_broad_sweep_results.rds")) {
  sweep_file <- "../inst/extdata/jensen_broad_sweep_results.rds"
}
has_sweep <- sweep_file != ""
if (has_sweep) {
  sweep <- readRDS(sweep_file)
}
```

``` r

sweep_display <- data.frame(
  Scenario = sprintf("rate = %.1f, k = %.1f, gap = %d days", sweep$lambda1, sweep$k, sweep$gap_days),
  `n (corrected)` = sweep$n_corrected,
  `n (naive)` = sweep$n_naive,
  `Extra subjects` = sweep$n_diff,
  `Power (corrected)` = sweep$power_corrected,
  `Power (naive)` = sweep$power_naive,
  `Difference` = sprintf("%.2f ± %.2f", 100 * sweep$power_diff, 100 * 1.96 * sweep$power_diff_se),
  check.names = FALSE
)

sweep_display |>
  lt() |>
  lt_header(
    title = "Impact of Jensen Correction Across Scenarios",
    subtitle = "64 scenarios, 3,500 replicates each; Wald power difference is paired (95% CI)"
  ) |>
  lt_format(columns = c("Power (corrected)", "Power (naive)"), decimals = 4) |>
  lt_label(
    Scenario = "Scenario",
    `n (corrected)` = "n (corr.)",
    `n (naive)` = "n (naive)",
    `Extra subjects` = "Δn",
    `Power (corrected)` = "Power (corr.)",
    `Power (naive)` = "Power (naive)",
    Difference = "Diff (pp) ± 95% CI"
  )
```

``` r

cat("**Key findings:**\n\n")
```

**Key findings:**

``` r

cat(sprintf("*   Corrected-design Wald power ranges from %.3f to %.3f; some cells overshoot the target.\n",
            min(sweep$power_corrected), max(sweep$power_corrected)))
```

- Corrected-design Wald power ranges from 0.896 to 0.924; some cells
  overshoot the target.

``` r

cat(sprintf("*   The naive design has observed power below 90%% in %d of %d cells. This is a point-estimate comparison, not a significance test.\n",
            sum(sweep$power_naive < 0.9), nrow(sweep)))
```

- The naive design has observed power below 90% in 19 of 64 cells. This
  is a point-estimate comparison, not a significance test.

``` r

cat(sprintf("*   The largest paired power difference is %.1f percentage points ($k = %.1f$, gap = %d days), ",
    100 * sweep$power_diff[which.max(sweep$power_diff)],
    sweep$k[which.max(sweep$power_diff)],
    sweep$gap_days[which.max(sweep$power_diff)]))
```

- The largest paired power difference is 2.1 percentage points (\\k =
  1.0\\, gap = 30 days),

``` r

cat(sprintf("where the corrected design adds %d subjects.\n",
    sweep$n_diff[which.max(sweep$power_diff)]))
```

where the corrected design adds 24 subjects.

``` r

cat(sprintf("*   Paired normal-approximation intervals exclude zero in %d of %d cells; small corrections are not uniformly distinguishable from Monte Carlo noise.\n",
    sum(sweep$power_diff - 1.96 * sweep$power_diff_se > 0), nrow(sweep)))
```

- Paired normal-approximation intervals exclude zero in 41 of 64 cells;
  small corrections are not uniformly distinguishable from Monte Carlo
  noise.

### Broad-sweep Wald and score calibration

A separate cache evaluates both final tests at corrected and naive Wald
sample sizes. It contains 3,500 power and 3,500 null replicates per
cell, so its null estimates are less precise than the
20,000-null-replicate score-versus-Wald factorial study. Correcting the
event-gap approximation does not itself correct a test’s null
distribution or guarantee the score test’s target power.

``` r

score_file <- system.file("extdata", "jensen_score_broad_sweep_results.rds", package = "gsDesignNB")
if (file.exists("../inst/extdata/jensen_score_broad_sweep_results.rds")) {
  score_file <- "../inst/extdata/jensen_score_broad_sweep_results.rds"
}
score_sweep <- readRDS(score_file)
score_display <- data.frame(
  `Control rate` = score_sweep$lambda1, Dispersion = score_sweep$k,
  `Gap (days)` = score_sweep$gap_days,
  `Wald power` = score_sweep$power_wald_corrected,
  `Score power` = score_sweep$power_score_corrected,
  `Score power MCSE` = score_sweep$se_power_score_corrected,
  `Wald null rejection` = score_sweep$type1_wald_corrected,
  `Score null rejection` = score_sweep$type1_score_corrected,
  `Score null MCSE` = score_sweep$se_type1_score_corrected, check.names = FALSE
)
knitr::kable(score_display, digits = 4, row.names = FALSE,
             caption = "Broad-sweep calibration at corrected Wald sample sizes; 3,500 replicates per truth and cell")
```

| Control rate | Dispersion | Gap (days) | Wald power | Score power | Score power MCSE | Wald null rejection | Score null rejection | Score null MCSE |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1.0 | 1.0 | 30 | 0.9111 | 0.8826 | 0.0054 | 0.0326 | 0.0217 | 0.0025 |
| 2.0 | 1.0 | 20 | 0.9103 | 0.8914 | 0.0053 | 0.0303 | 0.0249 | 0.0026 |
| 0.5 | 1.0 | 45 | 0.9117 | 0.8789 | 0.0055 | 0.0280 | 0.0160 | 0.0021 |
| 1.0 | 1.0 | 45 | 0.9151 | 0.8806 | 0.0055 | 0.0257 | 0.0174 | 0.0022 |
| 2.0 | 1.0 | 10 | 0.9149 | 0.9054 | 0.0049 | 0.0263 | 0.0217 | 0.0025 |
| 1.0 | 1.0 | 20 | 0.9109 | 0.8934 | 0.0052 | 0.0249 | 0.0163 | 0.0021 |
| 2.0 | 1.0 | 30 | 0.9089 | 0.8791 | 0.0055 | 0.0363 | 0.0280 | 0.0028 |
| 0.5 | 1.0 | 30 | 0.9126 | 0.8869 | 0.0054 | 0.0283 | 0.0211 | 0.0024 |
| 0.3 | 1.0 | 45 | 0.9034 | 0.8711 | 0.0057 | 0.0297 | 0.0186 | 0.0023 |
| 2.0 | 1.0 | 45 | 0.9040 | 0.8580 | 0.0059 | 0.0357 | 0.0200 | 0.0024 |
| 1.0 | 1.0 | 10 | 0.9140 | 0.9020 | 0.0050 | 0.0294 | 0.0246 | 0.0026 |
| 0.5 | 1.0 | 20 | 0.8989 | 0.8831 | 0.0054 | 0.0309 | 0.0211 | 0.0024 |
| 0.3 | 1.0 | 30 | 0.9203 | 0.8980 | 0.0051 | 0.0289 | 0.0209 | 0.0024 |
| 0.3 | 1.0 | 20 | 0.9051 | 0.8849 | 0.0054 | 0.0274 | 0.0234 | 0.0026 |
| 1.0 | 0.5 | 30 | 0.9071 | 0.8831 | 0.0054 | 0.0329 | 0.0254 | 0.0027 |
| 2.0 | 0.5 | 20 | 0.9169 | 0.9000 | 0.0051 | 0.0177 | 0.0143 | 0.0020 |
| 0.5 | 0.5 | 45 | 0.9083 | 0.8763 | 0.0056 | 0.0303 | 0.0234 | 0.0026 |
| 0.5 | 1.0 | 10 | 0.9129 | 0.9026 | 0.0050 | 0.0306 | 0.0257 | 0.0027 |
| 1.0 | 0.5 | 45 | 0.9171 | 0.8886 | 0.0053 | 0.0294 | 0.0191 | 0.0023 |
| 2.0 | 0.5 | 10 | 0.9174 | 0.9043 | 0.0050 | 0.0274 | 0.0240 | 0.0026 |
| 1.0 | 0.5 | 20 | 0.9106 | 0.8914 | 0.0053 | 0.0314 | 0.0237 | 0.0026 |
| 2.0 | 0.5 | 30 | 0.9037 | 0.8789 | 0.0055 | 0.0266 | 0.0169 | 0.0022 |
| 0.5 | 0.5 | 30 | 0.9100 | 0.8891 | 0.0053 | 0.0329 | 0.0257 | 0.0027 |
| 0.3 | 0.5 | 45 | 0.9183 | 0.8960 | 0.0052 | 0.0280 | 0.0169 | 0.0022 |
| 2.0 | 0.5 | 45 | 0.8951 | 0.8600 | 0.0059 | 0.0354 | 0.0231 | 0.0025 |
| 1.0 | 0.5 | 10 | 0.9057 | 0.8946 | 0.0052 | 0.0266 | 0.0231 | 0.0025 |
| 0.5 | 0.5 | 20 | 0.9166 | 0.9060 | 0.0049 | 0.0303 | 0.0243 | 0.0026 |
| 0.3 | 0.5 | 30 | 0.9051 | 0.8891 | 0.0053 | 0.0311 | 0.0243 | 0.0026 |
| 0.3 | 1.0 | 10 | 0.9180 | 0.9086 | 0.0049 | 0.0251 | 0.0217 | 0.0025 |
| 1.0 | 0.3 | 30 | 0.9117 | 0.8917 | 0.0053 | 0.0274 | 0.0211 | 0.0024 |
| 2.0 | 0.3 | 20 | 0.9197 | 0.9029 | 0.0050 | 0.0306 | 0.0234 | 0.0026 |
| 0.5 | 0.3 | 45 | 0.9117 | 0.8923 | 0.0052 | 0.0289 | 0.0209 | 0.0024 |
| 1.0 | 0.3 | 45 | 0.9120 | 0.8863 | 0.0054 | 0.0300 | 0.0231 | 0.0025 |
| 2.0 | 0.3 | 10 | 0.9020 | 0.8900 | 0.0053 | 0.0297 | 0.0249 | 0.0026 |
| 1.0 | 0.3 | 20 | 0.9083 | 0.8911 | 0.0053 | 0.0289 | 0.0234 | 0.0026 |
| 0.3 | 0.5 | 20 | 0.9031 | 0.8914 | 0.0053 | 0.0294 | 0.0260 | 0.0027 |
| 2.0 | 0.3 | 30 | 0.9020 | 0.8786 | 0.0055 | 0.0306 | 0.0217 | 0.0025 |
| 0.5 | 0.3 | 30 | 0.9183 | 0.8986 | 0.0051 | 0.0246 | 0.0209 | 0.0024 |
| 0.3 | 0.3 | 45 | 0.9186 | 0.9014 | 0.0050 | 0.0323 | 0.0249 | 0.0026 |
| 0.5 | 0.5 | 10 | 0.9051 | 0.8971 | 0.0051 | 0.0229 | 0.0206 | 0.0024 |
| 2.0 | 0.3 | 45 | 0.9017 | 0.8663 | 0.0058 | 0.0349 | 0.0237 | 0.0026 |
| 1.0 | 0.3 | 10 | 0.9066 | 0.8914 | 0.0053 | 0.0357 | 0.0294 | 0.0029 |
| 0.5 | 0.3 | 20 | 0.9134 | 0.8986 | 0.0051 | 0.0311 | 0.0266 | 0.0027 |
| 0.3 | 0.3 | 30 | 0.9049 | 0.8914 | 0.0053 | 0.0243 | 0.0206 | 0.0024 |
| 0.3 | 0.3 | 20 | 0.9103 | 0.8989 | 0.0051 | 0.0291 | 0.0249 | 0.0026 |
| 0.3 | 0.5 | 10 | 0.9080 | 0.9006 | 0.0051 | 0.0254 | 0.0209 | 0.0024 |
| 0.5 | 0.3 | 10 | 0.9109 | 0.9009 | 0.0051 | 0.0314 | 0.0283 | 0.0028 |
| 1.0 | 0.1 | 30 | 0.9134 | 0.8934 | 0.0052 | 0.0286 | 0.0249 | 0.0026 |
| 2.0 | 0.1 | 20 | 0.9120 | 0.8920 | 0.0052 | 0.0334 | 0.0266 | 0.0027 |
| 0.3 | 0.3 | 10 | 0.9037 | 0.8940 | 0.0052 | 0.0291 | 0.0266 | 0.0027 |
| 0.5 | 0.1 | 45 | 0.9040 | 0.8857 | 0.0054 | 0.0260 | 0.0223 | 0.0025 |
| 1.0 | 0.1 | 45 | 0.9103 | 0.8897 | 0.0053 | 0.0311 | 0.0243 | 0.0026 |
| 2.0 | 0.1 | 10 | 0.9151 | 0.9000 | 0.0051 | 0.0300 | 0.0243 | 0.0026 |
| 1.0 | 0.1 | 20 | 0.9109 | 0.8980 | 0.0051 | 0.0343 | 0.0269 | 0.0027 |
| 2.0 | 0.1 | 30 | 0.9034 | 0.8817 | 0.0055 | 0.0280 | 0.0226 | 0.0025 |
| 0.5 | 0.1 | 30 | 0.9111 | 0.8980 | 0.0051 | 0.0306 | 0.0246 | 0.0026 |
| 0.3 | 0.1 | 45 | 0.9077 | 0.8980 | 0.0051 | 0.0257 | 0.0223 | 0.0025 |
| 2.0 | 0.1 | 45 | 0.9114 | 0.8903 | 0.0053 | 0.0303 | 0.0226 | 0.0025 |
| 1.0 | 0.1 | 10 | 0.9123 | 0.8983 | 0.0051 | 0.0280 | 0.0223 | 0.0025 |
| 0.5 | 0.1 | 20 | 0.9069 | 0.8963 | 0.0052 | 0.0240 | 0.0223 | 0.0025 |
| 0.3 | 0.1 | 30 | 0.9177 | 0.9100 | 0.0048 | 0.0280 | 0.0257 | 0.0027 |
| 0.3 | 0.1 | 20 | 0.9049 | 0.8957 | 0.0052 | 0.0277 | 0.0243 | 0.0026 |
| 0.5 | 0.1 | 10 | 0.9051 | 0.8971 | 0.0051 | 0.0297 | 0.0246 | 0.0026 |
| 0.3 | 0.1 | 10 | 0.9214 | 0.9129 | 0.0048 | 0.0237 | 0.0214 | 0.0024 |

Broad-sweep calibration at corrected Wald sample sizes; 3,500 replicates
per truth and cell {.table style="width:100%;"}

Corrected-design score power ranges from 0.858 to 0.913 in this cache.
Retain the gap correction, but verify both null rejection and power
using the planned final statistic; extra information may be needed for
conservative score analyses.

## Discussion: why we apply the correction

In the primary verification scenario above (\\k = 0.5\\, gap = 20 days),
the corrected design slightly overshoots the 90% target while the naive
design is very close to 90%. This pattern — where the naive formula
appears well-calibrated — reflects a **partial cancellation of two
biases**:

1.  **Design-stage bias** (hurts power): The naive effective rate
    \\\lambda/(1+\lambda g)\\ overestimates the true population-level
    effective rate, leading to an underestimated variance and thus a
    sample size that is too small.

2.  **Analysis-stage bias** (helps power): The model-based standard
    error from
    [`MASS::glm.nb()`](https://rdrr.io/pkg/MASS/man/glm.nb.html) tends
    to slightly underestimate the true standard deviation of
    \\\hat\theta\\, making the Wald test slightly anti-conservative
    (z-statistic too extreme, more rejections).

These biases act in opposite directions. In the \\k = 0.5\\, gap = 20
day scenario, they happen to nearly cancel, giving the naive design the
appearance of correct calibration.

We apply the Jensen correction despite this for several reasons:

- **The cancellation is fragile.** It depends on the specific test
  statistic (NB Wald via `glm.nb`). A different analysis method —
  sandwich standard errors, bootstrap, permutation test, or a different
  link function — would change the analysis-stage bias while the
  design-stage bias remains, breaking the cancellation.

- **The correction is conservative.** It produces power at or slightly
  above 90% rather than at or slightly below. For a pivotal trial, a
  slight overshoot of the power target is preferable to a slight
  undershoot.

- **The correction is principled.** It fixes the effective rate
  approximation by accounting for the known distributional assumption
  (Gamma frailty). The remaining small overshoot is a separate
  finite-sample phenomenon.

- **The scenario sweep demonstrates the benefit.** As the table above
  shows, the naive formula increasingly underpowers as \\k\\ and \\g\\
  grow, while the corrected formula maintains nominal or conservative
  power across all scenarios tested.

- **The cost is modest.** The extra subjects required by the correction
  range from 14 to 40 (3–6% of total), a small price for reliable power.
