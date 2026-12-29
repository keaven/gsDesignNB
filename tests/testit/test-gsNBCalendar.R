assert("gsNBCalendar creates valid gsNB object", {
  # Create sample size object
  nb_ss <- sample_size_nbinom(
    lambda1 = 0.5, lambda2 = 0.3, dispersion = 0.1, power = 0.9,
    accrual_rate = 10, accrual_duration = 20, trial_duration = 24
  )

  # Create group sequential design
  gs_design <- gsNBCalendar(nb_ss, k = 3, test.type = 4, analysis_times = c(12, 18, 24))

  # Check class inheritance
  (inherits(gs_design, "gsNB"))
  (inherits(gs_design, "gsDesign"))
  (inherits(gs_design, "sample_size_nbinom_result"))

  # Check that nb_design is preserved
  (gs_design$nb_design %==% nb_ss)

  # Check sample size vectors
  (length(gs_design$n1) %==% 3L)
  (length(gs_design$n2) %==% 3L)
  (length(gs_design$n_total) %==% 3L)

  # Cumulative sample sizes should increase
  (diff(gs_design$n1) > 0)
  (diff(gs_design$n2) > 0)

  # Final sample sizes should match original (approximately, due to inflation)
  (all.equal(
    gs_design$n1[3] + gs_design$n2[3],
    gs_design$n_total[3]
  ))
})

assert("gsNBCalendar rejects invalid input", {
  # Not a sample_size_nbinom_result object
  (has_error(
    gsNBCalendar(list(n_total = 100)),
    "must be an object of class 'sample_size_nbinom_result'"
  ))
})

assert("calendar cuts require increasing dates and information", {
  fixed <- sample_size_nbinom(
    lambda1 = 1, lambda2 = 0.7, dispersion = 0.5, power = 0.9,
    accrual_rate = 1, accrual_duration = 1, trial_duration = 3, max_followup = 1
  )
  for (dates in list(c(0, 1, 3), c(1, NA, 3), c(1, 2, Inf), c(2, 1, 3), c(1, 1, 3))) {
    (has_error(gsNBCalendar(fixed, analysis_times = dates), "analysis_times"))
  }
  # All participants have completed follow-up by year 2.
  (has_error(gsNBCalendar(fixed, analysis_times = c(1, 2, 3)), "information"))
})

assert("early and late calendar cuts spend alpha at their projected information", {
  fixed <- sample_size_nbinom(
    lambda1 = 1, lambda2 = 0.7, dispersion = 0.5, power = 0.9,
    accrual_rate = 1, accrual_duration = 1, trial_duration = 3
  )
  for (dates in list(c(0.75, 1.5, 3), c(1.5, 2.25, 3))) {
    info <- vapply(
      dates, compute_info_at_time, numeric(1),
      accrual_rate = fixed$accrual_rate, accrual_duration = 1,
      lambda1 = 1, lambda2 = 0.7, dispersion = 0.5
    )
    fractions <- info / info[3]
    design <- gsNBCalendar(
      fixed, analysis_times = dates, test.type = 1, sfu = gsDesign::sfLDOF
    )
    by_info <- gsNB(fixed, timing = fractions, test.type = 1, sfu = gsDesign::sfLDOF)
    reference <- gsDesign::gsDesign(
      k = 3, timing = fractions, test.type = 1, n.fix = 1 / fixed$variance,
      delta1 = log(0.7), delta0 = 0, sfu = gsDesign::sfLDOF
    )
    (all.equal(by_info$T, dates, tolerance = 1e-6))
    (all.equal(design$n_total, by_info$n_total, tolerance = 1e-6))
    (all.equal(design$upper$bound, by_info$upper$bound, tolerance = 1e-6))
    (all.equal(design$n.I, reference$n.I, tolerance = 1e-6))
    (all.equal(design$upper$bound, reference$upper$bound, tolerance = 1e-6))

    rounded <- toInteger(design)
    (rounded$n_total[3] == 2 * ceiling(fixed$n_total * reference$n.I[3] / info[3] / 2))
    (all.equal(rounded$n.I, info * rounded$n_total[3] / fixed$n_total))
    (all.equal(rounded$upper$bound, reference$upper$bound, tolerance = 1e-6))
    (gsNBPower(rounded, boundary_update = "fixed")$power >= 0.9)
    for (x in list(design, rounded)) {
      (all.equal(x$timing, fractions))
      # Verify crossing probabilities at the returned information independently
      # of the spending and probabilities stored on the object (issue #64).
      p <- gsDesign::gsProbability(
        k = 3, theta = c(0, reference$delta),
        n.I = x$n.I, a = rep(-Inf, 3), b = x$upper$bound
      )
      target <- gsDesign::sfLDOF(0.025, fractions)$spend
      (max(abs(cumsum(p$upper$prob[, 1]) - target)) < 1e-6)
      (max(abs(cumsum(x$upper$spend) - target)) < 1e-6)
      (sum(p$upper$prob[, 2]) >= 0.9 - 1e-6)
    }
  }
})

assert("calendar timing keeps separate spending clocks and scales to the final cut", {
  fixed <- sample_size_nbinom(
    lambda1 = 0.5, lambda2 = 0.3, dispersion = 0.1, power = 0.9, ratio = 3,
    accrual_rate = 10, accrual_duration = 20, trial_duration = 24
  )
  # End the study before planned accrual completes.
  dates <- c(9, 13, 18)
  info <- vapply(
    dates, compute_info_at_time, numeric(1),
    accrual_rate = fixed$accrual_rate, accrual_duration = 20,
    lambda1 = 0.5, lambda2 = 0.3, dispersion = 0.1, ratio = 3
  )
  upper <- c(0.2, 0.55, 1)
  lower <- c(0.3, 0.65, 1)
  design <- gsNBCalendar(fixed, analysis_times = dates, usTime = upper, lsTime = lower)
  reference <- gsDesign::gsDesign(
    k = 3, test.type = 4, timing = info / info[3], n.fix = 1 / fixed$variance,
    delta1 = log(0.6), delta0 = 0, usTime = upper, lsTime = lower
  )
  # Different final dates require different enrollment rates for the same
  # target. The fixed sample sizes were rounded separately in the two arms.
  by_info <- gsNB(fixed, timing = info / info[3], usTime = upper, lsTime = lower)
  (all.equal(by_info$n.I, reference$n.I, tolerance = 1e-6))
  (all.equal(design$n.I, reference$n.I))
  (all.equal(design$upper$bound, reference$upper$bound))
  (all.equal(design$lower$bound, reference$lower$bound))
  enrollment <- fixed$accrual_rate * dates * reference$n.I[3] / info[3]
  (all.equal(design$n_total, enrollment))
  rounded <- toInteger(design)
  (rounded$n_total[3] == 4 * ceiling(enrollment[3] / 4))
  (all.equal(rounded$n.I, reference$n.I * rounded$n_total[3] / enrollment[3]))
  for (x in list(design, rounded)) {
    (all.equal(x$timing, info / info[3]))
    (all.equal(x$upper$spend, reference$upper$spend))
    (all.equal(x$lower$spend[1:2], reference$lower$spend[1:2]))
    update <- update_gsNB(x, observed_info = x$n.I[1])
    (all.equal(update$info$spending_time, upper))
    (all.equal(update$design$lower$bound, x$lower$bound, tolerance = 1e-6))
  }
})

assert("gsNBCalendar respects allocation ratio", {
  # Create sample size with 2:1 allocation
  nb_ss <- sample_size_nbinom(
    lambda1 = 0.5, lambda2 = 0.3, dispersion = 0.1, power = 0.9,
    ratio = 2,
    accrual_rate = 10, accrual_duration = 20, trial_duration = 24
  )

  gs_design <- gsNBCalendar(nb_ss, k = 2, analysis_times = c(12, 24))

  # Check ratio is preserved
  (all.equal(gs_design$n2[2] / gs_design$n1[2], 2))
})

assert("gsNBCalendar works with different test types", {
  nb_ss <- sample_size_nbinom(
    lambda1 = 0.5, lambda2 = 0.3, dispersion = 0.1, power = 0.9,
    accrual_rate = 10, accrual_duration = 20, trial_duration = 24
  )

  # One-sided
  gs1 <- gsNBCalendar(nb_ss, k = 2, test.type = 1, analysis_times = c(12, 24))
  (inherits(gs1, "gsNB"))

  # Two-sided symmetric
  gs2 <- gsNBCalendar(nb_ss, k = 2, test.type = 2, analysis_times = c(12, 24))
  (inherits(gs2, "gsNB"))

  # Two-sided asymmetric non-binding
  gs4 <- gsNBCalendar(nb_ss, k = 2, test.type = 4, analysis_times = c(12, 24))
  (inherits(gs4, "gsNB"))
})

assert("gsNBCalendar supports harm-bound designs from gsDesign", {
  nb_ss <- sample_size_nbinom(
    lambda1 = 0.5, lambda2 = 0.3, dispersion = 0.1, power = 0.9,
    accrual_rate = 10, accrual_duration = 20, trial_duration = 24
  )

  gs_design <- gsNBCalendar(
    nb_ss,
    k = 3,
    test.type = 8,
    astar = 0.025,
    analysis_times = c(10, 18, 24),
    testHarm = c(FALSE, TRUE, TRUE)
  )

  (inherits(gs_design, "gsNB"))
  (!is.null(gs_design$harm))
  (gs_design$testHarm %==% c(FALSE, TRUE, TRUE))
  (gs_design$harm$bound[1] < 0)
  (all.equal(gs_design$harm$spend[1], 0))
  (all.equal(as.numeric(gs_design$harm$prob[1, ]), rep(0, length(gs_design$theta))))
  (is.finite(gs_design$harm$bound[-1]))
  ("Harm" %in% names(gsDesign::gsBoundSummary(gs_design)))
  reference <- gsDesign::gsDesign(
    k = 3, test.type = 8, astar = 0.025, timing = gs_design$n.I / gs_design$n.I[3],
    n.fix = 1 / nb_ss$variance, delta1 = log(0.6), delta0 = 0,
    sfharm = gsDesign::sfLDPocock, testHarm = c(FALSE, TRUE, TRUE)
  )
  (all.equal(gs_design$harm$bound, reference$harm$bound, tolerance = 1e-6))
})

assert("gsNBCalendar works with custom spending functions", {
  nb_ss <- sample_size_nbinom(
    lambda1 = 0.5, lambda2 = 0.3, dispersion = 0.1, power = 0.9,
    accrual_rate = 10, accrual_duration = 20, trial_duration = 24
  )

  # O'Brien-Fleming-like spending
  gs_design <- gsNBCalendar(
    nb_ss,
    k = 3,
    sfu = gsDesign::sfHSD,
    sfupar = -4,
    sfl = gsDesign::sfHSD,
    sflpar = -2,
    analysis_times = c(12, 18, 24)
  )

  (inherits(gs_design, "gsNB"))
})

assert("summary.gsNB returns gsNBsummary object", {
  nb_ss <- sample_size_nbinom(
    lambda1 = 0.5, lambda2 = 0.3, dispersion = 0.1, power = 0.9,
    accrual_rate = 10, accrual_duration = 20, trial_duration = 24
  )
  gs_design <- gsNBCalendar(nb_ss, k = 3, analysis_times = c(12, 18, 24))

  s <- summary(gs_design)
  (inherits(s, "gsNBsummary"))
  (is.character(s))

  s_collapsed <- paste(s, collapse = " ")
  (nchar(s_collapsed) > 0)

  # Should mention key terms
  (grepl("negative binomial", s_collapsed, ignore.case = TRUE))
  (grepl("0.5", s_collapsed))
  (grepl("0.3", s_collapsed))
})

assert("print.gsNBsummary prints without error", {
  nb_ss <- sample_size_nbinom(
    lambda1 = 0.5, lambda2 = 0.3, dispersion = 0.1, power = 0.9,
    accrual_rate = 10, accrual_duration = 20, trial_duration = 24
  )
  gs_design <- gsNBCalendar(nb_ss, k = 2, analysis_times = c(12, 24))
  s <- summary(gs_design)

  (length(capture.output(print(s))) > 0)
})

assert("toInteger.gsNB rounds final sample size", {
  nb_ss <- sample_size_nbinom(
    lambda1 = 0.5, lambda2 = 0.3, dispersion = 0.1, power = 0.9,
    accrual_rate = 10, accrual_duration = 20, trial_duration = 24
  )
  gs_design <- gsNBCalendar(nb_ss, k = 2, analysis_times = c(12, 24))

  gs_int <- toInteger(gs_design)

  (inherits(gs_int, "gsNB"))

  # Final sample size should be integer (within rounding)
  k <- gs_int$k
  (all.equal(gs_int$n_total[k], round(gs_int$n_total[k])))

  # n1 + n2 should equal n_total
  (all.equal(gs_int$n1[k] + gs_int$n2[k], gs_int$n_total[k]))
})

assert("toInteger.gsNB stores whole-number sample sizes exactly", {
  for (accrual in list(c(rate = 7, duration = 3), c(rate = 13, duration = 1))) {
    fixed <- sample_size_nbinom(
      lambda1 = 0.5, lambda2 = 0.325, dispersion = 0.3, power = NULL,
      accrual_rate = accrual[["rate"]], accrual_duration = accrual[["duration"]],
      trial_duration = accrual[["duration"]] + 3, max_followup = 3
    )
    design <- toInteger(gsNB(fixed))
    n_final <- design$n_total[design$k]
    (n_final == round(n_final))
    # Analyses after enrollment ends have exactly the final sample size.
    (design$n_total[design$T >= accrual[["duration"]]] == n_final)
  }
})

assert("toInteger.gsNB respects ratio", {
  nb_ss <- sample_size_nbinom(
    lambda1 = 0.5, lambda2 = 0.3, dispersion = 0.1, power = 0.9,
    ratio = 2,
    accrual_rate = 10, accrual_duration = 20, trial_duration = 24
  )
  gs_design <- gsNBCalendar(nb_ss, k = 2, analysis_times = c(12, 24))

  gs_int <- toInteger(gs_design)

  # Final total should be divisible by (ratio + 1) = 3
  (all.equal(gs_int$n_total[2] %% 3, 0))
})

assert("toInteger.gsNB preserves calendar enrollment at interim analyses", {
  nb_ss <- sample_size_nbinom(
    lambda1 = 0.5, lambda2 = 0.3, dispersion = 0.1, power = 0.9,
    accrual_rate = 10, accrual_duration = 12, trial_duration = 24
  )
  analysis_times <- c(10, 18, 24)
  gs_design <- gsNBCalendar(nb_ss, k = 3, analysis_times = analysis_times)

  gs_int <- toInteger(gs_design)

  expected_n <- gs_int$n_total[gs_int$k] *
    pmin(analysis_times, nb_ss$accrual_duration) / nb_ss$accrual_duration

  (all.equal(gs_int$n_total, expected_n, tolerance = 1e-8))
  (diff(gs_int$n.I) > 0)
})

assert("the paper's calendar design preserves piecewise accrual and nonbinding futility", {
  nb_ss <- sample_size_nbinom(
    lambda1 = 0.5, lambda2 = 0.35, dispersion = 0.5, power = 0.9,
    accrual_rate = c(12, 24), accrual_duration = c(6, 6),
    trial_duration = 24, dropout_rate = 0.10 / 12,
    max_followup = 12, event_gap = 20 / 30.4375,
    test_type = "score"
  )
  analysis_times <- c(9, 14, 24)
  lower_param <- c(0.4, 0.75, 0.56, 0.63)
  gs_design <- gsNBCalendar(
    nb_ss, k = 3, analysis_times = analysis_times, test.type = 4,
    sfu = gsDesign::sfHSD, sfupar = -2,
    sfl = gsDesign::sfCauchy, sflpar = lower_param
  )

  gs_int <- toInteger(gs_design)
  (gs_int$n_total[3] == 326)
  for (x in list(gs_design, gs_int)) {
    # Nonbinding futility is ignored for alpha and followed for power.
    fractions <- x$n.I / x$n.I[3]
    null <- gsDesign::gsProbability(
      k = 3, theta = 0, n.I = x$n.I, a = rep(-Inf, 3), b = x$upper$bound
    )
    target <- gsDesign::sfHSD(0.025, fractions, -2)$spend
    (max(abs(cumsum(null$upper$prob) - target)) < 1e-6)
    alt <- gsDesign::gsProbability(
      k = 3, theta = x$delta, n.I = x$n.I, a = x$lower$bound, b = x$upper$bound
    )
    futility <- gsDesign::sfCauchy(0.1, fractions, lower_param)$spend
    (sum(alt$upper$prob) >= 0.9 - 1e-6)
    (max(abs(cumsum(alt$lower$prob)[1:2] - futility[1:2])) < 1e-6)
  }

  information_scale <- gs_design$n.I[gs_design$k] / (1 / nb_ss$variance)
  rounding_scale <- gs_int$n_total[gs_int$k] / gs_design$n_total[gs_design$k]
  expected_n <- vapply(
    analysis_times,
    function(t) {
      sample_size_nbinom(
        lambda1 = nb_ss$inputs$lambda1,
        lambda2 = nb_ss$inputs$lambda2,
        rr0 = nb_ss$inputs$rr0,
        dispersion = nb_ss$inputs$dispersion,
        power = NULL,
        alpha = nb_ss$inputs$alpha,
        sided = nb_ss$inputs$sided,
        ratio = nb_ss$inputs$ratio,
        accrual_rate = nb_ss$accrual_rate * information_scale * rounding_scale,
        accrual_duration = nb_ss$accrual_duration,
        trial_duration = t,
        dropout_rate = nb_ss$inputs$dropout_rate,
        max_followup = nb_ss$inputs$max_followup,
        event_gap = nb_ss$inputs$event_gap
      )$n_total
    },
    numeric(1)
  )

  (all.equal(gs_int$n_total, expected_n, tolerance = 1e-8))
  (gs_int$n_total[gs_int$k] < 1.05 * gs_design$n_total[gs_design$k])
})

assert("toInteger.gsDesign dispatches correctly", {
  gs <- gsDesign::gsDesign(k = 2, n.fix = 100, test.type = 2)
  gs_int <- toInteger(gs)
  (inherits(gs_int, "gsDesign"))
})

assert("observing planned information preserves the calendar design at the interim", {
  fixed <- sample_size_nbinom(
    lambda1 = 1, lambda2 = 0.7, dispersion = 0.5, power = 0.9,
    accrual_rate = 1, accrual_duration = 1, trial_duration = 3
  )
  for (type in c(1, 4)) {
    design <- gsNBCalendar(
      fixed, analysis_times = c(1.5, 2.25, 3), test.type = type, sfu = gsDesign::sfLDOF
    )
    for (x in list(design, toInteger(design))) {
      update <- update_gsNB(x, observed_info = x$n.I[1])
      (all.equal(update$design$n.I, x$n.I, tolerance = 1e-6))
      (all.equal(update$info$IF, round(x$timing, 4)))
      (all.equal(update$design$upper$bound, x$upper$bound, tolerance = 1e-6))
      if (type == 1) {
        (is.na(update$info$lower_bound))
        (update$info$cum_lower_spend == 0)
      } else {
        (all.equal(update$design$lower$bound, x$lower$bound, tolerance = 1e-6))
      }
      # The log rate ratio has the opposite sign from the efficacy Z.
      rows <- data.frame(
        sim = rep(1:2, each = 3), analysis = rep(1:3, 2),
        blinded_info = rep(x$n.I, 2),
        z_stat = c(-x$upper$bound[1] + 0.001, 0, 0, -x$upper$bound[1] - 0.001, 0, 0)
      )
      checked <- check_gs_bound(rows, x)
      (checked$cross_upper[checked$analysis == 1] %==% c(FALSE, TRUE))
    }
  }
})

assert("update_gsNB preserves selective harm-bound settings", {
  nb_ss <- sample_size_nbinom(
    lambda1 = 0.5, lambda2 = 0.3, dispersion = 0.1, power = 0.9,
    accrual_rate = 10, accrual_duration = 20, trial_duration = 24
  )

  gs_design <- gsNBCalendar(
    nb_ss,
    k = 3,
    test.type = 8,
    astar = 0.025,
    analysis_times = c(10, 18, 24),
    testUpper = c(FALSE, TRUE, TRUE),
    testLower = c(TRUE, TRUE, FALSE),
    testHarm = c(FALSE, TRUE, TRUE)
  )

  original <- gs_design
  updated <- update_gsNB(gs_design, observed_info = gs_design$n.I[1])

  (gs_design %==% original)
  (updated$design$testUpper %==% gs_design$testUpper)
  (updated$design$testLower %==% gs_design$testLower)
  (updated$design$testHarm %==% gs_design$testHarm)
  (updated$design$upper$bound[1] %==% gs_design$upper$bound[1])
  (updated$design$harm$bound[1] %==% gs_design$harm$bound[1])
  (updated$design$lower$bound[3] %==% gs_design$lower$bound[3])
  (all.equal(updated$design$upper$spend[1], 0))
  (all.equal(updated$design$harm$spend[1], 0))
  (inherits(updated$bounds, "gsBoundSummary"))
  (all.equal(updated$bounds, gsDesign::gsBoundSummary(updated$design)))
  (names(updated$bounds) %==% c("Analysis", "Value", "Harm", "Futility", "Efficacy"))
  z_rows <- which(updated$bounds$Value == "Z")
  (length(z_rows) %==% gs_design$k)
  (is.na(updated$bounds$Harm[z_rows[1]:(z_rows[2] - 1)]))
  (is.na(updated$bounds$Efficacy[z_rows[1]:(z_rows[2] - 1)]))
  (all.equal(
    updated$bounds$Harm[z_rows[-1]],
    round(updated$design$harm$bound[-1], 4)
  ))
})

assert("update_gsNB retains the usual summary for active bounds", {
  for (test_type in c(2, 4, 7, 8)) {
    design <- gsDesign::gsDesign(
      k = 3, test.type = test_type, astar = 0.025,
      n.fix = 100, timing = c(0.35, 0.7, 1)
    )
    updated <- update_gsNB(design, observed_info = 0.35 * design$n.fix)

    (all.equal(updated$bounds, gsDesign::gsBoundSummary(design)))
  }
})

assert("update_gsNB summaries preserve harm designs with absent bounds", {
  for (test_type in c(7, 8)) {
    for (zero_spend in c(FALSE, TRUE)) {
      args <- list(
        k = 3, test.type = test_type, astar = 0.025,
        n.fix = 100, timing = c(0.35, 0.7, 1)
      )
      if (zero_spend) {
        # Zero spending also creates an absent bound when testHarm is TRUE.
        args$sfharm <- gsDesign::sfPoints
        args$sfharmparam <- c(0, 0.5, 1)
        inactive <- 1L
      } else {
        args$testHarm <- c(FALSE, FALSE, TRUE)
        inactive <- 1:2
      }
      design <- do.call(gsDesign::gsDesign, args)
      original <- design
      updated <- update_gsNB(design, observed_info = 0.35 * design$n.fix)

      (design %==% original)
      components <- c("n.I", "theta", "upper", "lower", "harm", "testHarm")
      (all.equal(updated$design[components], design[components]))

      bounds <- updated$bounds
      (inherits(bounds, "gsBoundSummary"))
      (!bounds$Value %in% c("CP", "CP H1", "PP"))
      analysis <- cumsum(bounds$Value == "Z")
      (is.na(bounds$Harm[analysis %in% inactive]))
      (is.finite(bounds$Harm[!analysis %in% inactive]))
      active <- setdiff(seq_len(design$k), inactive)
      (all.equal(
        bounds$Harm[bounds$Value == "Z"][-inactive],
        round(design$harm$bound[active], 4)
      ))
      (all.equal(
        bounds$Harm[bounds$Value == "p (1-sided)"][-inactive],
        round(pnorm(design$harm$bound[active], lower.tail = FALSE), 4)
      ))
      (all.equal(
        bounds$Harm[bounds$Value == "~delta at bound"][-inactive],
        round(gsDesign::gsDelta(design, z = design$harm$bound, i = 1:3)[active], 4)
      ))
      for (j in seq_along(design$theta)) {
        cross_rows <- bounds$Value == paste0("P(Cross) if delta=", design$theta[j] / design$delta)
        for (bound in c("upper", "lower", "harm")) {
          column <- c(upper = "Efficacy", lower = "Futility", harm = "Harm")[[bound]]
          expected <- round(cumsum(design[[bound]]$prob[, j]), 4)
          if (bound == "harm") expected[inactive] <- NA_real_
          (all.equal(bounds[[column]][cross_rows], expected))
        }
      }
    }
  }
})

assert("compute_info_at_time returns positive value", {
  info <- compute_info_at_time(
    analysis_time = 12,
    accrual_rate = 10,
    accrual_duration = 10,
    lambda1 = 0.5,
    lambda2 = 0.3,
    dispersion = 0.1
  )

  (is.numeric(info))
  (info > 0)
})

assert("compute_info_at_time increases with analysis time", {
  base_args <- list(
    accrual_rate = 10,
    accrual_duration = 10,
    lambda1 = 0.5,
    lambda2 = 0.3,
    dispersion = 0.1
  )

  info_early <- do.call(compute_info_at_time, c(list(analysis_time = 6), base_args))
  info_late <- do.call(compute_info_at_time, c(list(analysis_time = 12), base_args))

  (info_late > info_early)
})

assert("gsNB defaults to gsDesign information fractions", {
  nb_ss <- sample_size_nbinom(
    lambda1 = 0.5, lambda2 = 0.3, dispersion = 0.1, power = 0.9,
    accrual_rate = 10, accrual_duration = 20, trial_duration = 24
  )

  design <- gsNB(nb_ss, k = 3)
  (inherits(design, "gsNB"))
  (inherits(design, "gsDesign"))
  (inherits(design, "sample_size_nbinom_result"))
  (design$nb_design %==% nb_ss)
  (all.equal(design$timing, c(1 / 3, 2 / 3, 1), tolerance = 1e-6))
  (design$T[3] %==% 24)
  (diff(design$T) > 0)
  (has_error(gsNBCalendar(nb_ss), "analysis_times must be provided"))
  (has_error(gsNB(list(n_total = 100)), "must be an object of class"))
  (has_error(gsNBCalendar(nb_ss, analysis_times = c(12, 18, 24),
                         timing = c(0.4, 0.7)), "unused argument"))
  (has_error(gsNB(nb_ss, analysis_times = c(12, 18, 24)), "unused argument"))
  calendar <- gsNBCalendar(nb_ss, analysis_times = design$T)
  (all.equal(calendar$T, design$T))
  (all.equal(calendar$n_total, design$n_total, tolerance = 1e-6))
  (all.equal(calendar$n.I, design$n.I, tolerance = 1e-6))
  (all.equal(calendar$upper$bound, design$upper$bound, tolerance = 1e-6))
  (all.equal(calendar$lower$bound, design$lower$bound, tolerance = 1e-6))
})

assert("gsNBCalendar errors when analysis_times length != k", {
  nb_ss <- sample_size_nbinom(
    lambda1 = 0.5, lambda2 = 0.3, dispersion = 0.1, power = 0.9,
    accrual_rate = 10, accrual_duration = 20, trial_duration = 24
  )

  (has_error(
    gsNBCalendar(nb_ss, k = 3, analysis_times = c(12, 24)),
    "analysis_times must have length k"
  ))
})

assert("information timing retains expected information and gsDesign spending", {
  nb_args <- list(
    lambda1 = 0.5, lambda2 = 0.3, dispersion = c(0.1, 0.2),
    power = NULL, ratio = 2,
    accrual_rate = c(5, 10), accrual_duration = c(4, 16),
    trial_duration = 24, max_followup = c(12, 10), event_gap = 0.02,
    dropout_rate = data.frame(rate = c(0.01, 0.03), duration = c(6, Inf))
  )
  fixed <- do.call(sample_size_nbinom, nb_args)
  fractions <- c(0.4, 0.7, 1)
  design <- gsNB(fixed, k = 3, timing = fractions[-3],
                 usTime = c(0.2, 0.6, 1), lsTime = c(0.3, 0.65, 1))
  full <- gsNB(fixed, k = 3, timing = fractions,
               usTime = c(0.2, 0.6, 1), lsTime = c(0.3, 0.65, 1))
  reference <- gsDesign::gsDesign(
    k = 3, test.type = 4, n.fix = 1 / fixed$variance,
    delta1 = log(0.6), delta0 = 0, timing = fractions,
    usTime = c(0.2, 0.6, 1), lsTime = c(0.3, 0.65, 1)
  )
  (all.equal(design$T, full$T))
  (all.equal(design$timing, fractions, tolerance = 1e-6))
  (all.equal(design$n.I, reference$n.I, tolerance = 1e-6))
  (all.equal(design$upper$bound, reference$upper$bound))
  (all.equal(design$lower$bound, reference$lower$bound))
  (all.equal(design$upper$spend, reference$upper$spend))
  (all.equal(design$lower$spend, reference$lower$spend))
  (design$T[3] %==% nb_args$trial_duration)
  (diff(design$T) > 0)

  expected_info <- vapply(design$T, function(time) {
    stage_args <- nb_args
    stage_args$trial_duration <- time
    1 / do.call(sample_size_nbinom, stage_args)$variance
  }, numeric(1))
  (all.equal(expected_info / expected_info[3], fractions, tolerance = 1e-6))

  scaled_args <- nb_args
  scaled_args$accrual_rate <- 2.7 * nb_args$accrual_rate
  scaled <- gsNB(do.call(sample_size_nbinom, scaled_args), k = 3,
                 timing = fractions)
  (all.equal(scaled$T, design$T, tolerance = 1e-6))
  rounded <- toInteger(design)
  (all.equal(rounded$T, design$T))
  (all.equal(rounded$timing, fractions, tolerance = 1e-6))
})

assert("gsNB forwards custom spending and selective bounds", {
  fixed <- sample_size_nbinom(
    lambda1 = 0.5, lambda2 = 0.3, dispersion = 0.1, power = 0.9,
    accrual_rate = 10, accrual_duration = 20, trial_duration = 24
  )
  args <- list(
    k = 3, timing = c(0.4, 0.7), test.type = 8,
    alpha = 0.02, beta = 0.15, astar = 0.015,
    sfu = gsDesign::sfHSD, sfupar = -3,
    sfl = gsDesign::sfHSD, sflpar = -1,
    sfharm = gsDesign::sfHSD, sfharmparam = -3,
    testUpper = c(FALSE, TRUE, TRUE),
    testLower = c(TRUE, TRUE, FALSE),
    testHarm = c(FALSE, TRUE, TRUE),
    usTime = c(0.2, 0.6, 1), lsTime = c(0.3, 0.65, 1),
    tol = 1e-7, r = 20
  )
  design <- do.call(gsNB, c(list(x = fixed), args))
  reference <- do.call(gsDesign::gsDesign, c(args, list(
    n.fix = 1 / fixed$variance, delta1 = log(0.6), delta0 = 0
  )))
  components <- c("upper", "lower", "harm", "testUpper", "testLower",
                  "testHarm", "alpha", "beta", "astar", "usTime", "lsTime")
  (all.equal(design[components], reference[components]))
  (all.equal(design$n.I, reference$n.I, tolerance = 1e-6))
  (all.equal(design$timing, c(0.4, 0.7, 1), tolerance = 1e-6))
  (design$T[3] %==% 24)
  (inherits(summary(design), "gsNBsummary"))
})

assert("gsNB and gsNBCalendar default astar to 0.1 without astar warnings", {
  fixed <- sample_size_nbinom(
    lambda1 = 0.5, lambda2 = 0.3, dispersion = 0.1, power = 0.9,
    accrual_rate = 10, accrual_duration = 20, trial_duration = 24
  )
  warning_classes <- function(expr) {
    classes <- character()
    withCallingHandlers(
      expr,
      warning = function(w) {
        classes <<- c(classes, class(w))
        invokeRestart("muffleWarning")
      }
    )
    classes
  }
  for (test_type in 5:8) {
    reference <- gsDesign::gsDesign(
      k = 3, test.type = test_type, astar = 0.1, sfharm = gsDesign::sfLDPocock,
      n.fix = 1 / fixed$variance, timing = c(0.5, 0.75, 1),
      delta1 = log(0.6), delta0 = 0
    )
    classes <- warning_classes({
      design_gs <- gsNB(fixed, k = 3, timing = c(0.5, 0.75), test.type = test_type)
      design_cal <- gsNBCalendar(
        fixed, k = 3, test.type = test_type, analysis_times = c(12, 18, 24)
      )
    })
    (!"gsDesign_astar_zero_deprecated" %in% classes)
    (design_gs$astar %==% 0.1)
    (design_cal$astar %==% 0.1)
    (all.equal(design_gs$upper$bound, reference$upper$bound, tolerance = 1e-6))
    (all.equal(design_gs$lower$bound, reference$lower$bound, tolerance = 1e-6))
    if (test_type %in% 7:8) {
      (all.equal(design_gs$harm$bound, reference$harm$bound, tolerance = 1e-6))
    }
    # Rebuilding from a stored design reuses its astar and must not warn.
    (!"gsDesign_astar_zero_deprecated" %in% warning_classes(
      update_gsNB(design_gs, observed_info = 0.5 * design_gs$n.I[3])
    ))
  }
})

assert("explicit astar = 1 - alpha reproduces the earlier type 5 and 6 default", {
  fixed <- sample_size_nbinom(
    lambda1 = 0.5, lambda2 = 0.3, dispersion = 0.1, power = 0.9,
    accrual_rate = 10, accrual_duration = 20, trial_duration = 24
  )
  design <- gsNBCalendar(
    fixed, k = 3, test.type = 6, astar = 0.975, analysis_times = c(12, 18, 24)
  )
  (design$astar %==% 0.975)
  (all.equal(design$lower$bound[3], design$upper$bound[3], tolerance = 1e-6))
})

assert("explicit astar = 0 passes the gsDesign deprecation warning through", {
  fixed <- sample_size_nbinom(
    lambda1 = 0.5, lambda2 = 0.3, dispersion = 0.1, power = 0.9,
    accrual_rate = 10, accrual_duration = 20, trial_duration = 24
  )
  classes <- character()
  withCallingHandlers(
    gsNB(fixed, k = 3, test.type = 7, astar = 0),
    warning = function(w) {
      classes <<- c(classes, class(w))
      invokeRestart("muffleWarning")
    }
  )
  ("gsDesign_astar_zero_deprecated" %in% classes)
})

assert("gsNB validates information timing as gsDesign does", {
  fixed <- sample_size_nbinom(
    lambda1 = 0.5, lambda2 = 0.3, dispersion = 0.1, power = 0.9,
    accrual_rate = 10, accrual_duration = 20, trial_duration = 24
  )
  (has_error(gsNB(fixed, k = 3, timing = c(0.7, 0.4))))
  (has_error(gsNB(fixed, k = 3, timing = c(0.4, 0.7, 0.9))))
  (has_error(gsNB(fixed, k = 3, timing = c(0, 0.7))))
  (has_error(gsNB(fixed, k = 3, timing = c(0.4, 1))))
  (has_error(gsNB(fixed, k = 3, timing = c(0.2, 0.4, 0.6, 1))))
  (all.equal(gsNB(fixed, k = 2, timing = 0.6)$timing,
             c(0.6, 1), tolerance = 1e-6))
})
