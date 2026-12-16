# TODO

Open questions and known limitations. Each entry names the code it affects.
Move an entry out of this file when it is resolved.

## Estimation

- **`R/estimate_did.R`, `estimate_did_bp()`, the outcome-regression branch.**
  The OR path refits the regression for every (g, t) cell. Optimize it with a
  better backend and a cache. `speedlm` is one candidate.

- **`R/estimate_did.R`, `estimate_did_rc()`, the `score_ps` term.** Confirm the
  `n / (n_pre + n_post)` factor on the propensity-score weights. A unit present
  in both the pre and the post period enters twice, so the factor is there to
  halve it. Verify that the same factor belongs in the influence function, where
  it is repeated.

- **`R/estimate_did.R`, `estimate_did_rc()`.** The function accepts a `cache`
  argument and never reads it. It still returns a cache. Decide whether the
  repeated-cross-section path can reuse a propensity score across outcomes. The
  weights depend on `inpre` and `inpost`, which depend on the current outcome's
  missingness pattern, so reuse is likely unsafe. If it is unsafe, drop the
  argument.

## Second stage

- **`R/effect_model.R`, `get_effect_scheme()`.** The weights of the WLS fit
  are the cohort shares `pg`, and the influence function treats them as fixed.
  The correction is second order under a correct model. If a Monte Carlo shows
  under-coverage, add the delta-method term through the pseudo-inverse, as
  `get_weight_influence_param()` does for the share weights of the parallel
  scheme.
  Chamberlain (1994, Appendix A.1) gives the term in closed form: it is zero
  when the residuals of the fit cells are zero, and it grows with their squares.
  It matters only for the pseudo-true value of a wrong model. The doubledid
  cells and the shares can also covary, so the correction can need a cross term.

- **`R/effect_model.R`, the filters of the fit set.** `double_control_option`
  and `control_option = "notyet"` restrict the control cohorts of the parallel
  scheme cell by cell. A global fit cannot apply them without per-target fits,
  so a formula ignores them with a warning. Decide whether a per-target local
  fit is worth its cost.

- **`R/estimate_gtatt.R`, `get_base_period()`.** The base period of a cohort
  uses `anticipation`, the horizon of event 1, even when a confounding event
  comes first. With one horizon per event the base period must be one before
  the earliest shifted date, `min_d (g^d - a_d) - 1`. The parallel scheme keeps
  the current rule. Decide before the first stage moves to that rule.

- **`R/aggregate_gt.R`, `get_agg_sch()`, a "balanced donor" option (working
  name, 2026-12-04).** A summary of the second stage averages the cells that
  are estimable (Equation `eq:feasible` of the doubledid paper). The cohorts
  of a summary can then change with the event time, and the dynamic series
  moves when only the cohorts change. On simulated data with a constant true
  effect in each cohort, the series went from 2.6 to 0.9 at the event time
  where one cohort had no comparison. Add an option that keeps one set of
  cohorts over a range of event times: a cohort is in every summary of the
  range, or in none. `balanced_event_time` is the model, but it reads only
  the largest event time of a cohort (line 94), and it does not know which
  cells the second stage can estimate. Decide the name, whether the option
  replaces `balanced_event_time` or extends it, and what the result says
  about the cohorts that it leaves out (a count and their share).

## Inference

- **`R/aggregate_gt.R`, `get_se()`, the analytic branch.** The standard error
  divides the sum of squared influence functions by `n`, not by `n - 1`. This
  matches the `did` package (Callaway and Sant'Anna), which fastdid is tested
  against. Decide whether to keep the match or to switch to `n - 1`. A switch
  breaks the equality tests in `inst/tinytest/test_2_compare_est.R`.

- **`R/aggregate_gt.R`, `get_se()`, the uniform band.** The critical value comes
  from `quantile(boot_tv, 1 - p$alpha)`. Confirm that `alpha` is the right knob
  for the band, and that the band and the pointwise interval must share it.

- **`get_effect_overid()`, the size of the bin test.** 77d84bf (1.1.1) moved the
  over-identification test from every residual (it rejected a true model in about
  half of the draws at N = 2,000) to the mean residual of bins (`exper$overid_by`).
  Rerun the ordered-events Monte Carlo of `project/doubledid/scripts/5c-ordered-sim.R`
  and record the rejection rate of the bin test under a true model.

- **The share influence of a stacked fit.** It uses the fitted cells, so the standard
  error assumes the model (documented under `effect_model` in `R/fastdid.R`, 2026-12-16).
  Under a cohort-level misspecification the s.e. understates (Monte Carlo s.d. about
  0.32 against an average s.e. of 0.19 at 10 replications). The fix, if wanted: take
  the share influence from the raw cells.

## Simulation

- **`R/sim_did.R`, `sim_did()`, the `vary_cov` branch.** Confirm that `xvar` is
  meant to confound the treatment. It is built from `pmin(G, time_period + 4)`,
  so it correlates with the cohort. The `pmin` also caps `G == Inf` for the
  never-treated units. Without the cap the covariate is infinite.

## Tests

- **`inst/tinytest/test_2_compare_est.R`.** fastdid and `did` do not agree on
  `control_type = "reg"` with a truly unbalanced panel. The comparison is
  disabled there. `inst/tinytest/test_99_coverage.R` covers the case instead,
  and that file is disabled with `if (FALSE)` because it is slow. Find the
  source of the disagreement.
