# ISSUES

Decisions with their reasons, and traps to avoid.

### Key design decisions

1. **Sort once.** Coercion sorts the data by `(time, G, unit)`. Every later
   access is sequential and fast. Do not reorder the data after coercion.
2. **Two estimation paths.** `estimate_did_bp()` handles a balanced panel.
   `estimate_did_rc()` handles an unbalanced one.
3. **Influence functions.** The package computes a full semiparametric influence
   function at the 2x2 level, then aggregates it. The bootstrap runs through
   `BMisc::multiplier_bootstrap`.
4. **Locked lists.** A parameter object carries the `locked` S3 class. `$<-`,
   `[<-` and `[[<-` all raise an error, so nothing mutates it.
5. **Time normalization.** User time (for example 2000, 2005, 2010) becomes
   1, 2, 3 internally. `time_offset` and `time_step` recover the original scale.
6. **Two stages.** The first stage is Callaway-Sant'Anna on the cohort label.
   With `cohortvar2` the label is the G-string `"g1-g2-...-gM"`, and the first
   stage identifies the combined effect of all events in each cell. The second
   stage (`second_stage.R`) reads the cell table only. It returns one weight
   row per identified cell over the first-stage cells, so the estimate and its
   influence function are linear combinations of the first stage. The
   parallel-treatment-effects scheme uses three cases, chosen by the relative
   timing of g1 and g', and implements Theorem 3 of Tsai (2026).
7. **IPW caching.** When several outcomes share the same covariates, the
   propensity scores are computed once and reused.
8. **Effect models.** A formula in `effect_model` states a linear model for one
   component of a cell. `effect_model.R` fits it by weighted least squares on
   the clean cells, checks that each target row lies in the row space of the
   fit design, and writes the imputed value as a weight row over first-stage
   cells. The WLS weights are the cohort shares and are treated as fixed in
   the influence function. The `"parallel"` preset dispatches to the original
   scheme, so it is bit-identical to earlier versions.
9. **Switches and levels.** The ordered and the state fit model the k-th
   switch of one treatment. `add_switch_columns()` adds the date `S_k` and the
   level `L_k` of the k-th switch to the cell table. Without
   `exper$event_level` the cohort columns are in the order of the switches and
   the level is the parity. With it, each cohort column is one event "switch
   to this level", and the k-th switch is the k-th date of the cohort. The
   columns `G1..GM` stay in the order of the cohort label, because
   `get_weight_influence()` sorts the rows by them. Do not overwrite them with
   the sorted dates. The other result types read the target event from the
   first cohort column, so `event_level` needs `dynamic_event` or an
   `aggregate_scheme`.
10. **The strata path.** `control_type = "strata"` replaces the loop of 2x2
   estimates with `estimate_gtatt_outcome_strata()`. A stratum is one value of
   `covariatesvar`. Every cell is a function of the sums of the outcome by
   cohort row, stratum, and period, and the control cohorts of a cell are a
   range of rows, so prefix sums over the rows give every control mean. The
   influence function is a `strata_inf` object, not a matrix. Within a group
   of units with one cohort vector and stratum, it is linear in the outcome
   path of the unit, so the targets need only its coefficients
   (`strata_coef()`), never a matrix of the units times the cells. The
   terms are those of `estimate_did_bp()` with `control_type = "reg"` and
   one dummy for each stratum, with its
   small-group inflation, so the two paths agree to 1e-8
   (`inst/tinytest/test_9_strata.R`). Everything else is shared: validation,
   coercion, the base period, `get_control_range()`, the skip rules, the cell
   table, the second stage, and the standard errors. A result type with one
   target per cell (`group_time`) still builds a matrix of the targets times
   the cells, so a large panel needs a result type with few targets and
   custom weights.
11. **The first stage as an object.** `new_first_stage()` holds the cells,
   the cohort shares, and one uncertainty object. The second stage reads
   only this object, so `double_did()` runs on the cells of fastdid or of
   another estimator. The uncertainty has four classes:
   - `unit_inf`: the influence functions of the units (the 2x2 path, or
     `as_first_stage(inf_func =)`).
   - `strata_inf`: the strata object above.
   - `strata_vcov`: the factored covariance of the strata path, from
     `first_stage()`. It needs no unit data.
   - a dense covariance matrix of the cells (`as_first_stage(vcov =)`). The
     shares are fixed, and the bootstrap stops with an error.

   The map to the targets is lazy (`lin = list(W, Wm, cc)`): the weights
   on the cells, the weights on the means, and the influence of the shares,
   which is constant within a cohort. `lin_compose()` adds each step, and
   `lin_se()` evaluates the map once, for the targets.
12. **The factored covariance.** For a group k of the strata path,
   `strata_moments()` centers the outcome paths at the group mean, forms the
   moments of `(1, y)`, and keeps the factor `F_k` of their eigen
   decomposition. `F_k` has at most `min(n_k, T + 1)` rows, so the object is
   small. The covariance of a target is `sum_k |F_k theta_k|^2 / N^2`. Do
   not use the moments without the centering: at 150,000 units the standard
   error then differs by 2e-3 in relative terms.
13. **The factored weights of an effect model.** An imputed cell uses every
   fit cell, so the dense weight matrix of the reported rows times the cells
   has no zero to drop. At the size of one birth year of the NHI data it
   needs hundreds of GB. The weights are low rank instead: the class
   `fastdid_effect_weight` (`R/effect_weight.R`) holds `D + sum_c X_c P_c C_c`,
   with `D` the clean cells and the own cell of a confound row, and for each
   fit component the sparse design rows `X_c`, the pseudo-inverse `P_c`, and
   the sparse weighted transpose `C_c`. `ew_apply()` gives the reported
   cells, and `w_mult()` in `lin_compose()` multiplies the aggregation
   weights into it, so only a matrix of the targets times the cells is
   dense. The design is a sparse model matrix, and the estimability and
   leverage checks run in chunks of rows. `as.matrix()` gives the dense
   matrix for a small problem. The outputs equal those of the dense scheme
   to 5e-14 (`development/compare_effect_scheme.R`). Traps:
   - Do not call `as.matrix()` on the weights in the package code. It
     brings back the square memory.
   - The SVD of the normal matrix is dense in the number of parameters. A
     model with one column per cohort vector (the pooled and the parallel
     effects formulas) is still slow at tens of thousands of cohorts. The fix
     is an iterative solver that never forms that matrix (TODO).
14. **The test of an effect model is on bins.** The test of every residual
   inverts the estimated variance of the residuals, with as many dimensions
   as restrictions. In the ordered-events Monte Carlo of
   `project/doubledid/scripts/5f-overid-size.R` (1,000 draws, true models) it
   rejected 56% (on-and-off, 132 restrictions) and 53% (repeated events) at
   N = 2,000, and 6% and 10% at N = 8,000. With the average of the estimated
   variance over the draws in its place, the size was 2% to 3%, so the
   residuals have mean zero and the noise of the variance is the cause. The
   test now compares the weighted mean residual of bins of fit cells with
   zero (`exper$overid_by`, default `paste(event, e)`): 11% and 6% at
   N = 2,000, 5% and 6% at N = 8,000, with 7 to 13 restrictions. Traps:
   - A bin that the columns of the model span has a mean residual of zero by
     construction, so it adds no restriction. A model with one parameter per
     event and event time spans the default bins and has 0 df on them. Bins
     must split the cells that the model forces to share a parameter.
   - The rank cut of the residual map is relative to the bin means `A`, not
     to the map itself. A cut relative to the map counts the zero rows of
     spanned bins (about 1e-16) as restrictions, and the test then rejects in
     every draw.
   - The bins must be fixed before the results. A bin chosen after the
     residuals is not chi-square.
15. **The fixed cost of a first-stage cell.** The 2x2 of `estimate_did_bp()`
   ran about 3 ms per cell in data.table overhead, so an effect-model call on
   300 cells took 2 s. It now reads plain vectors, and `get_auxdata()`
   computes the cohort positions once. Do not put a data.table call back into
   the per-cell code (`development/profile_effect_model.R` times it).
16. **A summary and a cohort with no comparison.** A summary of the second
   stage takes its cells from every cell with an effect of the first event,
   not from the cells that stay after the second stage. If a cohort has no
   comparison, the summary is the average over the other cohorts, and one
   warning names the summary, the cohort, and its share. With
   `exper$fixed_target` it keeps its cohorts and is NA. A cohort with the
   first event and a confounding event in the same period is out of every
   summary by rule, with a count in a message. Before, a summary left such a
   cohort out with no message.
17. **Each confounding event has its own model.** (2026-12-17, the user.) In
   the separate fit, the confounding component has one row for each active
   confounding event (`event` is `d`, `gown` is `G_d`), and the design row of
   a cell is their sum. The old component was one bundle with the profile of
   the active confounders, a joint effect that has no use. The parallel
   preset (Case 3 of `get_es_ggt_weight()`) skips a cell where a confounding
   event starts after the base period and by `t`, because its cohort level
   has no pre-period cell. With one confounding event, nothing changes. If
   no cell is valid, the preset stops with "no cell is estimable", as the
   formula path does. Trap: with two or more confounding events, a formula
   with a plain `factor(gvec)` counts the cohort level once for each active
   event. Use `factor(gvec):factor(event)`, as the roxygen of `fastdid()`
   says. `inst/tinytest/test_8_effect_model.R` checks three designs with two
   confounding events.
