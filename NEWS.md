# fastdid 1.1.1

- The second stage of an effect model keeps its weights in factored form (class `fastdid_effect_weight`: the clean cells, plus the design rows, the pseudo-inverse, and the weighted transpose of each fit). The memory grows linearly with the cells, not with their square. `as.matrix()` gives the dense matrix. The estimates and the standard errors are unchanged
- The design of an effect model is a sparse model matrix, and the estimability and leverage checks run in chunks of rows. Matrix is a new import
- The over-identification test of an effect model tests the weighted mean residual of bins of fit cells, not every residual. A test of every residual inverts a noisy variance with as many dimensions as restrictions, and it rejected a true model in about half of the draws at N = 2,000. The `exper` option `overid_by` sets the bins (default: the last active event and its event time). A bin that the columns of the model span adds no restriction. `effect_diag$overid` also returns the mean residual and the standard error of each bin
- `double_did()` returns the diagnostics of the effect model as the attribute `effect_diag`

# fastdid 1.1.0

- Separated the second stage from the first stage. The first stage is Callaway-Sant'Anna on the cohort label. The second stage reads the cell table only and returns weights over the first-stage cells (`R/second_stage.R`). Existing results are unchanged
- Added `effect_model`: a formula for the second stage. It models one component of a cell (the pure target effect or the confounding effect) as a linear function of the cell features, fits it by weighted least squares on the clean cells, and imputes it into the confounded cells. A cell is reported when it is estimable. `"parallel"` (the default) is the current estimator, `"unrestricted"` reports the clean cells only
- Added `effect_fit`: `"separate"` (one fit per component on its clean cells), `"joint"` (a model for the sequential marginal effect of every event, fit on every cell; the cell is the telescoping sum of its active marginal effects, so no additivity is assumed), `"ordered"` (the same for the k-th occurrence of one event kind, with a check that the dates increase), and `"state"` (the cell as a function of its state: number of active events, parity, time since the last event; the effect of event k is the change of state, which covers an on-and-off treatment)
- Added `result_type = "dynamic_event"`: the average effect of every event at each event time, for the ordered fit
- Added `effect_diag` to the full result: the weight of every first-stage cell in every reported cell, the estimability and the extrapolation gap of every candidate cell, the fit residuals, and an over-identification test
- Added the `exper` option `effect_tol`
- Added the `exper` option `event_level`, for a multi-valued treatment in the ordered and the state fit. Each cohort column is one event "switch to this level", the k-th switch of a unit is its k-th date, and a formula can use `level` and `level_prev`. `~ 0 + factor(level):factor(e)` with `effect_fit = "state"` is the effect of the current level. An on-and-off treatment is the case with levels 0 and 1
- `plot_did_dynamics()` accepts a result with no missing base period
- Added `control_type = "strata"`: the DiD within each value of `covariatesvar`, averaged with the shares of the treated cohort. It equals `control_type = "reg"` with one dummy for each value, standard errors included. It computes every cell from the means by cohort, value, and period, and it forms the influence function of a target only when the aggregation asks for it, so the memory grows with the units times the periods, not with the cells. Without covariates it is the estimator without covariates
- Added `combine_cells()`: a target with its own weights on the cells and on the means of a `control_type = "strata"` result, with its standard error
- Added `double_did()`: the second stage and the aggregation on a first-stage object. `fastdid()` runs its own second stage through it, so the two give the same result. It takes `result_type`, `effect_model`, and the other second-stage arguments, or custom weights on the cells and the means (`w_cell`, `w_mean`)
- Added `first_stage()`: the first-stage object of a full result (`full = TRUE`). For `control_type = "strata"` it holds a factored covariance with no unit data
- Added `as_first_stage()`: a first-stage object from the cells of another estimator, with the cohort shares and either the influence functions of the units or a covariance matrix of the cells. A covariance matrix treats the shares as fixed and has no bootstrap
- `combine_cells()` runs through `double_did()`
- The full result has `first_stage`, one first-stage object per outcome
- The full result has `time_info`, the offset and the step of the time normalization
- The influence of the aggregation weights and the aggregation matrix no longer build a matrix of the units times the cells

# fastdid 1.0.7

- Fixed the double DiD control set of the DiD case: with M >= 3 events a control cohort with an event that the target cohort does not have was used, which biased `ATT^1`. A control must now be not yet confounded by every such event
- The DiD case of double DiD is now reported for the post-periods of the first event only, as the theorem states
- Fixed the influence function of the double DiD weights: the weights are a signed pair and each period is normalized on its own
- Fixed the control cohorts of double DiD when a first-stage cell is missing: both periods now normalize over the cohorts available at both
- `anticipation2` now moves the boundary of the direct case, and enters the not-yet-treated control cutoff of the first stage
- Added validation of the confounding cohort columns: a missing value drops the unit with a warning, and a fractional value raises an error
- Added a warning when no event-specific post-period effect is identified for any cohort
- Fixed small-group variance understatement: the residual influence of each 2x2 group is inflated by the Kish effective size, `sqrt(ess/(ess-1))`. Without the inflation the plug-in variance of a group of m units is deflated by (m-1)/m, which under-covers when cells are small (for example the cross-cohorts of double DiD)
- A 2x2 cell with fewer than 2 effective units in a group is now skipped with a warning: its residual is zero, so its variance is not estimable and the standard error understates the truth

- Extended double DiD to support M>2 treatment events: `cohortvar2` now accepts a character vector of length M-1 (e.g. `c("G2", "G3")` for three events)
- Added `add_base_period` parameter: inserts a zero-ATT placeholder at the base period in `result_type = "dynamic"` results
- Added experimental options `only_est_min` and `only_est_max` in `exper`: restrict estimation to a specific event-time range in dynamic mode, skipping g-t pairs outside the window
- Improved input validation: errors on negative `anticipation`/`anticipation2`, time-varying weights, and `balanced_event_time` exceeding data range
- Restored `parglm` dependency for multi-threaded propensity score estimation; thread count automatically matched to `getDTthreads()` (or 1 when `parallel = TRUE`)
- Various bug fixes and robustness improvements for double DiD aggregation and weight handling

# fastdid 1.0.6

 - Remove archived parglm dependency

# fastdid 1.0.5

 - Various bug fixes

# fastdid 1.0.4

- Fixed Double DiD inference: account for stolastic part of the double DiD weight 

# fastdid 1.0.3

- Fixed Check for CRAN

# fastdid 1.0.2

- Fixed Typo for CRAN

# fastdid 1.0.1

- Fixed Typo for CRAN

# Version 1.0.0

- Release to CRAN!

# Version 0.9.9

- add double did (see the vignette for the introduction)
- add `parallel`, parallization for unix systems, useful if the number of g-t is large. 
- add `full`, return full result such as influence function, aggregate scheme, and such
- add `min`/`max_dynamic`, `custom_scheme` to experimental features

0.9.9.1 (2024/9/13): fix a bug that affects not-yet control with max treated group != max time

# Version  0.9.4

> Some BREAKING change is introduced in this update. 

- add uniform confidence interval option with `cband` and significance level `alpha`, confidence interval are now provided in result as column `att_ciub` and `att_cilb`
- BREAKING: `filtervar`, `max_control_cohort_diff`, `min_control_cohort_diff` are moved into the experimental features. See the above section for the explanation.
- add `max_dynamic` and `min_dynamic` as experimental features. 
- more informative error message when estimation fails for a specific `gt`, some internal interface overhaul

# Version 0.9.3

- add anticipation and varying base period option
- add min and max control cohort difference
- add time-varying control ([reference](https://arxiv.org/abs/2202.02903))
- add filtervar 

0.9.3.1 (2024/5/24): fix the bug with `univar == clustervar` (TODO: address problems with name-changing and collision). 
0.9.3.2 (2024/7/17): fix group_time result when using `control_type = "notyet"` and make the base period in plots adapt to anticipation.
0.9.3.3 (2024/7/22): fix anticipation out of bound problem, more permanent solution for group_time target problem

# Version  0.9.2

- add support to doubly robust and outcome regression estimators
- add support to unbalanced panels (simple and ipw only)
- add support to balanced composition option in dynamics aggregation
- fixed argument checking that was not working properly
- set the default to copying the entire dataset to avoid unexpected modification of the original data (thanks @grantmcdermott for the suggestion.)

# Version  0.9.1

- now supprts estimation for multiple outcomes in one go! 
- data validation: no longer check missing values for columns not used. 
