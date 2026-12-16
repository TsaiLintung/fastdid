# a summary is a fixed target: its cohorts do not change with the comparisons

catch_warn <- function(expr) {
  msg <- character(0)
  value <- withCallingHandlers(expr, warning = function(w) {
    msg <<- c(msg, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  return(list(value = value, msg = msg))
}

# a cohort with no comparison at some event times ------------------------------

# event 1 adds 1 for G = 4 and 5 for G = 5, so all treated cohorts give 0.6 * 1 + 0.4 * 5
# cohort (5, 7) has no cohort (5, later), so it has no comparison from time 7
set.seed(1)
coh <- data.table::data.table(G = c(4, 4, 5, Inf),
                              G2 = c(6, Inf, 7, Inf), n = c(300, 300, 400, 500))
dt_gap <- coh[rep(1:4, n), .(G, G2)][, unit := .I]
dt_gap <- dt_gap[, .(time = 1:8), by = .(unit, G, G2)]
dt_gap[, y := stats::rnorm(.N) + time + (time >= G) * data.table::fifelse(G == 5, 5, 1) +
         (time >= G2) * 2]

models <- list(parallel = "parallel", formula = ~ factor(gvec) + factor(gactive):factor(t))
for (m in names(models)) {
  # the default leaves cohort (5, 7) out of the summary and says so
  res <- catch_warn(fastdid(data.table::copy(dt_gap), "time", "G", "unit", "y", cohortvar2 = "G2",
                            result_type = "dynamic", effect_model = models[[m]], boot = FALSE))
  part <- res$value[event_time %in% 2:3]
  expect_true(all(abs(part$att - 1) < 4 * part$se),
              info = paste(m, "the cohorts with a comparison: the truth is 1"))
  expect_true(any(grepl("leave out", res$msg) &
                  grepl("5-7", res$msg) & grepl("0.4", res$msg, fixed = TRUE)),
              info = paste(
                m, "the warning names the cohort that the summary leaves out, and its share"))

  res <- catch_warn(fastdid(data.table::copy(dt_gap), "time", "G", "unit", "y", cohortvar2 = "G2",
                            result_type = "dynamic", effect_model = models[[m]], boot = FALSE,
                            exper = list(fixed_target = TRUE)))
  est <- res$value
  full <- est[event_time %in% 0:1]
  expect_true(all(abs(full$att - 2.6) < 4 * full$se),
              info = paste(m, "all cohorts: the truth is 2.6"))
  expect_true(all(is.na(est[event_time %in% 2:3, att])),
              info = paste(m, "a summary that misses cohort (5, 7) is NA"))
  expect_true(all(is.na(est[event_time %in% 2:3, se])), info = paste(m, "its standard error is NA"))
  # cohort (5, 7) has no cell at event time 4, so the target is the cohorts with G = 4
  last <- est[event_time == 4]
  expect_true(abs(last$att - 1) < 4 * last$se,
              info = paste(m, "a target without the cohort is not NA"))
  expect_true(any(grepl("5-7", res$msg) & grepl("0.4", res$msg, fixed = TRUE)),
              info = paste(m, "the warning names the cohort and its share"))
}

# a sum that is estimable when its cells are not -------------------------------

# the effect of event 1 is a[g2] + d[t], and the estimates have no noise
a <- c(`3` = 1, `4` = 2, `5` = 3, `6` = 4)
d <- c(0.1, 0.2, 0.3, 0.4)
cl <- data.table::data.table(g1 = 1, g2 = c(3, 5, 5, 4, 6, 6, 3, 4),
                             time = c(2, 2, 4, 1, 1, 3, 3, 4))
cl[, estimate := a[as.character(g2)] + d[time]]
# the cells at or after g2 hold the effect of event 2 as well
cl[time >= g2, estimate := estimate + 10]
fs_swap <- as_first_stage(cl, data.table::data.table(g1 = 1, g2 = 3:6, share = 0.25),
                          c("g1", "g2"), "time", vcov = diag(8))
swap_model <- ~ 0 + factor(gvec) + factor(t)
w_sum <- data.table::data.table(target = "sum", g1 = 1, g2 = c(3, 4), time = c(3, 4), w = 1)

X <- stats::model.matrix(~ 0 + factor(g2) + factor(time), cl)
in_row_space <- function(x) qr(rbind(X[1:6, ], x))$rank == qr(X[1:6, ])$rank
expect_false(in_row_space(X[7, ]), info = "the design: cell (1, 3) at time 3 is not estimable")
expect_false(in_row_space(X[8, ]), info = "the design: cell (1, 4) at time 4 is not estimable")
expect_true(in_row_space(X[7, ] + X[8, ]), info = "the design: the sum is estimable")

out <- double_did(fs_swap, effect_model = swap_model, effect_fit = "separate", boot = FALSE,
                  w_cell = w_sum)
truth <- unname(a["3"] + d[3] + a["4"] + d[4])
expect_equal(out$estimate, truth, tolerance = 1e-8, info = "the sum gives the truth")
# the rows of the fit design are independent, so the regression weights are unique
v <- qr.solve(t(X[1:6, ]), X[7, ] + X[8, ])
expect_equal(out$se, sqrt(sum(v^2)), tolerance = 1e-8, info = "the standard error of the sum")

w_one <- w_sum[1][, target := "one"]
res <- catch_warn(double_did(fs_swap, effect_model = swap_model, effect_fit = "separate",
                             boot = FALSE, w_cell = rbind(w_sum, w_one)))
expect_equal(res$value[target == "sum", estimate], truth, tolerance = 1e-8,
             info = "the sum is not NA next to a target that fails")
expect_true(is.na(res$value[target == "one", estimate]), info = "one cell alone is NA")
expect_true(any(grepl("one", res$msg)), info = "the warning names the target that fails")
