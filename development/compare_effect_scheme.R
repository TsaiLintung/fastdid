# The estimates and standard errors of effect-model calls, for a check of
# equal outputs across a change to the second stage.
# Usage: Rscript development/compare_effect_scheme.R <out.rds> [<baseline.rds>]
# With a baseline, it prints the largest gap of each call and stops on a gap
# above 1e-8.

suppressMessages({ library(data.table); devtools::load_all(quiet = TRUE) })
args <- commandArgs(trailingOnly = TRUE)
set.seed(1)

# a staggered panel with three events and cohort-varying effects
make_dt <- function(N = 3000, TT = 12) {
  g1 <- sample(c(3:8, Inf), N, TRUE)
  g2 <- fifelse(is.finite(g1) & runif(N) < 0.7, g1 + sample(1:3, N, TRUE), Inf)
  last <- fifelse(is.finite(g2), g2, g1)
  g3 <- fifelse(is.finite(last) & runif(N) < 0.5, last + sample(2:5, N, TRUE), Inf)
  # some units without the first event have the third
  g3 <- fifelse(!is.finite(g1) & runif(N) < 0.3, sample(4:10, N, TRUE), g3)
  dt <- CJ(unit = seq_len(N), time = seq_len(TT))
  dt[, `:=`(G1 = g1[unit], G2 = g2[unit], G3 = g3[unit])]
  dt[, y := rnorm(.N) + 0.1 * time + unit %% 7 +
       (time >= G1) * (1 + 0.2 * (time - G1) + 0.05 * G1) +
       (time >= G2) * (-2 - 0.1 * (time - G2)) + (time >= G3) * 0.5]
  return(dt)
}
dt <- make_dt()
dt[G3 <= G1 | (is.finite(G2) & G3 <= G2), G3 := Inf] # keep the events ordered

run <- function(f, fit, rt, ...) {
  r <- suppressWarnings(suppressMessages(
    fastdid(dt, "time", "G1", "unit", "y", cohortvar2 = c("G2", "G3"), result_type = rt,
            effect_model = f, effect_fit = fit, ...)))
  keys <- setdiff(names(r), c("att", "se", "outcome", "att_ciub", "att_cilb"))
  return(data.table(target = do.call(paste, unname(as.list(r[, keys, with = FALSE]))),
                    att = r$att, se = r$se))
}
calls <- list(
  profile_joint = \() run(~ 0 + factor(event):factor(e), "joint", "dynamic"),
  period_joint = \() run(~ 0 + factor(event):factor(t), "joint", "group_time"),
  pooled_joint = \() run(~ 0 + factor(event):factor(gvec) + factor(event):factor(t), "joint",
                         "dynamic"),
  parallel_joint = \() run(~ 0 + factor(gvec):factor(event) + factor(ghist):factor(t), "joint",
                           "simple"),
  poly_separate = \() run(~ factor(gvec) + poly(e, 2), "separate", "group_time"),
  scheme_joint = \() run(~ 0 + factor(event):factor(e), "joint", "group_time",
                         exper = list(aggregate_scheme =
                                        "ifelse(event == 2, paste0('b', e), 'other')"))
)
out <- lapply(calls, \(f) f())
saveRDS(out, args[1])
if (length(args) > 1) {
  base <- readRDS(args[2])
  gaps <- vapply(names(out), function(nm) {
    a <- out[[nm]]
    b <- base[[nm]]
    if (!identical(a$target, b$target) || !identical(is.na(a$att), is.na(b$att))) return(Inf)
    # a target that is NA in both runs has no gap
    ok <- !is.na(a$att)
    return(max(abs(c(a$att[ok] - b$att[ok], a$se[ok] - b$se[ok]))))
  }, numeric(1))
  print(gaps)
  if (any(gaps > 1e-8)) stop("the outputs differ from the baseline: ",
                             paste(names(gaps)[gaps > 1e-8], collapse = ", "))
}
