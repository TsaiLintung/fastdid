# Time the effect-model second stage on the ordered-events designs of doubledid.
# Run from the package root: Rscript development/profile_effect_model.R [out.rds]
# The optional argument saves every result, to compare two versions of the code.
# PROF_N sets the number of units, PROF_RPROF names one spec to profile,
# and PROF_SIM points to sim_ordered.R of doubledid.

suppressMessages({ library(data.table); devtools::load_all(quiet = TRUE) })
source(Sys.getenv("PROF_SIM", "../../project/doubledid/scripts/sim_ordered.R"))
setDTthreads(1)

args <- commandArgs(trailingOnly = TRUE)
N <- as.integer(Sys.getenv("PROF_N", "2000"))

SPECS <- list(
  onoff_nocarry = list(sim = "onoff", fit = "state", model = ~ 0 + status:factor(e)),
  onoff_state = list(sim = "onoff", fit = "state", model = ~ 0 + factor(status):factor(e)),
  onoff_exact = list(sim = "onoff", fit = "ordered",
                     model = ~ 0 + factor(gvec):factor(event) + factor(ghist):factor(t)),
  rep_pooled = list(sim = "repeat", fit = "ordered", model = ~ 0 + factor(e)),
  rep_shared = list(sim = "repeat", fit = "ordered",
                    model = ~ 0 + factor(gvec):factor(event) + factor(e)),
  rep_exact = list(sim = "repeat", fit = "ordered",
                   model = ~ 0 + factor(gvec):factor(event) + factor(ghist):factor(t)),
  rep_parallel = list(sim = "repeat", fit = "separate", model = "parallel")
)

run_spec <- function(spec, dt) {
  is_par <- identical(spec$model, "parallel")
  out <- suppressWarnings(suppressMessages(fastdid(
    dt, timevar = "time", unitvar = "unit", outcomevar = "y", cohortvar = "G1", cohortvar2 = "G2",
    result_type = if (is_par) "dynamic" else "dynamic_event",
    control_option = "notyet", control_type = "dr", boot = FALSE, full = TRUE,
    effect_model = spec$model, effect_fit = spec$fit,
    exper = if (is_par) list() else
      list(aggregate_scheme = "ifelse(event == 1, ifelse(e >= 0, 'first', 'pre'), 'second')"))))
  return(out)
}

set.seed(1)
data <- list(onoff = sim_onoff("none", N = N), `repeat` = sim_repeat("same", N = N))

results <- list()
times <- rbindlist(lapply(names(SPECS), function(nm) {
  spec <- SPECS[[nm]]
  el <- system.time(results[[nm]] <<- run_spec(spec, data[[spec$sim]]))[["elapsed"]]
  return(data.table(spec = nm, seconds = el))
}))
print(times)

if (Sys.getenv("PROF_RPROF") != "") {
  nm <- Sys.getenv("PROF_RPROF")
  tmp <- tempfile()
  Rprof(tmp, interval = 0.005)
  invisible(run_spec(SPECS[[nm]], data[[SPECS[[nm]]$sim]]))
  Rprof(NULL)
  s <- summaryRprof(tmp)
  print(head(s$by.total, 45))
  print(head(s$by.self, 20))
}

if (length(args) > 0) saveRDS(results, args[1])
