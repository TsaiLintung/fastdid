# effect model scheme ----------------------------------------------------------

#' The scheme for a formula-based second stage.
#'
#' A cell equals the pure target effect plus the confounding effect. The user
#' models one component as a linear function of cell features. The model is fit
#' by weighted least squares on the cells where the component is observed alone
#' (the clean cells), and imputed into the confounded cells. A cell is estimable
#' when its regressor row lies in the row space of the fit design. The imputed
#' value is then a linear combination of first-stage cells, so the weights slot
#' into the same contract as `get_es_scheme()`.
#'
#' Fit modes: `"separate"` fits one component on its clean cells. `"joint"`
#' models the sequential marginal effect of every event in the order of the
#' cohort columns and fits on every cell; the cell is the telescoping sum of
#' the marginal effects of its active events, so no additivity is assumed.
#' `"ordered"` is the same for the k-th occurrence of one event kind, and
#' `"state"` models the cell by its state.
#'
#' @param cells the cell table from `get_cell_table()`.
#' @param att the first-stage estimates.
#' @param fs the first stage, for the over-identification test.
#' @return a list: `group_time` (the reported rows), `es_det_weight`,
#'   `es_sto_weight` (zero), `missing` (the rows that are not estimable alone),
#'   `miss` (their design rows and the fits), and `diag` (weights, cells, fit,
#'   overid).
#' @noRd
get_effect_scheme <- function(cells, att, fs, p) {
  tab <- build_effect_table(cells, p)
  K <- nrow(tab)

  # the direct rows: a clean cell is the pure target effect, pre-periods included
  direct <- tab[clean1 == TRUE & is.finite(first)]
  direct[, `:=`(event = 1L, e = t - first, component = "direct", estimable = TRUE, leverage = 0, e_gap = 0,
                xi = NA_integer_, dval = 1, xsign = NA_real_)]
  if (p$effect_fit %in% c("ordered", "state")) direct[, `:=`(level = L1, level_prev = 0)]
  rep_rows <- direct
  fits <- list()
  xrows <- list()

  if (p$effect_kind != "unrestricted") {
    long <- switch(p$effect_fit,
                   separate = build_component_rows(tab, p),
                   state = build_state_rows(tab, p),
                   build_event_rows(tab, p))
    long[, lid := .I] # a cell has one row per modeled event, so the cell index is not unique
    if (p$effect_fit == "state") { # the state before event k is the row of event k - 1
      long[, lid_prev := lid[match(paste(cell, event - 1L), paste(cell, event))]]
    }
    X <- build_design(p$effect_model, long)

    # fit each component, and record the design row of each modeled row
    for (comp in unique(long[, component])) {
      in_comp <- long[, component == comp]
      lr <- long[in_comp]
      Xc <- X[in_comp, , drop = FALSE]
      fit_long <- lr[, fit]
      tr <- lr[target == TRUE]
      if (nrow(tr) == 0) next
      # a component with no clean cell identifies nothing
      if (!any(fit_long)) {
        tr[, `:=`(estimable = FALSE, leverage = NA_real_, e_gap = NA_real_, dval = NA_real_, xsign = NA_real_)]
        if (comp == "confound") tr[, `:=`(event = 1L, e = e1)]
        rep_rows <- rbind(rep_rows, tr, fill = TRUE)
        next
      }
      # a stacked design sums the event rows of a cell
      fit_cells <- sort(unique(lr[fit_long, cell]))
      S <- Matrix::sparseMatrix(i = match(lr[fit_long, cell], fit_cells), j = seq_len(sum(fit_long)), x = 1,
                                dims = c(length(fit_cells), sum(fit_long)))
      Xf <- S %*% Xc[fit_long, , drop = FALSE]
      fit <- wls_fit(Xf, as.vector(att)[fit_cells], tab[fit_cells, pg], p$exper$effect_tol)
      fit$cells <- fit_cells
      fit$component <- comp
      # the bin of a fit cell for the test reads the row of its last active event
      last <- lr[fit_long][order(cell, -event)][!duplicated(cell)]
      fit$bin <- rep_len(as.character(last[, eval(parse(text = p$exper$overid_by))]), nrow(last))
      fits[[comp]] <- fit

      # the event-time gap to the last fit cell of the same cohort and event
      own_max <- lr[fit == TRUE, .(emax = max(e)), by = .(G, event)]
      tr <- merge(tr, own_max, by = c("G", "event"), all.x = TRUE, sort = FALSE)
      tr[, e_gap := pmax(e - emax, 0)]
      Xt <- Xc[match(tr[, lid], lr[, lid]), , drop = FALSE]
      if (comp == "state") { # the marginal effect of event k is the state after it minus the state before it
        prev <- match(tr[, lid_prev], lr[, lid])
        Xp <- Matrix::Diagonal(x = as.numeric(!is.na(prev))) %*% Xc[ifelse(is.na(prev), 1L, prev), , drop = FALSE]
        Xt <- Xt - Xp
      }
      tr[, xi := .I]
      xrows[[comp]] <- Xt

      est <- rows_estimable(Xt, fit, p$exper$effect_tol)
      lev <- rep(NA_real_, nrow(tr))
      lev[est] <- rows_leverage(Xt[est, , drop = FALSE], fit)
      # the interacted target effect of a confound row is the cell minus the confounding effect
      confound <- comp == "confound"
      tr[, `:=`(estimable = est, leverage = lev, dval = if (confound) 1 else NA_real_,
                xsign = fifelse(est, if (confound) -1 else 1, NA_real_))]
      # the reported row is the effect of event 1, whichever component was modeled
      if (confound) tr[, `:=`(event = 1L, e = e1)]
      rep_rows <- rbind(rep_rows, tr, fill = TRUE)
    }
  }

  return(finish_effect_scheme(rep_rows, tab, fits, xrows, p, att, fs))
}

#' Order the reported rows, split the rows that are not estimable alone from
#' them, and build the diagnostics.
#' @noRd
finish_effect_scheme <- function(rep_rows, tab, fits, xrows, p, att, fs) {
  M <- 1L + length(p$cohortvar2)
  gcol <- paste0("G", seq_len(M))
  rep_rows[, prio := match(component, c("direct", "target", "confound", "joint", "state"))]
  do.call(setorderv, c(list(rep_rows), list(c("time", "mg", gcol, "event", "prio"))))

  # the effect of event 1 of a cohort with a confounding event in the same period is in no target
  same <- rep_rows[, component != "direct" & event == 1L & first == gp]
  message_same_period(tab[cell %in% rep_rows[same, cell], unique(G)], tab)
  if (anyDuplicated(rep_rows[!same, paste(cell, event)])) {
    stop("a cell has two rows for one event. please report this to the maintainer.")
  }
  keep <- rep_rows[, estimable & !same]
  if (!any(keep)) {
    stop("no cell is estimable under the effect model.")
  }
  if (!rep_rows[keep, any(event == 1L & e >= -p$anticipation)]) {
    warning("no event-specific post-period effect is identified for any cohort. ",
            "check that some cohort has the first event at a different time than the confounding events.")
  }

  weight <- effect_weight(rep_rows[keep], fits, xrows, tab)
  diag <- list(
    weights = weight,
    cells = rep_rows[, .(G, time, event, component, estimable, leverage, e_gap)],
    fit = lapply(fits, function(f) fit_summary(f, att, tab)),
    overid = lapply(fits, function(f) get_effect_overid(f, fs, f$bin))
  )

  # the levels of a switch serve a custom aggregation, for example one target per move
  out_cols <- c("G", "time", "pg", "mg", gcol, "event", "e", "component")
  if (!allNA(p$exper$event_level)) out_cols <- c(out_cols, "level", "level_prev")
  out <- rep_rows[keep, out_cols, with = FALSE]
  missing <- rep_rows[!estimable & !same, c(out_cols, "cell", "xi"), with = FALSE]
  return(list(group_time = out, es_det_weight = weight, es_sto_weight = NULL, missing = missing,
              miss = list(X = xrows, fits = fits), diag = diag))
}

#' The factored weights of the reported rows, from the design row of each one.
#' @noRd
effect_weight <- function(rows, fits, xrows, tab) {
  n <- nrow(rows)
  K <- nrow(tab)
  d <- rows[, which(!is.na(dval))]
  D <- Matrix::sparseMatrix(i = d, j = rows[d, cell], x = rows[d, dval], dims = c(n, K))
  terms <- list()
  for (comp in names(fits)) {
    fit <- fits[[comp]]
    r <- rows[, which(component == comp & !is.na(xsign))]
    if (!length(r)) next
    # a row of the selection matrix carries the sign of the row
    Sel <- Matrix::sparseMatrix(i = r, j = seq_along(r), x = rows[r, xsign], dims = c(n, length(r)))
    tw <- Matrix::summary(fit$XtW)
    C <- Matrix::sparseMatrix(i = tw$i, j = fit$cells[tw$j], x = tw$x, dims = c(ncol(fit$X), K))
    terms[[comp]] <- list(X = Sel %*% xrows[[comp]][rows[r, xi], , drop = FALSE], P = fit$pinv, C = C)
  }
  return(new_effect_weight(D, terms, rows = rows[, paste0(G, ".", time, ".", event)],
                           cols = tab[, paste0(G, ".", time)]))
}

#' Say how many cohorts are out of every target because the first event and a
#' confounding event are in the same period.
#' @noRd
message_same_period <- function(cohorts, cells) {
  if (length(cohorts) == 0) return(invisible(NULL))
  sizes <- unique(cells[is.finite(G1), .(G, pg)])
  share <- sizes[G %in% cohorts, sum(pg)] / sizes[, sum(pg)]
  message(length(cohorts), " cohort(s) have the first event and a confounding event in the same period. ",
          "the effects after the event of these cohorts are in no summary. ",
          "their share of the treated units is ", signif(share, 3), ".")
  return(invisible(NULL))
}

# cell features ----------------------------------------------------------------

#' The cell table with the features that a formula can use.
#'
#' Adds the cell index, the event times `e1..eM`, the earliest confounding
#' date `gp`, the confounding profile `gconf`, and the windows: `active1` and
#' `clean1` for the target effect, `activec` and `cleanc` for the confounding
#' effect. The windows use the anticipation of each event. `first` is the date
#' of the target event. With ordered events the target event is the first
#' switch, and `clean1` ends at the second switch.
#' @noRd
build_effect_table <- function(cells, p) {
  tab <- copy(cells)
  M <- 1L + length(p$cohortvar2)
  tab[, cell := .I]
  tab[, ord := .I]
  tab[, gvec := G]
  tab[, t := as.numeric(time)]
  for (d in seq_len(M)) {
    tab[, (paste0("e", d)) := t - get(paste0("G", d))]
  }
  tab[, gp := gprime(G)]
  tab[, gconf := str_split_fixed(G, "-", 2)[, 2]]
  a1 <- p$anticipation
  a2 <- p$anticipation2
  tab[, first := G1]
  if (p$effect_fit %in% c("ordered", "state")) {
    add_switch_columns(tab, M, p$exper$event_level)
    tab[, `:=`(first = S1, gp = S2)]
  }
  tab[, active1 := t >= first - a1]
  tab[, clean1 := t < gp - a2]
  tab[, activec := t >= gp - a2]
  tab[, cleanc := t < first - a1]
  return(tab)
}

#' The switches of an ordered treatment, by reference.
#'
#' Adds the date `S_k` of the k-th switch and the level `L_k` that it moves
#' the treatment to. Without `event_level` the cohort columns are in the order
#' of the switches and the level is the parity, the status of an on-and-off
#' treatment. With `event_level` a cohort column is one event "switch to this
#' level", so the k-th switch of a cohort is its k-th date.
#' @noRd
add_switch_columns <- function(tab, M, event_level) {
  dates <- as.matrix(tab[, paste0("G", seq_len(M)), with = FALSE])
  if (allNA(event_level)) {
    sw <- matrix(seq_len(M), nrow(tab), M, byrow = TRUE)
    event_level <- seq_len(M) %% 2L
  } else {
    sw <- t(apply(dates, 1, order))
  }
  # `set` reads no column of `tab`, so a local name cannot collide with one
  for (k in seq_len(M)) {
    set(tab, j = paste0("S", k), value = dates[cbind(seq_len(nrow(tab)), sw[, k])])
    set(tab, j = paste0("L", k), value = event_level[sw[, k]])
  }
  return(invisible(tab))
}

#' Add the features of switch `k` to its rows, by reference: the date, the
#' event time, the level after the switch and before it, and the history.
#' With `event_level` the history holds the level of each switch as well.
#' @noRd
set_switch_features <- function(r, k, p) {
  r[, `:=`(event = as.integer(k), gown = as.character(get(paste0("S", k))), e = t - get(paste0("S", k)),
           level = get(paste0("L", k)), level_prev = if (k == 1L) 0 else get(paste0("L", k - 1L)))]
  r[, gactive := gown]
  hist <- lapply(seq_len(k), function(j) {
    if (allNA(p$exper$event_level)) return(r[, as.character(get(paste0("S", j)))])
    r[, paste0(get(paste0("S", j)), ":", get(paste0("L", j)))]
  })
  r[, ghist := do.call(paste, c(hist, list(sep = "-")))]
  return(invisible(r))
}

#' One row per cell and modeled component, for the separate fit.
#'
#' The target component has one row per cell where event 1 is active. Its fit
#' set is the clean cells. The confounding component has one row per cell where
#' a confounding event is active. Its fit set is the cells before event 1.
#' `gactive` is the confounding profile active at `t`, so a control cohort with
#' an extra active event gets its own column.
#' @noRd
build_component_rows <- function(tab, p) {
  M <- 1L + length(p$cohortvar2)
  a2 <- p$anticipation2

  target <- tab[active1 == TRUE & is.finite(G1)]
  target[, `:=`(component = "target", event = 1L, gown = as.character(G1), gactive = as.character(G1),
                ghist = as.character(G1), e = e1)]
  target[, fit := clean1]
  # a cohort treated and confounded in the same period is tried under both components
  target[, target := !clean1 & G1 <= gp]

  confound <- tab[activec == TRUE]
  confound[, `:=`(component = "confound", event = 2L, gown = gconf, ghist = gconf, e = t - gp)]
  active_dates <- lapply(2:M, function(d) {
    confound[, ifelse(t >= get(paste0("G", d)) - a2, as.character(get(paste0("G", d))), "Inf")]
  })
  confound[, gactive := do.call(paste, c(active_dates, list(sep = "-")))]
  confound[, fit := cleanc]
  confound[, target := active1 & G1 >= gp]

  rows <- rbind(target, confound)
  return(rows)
}

#' One row per cell and active event, for the stacked fits.
#'
#' The design row of a cell is the sum of its event rows. `ghist` is the
#' cohort vector truncated at the event, so a formula can stratify on the
#' history of earlier events. In the ordered fit the event is the k-th switch.
#' @noRd
build_event_rows <- function(tab, p) {
  M <- 1L + length(p$cohortvar2)
  a <- c(p$anticipation, rep(p$anticipation2, M - 1))
  rows <- rbindlist(lapply(seq_len(M), function(d) {
    if (p$effect_fit == "ordered") {
      r <- tab[t >= get(paste0("S", d)) - a[d]]
      if (nrow(r) == 0) return(NULL)
      r[, component := "joint"]
      return(set_switch_features(r, d, p))
    }
    r <- tab[t >= get(paste0("G", d)) - a[d]]
    if (nrow(r) == 0) return(NULL)
    r[, `:=`(component = "joint", event = as.integer(d), gown = as.character(get(paste0("G", d))),
             e = get(paste0("e", d)))]
    r[, gactive := gown]
    r[, ghist := do.call(paste, c(lapply(seq_len(d), function(k) as.character(get(paste0("G", k)))), list(sep = "-")))]
    r
  }))
  rows[, fit := TRUE]
  # a clean cell of event 1 is reported as it is
  rows[, target := !(event == 1L & clean1)]
  return(rows)
}

#' One row per cell and number of active events, for the state fit.
#'
#' The cell is a function of its state: the number of active events `nact`,
#' the current `level` of the treatment, the `status` (1 when the level is not
#' zero, the "on" state of an on-and-off treatment), and the time since the
#' last active event `e`. The row of event `k` describes the state after the
#' first `k` events. The actual state of the cell is its fit row, and the
#' marginal effect of event `k` is the difference between the states after `k`
#' and after `k - 1` events.
#' @noRd
build_state_rows <- function(tab, p) {
  M <- 1L + length(p$cohortvar2)
  a <- p$anticipation
  nact <- Reduce(`+`, lapply(seq_len(M), function(d) as.integer(tab[, t >= get(paste0("G", d)) - a])))
  tab[, nact_cell := nact]
  rows <- rbindlist(lapply(seq_len(M), function(k) {
    r <- tab[nact_cell >= k]
    if (nrow(r) == 0) return(NULL)
    r[, `:=`(component = "state", nact = as.integer(k))]
    set_switch_features(r, k, p)
    r[, status := as.integer(level != 0)]
    r
  }))
  rows[, fit := event == nact_cell]
  rows[, target := !(event == 1L & clean1)]
  return(rows)
}

#' The design matrix of the long rows.
#'
#' One `model.matrix()` call over every row, so the factor levels and the
#' polynomial bases are shared between the fit rows and the target rows.
#' @noRd
build_design <- function(formula, long) {
  vars <- all.vars(formula)
  allowed <- names(long)
  bad <- setdiff(vars, allowed)
  if (length(bad) > 0) {
    stop("the effect model uses ", paste(bad, collapse = ", "), ". the available variables are: ",
         "gvec, t, event, e, gown, gactive, ghist, G1..GM, e1..eM, level and level_prev in the ordered ",
         "and the state fit, and status, nact in the state fit.")
  }
  X <- tryCatch({
    mf <- stats::model.frame(formula, data = long, na.action = stats::na.pass)
    Matrix::sparse.model.matrix(formula, mf)
  }, error = function(err) {
    stop("the effect model cannot be built: ", conditionMessage(err),
         ". an event time `e2..eM` is infinite for a cohort without that event; use `e` and `gown`.")
  })
  if (any(!is.finite(X@x))) {
    stop("the effect model has a non-finite regressor. an event time `e2..eM` is infinite for a cohort ",
         "without that event; use `e` and `gown`, which refer to the modeled event.")
  }
  return(X)
}

# linear algebra ---------------------------------------------------------------

#' Weighted least squares through the SVD of the normal matrix.
#'
#' The singular values below `tol` times the largest are treated as zero. The
#' right singular vectors that remain span the row space of the design, which
#' the estimability check reads.
#' @return a list: `pinv`, `rank`, `V`, `X`, `w`, `XtW` (the weighted transpose), `y`, `coef`,
#'   `fitted`, `resid`.
#' @noRd
wls_fit <- function(X, y, w, tol) {
  XtW <- Matrix::t(X) %*% Matrix::Diagonal(x = w)
  A <- as.matrix(XtW %*% X)
  s <- svd(A)
  keep <- s$d > tol * max(s$d, .Machine$double.eps)
  V <- s$v[, keep, drop = FALSE]
  pinv <- V %*% (t(V) / s$d[keep])
  coef <- as.vector(pinv %*% as.vector(XtW %*% y))
  fitted <- as.vector(X %*% coef)
  return(list(pinv = pinv, rank = sum(keep), V = V, X = X, w = w, XtW = XtW, y = y,
              coef = stats::setNames(coef, colnames(X)), fitted = fitted, resid = y - fitted))
}

#' Is the regressor row in the row space of the fit design?
#' @noRd
is_estimable <- function(x, fit, tol) {
  return(rows_estimable(matrix(x, nrow = 1), fit, tol))
}

#' Is each row of `X` in the row space of the fit design?
#'
#' The columns of `V` are orthonormal, so the squared distance of a row to the
#' row space is its squared norm minus the squared norm of its projection. The
#' rows go in chunks, because `X V` is dense.
#' @noRd
rows_estimable <- function(X, fit, tol) {
  out <- logical(nrow(X))
  for (i in row_chunks(nrow(X))) {
    x <- X[i, , drop = FALSE]
    nx <- Matrix::rowSums(x^2)
    r2 <- pmax(nx - rowSums(as.matrix(x %*% fit$V)^2), 0)
    out[i] <- sqrt(r2) <= sqrt(tol) * pmax(1, sqrt(nx))
  }
  return(out)
}

#' The leverage `x' P x` of each row of `X`, in chunks.
#' @noRd
rows_leverage <- function(X, fit) {
  out <- numeric(nrow(X))
  for (i in row_chunks(nrow(X))) {
    x <- X[i, , drop = FALSE]
    out[i] <- Matrix::rowSums(as.matrix(x %*% fit$pinv) * x)
  }
  return(out)
}

#' The row indices in chunks of at most `size`.
#' @noRd
row_chunks <- function(n, size = 20000L) {
  return(split(seq_len(n), ceiling(seq_len(n) / size)))
}

#' The weight of each fit cell in the imputed value `x' beta`.
#' @noRd
impute_weights <- function(x, fit) {
  return(as.vector(crossprod(fit$pinv %*% as.vector(x), fit$XtW)))
}

#' The weights of the first-stage cells in a weighted sum of rows that are not
#' estimable alone.
#'
#' The sum is estimable when the weighted sum of the design rows of each
#' component lies in the row space of its fit design.
#'
#' @param miss the design rows `X` and the `fits`, by component.
#' @param rows the rows of the sum: `component`, `xi` (the row of `X`), `cell`.
#' @param a the weight of each row.
#' @return the weights of the `K` first-stage cells, or NULL when the sum is
#'   not estimable.
#' @noRd
impute_sum <- function(miss, rows, a, K, tol) {
  out <- numeric(K)
  for (comp in unique(rows[, component])) {
    fit <- miss$fits[[comp]]
    if (is.null(fit)) return(NULL)
    i <- which(rows[, component] == comp)
    x <- Matrix::colSums(miss$X[[comp]][rows[i, xi], , drop = FALSE] * a[i])
    if (!is_estimable(x, fit, tol)) return(NULL)
    w <- impute_weights(x, fit)
    if (comp == "confound") { # the interacted target effect is the cell minus the confounding effect
      out[fit$cells] <- out[fit$cells] - w
      out <- out + tabulate_sum(rows[i, cell], a[i], K)
    } else {
      out[fit$cells] <- out[fit$cells] + w
    }
  }
  return(out)
}

# diagnostics ------------------------------------------------------------------

#' A summary of one fit: the formula, the size, the rank, the coefficients,
#' and the residual of every fit cell.
#' @noRd
fit_summary <- function(fit, att, tab) {
  list(
    component = fit$component,
    n_fit = length(fit$cells),
    rank = fit$rank,
    coef = fit$coef,
    residuals = data.table(G = tab[fit$cells, G], time = tab[fit$cells, time],
                           att = fit$y, fitted = fit$fitted, resid = fit$resid)
  )
}

#' The over-identification test of one fit.
#'
#' The residual of the fit cells is a linear combination of first-stage cells,
#' so its variance comes from the first stage. The statistic is the
#' residual quadratic form in the pseudo-inverse of that variance, with the
#' degrees of freedom of the null space. The bootstrap does not cover it.
#' @noRd
get_effect_overid <- function(fit, fs) {
  n <- length(fit$cells)
  H <- fit$X %*% fit$pinv %*% fit$XtW
  R <- diag(n) - H
  W <- matrix(0, n, nrow(fs$cells))
  W[, fit$cells] <- R
  V <- lin_vcov(fs, list(W = W))
  r <- fit$resid
  df <- n - fit$rank
  if (df <= 0) return(list(stat = 0, df = 0, pvalue = NA_real_))
  s <- svd(V)
  keep <- s$d > 1e-10 * max(s$d)
  Vinv <- s$v[, keep, drop = FALSE] %*% (t(s$u[, keep, drop = FALSE]) / s$d[keep])
  stat <- as.numeric(t(r) %*% Vinv %*% r)
  list(stat = stat, df = df, pvalue = stats::pchisq(stat, df, lower.tail = FALSE))
}
