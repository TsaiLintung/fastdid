# the weights of an effect model ------------------------------------------------

#' The weights of the reported rows of an effect model on the first-stage cells.
#'
#' A reported row is a clean cell, or a cell imputed from the fit. The weights
#' are `D + sum_c X_c P_c C_c`: `D` holds the clean cells and the own cell of a
#' confound row, and each fit component `c` adds its design rows `X_c`, the
#' pseudo-inverse `P_c`, and the weighted transpose `C_c` of its fit design.
#' An imputed row uses every fit cell, so the dense matrix has one row and one
#' column per cell. The factored form keeps the memory linear in the cells.
#'
#' @param D sparse, rows times cells.
#' @param terms a list of `X` (sparse, rows times parameters), `P` (dense), and
#'   `C` (sparse, parameters times cells).
#' @param rows,cols the names of the rows and of the cells.
#' @return an object of class `fastdid_effect_weight`. `as.matrix()` gives the
#'   dense matrix.
#' @noRd
new_effect_weight <- function(D, terms, rows, cols) {
  return(structure(list(D = D, terms = terms, rows = rows, cols = cols), class = "fastdid_effect_weight"))
}

#' The weights applied to the first-stage estimates, one row per reported row.
#' @noRd
ew_apply <- function(ew, v) {
  out <- as.vector(ew$D %*% v)
  for (tm in ew$terms) out <- out + as.vector(tm$X %*% (tm$P %*% as.vector(tm$C %*% v)))
  return(matrix(out, ncol = 1))
}

#' A dense matrix of targets times reported rows, times the weights.
#' @noRd
ew_left <- function(A, ew) {
  out <- as.matrix(A %*% ew$D)
  for (tm in ew$terms) out <- out + as.matrix(((A %*% tm$X) %*% tm$P) %*% tm$C)
  dimnames(out) <- list(rownames(A), ew$cols)
  return(out)
}

#' The weights of a subset of the reported rows.
#' @noRd
ew_rows <- function(ew, i) {
  terms <- lapply(ew$terms, function(tm) {
    tm$X <- tm$X[i, , drop = FALSE]
    return(tm)
  })
  return(new_effect_weight(ew$D[i, , drop = FALSE], terms, ew$rows[i], ew$cols))
}

#' The product of a weight matrix and the weights of an earlier step, dense or
#' factored.
#' @noRd
w_mult <- function(A, W) {
  if (inherits(W, "fastdid_effect_weight")) return(ew_left(A, W))
  return(A %*% W)
}

#' @export
dim.fastdid_effect_weight <- function(x) {
  return(c(length(x$rows), length(x$cols)))
}

#' @export
as.matrix.fastdid_effect_weight <- function(x, ...) {
  out <- as.matrix(x$D)
  for (tm in x$terms) out <- out + as.matrix((tm$X %*% tm$P) %*% tm$C)
  dimnames(out) <- list(x$rows, x$cols)
  return(out)
}

#' @export
print.fastdid_effect_weight <- function(x, ...) {
  cat("<fastdid_effect_weight>", length(x$rows), "reported rows x", length(x$cols),
      "first-stage cells, in", length(x$terms), "fit component(s). as.matrix() gives the dense matrix.\n")
  return(invisible(x))
}

# the test of the effect model ------------------------------------------------

#' The over-identification test of one fit, on fixed contrasts of the residual.
#'
#' The fit cells fall into bins, by default the last active event and its event
#' time (`exper$overid_by`). The statistic is the quadratic form of the mean
#' residual of each bin, weighted by the fit weights, in the pseudo-inverse of
#' its variance from the first stage. A test of every residual has as many
#' restrictions as cells, and its estimated variance is too noisy to invert
#' (see agent/ISSUES.md). A bin that the columns of the model span adds no
#' restriction. The bootstrap does not cover it.
#' @param bin the bin of each fit cell, in the order of `fit$cells`.
#' @return a list: `stat`, `df`, `pvalue`, and `bins` (the bin, its number of
#'   cells, its mean residual, and the standard error).
#' @noRd
get_effect_overid <- function(fit, fs, bin) {
  ub <- sort(unique(bin))
  bi <- match(bin, ub)
  wb <- fit$w / rowsum(fit$w, bi)[bi]
  A <- Matrix::sparseMatrix(i = bi, j = seq_along(bin), x = wb, dims = c(length(ub), length(bin)))
  # the mean residual of a bin is A (I - H) y, with H the fit
  M <- as.matrix(A - ((A %*% fit$X) %*% fit$pinv) %*% fit$XtW)
  W <- matrix(0, nrow(M), nrow(fs$cells))
  W[, fit$cells] <- M
  V <- lin_vcov(fs, list(W = W))
  r <- as.vector(M %*% fit$y)
  # a bin that the columns of the model span has a mean residual of zero by construction, so
  # the rank cut is relative to the bin means, not to the residual map
  sm <- svd(M, nu = 0, nv = 0)$d
  df <- sum(sm > 1e-8 * max(svd(as.matrix(A), nu = 0, nv = 0)$d))
  bins <- data.table(bin = ub, n_cells = tabulate(bi, length(ub)), mean_resid = r, se = sqrt(pmax(diag(V), 0)))
  if (df == 0) return(list(stat = 0, df = 0, pvalue = NA_real_, bins = bins))
  e <- eigen(V, symmetric = TRUE)
  keep <- seq_len(df)
  stat <- sum(as.vector(crossprod(e$vectors[, keep, drop = FALSE], r))^2 / e$values[keep])
  return(list(stat = stat, df = df, pvalue = stats::pchisq(stat, df, lower.tail = FALSE), bins = bins))
}
