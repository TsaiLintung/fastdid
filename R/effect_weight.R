# the weights of an effect model ------------------------------------------------

#' The factored weights of the reported rows of an effect model on the cells.
#' @noRd
new_effect_weight <- function(D, terms, rows, cols) {
  # the weights are D + sum over the terms of X P C: see agent/ISSUES.md, entry 13
  return(structure(list(D = D, terms = terms, rows = rows, cols = cols),
                   class = "fastdid_effect_weight"))
}

#' The weights applied to the first-stage estimates, one row per reported row.
#' @noRd
ew_apply <- function(ew, v) {
  out <- as.vector(ew$D %*% v)
  for (tm in ew$terms) {
    out <- out + as.vector(tm$X %*% (tm$P %*% as.vector(tm$C %*% v)))
  }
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

#' The product of a weight matrix and the dense or factored weights of an earlier step.
#' @noRd
w_mult <- function(A, W) {
  if (inherits(W, "fastdid_effect_weight")) return(ew_left(A, W))
  return(A %*% W)
}

#' The number of reported rows and of first-stage cells.
#' @export
dim.fastdid_effect_weight <- function(x) {
  return(c(length(x$rows), length(x$cols)))
}

#' The dense matrix of the weights.
#' @export
as.matrix.fastdid_effect_weight <- function(x, ...) {
  out <- as.matrix(x$D)
  for (tm in x$terms) out <- out + as.matrix((tm$X %*% tm$P) %*% tm$C)
  dimnames(out) <- list(x$rows, x$cols)
  return(out)
}

#' A one-line summary of the weights.
#' @export
print.fastdid_effect_weight <- function(x, ...) {
  cat("<fastdid_effect_weight>", length(x$rows), "reported rows x", length(x$cols),
      "first-stage cells, in", length(x$terms),
      "fit component(s). as.matrix() gives the dense matrix.\n")
  return(invisible(x))
}

# the test of the effect model ------------------------------------------------

#' The over-identification test of one fit, on the mean residual of the bins `bin`.
#' @noRd
get_effect_overid <- function(fit, fs, bin) {
  ub <- sort(unique(bin))
  bi <- match(bin, ub)
  wb <- fit$w / rowsum(fit$w, bi)[bi]
  A <- Matrix::sparseMatrix(i = bi, j = seq_along(bin), x = wb,
                            dims = c(length(ub), length(bin)))
  # the mean residual of a bin is A (I - H) y, with H the fit
  M <- as.matrix(A - ((A %*% fit$X) %*% fit$pinv) %*% fit$XtW)
  W <- matrix(0, nrow(M), nrow(fs$cells))
  W[, fit$cells] <- M
  V <- lin_vcov(fs, list(W = W))
  r <- as.vector(M %*% fit$y)
  # a spanned bin has a mean residual of zero, so the cut is relative to A, not to M
  sm <- svd(M, nu = 0, nv = 0)$d
  df <- sum(sm > 1e-8 * max(svd(as.matrix(A), nu = 0, nv = 0)$d))
  bins <- data.table(bin = ub, n_cells = tabulate(bi, length(ub)), mean_resid = r,
                     se = sqrt(pmax(diag(V), 0)))
  if (df == 0) return(list(stat = 0, df = 0, pvalue = NA_real_, bins = bins))
  e <- eigen(V, symmetric = TRUE)
  keep <- seq_len(df)
  stat <- sum(as.vector(crossprod(e$vectors[, keep, drop = FALSE], r))^2 / e$values[keep])
  return(list(stat = stat, df = df, pvalue = stats::pchisq(stat, df, lower.tail = FALSE),
              bins = bins))
}
