ocra <- function(dmatrix, bcvec, weights, tiesmethod = "average") {
  # Input Checks
  if (!is.matrix(dmatrix) && !is.data.frame(dmatrix)) {
    stop("Decision matrix (dmatrix) must be a matrix or a data frame.")
  }
  if (!all(bcvec %in% c(1, -1)) || length(bcvec) != ncol(dmatrix)) {
    stop("The benefit/cost vector (bcvec) must contain 1 (benefit) or -1 (cost) values.")
  }
  if (!is.numeric(weights) || length(weights) != ncol(dmatrix)) {
    stop("Weights must be a numeric vector with the same length as the number of criteria.")
  }

  n <- nrow(dmatrix)
  m <- ncol(dmatrix)

  dmatrix <- as.matrix(dmatrix)
  cmin <- apply(dmatrix, 2, min)
  cmax <- apply(dmatrix, 2, max)
  cmin[cmin == 0] <- 1e-6   # OCRA divides by the column minimum

  I <- rep(0, n)  # Input (cost) preference
  O <- rep(0, n)  # Output (benefit) preference
  for (j in seq_len(m)) {
    if (bcvec[j] == 1) {
      O <- O + weights[j] * (dmatrix[, j] - cmin[j]) / cmin[j]
    } else {
      I <- I + weights[j] * (cmax[j] - dmatrix[, j]) / cmin[j]
    }
  }
  I <- I - min(I)
  O <- O - min(O)
  P <- I + O - min(I + O)

  ranking <- rank(-P, ties.method = tiesmethod)
  names(ranking) <- rownames(dmatrix)

  results <- list(
    reference_values = cmin,
    cost_impact_I = I,
    benefit_impact_O = O,
    total_performance_P = P,
    rank = ranking
  )
  return(results)
}
