# MACONT 6
macont6 <- function(dmatrix, bcvec, weights, p=0.4, q=0.3, delta=0.5, theta=0.5, tiesmethod="average") {
  if (!is.matrix(dmatrix) && !is.data.frame(dmatrix)) {
    stop("Decision matrix (dmatrix) must be a matrix or a data frame.")
  }
  if (!is.numeric(weights) || length(weights) != ncol(dmatrix)) {
    stop("The weights must be a numeric vector with the same length as the number of criteria.")
  }
  if (!all(bcvec %in% c(-1, 1)) || length(bcvec) != ncol(dmatrix)) {
    stop("The benefit/cost vector (bcvec) must contain -1 (cost) or 1 (benefit) values and have the same length as the number of criteria.")
  }

  if (!is.numeric(weights) || length(weights) != ncol(dmatrix)) {
      stop("Weights must be a numeric vector with the same length as the number of criteria.")
  }

  m <- nrow(dmatrix)
  n <- ncol(dmatrix)

  if (p < 0 || q < 0 || p + q > 1) {
    stop("p and q must be non-negative and p + q must not exceed 1.")
  }

  # Three normalizations: sum-based, ratio-based and max-min
  nmatrix1 <- calcnormal(dmatrix, bcvec, type="sum")
  nmatrix2 <- calcnormal(dmatrix, bcvec, type="zavadskas")
  nmatrix3 <- calcnormal(dmatrix, bcvec, type="maxmin")

  # Mixed (balanced) normalization
  xbmatrix <- p * nmatrix1 + q * nmatrix2 + (1 - p - q) * nmatrix3

  # Deviations from the virtual reference (column means)
  devmatrix <- sweep(xbmatrix, 2, colMeans(xbmatrix), "-")
  wdev <- sweep(devmatrix, 2, weights, "*")

  # rho_i: signed weighted sum of deviations
  rho <- rowSums(wdev)

  # zeta_i: geometric ratio of the above-average to the below-average deviations
  zeta <- numeric(m)
  for (i in 1:m) {
    above <- devmatrix[i, ] > 0
    below <- devmatrix[i, ] < 0
    zeta[i] <- prod(devmatrix[i, above]^weights[above]) /
               prod((-devmatrix[i, below])^weights[below])
  }

  S1 <- delta * rho / sqrt(sum(rho^2)) + (1 - delta) * zeta / sqrt(sum(zeta^2))
  S2 <- theta * apply(wdev, 1, max) + (1 - theta) * apply(wdev, 1, min)

  # Final comprehensive score
  S <- 0.5 * (S1 + S2 / sqrt(sum(S2^2)))

  ranking <- rank(-S, ties.method=tiesmethod)

  results <- list(
    balance_matrix = xbmatrix,
    S1_values = S1,
    S2_values = S2,
    comprehensive_scores = S,
    rank = ranking
  )
  return(results)
}
