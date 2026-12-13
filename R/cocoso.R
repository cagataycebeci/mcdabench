cocoso <- function(dmatrix, bcvec, weights, lambda = 0.5, tiesmethod="average") {
  # Input checks
  if (!is.matrix(dmatrix) && !is.data.frame(dmatrix)) {
    stop("Decision matrix (dmatrix) must be a matrix or a data frame.")
  }
  if (!is.numeric(weights) || length(weights) != ncol(dmatrix)) {
    stop("weights must be a numeric vector with the same length as the number of criteria.")
  }
  if (!all(bcvec %in% c(-1, 1)) || length(bcvec) != ncol(dmatrix)) {
    stop("bcvec (benefit/cost vector) must contain -1 (cost) or 1 (benefit) values and have the same length as the number of criteria.")
  }
  if (lambda < 0 || lambda > 1) {
    stop("The lambda must be between 0 and 1.")
  }
  
  # Normalize the decision matrix (min-max; cost criteria reversed)
  nmatrix <- calcnormal(dmatrix, bcvec=bcvec, type="maxmin")

  # Weighted sum (WSM) and power-weighted sum (WPM) comparability sequences
  Si <- rowSums(sweep(nmatrix, 2, weights, "*"))
  Pi <- rowSums(sweep(nmatrix, 2, weights, "^"))

  # Three appraisal scores. The minima are bounded away from zero because an
  # alternative that is worst on every criterion has S_i = P_i = 0.
  eps <- 1e-6
  kia <- (Si + Pi) / sum(Si + Pi)
  kib <- Si / max(min(Si), eps) + Pi / max(min(Pi), eps)
  kic <- (lambda * Si + (1 - lambda) * Pi) / (lambda * max(Si) + (1 - lambda) * max(Pi))

  Ki <- (kia * kib * kic)^(1 / 3) + (1 / 3) * (kia + kib + kic)

  ranking <- rank(-Ki, ties.method = tiesmethod)
  names(ranking) <- rownames(dmatrix)

  results <- list(S_i = Si, P_i = Pi, k_ia = kia, k_ib = kib, k_ic = kic, k_i = Ki, rank = ranking)
  return(results)
}
