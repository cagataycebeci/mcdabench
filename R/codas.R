codas <- function(dmatrix, bcvec, weights, thr = 0.02, tiesmethod="average") {
  # Input checks
  if (!is.matrix(dmatrix) && !is.data.frame(dmatrix)) {
    stop("Decision matirx (dmatrix) must be a matrix or a data frame.")
  }
  if (!is.numeric(weights) || length(weights) != ncol(dmatrix)) {
    stop("The weights must be a numeric vector with the same length as the number of criteria.")
  }
  if (!all(bcvec %in% c(-1, 1)) || length(bcvec) != ncol(dmatrix)) {
    stop("The benefit/cost vector (bcvec) must contain -1 (cost) or 1 (benefit) values and have the same length as the number of criteria.")
  }
  if (thr < 0 || thr > 1) {
    stop("The threshold (thr) must be between 0 and 1.")
  }
  
  # Linear normalization (benefit: x/max, cost: min/x)
  nmatrix <- calcnormal(X=dmatrix, bcvec=bcvec, type="zavadskas")

  # Weighted normalized matrix
  wmatrix <- sweep(nmatrix, 2, weights, "*")

  # Negative-ideal solution: the column minimum (all criteria are oriented, higher = better)
  niv <- apply(wmatrix, 2, min)

  # Euclidean and Taxicab distances from the negative-ideal solution
  edist <- apply(wmatrix, 1, function(x) sqrt(sum((x - niv)^2)))
  tdist <- apply(wmatrix, 1, function(x) sum(abs(x - niv)))

  # Relative assessment: h_ik = (E_i - E_k) + psi(E_i - E_k) * (T_i - T_k),
  # psi = 1 if |E_i - E_k| >= thr (tau), otherwise 0
  n <- nrow(wmatrix)
  pii <- numeric(n)
  for (i in 1:n) {
    de <- edist[i] - edist
    dt <- tdist[i] - tdist
    pii[i] <- sum(de + as.numeric(abs(de) >= thr) * dt)
  }

  ranking <- rank(-pii, ties.method = tiesmethod)
  names(ranking) <- rownames(dmatrix)

  results <- list(niv = niv, euc_dist = edist, tax_dist = tdist, pi_i = pii, rank = ranking)
  return(results)
}
