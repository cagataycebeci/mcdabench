# Alternative Ranking Order Method Accounting for Two Step Normalization (AROMAN)
aroman <- function(dmatrix, bcvec, weights, beta=0.5, lambda=0.5, tiesmethod="average") {
  if (!is.matrix(dmatrix) && !is.data.frame(dmatrix)) {
    stop("Decision matrix (dmatrix) must be a matrix or a data frame.")
  }
  if (!all(bcvec %in% c(-1, 1)) || length(bcvec) != ncol(dmatrix)) {
    stop("The benefit/cost vector (bcvec) must contain -1 (cost) or 1 (benefit) values and have the same length as the number of criteria.")
  }
  if(beta < 0 || beta> 1) 
    stop("Beta must be between 0 and 1.")
 
  if(!is.null(lambda) && (lambda < 0 || lambda > 1))
    stop("Lambda must be between 0 and 1 (or NULL).")
  
  m <- nrow(dmatrix) 
  n <- ncol(dmatrix) 
  m <- nrow(dmatrix)
  n <- ncol(dmatrix)

  if(missing(weights)){
    W <- rep(1/n, n)
  } else {
    if(length(weights) != n) {
      stop("Check the lenght of weights vector.")
    }
    W <- weights
  }

  dmatrix <- as.matrix(dmatrix)

  # Two-step normalization (Bošković et al., 2023). The criterion type is NOT used here:
  # it enters through the separate sums L (cost) and A (benefit) below.
  tmm <- sweep(sweep(dmatrix, 2, apply(dmatrix, 2, min), "-"), 2,
               apply(dmatrix, 2, max) - apply(dmatrix, 2, min), "/")
  tmm[is.nan(tmm)] <- 0
  tvec <- sweep(dmatrix, 2, sqrt(colSums(dmatrix^2)), "/")
  Tnorm <- (beta * tmm + (1 - beta) * tvec) / 2

  # Weighted normalized matrix
  That <- sweep(Tnorm, 2, W, "*")

  # Sums over cost (min-type) and benefit (max-type) criteria
  L <- rowSums(That[, bcvec == -1, drop = FALSE])
  A <- rowSums(That[, bcvec == 1, drop = FALSE])

  # lambda = NULL uses the total weight of the cost criteria (Bošković et al., 2023)
  if (is.null(lambda)) lambda <- sum(W[bcvec == -1])

  # Final score: higher is better
  R <- exp(A^(1 - lambda) - L^lambda)
  names(R) <- rownames(dmatrix)

  ranking <- rank(-R, ties.method=tiesmethod)
  names(ranking) <- rownames(dmatrix)

  results <- list(
    L = L,
    A = A,
    R = R,
    rank = ranking
  )
  return(results)
}
