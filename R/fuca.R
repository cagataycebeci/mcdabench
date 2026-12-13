fuca <- function(dmatrix, bcvec, weights, tiesmethod="average") {
  # Input checks
  if (!is.matrix(dmatrix) && !is.data.frame(dmatrix)) {
    stop("Decision matrix (dmatrix) must be a matrix or a data frame.")
  }
  if (!is.numeric(weights) || length(weights) != ncol(dmatrix)) {
    stop("The weights must be a numeric vector with the same length as the number of criteria.")
  }
  if (!all(bcvec %in% c(-1, 1)) || length(bcvec) != ncol(dmatrix)) {
    stop("The benefit/cost vector (bcvec) must contain -1 (cost) or 1 (benefit) values and have the same length as the number of criteria.")
  }
  if (abs(sum(weights) - 1) > 1e-6) {
    stop("The sum of the weights must be 1.")
  }
  
  n <- nrow(dmatrix)
  m <- ncol(dmatrix)
  
  rmatrix <- matrix(0, nrow = n, ncol = m)
  colnames(rmatrix) <- colnames(dmatrix)
  rownames(rmatrix) <- rownames(dmatrix)

  for (j in 1:m) {
    values <- dmatrix[, j]
    # Best alternative gets the highest score (n) for both benefit and cost criteria
    original_order_ranks <- rank(if (bcvec[j] == 1) values else -values, ties.method = tiesmethod)
    rmatrix[, j] <- original_order_ranks
  }

  weighted_rank_scores <- rowSums(sweep(rmatrix, 2, weights, "*"))
  
  ranking <- rank(-weighted_rank_scores, ties.method = tiesmethod)
  names(ranking) <- rownames(dmatrix)
  
  results <- list(
    Rank_Matrix = rmatrix,
    Weighted_Rank_Scores = weighted_rank_scores,
    rank = ranking
  )
  return(results)
}
