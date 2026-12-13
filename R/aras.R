# ARAS: Additive Ratio Assessment
aras <- function(dmatrix, bcvec, weights, tiesmethod="average") {
  # Input checks
  if (!is.matrix(dmatrix) && !is.data.frame(dmatrix)) {
    stop("Decision matrix (dmatrix) must be a matrix or a data frame.")
  }
  if (!all(bcvec %in% c(-1, 1)) || length(bcvec) != ncol(dmatrix)) {
    stop("Benefit/cost vector (bcvec) must contain -1 (cost) or 1 (benefit) values and 
       have the same length as the number of criteria.")
  }

  n <- nrow(dmatrix)
  m <- ncol(dmatrix)
 
  if (!is.numeric(weights) || length(weights) != m) {
    stop("Weights must be a numeric vector with the same length as the number of criteria.")
  } 

  dmatrix <- as.matrix(dmatrix)

  # Optimal (ideal) row x0: maximum for benefit, minimum for cost criteria
  x0 <- ifelse(bcvec == 1, apply(dmatrix, 2, max), apply(dmatrix, 2, min))
  ematrix <- rbind(x0, dmatrix)

  # Sum normalization over the extended matrix (cost criteria use reciprocals)
  nmatrix <- calcnormal(ematrix, bcvec, type="sum")
  wmatrix <- sweep(nmatrix, 2, weights, "*")

  S <- rowSums(wmatrix)
  S0 <- S[1]
  Si <- S[-1]
  Ki <- Si / S0
  names(Si) <- rownames(dmatrix)
  names(Ki) <- rownames(dmatrix)

  ranking <- rank(-Ki, ties.method = tiesmethod)
  names(ranking) <- rownames(dmatrix)

  results <- list( Si = Si, Ki = Ki, rank = ranking)
  return(results)
}
