boxplotmcda <- function(datamatrix, labels = NULL, colors = NULL, mt = NULL, ...) {
  
  datamatrix <- as.matrix(datamatrix)
  
  if (!is.numeric(datamatrix)) {
    stop("datamatrix must be numeric.")
  }
  
  k <- ncol(datamatrix)
  
  if (is.null(colors)) {
    colors <- rainbow(k)
  }
  
  if (length(colors) < k) {
    stop("Length of 'colors' must be at least the number of columns in datamatrix.")
  }
  
  if (is.null(labels)) {
    labels <- paste0("C", seq_len(k))
  }
  
  if (length(labels) != k) {
    stop("Length of 'labels' must match the number of columns in datamatrix.")
  }
  
  res <- boxplot(datamatrix,
                 col = colors,
                 xaxt = "n",
                 main = mt,
                 ...)
  
  axis(1, at = seq_len(k), labels = labels, las = 2)
  grid(lty = "dotted", col = "grey")
  
  invisible(res)
}