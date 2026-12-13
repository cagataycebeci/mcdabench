rankwilcox <- function(rankmat, alpha = 0.05, padjmethod = "none") {

  n <- nrow(rankmat)
  rnames <- rownames(rankmat)

  pvalmat <- matrix(
    NA,
    nrow = n,
    ncol = n,
    dimnames = list(rnames, rnames)
  )

  teststatmat <- matrix(
    NA,
    nrow = n,
    ncol = n,
    dimnames = list(rnames, rnames)
  )

  pvals <- numeric()

  for (i in 1:(n - 1)) {
    for (j in (i + 1):n) {

      group1 <- as.numeric(rankmat[i, ])
      group2 <- as.numeric(rankmat[j, ])

      keep <- complete.cases(group1, group2)
      group1 <- group1[keep]
      group2 <- group2[keep]

      if (length(group1) < 2) {
        
        pval <- 1
        test_stat <- 0
        
      } else {
        
        d <- group1 - group2

        if (all(d == 0)) {
          
          pval <- 1
          test_stat <- 0
          
        } else {
          
          wilcox_test <- tryCatch(
            suppressWarnings(
              wilcox.test(
                group1,
                group2,
                paired = TRUE,
                exact = FALSE
              )
            ),
            error = function(e) NULL
          )

          if (
            is.null(wilcox_test) ||
            is.null(wilcox_test$p.value) ||
            is.na(wilcox_test$p.value)
          ) {
            
            pval <- 1
            test_stat <- 0
            
          } else {
            
            pval <- wilcox_test$p.value
            test_stat <- round(
              as.numeric(wilcox_test$statistic),
              3
            )
            
          }
        }
      }

      pvalmat[i, j] <- pval
      pvalmat[j, i] <- pval

      teststatmat[i, j] <- test_stat
      teststatmat[j, i] <- test_stat

      pvals <- c(pvals, pval)
    }
  }

  adjpvals <- p.adjust(pvals, method = padjmethod)

  adjpvalmat <- matrix(
    NA,
    nrow = n,
    ncol = n,
    dimnames = list(rnames, rnames)
  )

  k <- 1

  for (i in 1:(n - 1)) {
    for (j in (i + 1):n) {

      adjpvalmat[i, j] <- adjpvals[k]
      adjpvalmat[j, i] <- adjpvals[k]

      k <- k + 1
    }
  }

  displaymat <- matrix(
    "",
    nrow = n,
    ncol = n,
    dimnames = list(rnames, rnames)
  )

  for (i in 1:n) {
    for (j in 1:n) {

      if (i < j) {
        displaymat[i, j] <-
          format(round(adjpvalmat[i, j], 2),
                 nsmall = 2)
      } else if (i > j) {
        displaymat[i, j] <-
          format(round(teststatmat[i, j], 2),
                 nsmall = 2)
      }
    }
  }

  displaymat <- as.data.frame(displaymat)

  return(list(
    alpha = alpha,
    p_adjmethod = padjmethod,
    pvalmat = pvalmat,
    adjpvalmat = adjpvalmat,
    displaymat = displaymat
  ))
}