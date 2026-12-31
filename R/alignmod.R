alignmod <- 
  function(baselist, newlist, cnfac, isp2 = NULL, fourway = NULL) 
{
    if ((isp2 == TRUE) && (fourway == TRUE)) {
      Hmat <- abs(congru(baselist$B, newlist$B)) 
      Hmat <- Hmat * abs(congru(baselist$C, newlist$C))
      Hmat[!(is.finite(Hmat))] <- 0
      neword <- as.integer(solve_LSAP(Hmat, maximum = TRUE))
      newlist$A <- lapply(newlist$A, function(mat) mat[, neword, drop = FALSE])
      newlist$B <- newlist$B[, neword, drop = FALSE]
      newlist$C <- newlist$C[, neword, drop = FALSE]
      newlist$D <- newlist$D[, neword, drop = FALSE]
      newlist$predw <- newlist$predw[, neword, drop = FALSE]
      newlist$Phi <- newlist$Phi[neword, neword, drop = FALSE]
    } else if ((isp2 == TRUE) && (fourway == FALSE)) {
      Hmat <- abs(congru(baselist$B, newlist$B))
      Hmat[!(is.finite(Hmat))] <- 0
      neword <- as.integer(solve_LSAP(Hmat, maximum = TRUE))
      newlist$A <- lapply(newlist$A, function(mat) mat[, neword, drop = FALSE])
      newlist$B <- newlist$B[, neword, drop = FALSE]
      newlist$C <- newlist$C[, neword, drop = FALSE]
      newlist$predw <- newlist$predw[, neword, drop = FALSE]
      newlist$Phi <- newlist$Phi[neword, neword, drop = FALSE]
    } else if ((isp2 == FALSE) && (fourway == TRUE)) {
      Hmat <- abs(congru(baselist$A, newlist$A))
      Hmat <- Hmat * abs(congru(baselist$B, newlist$B)) 
      Hmat <- Hmat * abs(congru(baselist$C, newlist$C))
      Hmat[!(is.finite(Hmat))] <- 0
      neword <- as.integer(solve_LSAP(Hmat, maximum = TRUE))
      newlist$A <- newlist$A[, neword, drop = FALSE]
      newlist$B <- newlist$B[, neword, drop = FALSE]
      newlist$C <- newlist$C[, neword, drop = FALSE]
      newlist$D <- newlist$D[, neword, drop = FALSE]
      newlist$predw <- newlist$predw[, neword, drop = FALSE]
    } else {
      Hmat <- abs(congru(baselist$A, newlist$A))
      Hmat <- Hmat * abs(congru(baselist$B, newlist$B))
      Hmat[!(is.finite(Hmat))] <- 0
      neword <- as.integer(solve_LSAP(Hmat, maximum = TRUE))
      newlist$A <- newlist$A[, neword, drop = FALSE]
      newlist$B <- newlist$B[, neword, drop = FALSE]
      newlist$C <- newlist$C[, neword, drop = FALSE]
      newlist$predw <- newlist$predw[, neword, drop = FALSE]
    }
    finalB <- diag(abs(congru(baselist$B, newlist$B)))
    finalB[!(is.finite(finalB))] <- 0
    newlist$changeorder <- neword
    newlist$finalB <- finalB
    return(newlist)
}