stackhelper <- 
  function(preds, y, weight = NULL) 
{
    if (is.factor(y)) {
      ymat <- diag(length(levels(y)))[as.integer(y), , drop = FALSE]
      if (ncol(preds[[1]]) == 1L) {ymat <- ymat[, 2, drop = FALSE]}
    } else {
      ymat <- as.matrix(as.numeric(y))
    }
    if (is.null(weight)) {weight <- rep(1, nrow(ymat))}
    rootw <- sqrt(as.numeric(weight))
    resids <- lapply(preds, function(p) as.vector(rootw * (ymat - p)))
    lpreds <- length(preds)
    XtX <- crossprod(do.call(cbind, resids))
    XtX <- XtX / max(mean(diag(XtX)), .Machine$double.eps)
    XtX <- XtX + matrix(1, lpreds, lpreds) + diag(1e-8, lpreds)
    ensw <- as.numeric(fnnls(XtX = XtX, Xty = rep(1, lpreds)))
    return(ensw / sum(ensw))
}