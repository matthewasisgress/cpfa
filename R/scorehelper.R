scorehelper <- 
  function(object, newx, s = NULL, x = NULL, y = NULL) 
{
    if (inherits(object, "rda")) {
      rda.new <- rda(x = t(x), y = y, xnew = t(newx), prior = object$prior, 
                     alpha = object$alpha, delta = object$delta, 
                     regularization = object$reg)
      score <- drop(rda.new$posterior)
    } else {
      score <- drop(predict(object, newx = newx, type = "link", s = s))
    }
    if (!(is.matrix(score))) {score <- matrix(score, nrow = nrow(newx))}
    top <- apply(score, 1, max)
    top[which(abs(top) <= 700)] <- 0
    score <- exp(score - top)
    return(score / rowSums(score))
}