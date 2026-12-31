svmhelper <- 
  function(object, newdata, frac = NULL) 
{
    svm.prob <- attr(predict(object, newdata, probability = TRUE), 
                     "probabilities")
    svm.prob <- svm.prob[, order(match(colnames(svm.prob), object$levels)), 
                         drop = FALSE]
    if (!(is.null(frac))) {
      svm.prob <- sweep(svm.prob, 2, frac[colnames(svm.prob)], "*")
      svm.prob <- svm.prob / rowSums(svm.prob)
    }
    return(svm.prob)
}