svmcheck <- 
  function(object, x, frac = NULL) 
{
    svm.prob <- svmhelper(object, x, frac = frac)
    if (any(is.na(svm.prob))) {return(FALSE)}
    svm.pred <- as.character(predict(object, x))
    for (k in unique(svm.pred)) {
       ids <- which(svm.pred == k)
       if (length(ids) == length(svm.pred)) {return(TRUE)}
       if (mean(svm.prob[ids, k]) <= mean(svm.prob[-ids, k])) {return(FALSE)}
    }
    return(TRUE)
}