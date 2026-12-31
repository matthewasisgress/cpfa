foldhelper <- 
  function(y, nfolds, foldid = NULL, least = 1, required = 0) 
{
    random <- is.null(foldid)
    if (random == TRUE) {
      foldid <- sample(rep(1:nfolds, length.out = length(y)))
    }
    if (!(is.factor(y))) {
      single <- function() {
        any(sapply(1:nfolds, function(k) length(unique(y[foldid != k])) < 2L))
      }
      if ((random == TRUE) && (single())) {
        values <- unique(y)
        common <- values[which.max(tabulate(match(y, values)))]
        foldid[order(y == common, runif(length(y)))] <- rep(sample(1:nfolds), 
                                                        length.out = length(y))
      }
      if ((required > 0) && (single())) {
        stop("Input 'y' contains only one value if one of the folds is left \n
             out, but method 'PLR' requires at least two different values.", 
             call. = FALSE)
      }
      return(foldid)
    }
    count <- as.numeric(table(y))
    remain <- count - table(y, foldid)
    possible <- count - ceiling(count / nfolds)
    few <- (apply(remain, 1, min) < least) & (possible >= least)
    if ((random == TRUE) && 
        ((any(few)) || (min(colSums(remain >= least)) < required))) {
      foldid[order(count[y], y, runif(length(y)))] <- 
        rep(sample(1:nfolds), length.out = length(y))
      remain <- count - table(y, foldid)
    }
    if (min(colSums(remain >= least)) < required) {
      stop("Input 'y' contains at least one class with too few observations \n
           to fit a model if one of the folds is left out. Outside of each \n
           fold, method 'PLR' requires two observations of each class, \n
           methods 'RF' and 'RDA' require one observation of each class, and \n
           method 'SVM' requires observations of two classes. If using \n
           function 'cpfa', a training split can have too few observations \n
           of a rare class. In that case, consider setting input 'stratify' \n
           to TRUE.", call. = FALSE)
    }
    return(foldid)
}
