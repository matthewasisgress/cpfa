rpm.all <- 
  function(x, y) 
{   
    if (!(is.data.frame(x))) {stop("Input 'x' must be of class 'data.frame'.")}
    if (ncol(x) == 0L) {stop("Input 'x' must contain at least one column.")}
    if (any(duplicated(colnames(x)))) {
      stop("Input 'x' must have unique column names.")
    }
    if (!(all(vapply(x, is.numeric, logical(1))))) {
      stop("Input 'x' must only contain columns of class 'numeric' or \n
           'integer'.")
    }
    if (!(is.numeric(y))) {
      stop("Input 'y' must be of class 'numeric' or 'integer'.")
    }
    if (any(is.na(x))) {stop("Input 'x' cannot contain missing values.")}
    if (any(is.na(y))) {stop("Input 'y' cannot contain missing values.")}
    if (any(is.infinite(as.matrix(x)))) {
      stop("Input 'x' cannot contain infinite values.")
    }
    if (any(is.infinite(y))) {stop("Input 'y' cannot contain infinite values.")}
    if (nrow(x) != length(y)) {
      stop("Input 'x' must have one row for each value in input 'y'.") 
    }
    rpms <- NULL
    for (i in seq_len(ncol(x))) {rpms <- rbind(rpms, rpm(y, x[[i]]))}
    rownames(rpms) <- colnames(x)
    return(rpms)
}