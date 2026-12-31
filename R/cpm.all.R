cpm.all <- 
  function(x, y, ...) 
{   
    if (!(is.data.frame(x))) {stop("Input 'x' must be of class 'data.frame'.")}
    if (ncol(x) == 0L) {stop("Input 'x' must contain at least one column.")}
    if (any(duplicated(colnames(x)))) {
      stop("Input 'x' must have unique column names.")
    }
    if (!(all(vapply(x, inherits, logical(1), 
                     what = c("numeric", "factor", "integer"))))) {
      stop("Input 'x' must only contain columns of class 'numeric', \n
           'factor', or 'integer'.")
    }
    if (!(is.numeric(y))) {
      stop("Input 'y' must be of class 'numeric' or 'integer'.")
    }
    if (any(is.na(x))) {stop("Input 'x' cannot contain missing values.")}
    if (any(is.na(y))) {stop("Input 'y' cannot contain missing values.")}
    if (any(unlist(lapply(x, is.infinite)))) {
      stop("Input 'x' cannot contain infinite values.")
    }
    if (any(is.infinite(y))) {stop("Input 'y' cannot contain infinite values.")}
    if (nrow(x) != length(y)) {
      stop("Input 'x' must have one row for each value in input 'y'.") 
    }
    nvar <- ncol(x)
    cmat <- vector('list', nvar)
    cpms <- NULL
    values <- lapply(x, function(a){cpm(y, a, ...)})
    for (i in 1:nvar) {
       cmat[[i]] <- values[[i]][[1]]
       cpms <- rbind(cpms, values[[i]][[2]]) 
    }
    names(cmat) <- colnames(x)
    rownames(cpms) <- colnames(x)
    output <- list(cm.list = cmat, cpms = cpms)
    return(output)
}