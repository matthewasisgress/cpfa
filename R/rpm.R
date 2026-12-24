rpm <- 
  function(x, y) 
{   
    if (!(is.numeric(x))) {
      stop("Input 'x' must be of class 'numeric' or 'integer'.")
    }
    if (!(is.numeric(y))) {
      stop("Input 'y' must be of class 'numeric' or 'integer'.")
    }
    if (any(is.na(x))) {stop("Input 'x' cannot contain missing values.")}
    if (any(is.na(y))) {stop("Input 'y' cannot contain missing values.")}
    if (length(x) != length(y)) {
      stop("Input 'x' must be same length as input 'y'.") 
    }
    x <- as.numeric(x); y <- as.numeric(y)
    res <- x - y
    mse <- mean(res^2)
    rmse <- sqrt(mse)
    mae <- mean(abs(res))
    mdae <- median(abs(res))
    varx <- (length(unique(x)) > 1L); vary <- (length(unique(y)) > 1L)
    if (varx) {rsq <- 1 - (sum(res^2) / sum((x - mean(x))^2))} else {rsq <- NA}
    if (varx && vary) {corxy <- cor(x, y)} else {corxy <- NA}
    reg.eval <- data.frame(mse = mse, rmse = rmse, mae = mae, mdae = mdae, 
                           rsq = as.numeric(rsq), cor = as.numeric(corxy))
    return(reg.eval)
}
