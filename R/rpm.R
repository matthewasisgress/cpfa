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
    if (any(is.infinite(x))) {stop("Input 'x' cannot contain infinite values.")}
    if (any(is.infinite(y))) {stop("Input 'y' cannot contain infinite values.")}
    if (length(x) != length(y)) {
      stop("Input 'x' must be same length as input 'y'.") 
    }
    if (length(x) == 0L) {
      stop("Inputs 'x' and 'y' must contain at least one value.")
    }
    x <- as.numeric(x); y <- as.numeric(y)
    res <- x - y
    mse <- mean(res^2)
    rmse <- sqrt(mse)
    mae <- mean(abs(res))
    mdae <- median(abs(res))
    rsq <- corxy <- NA
    if (length(unique(x)) > 1L) {
      rsq <- 1 - (sum(res^2) / sum((x - mean(x))^2))
      if (length(unique(y)) > 1L) {corxy <- cor(x, y)}
    }
    reg.eval <- data.frame(mse = mse, rmse = rmse, mae = mae, mdae = mdae, 
                           rsq = as.numeric(rsq), cor = as.numeric(corxy))
    return(reg.eval)
}