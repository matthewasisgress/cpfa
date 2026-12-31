gridcheck <- 
  function(argum) 
{
    argnam <- deparse(substitute(argum))
    if (!(is.numeric(argum))) {
      stop(sprintf("Input '%s' must be numeric.", argnam), call. = FALSE)
    }
    if (length(argum) == 0L) {
      stop(sprintf("Input '%s' must contain at least one value.", argnam), 
           call. = FALSE)
    }
    if (!(all(is.finite(argum)))) {
      stop(sprintf("Input '%s' must contain only finite numbers and cannot \n
                   contain NA or NaN.", argnam), call. = FALSE)
    }
}