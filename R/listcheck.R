listcheck <- 
  function(argum) 
{
    argnam <- deparse(substitute(argum))
    nmodes <- lengths(lapply(argum, dim))
    numbers <- vapply(argum, function(a) (is.numeric(a)) || (is.logical(a)), 
                      logical(1))
    if ((length(argum) == 0L) || (!(all(numbers))) || 
        (!(all(nmodes == 2L) || all(nmodes == 3L)))) {
      stop(sprintf("Input '%s' must be a list that contains only numeric \n
                   matrices or only numeric 3-way arrays.", argnam), 
           call. = FALSE)
    }
    if (any(lengths(argum) == 0L)) {
      stop(sprintf("Input '%s' must be a list where each matrix or array has \n
                   at least one level for each mode.", argnam), call. = FALSE)
    }
}