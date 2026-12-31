cutback <- 
  function(fullmatrix, newcomps, cnfac, neword = 1:cnfac) 
{
    fullmatrix[, 1:cnfac] <- newcomps
    for (name in c("scaled:center", "scaled:scale")) {
       values <- attr(fullmatrix, name)
       if (!(is.null(values))) {
         values[1:cnfac] <- values[neword]
         attr(fullmatrix, name) <- values
       }
    }
    return(fullmatrix)
}