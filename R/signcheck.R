signcheck <- 
  function(constraint) 
{
    if ((length(constraint) == 1L) && (!(nonnegcheck(constraint)))) {
      signmessage <- "Input 'model' was 'parafac2', but weights for the last \n
              mode were not constrained to be non-negative. Without this \n
              constraint, the signs of these weights are arbitrary for each \n
              level of the last mode in Parafac2, and the weights can be poor \n
              predictors. Consider a non-negative constraint for the last \n
              mode, such as \n
              const = c('uncons', 'uncons', 'nonneg') for a 3-way array."
      warning(structure(class = c("signwarning", "warning", "condition"), 
                        list(message = signmessage, call = NULL)))
    }
}