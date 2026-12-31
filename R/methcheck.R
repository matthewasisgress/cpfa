methcheck <- 
  function(method, family, default = FALSE) 
{
    omethods <- c("PLR", "SVM", "RF", "NN", "RDA", "GBM") 
    if (!(all(toupper(method) %in% omethods))) {
      stop("Input 'method' contains at least one value that is not valid.", 
           call. = FALSE)
    }
    method <- omethods[omethods %in% toupper(method)]
    if (length(method) == 0L) {method <- omethods; default <- TRUE}
    if ((family == "gaussian") && ("RDA" %in% method)) {
      if (length(method) == 1L) {
        stop("Input 'method' was 'RDA', but regularized discriminant analysis \n
             requires class labels and cannot be used when 'family' is \n
             'gaussian'.", call. = FALSE)
      }
      if (default == FALSE) {
        warning("Input 'method' contains 'RDA', but regularized discriminant \n
                analysis requires class labels and cannot be used when \n
                'family' is 'gaussian'. Thus, 'RDA' was ignored.", 
                call. = FALSE)
      }
      method <- method[method != "RDA"]
    }
    return(method)
}