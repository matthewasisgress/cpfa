flagcheck <- 
  function(cflag, model, nfac) 
{
    if (isTRUE(cflag == 2)) {
      flagmessage <- paste0("Input 'model' was '", model, "', and the model \n
              with ", nfac, " component(s) ended abnormally due to a problem \n
              with the constraints in argument 'const' (i.e., output 'cflag' \n
              from package 'multiway' was equal to 2). Estimated weights for \n
              this number of components, and results based on them, are not \n
              reliable. Consider fewer components, different constraints, or \n
              a larger value for argument 'nstart'.")
      warning(structure(class = c("flagwarning", "warning", "condition"), 
                        list(message = flagmessage, call = NULL)))
    }
}