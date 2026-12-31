costcheck <- 
  function(method, family, input = "method") 
{
    uniform <- method[method %in% c("RF", "RDA")]
    weighted <- method[!(method %in% c("RF", "RDA"))]
    if ((!(identical(family, "gaussian"))) && (length(uniform) > 0L) && 
        (length(weighted) > 0L)) {
      costmessage <- paste0("Input '", input, "' contains methods with \n
              mismatched cost settings, because inverse probability \n
              weighting from input 'prior' is not uniform across methods. \n
              The following ignore 'prior' and use uniform priors: ", 
              paste(uniform, collapse = ", "), ". The following use weights \n
              based on 'prior': ", paste(weighted, collapse = ", "), ". Do \n
              not compare performance measures between these two sets of \n
              methods as if they share the same cost settings.")
      warning(structure(class = c("costwarning", "warning", "condition"), 
                        list(message = costmessage, call = NULL)))
    }
}