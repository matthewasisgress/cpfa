scalehelper <- 
  function(x, nfac) 
{
    strain <- scale(x)
    sscale <- attr(strain, "scaled:scale")
    maxabs <- apply(abs(x[, 1:nfac, drop = FALSE]), 2, max)
    limits <- pmax(sqrt(.Machine$double.eps) * maxabs, 
                   .Machine$double.eps^0.75 * max(maxabs))
    constant <- which(sscale[1:nfac] <= limits)
    if (length(constant) > 0L) {
      strain[, constant] <- 0
      sscale[constant] <- Inf
      attr(strain, "scaled:scale") <- sscale
    }
    return(strain)
}