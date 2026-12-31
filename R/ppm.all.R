ppm.all <- 
  function(x, y = NULL, ...) 
{   
    if (inherits(x, "wrapcpfa")) {
      level <- levels(x$y)
      if (is.null(level)) {
        stop("Input 'x' was created with 'family' of 'gaussian'. Class \n
             probabilities are only available for classification.")
      }
      if (length(level) == 2L) {
        family <- "binomial"
      } else {
        family <- "multinomial"
      }
      dots <- list(...)
      if (!(is.null(dots[["level"]]))) {
        warning("Input 'level' is ignored when input 'x' is of class \n
                'wrapcpfa' because class labels in input 'x' are used.")
      }
      dots[["level"]] <- level
      omethods <- c("PLR", "SVM", "RF", "NN", "RDA", "GBM")
      method <- which(omethods %in% toupper(x$method) == TRUE)
      if (('2' %in% method) && (is.null(x$priorweights))) {
        warning("Input 'x' was created with an earlier version of this \n
                package. Class probabilities for 'SVM' do not follow input \n
                'prior', unlike those for 'PLR', 'NN', and 'GBM'. To correct \n
                this, create input 'x' again.")
      }
      nrep <- length(x$testIDs)
      stor <- NULL
      for (i in 1:nrep) {
         rdata <- rephelper(object = x, i = i)
         probs <- probhelper(method = method, nfac = x$nfac, family = family,
                             nclass = length(level), 
                             opt.model = rdata$opt.model, 
                             opt.param = rdata$opt.param, 
                             C.pred = rdata$C.pred, C.train = rdata$C.train, 
                             ytrain = rdata$ytrain, 
                             frac = rdata$priorweights$frac)
         performance <- do.call(ppm.all, 
                                c(list(x = probs, y = x$y[x$testIDs[[i]]]), 
                                  dots))
         stor <- c(stor, as.matrix(performance))
      }
      stor <- array(stor, dim = c(dim(performance), nrep), 
                    dimnames = c(dimnames(performance), list(NULL)))
      output <- lapply(list(mean = mean, median = median, sd = sd), 
                       function(f) apply(stor, 1:2, f, na.rm = TRUE))
      return(c(output, list(measure = stor)))
    }
    if (!(is.list(x))) {
      stop("Input 'x' must be of class 'list', 'data.frame', or 'wrapcpfa'.")
    }
    if (is.null(y)) {
      stop("Input 'y' must be provided unless input 'x' is of class \n
           'wrapcpfa'.")
    }
    if (length(x) == 0L) {
      stop("Input 'x' must contain at least one set of predicted class \n
           probabilities.")
    }
    if (any(duplicated(names(x)))) {
      stop("Input 'x' must have unique names when names are provided.")
    }
    ppms <- NULL
    for (i in seq_along(x)) {ppms <- rbind(ppms, ppm(y, x[[i]], ...))}
    rownames(ppms) <- names(x)
    return(ppms)
}