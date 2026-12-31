enscpfa <- 
  function(object, newdata = NULL, newdata.z = NULL, method = NULL, 
           weights = c("equal", "stack"), nfolds = 10, threshold = NULL, 
           parallel = FALSE, cl = NULL) 
{
    if (!(inherits(object, c("tunecpfa", "wrapcpfa")))) {
      stop("Input 'object' must be of class 'tunecpfa' or 'wrapcpfa'.")
    }
    omethods <- c("PLR", "SVM", "RF", "NN", "RDA", "GBM")
    wrapped <- inherits(object, "wrapcpfa")
    if (wrapped == TRUE) {
      if ((!(is.null(newdata))) || (!(is.null(newdata.z)))) {
        warning("Inputs 'newdata' and 'newdata.z' are ignored when input \n
                'object' is of class 'wrapcpfa' because test sets from \n
                function 'cpfa' are used.")
      }
      omethod <- which(omethods %in% toupper(object$method) == TRUE)
      nfac <- object$nfac
      nrep <- length(object$testIDs)
    } else {
      omethod <- object$method
      nfac <- object$opt.param$nfac
      nrep <- 1
    }
    y <- object$y
    level <- levels(y)
    nclass <- length(level)
    if (is.null(level)) {
      family <- "gaussian"
    } else if (nclass == 2L) {
      family <- "binomial"
    } else {
      family <- "multinomial"
    }
    if (is.null(method)) {
      method <- omethod
    } else {
      if (length(method) == 0L) {
        stop("Input 'method' must contain at least one method when provided.")
      }
      if (!(all(toupper(method) %in% omethods))) {
        stop("Input 'method' contains at least one value that is not valid.")
      }
      method <- which(omethods %in% toupper(method) == TRUE)
      if (!(all(method %in% omethod))) {
        stop("Input 'method' contains at least one method that was not tuned \n
             in input 'object'.")
      }
    }
    uniform <- method %in% which(omethods %in% c("RF", "RDA"))
    if ((family != "gaussian") && (any(uniform))) {
      if (all(uniform)) {
        stop("Ensembles for classification cannot include 'RF' or 'RDA' \n
             because both ignore input 'prior' from function 'tunecpfa' and \n
             use uniform priors. At least one other method is required.")
      }
      warning(paste0("Ensembles for classification cannot include 'RF' or \n
              'RDA' because both ignore input 'prior' from function \n
              'tunecpfa' and use uniform priors, while other methods use \n
              inverse probability weights based on 'prior'. The following \n
              were ignored: ", 
              paste(omethods[method[uniform]], collapse = ", "), "."))
      method <- method[!(uniform)]
    }
    if (family == "binomial") {
      if (is.null(threshold)) {threshold <- 0.5}
      numcheck(threshold)
      if ((threshold < 0) || (threshold > 1)) {
        stop("Input 'threshold' must be a single real number from 0 to 1, \n
             inclusive, for binary classification.")
      }
    } else if (!(is.null(threshold))) {
      warning("Input 'threshold' is ignored because it is only used for \n
              binary classification.")
    }
    lnfac <- length(nfac)
    lmethod <- length(method)
    modnames <- paste0("fac.", rep(nfac, each = lmethod), 
                       tolower(omethods[method]))
    lmod <- length(modnames)
    if (lmod < 2L) {
      stop("An ensemble requires at least two models to combine (i.e., two \n
           or more classification or regression methods, or two or more \n
           values of 'nfac'). Models must be in input 'object' and are \n
           limited to those in input 'method' when provided. For \n
           classification, 'RF' and 'RDA' cannot be combined with other \n
           methods.")
    }
    if (is.character(weights)) {
      wtype <- match.arg(tolower(weights), c("equal", "stack"))
      members <- NULL
      if (lmethod > 1L) {
        members <- diag(lnfac)[, rep(1:lnfac, each = lmethod), drop = FALSE]
        rownames(members) <- paste0("fac.", nfac, "ens")
      }
      if (lnfac > 1L) {members <- rbind(members, fac.allens = rep(1, lmod))}
      colnames(members) <- modnames
      ensw <- members / rowSums(members)
    } else {
      wtype <- "supplied"
      if ((!(is.matrix(weights))) || (!(is.numeric(weights)))) {
        stop("Input 'weights' must be 'equal', 'stack', or a numeric matrix.")
      }
      if (nrow(weights) == 0L) {
        stop("Input 'weights', when a matrix, must contain at least one row.")
      }
      if (!(identical(sort(colnames(weights)), sort(modnames)))) {
        stop(paste0("Input 'weights', when a matrix, must have one column for \n
                    each model, with the following column names: ", 
                    paste(modnames, collapse = ", "), "."))
      }
      if ((any(is.na(weights))) || (any(weights < 0)) || 
          (any(abs(rowSums(weights) - 1) > 1e-8))) {
        stop("Input 'weights', when a matrix, must contain values of 0 or \n
             greater that sum to 1 for each row.")
      }
      ensw <- weights[, modnames, drop = FALSE]
      ensw <- ensw / rowSums(ensw)
      if (is.null(rownames(ensw))) {
        rownames(ensw) <- paste0("ens", 1:nrow(ensw))
      }
      if ((any(duplicated(rownames(ensw)))) || 
          (any(rownames(ensw) %in% c(modnames, "", NA)))) {
        stop("Input 'weights', when a matrix, must have row names that are \n
             unique and that differ from the column names.")
      }
    }
    logicheck(parallel)
    if (wtype == "stack") {
      numcheck(nfolds)
      if ((nfolds < 2) || (nfolds != floor(nfolds))) {
        stop("Input 'nfolds' must be an integer value of 2 or greater.")
      }
      if ((family != "gaussian") && (is.null(object$priorweights))) {
        stop("Input 'object' does not contain 'priorweights', which are \n
             required when 'weights' is 'stack'. If 'object' was created \n
             with an earlier version of this package, create it again.")
      }
      if (parallel == TRUE) {
        if (is.null(cl)) {
          cl <- makeCluster(max(1L, detectCores() - 1L, na.rm = TRUE))
          on.exit({stopCluster(cl); registerDoSEQ()}, add = TRUE)
        }
        registerDoParallel(cl)
      }
    } else if ((family != "gaussian") && ('2' %in% method) && 
               (is.null(object$priorweights))) {
      warning("Input 'object' was created with an earlier version of this \n
              package. Class probabilities for 'SVM' do not follow input \n
              'prior', unlike those for other methods. To correct this, \n
              create input 'object' again.")
    }
    stor <- NULL
    storw <- probs <- response <- vector("list", nrep)
    for (i in 1:nrep) {
       if (wrapped == TRUE) {
         rdata <- rephelper(object = object, i = i)
       } else {
         rdata <- object[c("opt.model", "opt.param", "priorweights", "ycenter", 
                           "yscale")]
         rdata$C.train <- object$train.weights
         rdata$ytrain <- y
         rdata$C.pred <- predict(object = object, newdata = newdata, 
                                 newdata.z = newdata.z, 
                                 type = "classify.weights")
       }
       if (wtype == "stack") {
         ensw <- enshelper(members = members, method = method, nfac = nfac, 
                           family = family, nclass = nclass, rdata = rdata, 
                           nfolds = nfolds, parallel = parallel)
       }
       preds <- probhelper(method = method, nfac = nfac, family = family, 
                           nclass = nclass, opt.model = rdata$opt.model, 
                           opt.param = rdata$opt.param, C.pred = rdata$C.pred, 
                           ycenter = rdata$ycenter, yscale = rdata$yscale, 
                           frac = rdata$priorweights$frac)
       for (j in 1:nrow(ensw)) {
          enspred <- 0
          for (k in 1:lmod) {
             enspred <- enspred + preds[[modnames[k]]] * ensw[j, k]
          }
          if (family != "gaussian") {enspred <- pmin(enspred, 1)}
          preds[[rownames(ensw)[j]]] <- enspred
       }
       if (family == "multinomial") {
         for (j in seq_along(preds)) {colnames(preds[[j]]) <- level}
         labs <- lapply(preds, 
                        function(p) as.numeric(apply(p, 1, which.max)) - 1)
       } else {
         preds <- labs <- lapply(preds, as.numeric)
         if (family == "binomial") {
           labs <- lapply(preds, function(p) as.numeric(p > threshold))
         }
       }
       response[[i]] <- data.frame(labs, check.names = FALSE)
       if (family != "gaussian") {probs[[i]] <- preds}
       storw[[i]] <- ensw
       if (wrapped == TRUE) {
         ytest <- y[object$testIDs[[i]]]
         if (family == "gaussian") {
           performance <- rpm.all(x = response[[i]], y = ytest)
         } else {
           performance <- cpm.all(x = response[[i]], y = as.numeric(ytest) - 1, 
                                  level = level)$cpms
           performance <- cbind(performance, ppm.all(x = preds, y = ytest, 
                                                     level = level))
         }
         stor <- c(stor, as.matrix(performance))
       }
    }
    if (family == "gaussian") {probs <- NULL}
    if (wrapped == FALSE) {
      return(list(response = response[[1]], prob = probs[[1]], weights = ensw))
    }
    stor <- array(stor, dim = c(dim(performance), nrep), 
                  dimnames = c(dimnames(performance), list(NULL)))
    descriptive <- lapply(list(mean = mean, median = median, sd = sd), 
                          function(f) apply(stor, 1:2, f, na.rm = TRUE))
    storw <- array(unlist(storw), dim = c(dim(ensw), nrep), 
                   dimnames = c(dimnames(ensw), list(NULL)))
    return(list(descriptive = descriptive, measure = stor, weights = storw, 
                response = response, prob = probs))
}