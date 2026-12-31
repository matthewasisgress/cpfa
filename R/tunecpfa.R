tunecpfa <- 
  function(x, y, z = NULL, model = c("parafac", "parafac2", "pca"), nfac = 1, 
           nfolds = 10, method = c("PLR", "SVM", "RF", "NN", "RDA", "GBM"),
           family = c("binomial", "multinomial", "gaussian"), 
           parameters = list(), foldid = NULL, prior = NULL, cmode = NULL, 
           parallel = FALSE, cl = NULL, verbose = TRUE, compscale = TRUE, 
           pcarot = c("unrotated", "varimax"), ...)
{   
    if (!(is.list(parameters))) {
      stop("Input 'parameters' must be of class 'list'.")
    }
    if (length(parameters) == 0) {
      size <- nodesize <- ntree <- gamma <- cost <- lambda <- alpha <- NULL 
      subsample <-  max.depth <- eta <- delta <- decay <- rda.alpha <- size
      nrounds <- epsilon <- subsample
    } else {
      names(parameters) <- tolower(names(parameters))
      paranames <- c("alpha", "lambda", "cost", "gamma", "ntree", "nodesize", 
                     "size", "decay", "rda.alpha", "delta", "eta", "max.depth", 
                     "subsample", "nrounds", "epsilon")
      paralogical <- paranames %in% names(parameters)
      if (sum(paralogical) == 0) {
        stop("Input 'parameters' was provided but does not contain any \n
             acceptable values. Input 'parameters' must contain only \n 
             acceptable values. See help file for function 'cpfa' under \n
             argument 'parameters' for a list of acceptable values.")
      }
      if (length(unique(names(parameters))) != length(names(parameters))) {
        stop("Input 'parameters' was provided but contains duplicate \n
             parameter names. Input 'parameters' cannot contain duplicates.")
      }
      logicalpara <- names(parameters) %in% paranames
      if ((sum(logicalpara) < length(parameters)) && (sum(logicalpara) > 0)) {
        stop("Input 'parameters' was provided and contains some acceptable \n
             values. However, 'parameters' also contains one or more values \n
             that are not acceptable. Input 'parameters' must contain only \n 
             acceptable values. See help file for function 'cpfa' under \n
             argument 'parameters' for a list of acceptable values.")
      }
      parainput <- paranames[which(paralogical)]
      paranull <- paranames[-which(paralogical)]
      if (length(parainput) > 0) {
        list2env(parameters[parainput], envir = environment())
      }
      iparam <- paranull
      if (length(iparam) > 0) {for (p in iparam) assign(p, NULL)} 
    }
    models <- c("parafac", "parafac2", "pca")
    model0 <- sum(tolower(model) %in% models)
    if ((model0 != 1L) || (length(model) != 1L)) {
      stop("Input 'model' not specified correctly. Input must be one of \n
           either 'parafac', 'parafac2', or 'pca'.")
    }
    model <- tolower(model)
    if (typeof(x) %in% c("character", "complex", "raw")) {
      stop("Input 'x' must be numeric.")
    }
    if ((is.array(x)) && (length(x) == 0L)) {
      stop("Input 'x' must contain at least one level for each mode.")
    }
    if (is.array(x) && (!(is.matrix(x))) && (model %in% c("parafac", "pca"))) {
      xdim <- origdim <- dim(x)                                                            
      lxdim <- length(xdim)
      if (!((lxdim == 3L) || (lxdim == 4L))) {
        stop("Input 'x' must be a 3-way or 4-way array.")
      }
      if (any(is.nan(x)) || any(is.infinite(x))) {
        stop("Input 'x' cannot contain NaN or Inf values.")
      }
      if (any(is.na(x))) {stop("Input 'x' cannot contain missing values.")}
      if (!(is.null(cmode))) {
        numcheck(cmode)
        if (!(cmode %in% (1:lxdim))) {
          stop("Input 'cmode' must be 1, 2, or 3 (or 4 if 'x' is 4-way).")
        }
        if (model == "parafac") {
          modeval <- 1:lxdim
          mode.re <- c(modeval[-cmode], cmode)
          x <- aperm(x, mode.re)
          xdim <- dim(x)
        } else {
          modeval <- 1:lxdim
          mode.re <- c(cmode, modeval[-cmode])
          x <- matrix(aperm(x, mode.re), nrow = xdim[cmode])
          xdim <- dim(x)
          lxdim <- length(xdim)
        }
      } else {
        cmode <- lxdim
        if (model == "pca") {
          modeval <- 1:lxdim
          mode.re <- c(cmode, modeval[-cmode])
          x <- matrix(aperm(x, mode.re), nrow = xdim[cmode])
          xdim <- dim(x)
          lxdim <- length(xdim)
          if (length(y) != dim(x)[1]) {
            stop("Input 'x' was a 3-way or 4-way array, and model was 'pca'. \n 
                 Input 'y' had a length different from the last mode of 'x'. \n 
                 When 'x' is a 3-way or 4-way array, the last mode is the \n 
                 classification mode unless input 'cmode' specifies a \n 
                 different mode.")
          }
        }
      }
    } else if (is.array(x) && (!(is.matrix(x))) && (model == "parafac2")) {
      xdim <- dim(x)                                                            
      lxdim <- length(xdim)
      if (!((lxdim == 3L) || (lxdim == 4L))) {
        stop("Input 'x' must be a 3-way or 4-way array.")
      }
      if (any(is.nan(x)) || any(is.infinite(x))) {
        stop("Input 'x' cannot contain NaN or Inf values.")
      }
      if (any(is.na(x))) {stop("Input 'x' cannot contain missing values.")}
      if (!(is.null(cmode))) {
        cmode <- lxdim
        warning("Input 'cmode' is ignored when 'model = parafac2'. Last mode \n
                is classification mode by default.")
      } else {
        cmode <- lxdim
      }
      storlist <- vector("list", xdim[cmode])
      for (k in 1:xdim[cmode]) {
         slab <- if (lxdim == 3L) x[, , k] else x[, , , k]
         if (any(xdim[-cmode] == 1)) {dim(slab) <- xdim[-cmode]}
         storlist[[k]] <- slab
      }
      x <- storlist
      rm(storlist)
    } else if (is.list(x) && (model == "parafac2")) {
      listcheck(x)
      xdim1 <- dim(x[[1]])
      lxdim <- length(xdim1) + 1L
      if (!(is.null(cmode))) {
        cmode <- lxdim
        warning("Input 'cmode' is ignored if 'model = parafac2'. Last mode \n
                is classification mode by default. First mode is nested \n
                within last mode (i.e., number of levels for first mode can \n
                vary for each level of the last mode).")
      } else {
        cmode <- lxdim
      }
      if (any(as.logical(lapply(x, function(a){return(any(is.nan(a)))})))) {
        stop("Input 'x' cannot contain NaN values")
      }
      if (any(as.logical(lapply(x,function(a){return(any(is.infinite(a)))})))) {
        stop("Input 'x' cannot contain Inf values")
      }
      if (any(as.logical(lapply(x,function(a){return(any(is.na(a)))})))) {
        stop("Input 'x' cannot contain missing values")
      }
      if (lxdim == 3L) {
        xdim <- rep(NA, 3)
        xdim[2] <- xdim1[2]
        xdim[3] <- length(x)
        if (any(unlist(lapply(x, ncol)) != xdim[2])) {
          stop("Input 'x' must be list of matrices with same \n
               number of columns.")
        }
      } else {
        xdim <- rep(NA, 4)
        xdim[2] <- xdim1[2]
        xdim[3] <- xdim1[3]
        xdim[4] <- length(x)
        index2 <- seq(2, (3 * length(x) - 1), by = 3)
        index3 <- seq(3, (3 * length(x)), by = 3)
        if (any(unlist(lapply(x, dim))[index2] != xdim[2])) {
          stop("Input 'x' must be list of arrays with same number of columns.")
        }
        if (any(unlist(lapply(x, dim))[index3] != xdim[3])) {
          stop("Input 'x' must be list of arrays with same number of slabs.")
        }
      }
    } else if (is.list(x) && (model != "parafac2")) {
      stop("Input 'x' cannot be of class 'list' if model is 'parafac' or \n 
           'pca'.")
    } else if (is.matrix(x) && (model != "pca")) {
      stop("Input 'x' cannot be of class 'matrix' if model is 'parafac' or \n 
           'parafac2'.")
    } else if (is.matrix(x) && (model == "pca")) {  
      xdim <- origdim <- dim(x)                                                            
      lxdim <- length(xdim)
      if (!((lxdim == 2L))) {
        stop("If 'x' has class 'matrix' and model is 'pca', 'x' must be a \n 
             2-way matrix.")
      }
      if (any(is.nan(x)) || any(is.infinite(x))) {
        stop("Input 'x' cannot contain NaN or Inf values.")
      }
      if (any(is.na(x))) {stop("Input 'x' cannot contain missing values.")}
      if (!(is.null(cmode))) {
        numcheck(cmode)
        if (!(cmode %in% (1:lxdim))) {
          stop("Input 'cmode' must be 1 or 2 when model is 'pca' and when \n
               'x' is of class 'matrix'.")
        }
        if (cmode == 1) {
          x <- x
        } else {
          modeval <- 1:lxdim
          mode.re <- c(cmode, modeval[-cmode])
          x <- aperm(x, mode.re)
          xdim <- dim(x)
        }
      } else {
        cmode <- 1
      }
    } else {
      stop("Input 'x' can be of class 'array' for any model, can be of class \n
           'list' for 'parafac2', and can be of class 'matrix' for 'pca'. \n
           Else, input 'x' cannot be of a different class.")
    }
    xrange <- range(if (is.list(x)) unlist(lapply(x, range)) else x)
    if (xrange[1] == xrange[2]) {
      stop("Input 'x' cannot be constant. If using function 'cpfa', input 'x' \n
           can be constant in a training split if nearly all of its values \n
           are the same.")
    }
    ctol <- list(...)$ctol
    if (is.null(ctol)) {ctol <- 1e-04}
    if ((model != "pca") && (isTRUE(sum(unlist(x)^2) + ctol <= ctol))) {
      stop("Input 'x' contains values that are too close to zero to fit a \n
           Parafac or Parafac2 model. Multiply input 'x' by a constant, such \n
           as 1e12.")
    }
    family <- famcheck(y = y, family = family)
    if (family == "gaussian") {y <- as.numeric(y)}
    if (is.ordered(y)) {class(y) <- "factor"}
    if (model == "parafac") {
      if (!(length(y) == origdim[cmode])) {
        stop("Length of 'y' must match number of levels in classification \n 
             mode of 'x'.")
      }
    } else if (model == "pca") {  
      if (!(length(y) == xdim[1])) {
        stop("Length of 'y' must match number of levels in classification \n 
             mode of 'x'.")
      }
    } else {
      if (!(length(y) == xdim[cmode])) {
        stop("Length of 'y' must match number of levels in classification \n 
             mode of 'x'.")
      }
    }
    ylev <- length(levels(y))
    if (!((is.numeric(nfac)) || (is.integer(nfac)))) {
      stop("Input 'nfac' must be of class integer or numeric.")
    }
    gridcheck(nfac)
    if (!(all(nfac == floor(nfac)))) {
      stop("Input 'nfac' must contain only integers.")
    }
    if (!(all(nfac > 0))) {
      stop("Input 'nfac' must contain integers greater than zero.")
    }
    nfac <- sort(unique(nfac))
    lnfac <- length(nfac)
    if (model == "pca") {
      maxfac <- min(xdim[1] - 1L, xdim[2])
      if (any(nfac > maxfac)) {
        stop(sprintf("Input 'nfac' cannot contain a value greater than %d \n
                     when 'model' is 'pca' for this input 'x' (i.e., greater \n
                     than the number of variables or than the number of \n
                     observations minus one).", maxfac))
      }
    }
    if (!((is.integer(nfolds)) || (is.numeric(nfolds)))) {
      stop("Input 'nfolds' must be of class integer or numeric.")
    }
    numcheck(nfolds)
    if (nfolds < 2L || nfolds != floor(nfolds)) {
      stop("Input 'nfolds' must be a single integer equal to or greater \n
           than 2.")
    }
    if (nfolds > length(y)) {
      stop("Input 'nfolds' must be a single whole number equal to or less \n 
           than the number of labels in 'y'.")
    }
    if (!(is.null(z))) {
      zdim <- dim(z)                                                            
      lzdim <- length(zdim)
      if (!((lzdim == 2L))) {stop("Input 'z' must have two modes.")}
      if (!(is.matrix(z))) {stop("Input 'z' must be of class 'matrix'.")}
      if (!((is.numeric(z)) || (is.logical(z)))) {
        stop("Input 'z' must be numeric.")
      }
      if (any(is.nan(z)) || any(is.infinite(z))) {
        stop("Input 'z' cannot contain NaN or Inf values.")
      }
      if (any(is.na(z))) {stop("Input 'z' cannot contain missing values.")}
      if (zdim[1] != length(y)) {
        stop("Input 'z', when provided, must have number of rows equal to \n
             the length of input 'y' (i.e., the number of observations).")
      }
      if (any(apply(z, 2, var) == 0)) {
        stop("Input 'z' must contain columns that each have non-zero variance.\n
             If using function 'cpfa', a column can be constant in a training \n
             split if nearly all of its values are the same.")
      }
    }
    if (!(is.null(foldid))) {
      if (length(foldid) != length(y)) {
        stop("Input 'foldid' must match number of levels in classification \n
             mode.")
      }
      if (!(is.numeric(foldid))) {
        stop("Input 'foldid' must be of class integer or numeric.")
      }
      if (any(is.na(foldid))) {
        stop("Input 'foldid' cannot contain missing values.")
      }
      if (length(unique(foldid)) < 2L) {
        stop("Input 'foldid' must contain IDs for two or more folds.")
      }
      if (!(all(foldid == floor(foldid)))) {
        stop("Input 'foldid' must contain only integers.")
      }
      if (length(unique(foldid)) != as.integer(nfolds)) {
        stop("Input 'foldid' must contain the number of unique values equal \n
             to nfolds.")
      }
      if (!(all(foldid %in% 1:nfolds))) {
        stop("Input 'foldid' must contain integers from 1 to 'nfolds'.")
      }
    }
    omethods <- c("PLR", "SVM", "RF", "NN", "RDA", "GBM") 
    method <- which(omethods %in% methcheck(method = method, family = family, 
                                            default = missing(method)))
    costcheck(method = omethods[method], family = family)
    if ((family != "gaussian") && (any(table(y) == 0L)) && 
        (!(all(method %in% c(4L, 6L))))) {
      stop("Input 'y' contains at least one class with no observations. If \n
           using function 'cpfa', a training split can lack a rare class. In \n
           that case, consider setting input 'stratify' to TRUE.")
    }
    required <- 2 * (1L %in% method)
    if (family != "gaussian") {
      required <- 2 * (2L %in% method)
      if (any(c(1L, 3L, 5L) %in% method)) {required <- ylev}
    }
    foldid <- foldhelper(y = y, nfolds = nfolds, foldid = foldid, 
                         least = 1 + (1L %in% method), required = required)
    if (model == "pca") {
      pcarots <- c("unrotated", "varimax")
      if ((is.null(pcarot)) || (identical(pcarot, pcarots))) {
        pcarot <- "unrotated"
      }
      if ((length(pcarot) != 1L) || (!(tolower(pcarot) %in% pcarots))) {
        stop("Input 'pcarot' must be either 'unrotated' or 'varimax'.")
      }
      pcarot <- tolower(pcarot)
    }
    logicheck(verbose)
    if ('1' %in% method) {
      if (is.null(alpha)) {alpha <- seq(0, 1, length.out = 6)}
      gridcheck(alpha)
      if (any(alpha < 0L) || any(alpha > 1L)) {
        stop("Input 'alpha' must contain real numbers between zero and \n 
             one (inclusive).")
      }
      alpha <- sort(alpha)
      if (!(is.null(lambda))) {
        gridcheck(lambda)
        if (any(lambda < 0L)) {
          stop("Input 'lambda' must contain real numbers equal to or greater \n
               than zero.")
        }
        if ((nfolds >= 3) && (length(unique(lambda)) < 2L)) {
          stop("Input 'lambda' must contain two or more different values when \n
               input 'nfolds' is 3 or greater.")
        }
      }
    }
    if ('2' %in% method) {
      if (is.null(gamma)) {gamma <- c(0.00001, 0.01, 0.1, 1, 10, 100, 1000)}
      gridcheck(gamma)
      if (any(gamma < 0L)) {
        stop("Input 'gamma' must contain real numbers equal to or greater \n 
             than zero.")
      }
      gamma <- sort(gamma)
      if (is.null(cost)) {cost <- c(1, 2, 4, 8, 16, 32, 64)}
      gridcheck(cost)
      if (any(cost <= 0L)) {
        stop("Input 'cost' must be a real number greater than zero.")
      }
      cost <- sort(cost)
      if ((is.null(epsilon)) || (family != "gaussian")) {epsilon <- 0.1}
      gridcheck(epsilon)
      if (any(epsilon < 0L)) {
        stop("Input 'epsilon' must contain real numbers equal to or greater \n
             than zero.")
      }
      epsilon <- sort(epsilon)
      svm.grid <- expand.grid(gamma, cost, epsilon)
    }
    if ('3' %in% method) {
      if (is.null(ntree)) {ntree <- c(100, 200, 400, 600, 800, 1600, 3200)} 
      gridcheck(ntree)
      if (any(ntree < 1L)) {
        stop("Input 'ntree' must be greater than or equal to one.")
      }
      if (!(all(ntree == floor(ntree)))) {
        stop("Input 'ntree' must contain only integers.")
      }
      ntree <- sort(ntree)
      if (is.null(nodesize)) {nodesize <- c(1, 2, 4, 8, 16, 32, 64)}
      gridcheck(nodesize)
      if (any(nodesize < 1L)) {
        stop("Input 'nodesize' must be greater than or equal to one.") 
      }
      if (!(all(nodesize == floor(nodesize)))) {
        stop("Input 'nodesize' must contain only integers.")
      }
      nodesize <- sort(nodesize)
      rf.grid <- expand.grid(ntree, nodesize)
    }
    if ('4' %in% method) {
      if (is.null(size)) {size <- c(1, 2, 4, 8, 16, 32, 64)} 
      gridcheck(size)
      if (any(size < 1L)) {
        stop("Input 'size' must be greater than or equal to one.")
      }
      if (!(all(size == floor(size)))) {
        stop("Input 'size' must contain only integers.")
      }
      size <- sort(size)
      if (is.null(decay)) {decay <- c(0.001, 0.01, 0.1, 1, 2, 4, 8, 16)}
      gridcheck(decay)
      if (any(decay < 0L)) {
        stop("Input 'decay' must contain real numbers equal to or greater \n
             than zero.")
      }
      decay <- sort(decay)
      nn.grid <- expand.grid(size, decay)
    }
    if ('5' %in% method) {
      if (is.null(rda.alpha)) {rda.alpha <- seq(0, 0.999, length.out = 6)}
      gridcheck(rda.alpha)
      if (any(rda.alpha < 0L) || any(rda.alpha >= 1L)) {
        stop("Input 'rda.alpha' must contain real numbers equal to or greater \n
             than zero, and less than one.")
      }
      rda.alpha <- sort(rda.alpha)
      if (is.null(delta)) {delta <- c(0, 0.1, 1, 2, 3, 4)}
      gridcheck(delta)
      if (any(delta < 0L)) {
        stop("Input 'delta' must be a real number greater than or equal \n 
             to zero.")
      }
      delta <- sort(delta)
      rda.grid <- expand.grid(rda.alpha, delta)
    }      
    if ('6' %in% method) {
      if (is.null(eta)) {eta <- c(0.1, 0.3, 0.5, 0.7, 0.9)}
      gridcheck(eta)
      if (any(eta <= 0L) || any(eta >= 1L)) {
        stop("Input 'eta' must contain real numbers greater than zero and \n 
             less than one.")
      }
      eta <- sort(eta)
      if (is.null(max.depth)) {max.depth <- c(1, 2, 3, 4)} 
      gridcheck(max.depth)
      if (any(max.depth < 1L)) {
        stop("Input 'max.depth' must be greater than or equal to one.")
      }
      if (!(all(max.depth == floor(max.depth)))) {
        stop("Input 'max.depth' must contain only integers.")
      }
      max.depth <- sort(max.depth)
      if (is.null(subsample)) {subsample <- c(0.6, 0.7, 0.8, 0.9)}
      gridcheck(subsample)
      if (any(subsample <= 0L) || any(subsample > 1L)) {
        stop("Input 'subsample' must be greater than zero and less than or \n
             equal to one.")
      }
      subsample <- sort(subsample)
      if (is.null(nrounds)) {nrounds <- c(100, 200, 300, 500)} 
      gridcheck(nrounds)
      if (any(nrounds < 1L)) {
        stop("Input 'nrounds' must be greater than or equal to one.")
      }
      if (!(all(nrounds == floor(nrounds)))) {
        stop("Input 'nrounds' must contain only integers.")
      }
      nrounds <- sort(nrounds)
      gbm.grid <- expand.grid(eta, max.depth, subsample, nrounds)
    }
    if (family == "gaussian") {
      if (!(is.null(prior))) {
        warning("Input 'prior' is ignored when 'family' is 'gaussian'.")
      }
      ycenter <- mean(y)
      yscale <- sd(y)
      yfit <- (y - ycenter) / yscale
      errscale <- yscale^2
      weight <- rep(1, length(y))
      frac <- pricorrect <- NULL
    } else {
      ycenter <- yscale <- NULL
      yfit <- y
      errscale <- 1
    }
    if (family == "gaussian") {
      priorweights <- NULL
    } else if (is.null(prior)) {
      prior <- as.numeric(table(y) / length(y))
      frac <- as.table(prior)
      names(frac) <- seq_along(levels(y)) - 1
      wtemp <- as.numeric(frac[y])
      weight <- 1 / (wtemp * (length(y) / sum(wtemp)))
      frac <- tapply(weight, y, unique)
      pricorrect <- rep(1 / length(frac), length(frac))
    } else {
      gridcheck(prior)
      if (!(abs(sum(prior) - 1) < .Machine$double.eps^0.5)) {
        stop("Values within input 'prior' must sum to one.")
      }
      if (any(as.numeric(prior) <= 0)) {
        stop("Input 'prior' must contain only positive numbers.")
      }
      if (family == "binomial") {
        if (!(length(prior) == 2L))
          stop("Input 'prior' must contain two values when 'family' is \n
                'binomial'.")
      }
      if (family == "multinomial") {
        if (!(length(prior) >= 3L))
          stop("Input 'prior' must contain three or more values when 'family' \n
                is 'multinomial'.")
      }
      if (length(prior) != ylev) {
        stop("Input 'prior' must have a length equal to the number of classes \n
             in input 'y'.")
      }
      frac <- as.table(prior)
      pricorrect <- rep(1 / length(frac), length(frac))
      if (family == "binomial") {
        names(frac) <- c(0, 1)
        wtemp <- as.numeric(frac[y])
        weight <- 1 / (wtemp * (length(y) / sum(wtemp)))
      }
      if (family == "multinomial") {
        names(frac) <- seq_along(levels(y)) - 1
        wtemp <- as.numeric(frac[y])
        weight <- 1 / (wtemp * (length(y) / sum(wtemp)))
      }
      frac <- tapply(weight, y, unique)
    }
    if (family != "gaussian") {
      priorweights <- list(weight = weight, frac = frac, 
                           pricorrect = pricorrect)
    }
    if ('1' %in% method) {plr.weights <- weight}
    Aweights <- Bweights <- Cweights <- Phi <- vector("list", lnfac)
    if (model == "parafac") {Phi <- NULL}
    scenters <- sscales <- Aweights
    train.weights <- opt.model <- Aweights                                         
    opt.param <- est.time <- kcv.error <- cflag <- NULL
    logicheck(parallel); logicheck(compscale)
    if (parallel == TRUE) {
      if (is.null(cl)) {
        cl <- makeCluster(max(1L, detectCores() - 1L, na.rm = TRUE))
        on.exit({stopCluster(cl); registerDoSEQ()}, add = TRUE)
      }
      ce <- clusterEvalQ(cl, library(multiway))
      registerDoParallel(cl)
    }
    for (w in 1:lnfac) {
       optmodel.new <- vector("list", 6)                                        
       if (parallel == TRUE) {
         clusterSetRNGStream(cl, iseed = sample.int(.Machine$integer.max, 1)) 
       }
       if (model == "parafac") {
         if (verbose == TRUE) {
           cat("nfac =", nfac[w], "model = parafac", fill = TRUE)
         }
         tic <- proc.time()
         pfac <- parafac(X = x, nfac = nfac[w], parallel = parallel, cl = cl,   
                         verbose = verbose, ...)
         toc <- proc.time()
         if (w == 1) {const <- pfac$control$const}
         flagcheck(pfac$cflag, model, nfac[w])
         cflag <- c(cflag, pfac$cflag)
         time.pfac <- toc[3] - tic[3]
         Aweights[[w]] <- pfac$A
         Bweights[[w]] <- pfac$B   
         if (lxdim == 4L) {Cweights[[w]] <- pfac$C}
         rtrain <- as.matrix(if (lxdim == 4L) pfac$D else pfac$C)
         if (!(is.null(z))) {rtrain <- cbind(rtrain, z)}
         if (compscale == TRUE) {
           strain <- scalehelper(rtrain, nfac[w])
           scenters[[w]] <- scenter <- attr(strain, "scaled:center") 
           sscales[[w]] <- sscale <- attr(strain, "scaled:scale")  
           train <- train.weights[[w]] <- strain
         } else {
           train <- train.weights[[w]] <- rtrain
           scenters[[w]] <- FALSE
           sscales[[w]] <- FALSE
         }
       } else if (model == "parafac2") {
         if (verbose == TRUE) {
           cat("nfac =", nfac[w], "model = parafac2", fill = TRUE)
         }
         tic <- proc.time()
         pfac <- parafac2(X = x, nfac = nfac[w], parallel = parallel, cl = cl,  
                          verbose = verbose, ...)
         toc <- proc.time()
         if (w == 1) {
           const <- pfac$control$const
           signcheck(const[lxdim])
         }
         flagcheck(pfac$cflag, model, nfac[w])
         cflag <- c(cflag, pfac$cflag)
         time.pfac <- toc[3] - tic[3]
         Aweights[[w]] <- pfac$A
         Bweights[[w]] <- pfac$B                                                  
         if (lxdim == 4L) {Cweights[[w]] <- pfac$C}
         rtrain <- as.matrix(if (lxdim == 4L) pfac$D else pfac$C)
         if (!(is.null(z))) {rtrain <- cbind(rtrain, z)}
         if (compscale == TRUE) {
           strain <- scalehelper(rtrain, nfac[w])
           scenters[[w]] <- scenter <- attr(strain, "scaled:center") 
           sscales[[w]] <- sscale <- attr(strain, "scaled:scale")
           train <- train.weights[[w]] <- strain
         } else {
           train <- train.weights[[w]] <- rtrain
           scenters[[w]] <- FALSE
           sscales[[w]] <- FALSE
         }
         Phi[[w]] <- pfac$Phi
       } else {
         if (verbose == TRUE) {
           cat("nfac =", nfac[w], "model = pca", fill = TRUE)
         }
         if (w == 1) {
           tic <- proc.time()
           xcent <- scale(x, center = TRUE, scale = FALSE)
           pcacenter <- attr(xcent, "scaled:center")
           USV <- svd(xcent)
           weights <- USV$v[, 1:nfac[w], drop = FALSE]
           leftsing <- USV$u[, 1:nfac[w], drop = FALSE]
           scores <- sweep(leftsing, 2, USV$d[1:nfac[w]], "*")
           toc <- proc.time()
           time.pfac <- toc[3] - tic[3]
           if (pcarot == "varimax") {
             if (nfac[w] != 1L) {
               varires <- varimax(weights)
               rotmat <- varires$rotmat
               weights <- unclass(as.matrix(varires$loadings))
               scores <- scores %*% rotmat
             }
           }
         } else {
           weights <- USV$v[, 1:nfac[w], drop = FALSE]
           leftsing <- USV$u[, 1:nfac[w], drop = FALSE]
           scores <- sweep(leftsing, 2, USV$d[1:nfac[w]], "*")
           if (pcarot == "varimax") {
             if (nfac[w] != 1L) {
               varires <- varimax(weights)
               rotmat <- varires$rotmat
               weights <- unclass(as.matrix(varires$loadings))
               scores <- scores %*% rotmat
             }
           }
         }
         Aweights[[w]] <- weights
         rtrain <- as.matrix(scores)
         if (!(is.null(z))) {rtrain <- cbind(rtrain, z)}
         if (compscale == TRUE) {
           strain <- scalehelper(rtrain, nfac[w])
           scenters[[w]] <- scenter <- attr(strain, "scaled:center") 
           sscales[[w]] <- sscale <- attr(strain, "scaled:scale")  
           train <- train.weights[[w]] <- strain
         } else {
           train <- train.weights[[w]] <- rtrain
           scenters[[w]] <- FALSE
           sscales[[w]] <- FALSE
         }
       }
       if ('1' %in% method) {
         if (verbose == TRUE) {
           cat("nfac =", nfac[w], "method = plr", fill = TRUE)
         }
         tic <- proc.time()
         if ((nfac[w] == 1) || (nfac[w] == 1L)) {
           train.plr <- cbind(train, 0)
         } else {
           train.plr <- train
         }
         plr.results <- kcv.plr(x = train.plr,  y = yfit, nfolds = nfolds,  
                                foldid = foldid, alpha = alpha,
                                family = family, lambda = lambda,
                                weights = plr.weights, parallel = parallel)
         toc <- proc.time()
         time.plr <- toc[3] - tic[3]
         error.plr <- plr.results$error
         plr.id <- plr.results$alpha.id
         plr.opt <- alpha[plr.id]
         optmodel.new[[1]] <- plr.fit <- plr.results$plr.fit
         if (nfolds == 2) {lambda.min <- plr.results$lambda.min}
         if (nfolds >= 3) {lambda.min <- plr.fit$lambda.min}
       } else {
         lambda.min <- plr.opt <- error.plr <- time.plr <- NA
         optmodel.new[[1]] <- NULL
       }
       if ('2' %in% method) {
         if (verbose == TRUE) {
           cat("nfac =", nfac[w], "method = svm", fill = TRUE)
         }
         tic <- proc.time()
         svm.results <- kcv.svm(x = train, y = yfit, nfolds = nfolds,
                                foldid = foldid, svm.grid = svm.grid, 
                                class.weights = frac, parallel = parallel,
                                scale = FALSE, family = family)
         toc <- proc.time()
         time.svm <- toc[3] - tic[3]
         error.svm <- svm.results$error
         svm.id <- svm.results$svm.grid.id
         svm.opt <- svm.grid[svm.id, ]
         optmodel.new[[2]] <- svm.fit <- svm.results$svm.fit
       } else {
         error.svm <- time.svm <- NA
         svm.opt <- data.frame(NA, NA, NA)
         optmodel.new[[2]] <- NULL
       }
       if ('3' %in% method) {
         if (verbose == TRUE) {
           cat("nfac =", nfac[w], "method = rf", fill = TRUE)
         }
         tic <- proc.time()
         rf.results <- kcv.rf(x = train, y = yfit, nfolds = nfolds,
                              foldid = foldid, rf.grid = rf.grid, 
                              classwt = pricorrect, parallel = parallel,
                              family = family)
         toc <- proc.time()
         time.rf <- toc[3] - tic[3]
         error.rf <- rf.results$error
         rf.id <- rf.results$rf.grid.id
         rf.opt <- rf.grid[rf.id, ]
         optmodel.new[[3]] <- rf.results$rf.fit
       } else {
         error.rf <- time.rf <- NA
         rf.opt <- data.frame(NA, NA)
         optmodel.new[[3]] <- NULL
       }
       if ('4' %in% method) {
         if (verbose == TRUE) {
           cat("nfac =", nfac[w], "method = nn", fill = TRUE)
         }
         if (family == "binomial") {
           entropy <- TRUE; softmax <- FALSE; linout <- FALSE
         } else if (family == "multinomial") {
           entropy <- TRUE; softmax <- TRUE; linout <- FALSE
         } else {
           entropy <- FALSE; softmax <- FALSE; linout <- TRUE
         }
         tic <- proc.time()
         nn.results <- kcv.nn(x = train, y = yfit, nfolds = nfolds,
                              foldid = foldid, nn.grid = nn.grid, 
                              weights = weight, parallel = parallel,
                              entropy = entropy, softmax = softmax, 
                              linout = linout, family = family)
         toc <- proc.time()
         time.nn <- toc[3] - tic[3]
         error.nn <- nn.results$error
         nn.id <- nn.results$nn.grid.id
         nn.opt <- nn.grid[nn.id, ]
         optmodel.new[[4]] <- nn.fit <- nn.results$nn.fit
       } else {
         error.nn <- time.nn <- NA
         nn.opt <- data.frame(NA, NA)
         optmodel.new[[4]] <- NULL
       }
       if ('5' %in% method) {
         if (verbose == TRUE) {
           cat("nfac =", nfac[w], "method = rda", fill = TRUE)
         }
         tic <- proc.time()
         rda.results <- kcv.rda(x = train, y = as.numeric(y) - 1, 
                                nfolds = nfolds, foldid = foldid, 
                                rda.grid = rda.grid, prior = pricorrect, 
                                parallel = parallel)
         toc <- proc.time()
         time.rda <- toc[3] - tic[3]
         error.rda <- rda.results$error
         rda.id <- rda.results$rda.grid.id
         rda.opt <- rda.grid[rda.id, ]
         optmodel.new[[5]] <- rda.fit <- rda.results$rda.fit                  
       } else {
         error.rda <- time.rda <- NA
         rda.opt <- data.frame(NA, NA)
         optmodel.new[[5]] <- NULL
       }
       if ('6' %in% method) {
         if (verbose == TRUE) {
           cat("nfac =", nfac[w], "method = gbm", fill = TRUE)
         }
         tic <- proc.time()
         gbm.results <- kcv.gbm(x = train, y = yfit, nfolds = nfolds, 
                                foldid = foldid, family = family, 
                                gbm.grid = gbm.grid, weights = weight, 
                                parallel = parallel)
         toc <- proc.time()
         time.gbm <- toc[3] - tic[3]
         error.gbm <- gbm.results$error
         gbm.id <- gbm.results$gbm.grid.id
         gbm.opt <- gbm.grid[gbm.id, ]
         optmodel.new[[6]] <- gbm.fit <- gbm.results$gbm.fit                  
       } else {
         error.gbm <- time.gbm <- NA
         gbm.opt <- data.frame(NA, NA, NA, NA)
         optmodel.new[[6]] <- NULL
       } 
       opt.model[[w]] <- optmodel.new
       optparam.new <- data.frame(nfac = nfac[w], alpha = plr.opt,
                                  lambda = lambda.min, gamma = svm.opt[1, 1], 
                                  cost = svm.opt[1, 2], ntree = rf.opt[1, 1], 
                                  nodesize = rf.opt[1, 2], size = nn.opt[1, 1], 
                                  decay = nn.opt[1, 2], 
                                  rda.alpha = rda.opt[1, 1], 
                                  delta = rda.opt[1, 2], eta = gbm.opt[1, 1],
                                  max.depth = gbm.opt[1, 2], 
                                  subsample = gbm.opt[1, 3], 
                                  nrounds = gbm.opt[1, 4])
       if (family == "gaussian") {optparam.new$epsilon <- svm.opt[1, 3]}
       esttime.new <- data.frame(nfac = nfac[w], time.pfac = time.pfac,
                                 time.plr = time.plr, time.svm = time.svm,
                                 time.rf = time.rf, time.nn = time.nn,
                                 time.rda = time.rda, time.gbm = time.gbm)
       kcv.error.new <- data.frame(nfac = nfac[w], 
                                   error.plr = error.plr * errscale,
                                   error.svm = error.svm * errscale, 
                                   error.rf = error.rf * errscale,
                                   error.nn = error.nn * errscale, 
                                   error.rda = error.rda * errscale,
                                   error.gbm = error.gbm * errscale)
       opt.param <- rbind(opt.param, optparam.new)
       est.time <- rbind(est.time, esttime.new)
       kcv.error <- rbind(kcv.error, kcv.error.new)
    }                                                                      
    if (family != "gaussian") {levels(y) <- names(frac)}
    if (!(is.null(cflag))) {names(cflag) <- paste0("fac.", nfac)}
    if (lxdim == 2L) {
      tcpfalist <- list(opt.model = opt.model, opt.param = opt.param, 
                        kcv.error = kcv.error, est.time = est.time, 
                        model = model, method = method, x = x, y = y, z = z,
                        Aweights = Aweights, Bweights = NULL, 
                        Cweights = NULL, Phi = NULL, const = pcarot,
                        cmode = cmode, family = family, xdim = xdim, 
                        lxdim = lxdim, train.weights = train.weights, 
                        priorweights = priorweights, scenters = scenters,
                        sscales = sscales, pcacenter = pcacenter,
                        ycenter = ycenter, yscale = yscale, cflag = cflag,
                        origdim = origdim)
    }
    if (lxdim == 3L) {
      tcpfalist <- list(opt.model = opt.model, opt.param = opt.param, 
                        kcv.error = kcv.error, est.time = est.time, 
                        model = model, method = method, x = x, y = y, z = z,
                        Aweights = Aweights, Bweights = Bweights, 
                        Cweights = NULL, Phi = Phi, const = const,
                        cmode = cmode, family = family, xdim = xdim, 
                        lxdim = lxdim, train.weights = train.weights, 
                        priorweights = priorweights, scenters = scenters,
                        sscales = sscales, pcacenter = NULL,
                        ycenter = ycenter, yscale = yscale, cflag = cflag,
                        origdim = NULL)
    }
    if (lxdim == 4L) {
      tcpfalist <- list(opt.model = opt.model, opt.param = opt.param, 
                        kcv.error = kcv.error, est.time = est.time, 
                        model = model, method = method, x = x, y = y, z = z,
                        Aweights = Aweights, Bweights = Bweights, 
                        Cweights = Cweights, Phi = Phi, const = const, 
                        cmode = cmode, family = family, xdim = xdim, 
                        lxdim = lxdim, train.weights = train.weights,
                        priorweights = priorweights, scenters = scenters,
                        sscales = sscales, pcacenter = NULL,
                        ycenter = ycenter, yscale = yscale, cflag = cflag,
                        origdim = NULL)
    }
    class(tcpfalist) <- "tunecpfa"
    return(tcpfalist)
}