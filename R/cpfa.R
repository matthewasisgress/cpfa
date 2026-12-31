cpfa <-
  function(x, y, z = NULL, model = c("parafac", "parafac2", "pca"), nfac = 1,
           nrep = 5, ratio = 0.8, nfolds = 10, align = FALSE,
           method = c("PLR", "SVM", "RF", "NN", "RDA", "GBM"),
           family = c("binomial", "multinomial", "gaussian"), 
           parameters = list(), type.out = c("descriptives", "measures"), 
           foldid = NULL, prior = NULL, cmode = NULL, seeds = NULL, 
           plot.out = FALSE, plot.measures = NULL, parallel = FALSE, cl = NULL,
           verbose = TRUE, compscale = TRUE, pcarot = c("unrotated", "varimax"),
           light = FALSE, stratify = FALSE, ...)
  {
    permflag <- FALSE
    models <- c("parafac", "parafac2", "pca")
    model0 <- sum(tolower(model) %in% models)
    if ((model0 != 1L) || (length(model) != 1L)) {
      stop("Input 'model' not specified correctly. Input must be one of \n
           either 'parafac', 'parafac2', or 'pca'.")
    }
    model <- tolower(model)
    flattened <- NULL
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
          permflag <- TRUE
        } else {
          modeval <- 1:lxdim
          mode.re <- c(cmode, modeval[-cmode])
          x <- matrix(aperm(x, mode.re), nrow = xdim[cmode])
          xdim <- dim(x)
          lxdim <- length(xdim)
          flattened <- TRUE
        }
      } else {
        cmode <- lxdim
        if (model == "pca") {
          modeval <- 1:lxdim
          mode.re <- c(cmode, modeval[-cmode])
          x <- matrix(aperm(x, mode.re), nrow = xdim[cmode])
          xdim <- dim(x)
          lxdim <- length(xdim)
          flattened <- TRUE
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
          stop("Input 'x' must be list of matrices with same 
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
          permflag <- TRUE
        }
      } else {
        cmode <- 1
      }
      flattened <- FALSE
    } else {
      stop("Input 'x' can be of class 'array' for any model, can be of class \n
           'list' for 'parafac2', and can be of class 'matrix' for 'pca'. \n
           Else, input 'x' cannot be of a different class.")
    }
    family <- famcheck(y = y, family = family)
    method <- methcheck(method = method, family = family, 
                        default = missing(method))
    if (family == "gaussian") {
      y <- as.numeric(y)
      if (!(is.null(prior))) {
        warning("Input 'prior' is ignored when 'family' is 'gaussian'.")
        prior <- NULL
      }
    }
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
    gridcheck(nfac)
    numcheck(nrep)
    if ((!(ceiling(nrep) == nrep)) || (nrep < 1)) {
      stop("Input 'nrep' must be an integer greater than 0.")
    }
    numcheck(ratio)
    if ((ratio >= 1) || (ratio <= 0)) {
      stop("Input 'ratio' must be a number between 0 and 1, exclusive.")
    }
    if (is.null(seeds)) {
      seeds <- 1:nrep
    } else {
      if (!((is.numeric(seeds)) || (is.integer(seeds)))) {
        stop("Input 'seeds' must be of class 'numeric' or 'integer'.")
      }
      if (length(seeds) != nrep) {
        stop("Input 'seeds' must have length equal to input 'nrep'.")
      }
      if ((!(all(is.finite(seeds)))) || 
          (any(abs(seeds) > .Machine$integer.max))) {
        stop("Input 'seeds' must contain only finite numbers that function \n
             'set.seed' accepts as integers.")
      }
      if (length(unique(seeds)) != length(seeds)) {
        warning("Not all seeds are unique.")
      }
    }
    types <- c("measures", "descriptives")
    type.out <- unique(tolower(type.out))
    numtype <- sum(type.out %in% types)
    if ((numtype == 0) || (numtype != length(type.out))) {
      stop("Input 'type.out' contains a value that is not valid. Must specify \n
           either 'measures' or 'descriptives' for 'type.out'.")
    }
    if (numtype == 2L) {type.out <- "descriptives"}
    if (model == "parafac") {
      nobs <- dim(x)[lxdim]
    } else if (model == "pca") {
      nobs <- nrow(x)
    } else {
      nobs <- length(x)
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
             the length of input 'y' (i.e., the number of class labels).")
      }
      if (any(apply(z, 2, var) == 0)) {
        stop("Input 'z' must contain columns that each have non-zero variance.")
      }
    }
    logicheck(stratify)
    if ((stratify == TRUE) && (family == "gaussian")) {
      warning("Input 'stratify' is ignored when 'family' is 'gaussian'.")
      stratify <- FALSE
    }
    trainsize <- function(n) {return(ceiling(signif(n * ratio, 12)))}
    if (stratify == TRUE) {
      cla <- unique(y)
      ntrainc0 <- vapply(cla, function(lev) {
        nc <- sum(y == lev) 
        as.integer(max(1L, min(nc - 1L, trainsize(nc))))}, 
        integer(1))
      ntrain <- sum(ntrainc0)
    } else {
      ntrain <- trainsize(nobs)
    }
    if (ntrain >= nobs) {
      stop("Input 'ratio' is too large. For the number of observations \n
           provided, no observations remain for the test set.")
    }
    if (!(is.null(foldid))) {
      if (!(is.list(foldid))) {
        stop("Input 'foldid' must be of class 'list' when provided.")
      }
      if (length(foldid) != nrep) {
        stop("Input 'foldid' must be a list of length equal to input 'nrep'.")
      }
      if (any(unlist(lapply(foldid, length)) != ntrain)) {
        stop("Each vector in 'foldid' must have length equal to \n
             the number of training observations.")
      }
    }
    logicheck(plot.out); logicheck(align)
    logicheck(parallel); logicheck(light)
    if ((align == TRUE) && (model == "pca")) {
      warning("Input 'align' was set to 'TRUE' while input 'model' was 'pca'. \n
              However, permutation alignment is only implemented for Parafac \n 
              or Parafac2. Thus, alignment was not implemented.")
      align <- FALSE
    }
    if ((align == TRUE) && (nrep == 1)) {
      stop("Input 'nrep' is 1 while input 'align' is 'TRUE'. Input 'nrep' \n
           must be greater than 1 when input 'align' is 'TRUE'.")
    }
    if (family == "gaussian") {
      cmeasures <- c("mse", "rmse", "mae", "mdae", "rsq", "cor")
    } else {
      cmeasures <- c("err", "acc", "tpr", "fpr", "tnr", "fnr", "ppv", "npv",
                     "fdr", "fom", "fs")
    }
    nmeasures <- length(cmeasures)
    if (plot.out) {
      if (is.null(plot.measures)) {
        plottype <- 5
      } else {
        plot.measures <- tolower(plot.measures)
        if ((length(plot.measures) == 0L) || 
            (!(all(plot.measures %in% cmeasures)))) {
          stop("Input 'plot.out' is true, but input 'plot.measures' does not \n
               contain only accepted values. See help file and argument \n
               'plot.measures' for a list of accepted values.")
        }
        plottype <- which(cmeasures %in% plot.measures == TRUE) + 3
      }
    }
    nfac <- sort(unique(nfac))
    stor <- array(0, dim = c(length(nfac) * length(method), nmeasures, nrep))
    predstor <- Aw <- Bw <- Cw <- Pw <- vector(mode = "list", length = nrep)
    trainIDs <- testIDs <- opara <- optmod <- Tw <- predstor
    ycenter <- yscale <- priorweights <- cflag <- NULL
    cmode0 <- cmode
    if (cmode == lxdim) {cmode <- NULL}
    logicheck(verbose)
    if ((parallel == TRUE) && (is.null(cl))) {
      cl <- makeCluster(max(1L, detectCores() - 1L, na.rm = TRUE))
      on.exit({stopCluster(cl); registerDoSEQ()}, add = TRUE)
      registerDoParallel(cl)
    }
    for (i in 1:nrep) {
       if (verbose == TRUE) {cat("nrep =", i, " \n")}
       set.seed(seed = seeds[i])
       alllevels <- 1:nobs
       if (stratify == TRUE) {
         cla <- unique(y)
         trainids <- vector("list", length(cla))
         for (gg in seq_along(cla)) {
           cidx <- which(y == cla[gg])
           ntrainc <- max(1, min(length(cidx) - 1, trainsize(length(cidx))))
           trainids[[gg]] <- cidx[sample.int(length(cidx), size = ntrainc)]
         }
         train.id <- trainIDs[[i]] <- unlist(trainids)
       } else {
         train.id <- trainIDs[[i]] <- sample.int(nobs, size = ntrain)
       }
       testIDs[[i]] <- alllevels[-train.id]
       y.train <- y[train.id]
       if (family == "gaussian") {
         y.test <- y[-train.id]
       } else {
         y.test <- as.numeric(y[-train.id]) - 1
       }
       if (!(is.null(z))) {
         z.train <- z[train.id, , drop = FALSE]
         z.test <- z[-train.id, , drop = FALSE]
       } else {
         z.train <- z.test <- NULL
       }
       if (model == "parafac") {
         if (lxdim == 3L) {
           X.train <- x[, , train.id, drop = FALSE]                       
           X.test <- x[, , -train.id, drop = FALSE]
         } else {
           X.train <- x[, , , train.id, drop = FALSE]
           X.test <- x[, , , -train.id, drop = FALSE]
         }
       } else if (model == "pca") {
         X.train <- x[train.id, , drop = FALSE]
         X.test <- x[-train.id, , drop = FALSE]
       } else {
         X.train <- x[train.id]
         X.test <- x[-train.id]
       }
       if (is.null(foldid)) {
         cfoldid <- NULL
       } else {
         cfoldid <- foldid[[i]]
       }
       tcpfalist <- withCallingHandlers(
                      tunecpfa(x = X.train, y = y.train, z = z.train, 
                               model = model, nfac = nfac, nfolds = nfolds, 
                               method = method, family = family, 
                               parameters = parameters, foldid = cfoldid, 
                               prior = prior, cmode = NULL, parallel = parallel, 
                               cl = cl, verbose = verbose, 
                               compscale = compscale, pcarot = pcarot, ...),
                      costwarning = function(w) {
                        if (i > 1) {invokeRestart("muffleWarning")}},
                      signwarning = function(w) {
                        if (i > 1) {invokeRestart("muffleWarning")}},
                      flagwarning = function(w) {
                        invokeRestart("muffleWarning")})
       cflag <- rbind(cflag, tcpfalist$cflag)
       Aw[[i]] <- tcpfalist$Aweights
       Bw[i] <- list(tcpfalist$Bweights)
       Cw[i] <- list(tcpfalist$Cweights)
       Pw[i] <- list(tcpfalist$Phi)
       Tw[[i]] <- tcpfalist$train.weights
       opara[[i]] <- tcpfalist$opt.param
       optmod[[i]] <- tcpfalist$opt.model
       predstor[[i]] <- predict(object = tcpfalist, newdata = X.test,
                                newdata.z = z.test, type = "classify.weights")
       yhat <- NULL
       for (w in seq_along(nfac)) {
          preds <- imphelper(w = w, method = tcpfalist$method, 
                             opt.model = tcpfalist$opt.model,
                             C.pred = as.matrix(predstor[[i]][[w]]), 
                             nfac = nfac, threshold = 0.5, 
                             storrows = length(y.test), family = family, 
                             y = y, ytrain = y.train, ylab = y.test, 
                             opt.param = tcpfalist$opt.param, 
                             train.weights = tcpfalist$train.weights[[w]],
                             ycenter = tcpfalist$ycenter, 
                             yscale = tcpfalist$yscale, 
                             frac = tcpfalist$priorweights$frac)
          colnames(preds) <- paste0("fac.", nfac[w], tolower(method))
          yhat <- cbind(yhat, preds)
       }
       yhat <- as.data.frame(yhat)
       if (family == "gaussian") {
         performance <- rpm.all(x = yhat, y = y.test)
         ycenter <- c(ycenter, tcpfalist$ycenter)
         yscale <- c(yscale, tcpfalist$yscale)
       } else {
         performance <- cpm.all(x = yhat, y = y.test, level = levels(y))$cpms
         priorweights[[i]] <- tcpfalist$priorweights
       }
       stor[ , , i] <- as.matrix(performance)
    }
    mconst <- tcpfalist$const
    if (any(cflag == 2)) {
      nflags <- colSums(cflag == 2)
      flagfac <- paste0(nflags, " with ", nfac, " component(s)")[nflags > 0]
      warning(paste0("Input 'model' was '", model, "', and the model ended \n
              abnormally in the following number of replications (of ", nrep, 
              "): \n
              ", paste(flagfac, collapse = ", "), ". The reason was a \n
              problem with the constraints in argument 'const'. Results for \n
              these replications are not reliable. See output 'cflag', where \n
              a value of 2 indicates these replications. Consider fewer \n
              components, different constraints, or a larger value for \n
              argument 'nstart'."))
    }
    rnam <- rownames(performance)
    cnam <- colnames(performance)
    dimnames(stor)[[1]] <- rnam
    dimnames(stor)[[2]] <- cnam
    train.weights <- list(Atrain.weights = Aw, Btrain.weights = Bw,
                          Ctrain.weights = Cw, Phitrain = Pw, 
                          Classtrain.weights = Tw)
    mean.tune.param <- Reduce("+", opara) / length(opara)
    if (plot.out == TRUE) {
      ncomps <- length(nfac)
      nmethods <- length(method)
      plotstor <- data.frame(matrix(0, nrow = (ncomps * nmethods * nrep),
                                    ncol = (nmeasures + 3)))
      plotcname <- c("method", "nfac", "rep", colnames(stor))
      colnames(plotstor) <- plotcname
      matnum <- ncomps * nmethods
      methnames0 <- sapply(strsplit(rownames(stor), split = '.', fixed = TRUE),
                           function(x) (x[2]))
      methnames <- gsub('[[:digit:]]+', '', methnames0)
      nfacnames <- as.numeric(gsub(".*?([0-9]+).*", "\\1", rownames(stor)))
      for (i in 1:nrep) {
         indl <- matnum * (i - 1) + 1
         indu <- matnum * i
         plotstor[indl:indu, 1] <- methnames
         plotstor[indl:indu, 2] <- nfacnames
         plotstor[indl:indu, 3] <- i
         plotstor[indl:indu, 4:(nmeasures + 3)] <- stor[, , i]
      }
      toplot <- colnames(plotstor)[plottype]
      for (j in 1:length(plottype)) {
         pformula <- formula(paste0(toplot[j], " ~ ", "method * nfac"))
         plotvals <- na.omit(plotstor[[toplot[j]]])
         if (length(plotvals) == 0L) {
           warning(paste0("All values are missing for performance measure '", 
                          toplot[j], "'. Thus, no box plot was created for \n 
                          this measure."))
           next
         }
         ylimits <- c(0, 1)
         if (family == "gaussian") {ylimits <- range(plotvals)}
         boxplot(pformula, data = plotstor, ylim = ylimits,
                 xlab = "Method and Number of Components", na.rm = FALSE,
                 ylab = toupper(toplot[j]), main = "Performance Measure")
      }
    }
    if (permflag == TRUE) {x <- aperm(x, perm = order(mode.re))}
    if (light == TRUE) {
      xll <- NULL
    } else {
      xll <- x
    }
    if (type.out == "measures") {
      cpfalist <- list(measure = stor, predweights = predstor,
                       train.weights = train.weights, opt.tune = opara,
                       opt.model = optmod, mean.opt.tune = mean.tune.param, 
                       X = xll, y = y, z = z, nfac = nfac, model = model, 
                       method = method, const = mconst, cmode = cmode0, 
                       family = family, lxdim = lxdim, trainIDs = trainIDs, 
                       testIDs = testIDs, flattened = flattened, 
                       targetmod = NULL, changeorders = NULL, tccb = NULL,
                       aligned = FALSE, ycenter = ycenter, yscale = yscale, 
                       priorweights = priorweights, cflag = cflag)
      class(cpfalist) <- "wrapcpfa"
      if (align == TRUE) {
        paligned <- postalign(cpfalist)
        cpfalist <- paligned$object
        cpfalist$targetmod <- paligned$targetmod
        cpfalist$changeorders <- paligned$changeorders
        cpfalist$tccb <- paligned$tccb
        cpfalist$aligned <- TRUE
      }
      return(cpfalist)                              
    } else { 
      dfun <- c("mean", "median", "sd")
      output <- vector(mode = "list", length = length(dfun))
      for (j in seq_along(dfun)) {
         output[[j]] <- apply(stor, 1:2,
                              FUN = function(x){return(get(dfun[j])(x,
                                                                na.rm = TRUE))})
         rownames(output[[j]]) <- rnam
         colnames(output[[j]]) <- cnam
      }
      names(output) <- dfun  
      cpfalist <- list(descriptive = output, predweights = predstor,
                       train.weights = train.weights, opt.tune = opara,
                       opt.model = optmod, mean.opt.tune = mean.tune.param, 
                       X = xll, y = y, z = z, nfac = nfac, model = model, 
                       method = method, const = mconst, cmode = cmode0, 
                       family = family, lxdim = lxdim, trainIDs = trainIDs, 
                       testIDs = testIDs, flattened = flattened, 
                       targetmod = NULL, changeorders = NULL, tccb = NULL,
                       aligned = FALSE, ycenter = ycenter, yscale = yscale, 
                       priorweights = priorweights, cflag = cflag)
      class(cpfalist) <- "wrapcpfa"
      if (align == TRUE) {
        paligned <- postalign(cpfalist)
        cpfalist <- paligned$object
        cpfalist$targetmod <- paligned$targetmod
        cpfalist$changeorders <- paligned$changeorders
        cpfalist$tccb <- paligned$tccb
        cpfalist$aligned <- TRUE
      }
      return(cpfalist)
    }
  }