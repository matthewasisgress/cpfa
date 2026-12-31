predict.tunecpfa <-
  function(object, newdata = NULL, newdata.z = NULL, method = NULL,
           type = c("response", "prob", "classify.weights"), 
           threshold = NULL, ...)                                               
{   
    if (!(inherits(object, "tunecpfa"))) {
      stop("Input 'object' must be of class 'tunecpfa'.")
    }
    model <- object$model
    xold.dim <- object$xdim
    cmode <- object$cmode
    oyold <- object$y
    zout <- object$z
    olddim <- newdim <- object$origdim
    byname <- function(new, old) {
      ids <- match(colnames(old), colnames(new))
      if ((length(ids) != ncol(new)) || (any(is.na(ids))) || 
          (any(duplicated(ids)))) {
        return(new)
      }
      return(new[, ids, drop = FALSE])
    }
    if (is.null(newdata)) {
      newdata <- object$x
      xdim <- object$xdim
      lxdim <- object$lxdim
      skippy <- TRUE
    } else {
      skippy <- FALSE
    }
    if (!(skippy)) {
      if (typeof(newdata) %in% c("character", "complex", "raw")) {
        stop("Input 'newdata' must be numeric.")
      }
      newdim <- dim(newdata)
      if ((is.array(newdata)) && (length(newdata) == 0L)) {
        nobs <- dim(newdata)[if (is.null(cmode)) 1 else cmode]
        if ((model != "pca") || (isTRUE(nobs == 0L))) {
          stop("Input 'newdata' must contain at least one observation.")
        }
      }
      if (is.array(newdata) && (!is.matrix(newdata)) && 
          (model %in% c("parafac", "pca"))) {
        xdim <- dim(newdata)                                                            
        lxdim <- length(xdim)
        if (!((lxdim == 3L) || (lxdim == 4L))) {
          stop("Input 'newdata' must be a 3-way or 4-way array.")
        }
        if (any(is.nan(newdata)) || any(is.infinite(newdata))) {
          stop("Input 'newdata' cannot contain NaN or Inf values.")
        }
        if (any(is.na(newdata))) {
          stop("Input 'newdata' cannot contain missing values.")
        }
        if (model == "parafac") {
          if (cmode != length(xold.dim)) {
            modeval <- 1:lxdim
            mode.re <- c(modeval[-cmode], cmode)
            newdata <- aperm(newdata, mode.re)
            xdim <- dim(newdata)
          }
        } else {
          if (cmode > lxdim) {
            stop("Input 'newdata' must have the same number of modes as the \n
                 data used in 'object'.")
          }
          modeval <- 1:lxdim
          mode.re <- c(cmode, modeval[-cmode])
          newdata <- matrix(aperm(newdata, mode.re), nrow = xdim[cmode])
          xdim <- dim(newdata)
          lxdim <- length(xdim)
        }
      } else if (is.array(newdata) && (!is.matrix(newdata)) 
                 && (model == "parafac2")) {
        xdim <- dim(newdata)                                                            
        lxdim <- length(xdim)
        if (!((lxdim == 3L) || (lxdim == 4L))) {
          stop("Input 'newdata' must be a 3-way or 4-way array.")
        }
        if (any(is.nan(newdata)) || any(is.infinite(newdata))) {
          stop("Input 'newdata' cannot contain NaN or Inf values.")
        }
        if (any(is.na(newdata))) {
          stop("Input 'newdata' cannot contain missing values.")
        }
        storlist <- vector("list", xdim[lxdim])
        for (k in 1:xdim[lxdim]) {
           slab <- if (lxdim == 3L) newdata[, , k] else newdata[, , , k]
           if (any(xdim[-lxdim] == 1)) {dim(slab) <- xdim[-lxdim]}
           storlist[[k]] <- slab
        }
        newdata <- storlist
        rm(storlist)
      } else if (is.list(newdata) && (model == "parafac2")) {
        listcheck(newdata)
        xdim1 <- dim(newdata[[1]])
        lxdim <- length(xdim1) + 1L
        if (any(as.logical(lapply(newdata, 
                                  function(a){return(any(is.nan(a)))})))) {
          stop("Input 'newdata' cannot contain NaN values")
        }
        if (any(as.logical(lapply(newdata,
                                  function(a){return(any(is.infinite(a)))})))) {
          stop("Input 'newdata' cannot contain Inf values")
        }
        if (any(as.logical(lapply(newdata, 
                                  function(a){return(any(is.na(a)))})))) {
          stop("Input 'newdata' cannot contain missing values")
        }
        if (lxdim == 3L) {
          xdim <- rep(NA, 3)
          xdim[2] <- xdim1[2]
          xdim[3] <- length(newdata)
          if (any(unlist(lapply(newdata, ncol)) != xdim[2])) {
            stop("Input 'newdata' must be list of matrices with same number \n
                 of columns.")
          }
        } else {
          xdim <- rep(NA, 4)
          xdim[2] <- xdim1[2]
          xdim[3] <- xdim1[3]
          xdim[4] <- length(newdata)
          index2 <- seq(2, (3 * length(newdata) - 1), by = 3)
          index3 <- seq(3, (3 * length(newdata)), by = 3)
          if (any(unlist(lapply(newdata, dim))[index2] != xdim[2])) {
            stop("Input 'newdata' must be list of arrays with same \n
                 number of columns.")
          }
          if (any(unlist(lapply(newdata, dim))[index3] != xdim[3])) {
            stop("Input 'newdata' must be list of arrays with same \n
                 number of slabs.")
          }
        }
      } else if (is.list(newdata) && (model != "parafac2")) {
        stop("Input 'newdata' cannot be of class 'list' unless \n
             'model = parafac2'.")
      } else if (is.matrix(newdata) && (model != "pca")) {
        stop("Input 'newdata' cannot be of class 'matrix' if model is \n
             'parafac' or 'parafac2'.")
      } else if (is.matrix(newdata) && (model == "pca")) {  
        xdim <- origdim <- dim(newdata)                                                            
        lxdim <- length(xdim)
        if (!((lxdim == 2L))) {
          stop("If 'newdata' has class 'matrix' and model is 'pca', 'newdata' \n 
               must be a 2-way matrix.")
        }
        if (any(is.nan(newdata)) || any(is.infinite(newdata))) {
          stop("Input 'newdata' cannot contain NaN or Inf values.")
        }
        if (any(is.na(newdata))) {
          stop("Input 'newdata' cannot contain missing values.")
        }
        if (!(is.null(cmode))) {
          if (!(cmode %in% (1:lxdim))) {
            stop("Input 'newdata' must have the same number of modes as the \n
                 data used in 'object'.")
          }
          if (cmode == 1) {
            newdata <- newdata
          } else {
            modeval <- 1:lxdim
            mode.re <- c(cmode, modeval[-cmode])
            newdata <- aperm(newdata, mode.re)
            xdim <- dim(newdata)
          }
        } else {
          cmode <- 1
        }
      } else {
        stop("Input 'newdata' can be of class 'array' for any model, can be \n
             of class 'list' for 'parafac2', and can be of class 'matrix' for \n
             'pca'. Else, input 'newdata' cannot be of a different class.")
      }
    }
    if (((model != "pca") && (lxdim != object$lxdim)) || 
        ((!(is.null(olddim))) && (length(newdim) != length(olddim)))) {
      stop("Input 'newdata' must have the same number of modes as the data \n
           used in 'object'.")
    }
    if (model == "parafac") {
      if (xdim[1] != xold.dim[1]) {
        stop("Number of levels for A mode of input 'newdata' must match \n
             number of levels for A mode used in 'object'.")
      }
      if (xdim[2] != xold.dim[2]) {
        stop("Number of levels for B mode of input 'newdata' must match \n
             number of levels for B mode used in 'object'.")
      }
      if (lxdim == 4L) {
        if (xdim[3] != xold.dim[3]) {
          stop("Number of levels for C mode of input 'newdata' must match \n 
               number of levels for C mode used in 'object'.")
        }
      }
    } else if (model == "parafac2") {
      if (xdim[2] != xold.dim[2]) {
        stop("Number of levels for B mode of input 'newdata' must match \n 
             number of levels for B mode used in 'object'.")
      }
      if (lxdim == 4L) {
        if (xdim[3] != xold.dim[3]) {
          stop("Number of levels for C mode of input 'newdata' must match \n 
               number of levels for C mode used in 'object'.")
        }
      }
    } else {
      if (xdim[2] != xold.dim[2]) {
        stop("Number of variables of input 'newdata' must match number of \n 
             variables used in 'object'.")
      }
      if (any(newdim[-cmode] != olddim[-cmode])) {
        stop("Input 'newdata' must have the same number of levels as the data \n
             used in 'object' for each mode except the classification mode.")
      }
      newdata <- byname(newdata, object$x)
    }
    if ((!(is.null(newdata.z))) && ((is.null(zout)))) {
      stop("Input 'newdata.z' was provided, but input 'z' from the \n 
           'tunecpfa' object is NULL. When 'newdata.z' is provided, \n
           input 'z' from 'tunecpfa' cannot be NULL.")
    } else if ((is.null(newdata.z)) && (!(is.null(zout)))) {
      stop("Input 'newdata.z' was not provided, but input 'z' from the \n
           'tunecpfa' object is not NULL. When 'z' from 'tunecpfa' is not \n
           NULL, 'newdata.z' must be provided.")
    } else if ((is.null(newdata.z)) && (is.null(zout))) {
      newdata.z <- NULL
    } else {
      newzdim <- dim(newdata.z)                                                            
      nlzdim <- length(newzdim)
      if (!((nlzdim == 2L))) {stop("Input 'newdata.z' must have two modes.")}
      if (!(is.matrix(newdata.z))) {
        stop("Input 'newdata.z', when provided, must be of class 'matrix'.")
      }
      if (!((is.numeric(newdata.z)) || (is.logical(newdata.z)))) {
        stop("Input 'newdata.z' must be numeric.")
      }
      if (any(is.nan(newdata.z)) || any(is.infinite(newdata.z))) {
        stop("Input 'newdata.z' cannot contain NaN or Inf values.")
      }
      if (any(is.na(newdata.z))) {
        stop("Input 'newdata.z' cannot contain missing values.")
      }
      if (newzdim[2] != dim(zout)[2]) {
        stop("Input 'newdata.z', when provided, must have the same number of \n
             features as the original input 'z' from 'tunecpfa'.")
      }
      newdata.z <- byname(newdata.z, zout)
    }
    nfac <- object$opt.param$nfac
    opt.param <- object$opt.param
    lnfac <- length(nfac)
    nfac.names <- paste("fac.", nfac, sep = "")
    if (is.null(method)) {
      method <- object$method
      lmethod <- length(method)
    } else {
      omethods <- c("PLR", "SVM", "RF", "NN", "RDA", "GBM")
      checkmethod <- sum(toupper(method) %in% omethods)
      if ((length(method) == 0L) || (checkmethod != length(method))) {
        stop("Input 'method' contains at least one value that is not valid.")
      }
      method <- which(omethods %in% toupper(method) == TRUE)
      lmethod <- length(method)
      if (sum(method %in% object$method) != lmethod) {
        stop("Input 'method' contains at least one method that was not tuned \n
             in input 'object'.")
      }
    }
    meth.names <- NULL
    if (1 %in% method) {meth.names <- c(meth.names, "PLR")}
    if (2 %in% method) {meth.names <- c(meth.names, "SVM")}
    if (3 %in% method) {meth.names <- c(meth.names, "RF")}
    if (4 %in% method) {meth.names <- c(meth.names, "NN")}
    if (5 %in% method) {
      meth.names <- c(meth.names, "RDA")
      train.weights <- object$train.weights
    }
    if (6 %in% method) {meth.names <- c(meth.names, "GBM")}
    meth.names <- tolower(meth.names)
    opt.model <- object$opt.model
    Aweights <- object$Aweights
    Bweights <- object$Bweights   
    Cweights <- object$Cweights
    Phi <- object$Phi
    scenters <- object$scenters
    sscales <- object$sscales
    frac <- object$priorweights$frac
    const <- object$const
    if ((model != "pca") && (!(is.null(const)))) {
      lconst <- length(const)
      if (nonnegcheck(const[lconst])) {
        const[lconst] <- "nonneg"
      } else {
        const[lconst] <- "uncons"
      }
    }
    classify.weights <- vector("list", lnfac)
    names(classify.weights) <- nfac.names
    if (length(type) != 1) {
      stop("Input 'type' must be a character of length equal to 1. Make sure \n
           to specify 'type'.")
    }
    types <- c("response", "prob", "classify.weights")
    if (!(tolower(type) %in% types)) {
      stop("Input 'type' must be 'response', 'prob', or 'classify.weights'.")
    }
    type <- tolower(type)
    family <- object$family
    if (family == "binomial") {
      if (!(is.null(threshold))) {
        if ((length(threshold) != 1L) || (!(is.numeric(threshold))) || 
            (!(isTRUE((threshold >= 0) && (threshold <= 1))))) {
          stop("Input 'threshold' must be a single real number from 0 to 1, \n
              inclusive, for binary classification.")
        }
      }
      if ((is.null(threshold)) && (type != "classify.weights")) {
        threshold <- 0.5
      }
    }
    if (family == "multinomial") {
      if (!(is.null(threshold))) {
        warning("Argument 'threshold' is not currently implemented for 
                multiclass classification.")
      }
    }
    if (family == "gaussian") {
      if (type == "prob") {
        stop("Input 'type' cannot be 'prob' when 'family' is 'gaussian'. \n
             Class probabilities are only available for classification.")
      }
      if (!(is.null(threshold))) {
        warning("Input 'threshold' is ignored when 'family' is 'gaussian'.")
      }
      ycenter <- object$ycenter
      yscale <- object$yscale
    }
    stor.name <- NULL
    for (i in 1:lnfac) {
       stor.name <- c(stor.name, paste0(nfac.names[i], meth.names)) 
    }
    if (model == "parafac") {
      storrows <- dim(newdata)[lxdim]
    } else if (model == "parafac2") {
      storrows <- length(newdata)
    } else {
      storrows <- xdim[1]
    }
    ctol <- sqrt(.Machine$double.eps)
    zeros <- (model != "pca") && (sum(unlist(newdata)^2) + ctol <= ctol)
    if (zeros == TRUE) {
      newdata <- c(newdata, object$x)
      if (model == "parafac") {
        newdata <- array(newdata, dim = c(xold.dim[-lxdim], 
                                          storrows + xold.dim[lxdim]))
      }
    }
    storfac <- matrix(NA, nrow = storrows, ncol = lmethod * lnfac)
    storprob <- vector("list", lmethod * lnfac)
    for (w in 1:lnfac) {
       colcount <- lmethod * (w - 1) + 1
       if (model == "parafac") {
         Afixed <- Aweights[[w]]
         Bfixed <- Bweights[[w]]
         if (lxdim == 3L) {
           ppfac <- parafac(X = newdata, nfac = nfac[w], nstart = 1, 
                            ctol = ctol, verbose = FALSE, 
                            const = const, Afixed = Afixed, Bfixed = Bfixed)                
           C.pred0 <- ppfac$C
           if (zeros == TRUE) {C.pred0 <- C.pred0[1:storrows, , drop = FALSE]}
           if (!(is.null(newdata.z))) {
             if (nrow(newdata.z) != nrow(C.pred0)) {
               stop("Input 'newdata.z', when provided, must have number of \n
                    observations equal to the number of levels of the \n
                    classification mode of input 'newdata'.")
             } else {
               C.pred0 <- cbind(C.pred0, newdata.z)
             }
           }
           C.pred <- scale(C.pred0, center = scenters[[w]], 
                           scale = sscales[[w]])
           classify.weights[[w]] <- C.pred
         }
         if (lxdim == 4L) {
           Cfixed <- Cweights[[w]]
           ppfac <- parafac(X = newdata, nfac = nfac[w], nstart = 1, 
                            ctol = ctol, verbose = FALSE, 
                            const = const, Afixed = Afixed, Bfixed = Bfixed,
                            Cfixed = Cfixed)                                
           C.pred0 <- ppfac$D
           if (zeros == TRUE) {C.pred0 <- C.pred0[1:storrows, , drop = FALSE]}
           if (!(is.null(newdata.z))) {
             if (nrow(newdata.z) != nrow(C.pred0)) {
               stop("Input 'newdata.z', when provided, must have number of \n
                    observations equal to the number of levels of the \n
                    classification mode of input 'newdata'.")
             } else {
               C.pred0 <- cbind(C.pred0, newdata.z)
             }
           }
           C.pred <- scale(C.pred0, center = scenters[[w]], 
                           scale = sscales[[w]])
           classify.weights[[w]] <- C.pred
         }
       } else if (model == "parafac2") {
         Phifixed <- Phi[[w]]
         phi.pfac2 <- eigen(Phifixed, symmetric = TRUE)
         phi.sqrt <- sqrt(pmax(phi.pfac2$values, 0))
         if (nfac[w] == 1) {
           Gfixed <- t(phi.pfac2$vectors * phi.sqrt)
         } else {
           Gfixed <- t(phi.pfac2$vectors %*% diag(phi.sqrt))
         }
         Bfixed <- Bweights[[w]]
         if (lxdim == 3L) {
           ppfac <- parafac2(X = newdata, nfac = nfac[w], nstart = 1, 
                             ctol = ctol, verbose = FALSE, 
                             const = const, Gfixed = Gfixed, Bfixed = Bfixed)                
           C.pred0 <- ppfac$C
           if (zeros == TRUE) {C.pred0 <- C.pred0[1:storrows, , drop = FALSE]}
           if (ppfac$cflag == 2) {
             ppfac <- parafac2(X = c(newdata, object$x), nfac = nfac[w], 
                               nstart = 1, ctol = ctol, 
                               verbose = FALSE, const = const, Gfixed = Gfixed, 
                               Bfixed = Bfixed)
             C.pred0 <- ppfac$C[1:storrows, , drop = FALSE]
           }
           if (!(is.null(newdata.z))) {
             if (nrow(newdata.z) != nrow(C.pred0)) {
               stop("Input 'newdata.z', when provided, must have number of \n
                    observations equal to the number of levels of the \n
                    classification mode of input 'newdata'.")
             } else {
               C.pred0 <- cbind(C.pred0, newdata.z)
             }
           }
           C.pred <- scale(C.pred0, center = scenters[[w]], 
                           scale = sscales[[w]])
           classify.weights[[w]] <- C.pred
         }
         if (lxdim == 4L) {
           Cfixed <- Cweights[[w]]
           ppfac <- parafac2(X = newdata, nfac = nfac[w], nstart = 1, 
                             ctol = ctol, verbose = FALSE, 
                             const = const, Gfixed = Gfixed, Bfixed = Bfixed,
                             Cfixed = Cfixed)                                
           C.pred0 <- ppfac$D
           if (zeros == TRUE) {C.pred0 <- C.pred0[1:storrows, , drop = FALSE]}
           if (ppfac$cflag == 2) {
             ppfac <- parafac2(X = c(newdata, object$x), nfac = nfac[w], 
                               nstart = 1, ctol = ctol, 
                               verbose = FALSE, const = const, Gfixed = Gfixed, 
                               Bfixed = Bfixed, Cfixed = Cfixed)
             C.pred0 <- ppfac$D[1:storrows, , drop = FALSE]
           }
           if (!(is.null(newdata.z))) {
             if (nrow(newdata.z) != nrow(C.pred0)) {
               stop("Input 'newdata.z', when provided, must have number of \n
                    observations equal to the number of levels of the \n
                    classification mode of input 'newdata'.")
             } else {
               C.pred0 <- cbind(C.pred0, newdata.z)
             }
           }
           C.pred <- scale(C.pred0, center = scenters[[w]], 
                           scale = sscales[[w]])
           classify.weights[[w]] <- C.pred
         }
       } else {
         pcacenter <- object$pcacenter
         Afixed <- Aweights[[w]]
         ndcent <- scale(newdata, center = pcacenter, scale = FALSE)
         C.pred0 <- ndcent %*% Afixed
         if (!(is.null(newdata.z))) {
           if (nrow(newdata.z) != nrow(C.pred0)) {
             stop("Input 'newdata.z', when provided, must have number of \n
                    observations equal to the number of levels of the \n
                    classification mode of input 'newdata'.")
           } else {
             C.pred0 <- cbind(C.pred0, newdata.z)
           }
         }
         C.pred <- scale(C.pred0, center = scenters[[w]], 
                         scale = sscales[[w]])
         classify.weights[[w]] <- C.pred
       }
       if (type != "classify.weights") {
         C.pred <- as.matrix(C.pred)
           if ('1' %in% method) {
             plr.fit <- opt.model[[w]][[1]]
             if (!(is.null(plr.fit$glmnet.fit))) {
               plr.fit.class <- plr.fit$glmnet.fit$classnames
               lambda.min <- plr.fit$lambda.min
             }
             if (is.null(plr.fit$glmnet.fit)) {
               plr.fit.class <- plr.fit$classnames
               lambda.min <- opt.param[which(
                                       opt.param$nfac == nfac[w]), ]$lambda
             }
             if ((nfac[w] == 1) || (nfac[w] == 1L)) {
               C.pred.plr <- cbind(C.pred, 0)
             } else {
               C.pred.plr <- C.pred
             }
             if (type == "response") {
               type.plr <- "response" 
               if (family == "binomial") {
                 vals <- as.numeric(predict(plr.fit, newx = C.pred.plr, 
                                            type = type.plr, s = lambda.min,
                                            levels = plr.fit.class))
                 storfac[, colcount] <- as.numeric(vals > threshold)
                 colcount <- colcount + 1
               }
               if (family == "multinomial") {
                 vals <- scorehelper(plr.fit, newx = C.pred.plr, 
                                     s = lambda.min)
                 storfac[, colcount] <- as.numeric((apply(vals, 1, 
                                                          which.max))) - 1
                 colcount <- colcount + 1
               }
               if (family == "gaussian") {
                 vals <- as.numeric(predict(plr.fit, newx = C.pred.plr, 
                                            type = type.plr, s = lambda.min))
                 storfac[, colcount] <- vals * yscale + ycenter
                 colcount <- colcount + 1
               }
             }
             if (type == "prob") {
               type.plr <- "response"
               if (family == "binomial") {
                 storprob[[colcount]] <- as.numeric(predict(plr.fit, 
                                                    newx = C.pred.plr, 
                                                    type = type.plr, 
                                                    s = lambda.min,
                                                    levels = plr.fit.class))
                 colcount <- colcount + 1
               }
               if (family == "multinomial") {
                 plr.vals <- as.numeric(scorehelper(plr.fit, 
                                                    newx = C.pred.plr, 
                                                    s = lambda.min))
                 plr.dim <- dim(C.pred.plr)
                 lplr.class <- length(plr.fit.class)
                 storprob[[colcount]] <- matrix(plr.vals, nrow = plr.dim[1], 
                                                ncol = lplr.class)
                 colcount <- colcount + 1
               }
             }
           }
           if ('2' %in% method) {
             svm.fit <- opt.model[[w]][[2]]
             if (type == "response") {
               if (family == "binomial") {
                 svm.prob <- svmhelper(svm.fit, C.pred, frac = frac)
                 svm.prob <- svm.prob[, which(colnames(svm.prob) == "1")]
                 storfac[, colcount] <- as.numeric(svm.prob > threshold)
                 colcount <- colcount + 1
               }
               if (family == "multinomial") {
                 svm.prob <- svmhelper(svm.fit, C.pred, frac = frac)
                 storfac[, colcount] <- as.numeric((apply(svm.prob, 1, 
                                                          which.max))) - 1
                 colcount <- colcount + 1
               }
               if (family == "gaussian") {
                 svm.pred <- as.numeric(predict(svm.fit, C.pred))
                 storfac[, colcount] <- svm.pred * yscale + ycenter
                 colcount <- colcount + 1
               }
             }
             if (type == "prob") {
               if (family == "binomial") {
                 svm.prob <- svmhelper(svm.fit, C.pred, frac = frac)
                 svm.prob <- svm.prob[, which(colnames(svm.prob) == "1")]
                 storprob[[colcount]] <- as.numeric(svm.prob)
                 colcount <- colcount + 1
               }
               if (family == "multinomial") {
                 storprob[[colcount]] <- svmhelper(svm.fit, C.pred, frac = frac)
                 colcount <- colcount + 1
               }
             }
           }
           if ('3' %in% method) {
             rf.fit <- opt.model[[w]][[3]]
             C.pred.rf <- C.pred
             colnames(C.pred.rf) <- NULL
             if (type == "response") {
               if (family == "binomial") {
                 rf.prob <- predict(rf.fit, C.pred.rf, type = "prob")
                 rf.prob <- rf.prob[, which(colnames(rf.prob) == "1")]
                 storfac[, colcount] <- as.numeric(rf.prob > threshold)
                 colcount <- colcount + 1
               }
               if (family == "multinomial") {
                 rf.prob <- predict(rf.fit, C.pred.rf, type = "prob")
                 storfac[, colcount] <- as.numeric((apply(rf.prob, 1, 
                                                          which.max))) - 1
                 colcount <- colcount + 1
               }
               if (family == "gaussian") {
                 rf.pred <- as.numeric(predict(rf.fit, C.pred.rf, 
                                               type = "response"))
                 storfac[, colcount] <- rf.pred * yscale + ycenter
                 colcount <- colcount + 1
               }
             }
             if (type == "prob") {
               if (family == "binomial") {
                 rf.prob <- predict(rf.fit, C.pred.rf, type = "prob")
                 rf.prob <- rf.prob[, which(colnames(rf.prob) =="1")]
                 storprob[[colcount]] <- as.numeric(rf.prob)
                 colcount <- colcount + 1
               }
               if (family == "multinomial") {
                 storprob[[colcount]]  <- predict(rf.fit, C.pred.rf, 
                                                  type = "prob")
                 colcount <- colcount + 1
               }
             }
           }
           if ('4' %in% method) {
             nn.fit <- opt.model[[w]][[4]]
             if (type == "response") {
               if (family == "binomial") {
                 nn.prob <- predict(nn.fit, newdata = C.pred, type = "raw")
                 nn.prob <- nn.prob[, which(colnames(nn.prob) == "y1")]
                 storfac[, colcount] <- as.numeric(nn.prob > threshold)
                 colcount <- colcount + 1
               }
               if (family == "multinomial") {
                 nn.prob <- predict(nn.fit, newdata = C.pred, type = "raw")
                 storfac[, colcount] <- as.numeric((apply(nn.prob, 1, 
                                                          which.max))) - 1
                 colcount <- colcount + 1
               }
               if (family == "gaussian") {
                 nn.pred <- as.numeric(predict(nn.fit, newdata = C.pred, 
                                               type = "raw"))
                 storfac[, colcount] <- nn.pred * yscale + ycenter
                 colcount <- colcount + 1
               }
             }
             if (type == "prob") {
               if (family == "binomial") {
                 nn.prob <- predict(nn.fit, newdata = C.pred, type = "raw")
                 nn.prob <- nn.prob[, which(colnames(nn.prob) =="y1")]
                 storprob[[colcount]] <- as.numeric(nn.prob)
                 colcount <- colcount + 1
               }
               if (family == "multinomial") {
                 storprob[[colcount]]  <- predict(nn.fit, C.pred, type = "raw")
                 colcount <- colcount + 1
               }
             }
           }
           if ('5' %in% method) {
             rda.fit <- opt.model[[w]][[5]]
             num_classes <- length(levels(oyold))
             if (type == "response") {
               if (family == "binomial") {
                 rda.prob <- scorehelper(rda.fit, newx = C.pred, 
                                         x = train.weights[[w]], 
                                         y = as.numeric(oyold) - 1)
                 rda.prob <- matrix(rda.prob, ncol = num_classes)
                 colnames(rda.prob) <- c(0, 1)
                 rda.prob <- rda.prob[, which(colnames(rda.prob) == "1")]
                 storfac[, colcount] <- as.numeric(rda.prob > threshold)
                 colcount <- colcount + 1
               }
               if (family == "multinomial") {
                 rda.prob <- scorehelper(rda.fit, newx = C.pred, 
                                         x = train.weights[[w]], 
                                         y = as.numeric(oyold) - 1)
                 rda.prob <- matrix(rda.prob, ncol = num_classes)
                 storfac[, colcount] <- as.numeric((apply(rda.prob, 1, 
                                                          which.max))) - 1
                 colcount <- colcount + 1
               }
             }
             if (type == "prob") {
               if (family == "binomial") {
                 rda.prob <- scorehelper(rda.fit, newx = C.pred, 
                                         x = train.weights[[w]], 
                                         y = as.numeric(oyold) - 1)
                 rda.prob <- matrix(rda.prob, ncol = num_classes)
                 colnames(rda.prob) <- c(0, 1)
                 rda.prob <- rda.prob[, which(colnames(rda.prob) == "1")]
                 storprob[[colcount]] <- as.numeric(rda.prob)
                 colcount <- colcount + 1
               }
               if (family == "multinomial") {
                 rda.prob <- scorehelper(rda.fit, newx = C.pred, 
                                         x = train.weights[[w]], 
                                         y = as.numeric(oyold) - 1)
                 if (!(is.matrix(rda.prob))) {
                   rda.prob <- matrix(rda.prob, ncol = num_classes)
                 }
                 storprob[[colcount]] <- rda.prob
                 colcount <- colcount + 1
               }
             }
           }
           if ('6' %in% method) {
             gbm.fit <- opt.model[[w]][[6]]
             xgdata <- xgb.DMatrix(data = C.pred, nthread = 1)
             num_classes <- length(levels(oyold))
             if (type == "response") {
               if (family == "binomial") {
                 gbm.pred <- predict(gbm.fit, xgdata)
                 storfac[, colcount] <- as.numeric(gbm.pred > threshold)       
               }
               if (family == "multinomial") {
                 gbm.pred <- predict(gbm.fit, xgdata)
                 if (!(is.matrix(gbm.pred))) {
                   gbm.pred <- matrix(gbm.pred, ncol = num_classes, 
                                      byrow = TRUE)
                 }
                 storfac[, colcount] <- as.numeric((apply(gbm.pred, 1, 
                                                          which.max))) - 1
               }
               if (family == "gaussian") {
                 gbm.pred <- as.numeric(predict(gbm.fit, xgdata))
                 storfac[, colcount] <- gbm.pred * yscale + ycenter
               }
             }
             if (type == "prob") {
               if (family == "binomial") {
                 storprob[[colcount]] <- predict(gbm.fit, xgdata)
               }
               if (family == "multinomial") {
                 gbm.pred <- predict(gbm.fit, xgdata)
                 if (!(is.matrix(gbm.pred))) {
                   gbm.pred <- matrix(gbm.pred, ncol = num_classes, 
                                      byrow = TRUE)
                 }
                 storprob[[colcount]] <- matrix(gbm.pred, ncol = num_classes)
               }
             }
           } 
       }
    }
    storfac <- as.data.frame(storfac)
    colnames(storfac) <- stor.name
    names(storprob) <- stor.name
    if (type == "classify.weights") {
      classify.weight.names <- paste(nfac, "-component(s)", sep = "")
      names(classify.weights) <- classify.weight.names
      return(classify.weights)
    } 
    if (type == "response") {return(storfac)} 
    if (type == "prob") {return(storprob)}
}