enshelper <- 
  function(members, method, nfac, family, nclass, rdata, nfolds, 
           parallel = FALSE) 
{
    ytrain <- rdata$ytrain
    nobs <- length(ytrain)
    if (nfolds > nobs) {
      stop("Input 'nfolds' cannot be greater than the number of observations \n
           in the training set.", call. = FALSE)
    }
    if (family == "gaussian") {
      yfit <- (ytrain - rdata$ycenter) / rdata$yscale
      weight <- rep(1, nobs)
      frac <- NULL
      foldord <- sample.int(nobs)
    } else {
      yfit <- ytrain
      weight <- rdata$priorweights$weight
      frac <- rdata$priorweights$frac
      foldord <- order(ytrain, runif(nobs))
    }
    foldid <- integer(nobs)
    foldid[foldord] <- rep(sample.int(nfolds), length.out = nobs)
    foldpred <- function(gg) {
      ids <- which(foldid != gg)
      C.fit <- lapply(rdata$C.train, function(x) x[ids, , drop = FALSE])
      C.out <- lapply(rdata$C.train, function(x) x[-ids, , drop = FALSE])
      fits <- fithelper(method = method, nfac = nfac, family = family, 
                        nclass = nclass, opt.model = rdata$opt.model, 
                        opt.param = rdata$opt.param, C.train = C.fit, 
                        ytrain = yfit[ids], weight = weight[ids], frac = frac)
      return(probhelper(method = method, nfac = nfac, family = family, 
                        nclass = nclass, opt.model = fits, 
                        opt.param = rdata$opt.param, C.pred = C.out, 
                        ycenter = rdata$ycenter, yscale = rdata$yscale, 
                        frac = frac))
    }
    failed <- function(e) {
      stop("Weights could not be estimated with 'stack' because at least one \n
           method could not be fit with part of the training set left out. \n
           Consider a different value for 'nfolds', or use 'equal' for input \n
           'weights'. Error from method: ", conditionMessage(e), call. = FALSE)
    }
    if (parallel == TRUE) {
      ppac <- c("cpfa", "glmnet", "e1071", "randomForest", "nnet", "xgboost")
      outpred <- tryCatch(foreach(gg = 1:nfolds, .packages = ppac) %dorng% {
                            foldpred(gg)}, error = failed)
    } else {
      outpred <- vector("list", nfolds)
      for (gg in 1:nfolds) {
         outpred[[gg]] <- tryCatch(foldpred(gg), error = failed)
      }
    }
    preds <- outpred[[1]]
    for (j in seq_along(preds)) {
       preds[[j]] <- matrix(0, nrow = nobs, ncol = ncol(outpred[[1]][[j]]))
       for (gg in 1:nfolds) {
          preds[[j]][which(foldid == gg), ] <- outpred[[gg]][[j]]
       }
    }
    ensw <- members * 0
    for (j in 1:nrow(members)) {
       ids <- which(members[j, ] == TRUE)
       ensw[j, ids] <- stackhelper(preds = preds[ids], y = ytrain, 
                                   weight = weight)
    }
    return(ensw)
}