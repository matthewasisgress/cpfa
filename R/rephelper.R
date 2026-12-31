rephelper <- 
  function(object, i) 
{
    nfac <- object$nfac
    lnfac <- length(nfac)
    C.train <- object$train.weights$Classtrain.weights[[i]]
    C.pred <- object$predweights[[i]]
    for (w in 1:lnfac) {
       C.train[[w]] <- as.matrix(C.train[[w]])
       C.pred[[w]] <- as.matrix(C.pred[[w]])
       cnfac <- nfac[w]
       if ((isTRUE(object$aligned)) && (cnfac > 1L)) {
         change <- object$changeorders[[w]]
         change.row <- match(i, change[, 1L])
         if (!(is.na(change.row))) {
           model.order <- seq_len(ncol(C.pred[[w]]))
           model.order[1:cnfac] <- order(as.integer(change[change.row, -1L]))
           C.train[[w]] <- C.train[[w]][, model.order, drop = FALSE]
           C.pred[[w]] <- C.pred[[w]][, model.order, drop = FALSE]
         }
       }
    }
    ytrain <- object$y[object$trainIDs[[i]]]
    return(list(C.train = C.train, C.pred = C.pred, ytrain = ytrain, 
                opt.model = object$opt.model[[i]], 
                opt.param = object$opt.tune[[i]], 
                priorweights = object$priorweights[[i]], 
                ycenter = object$ycenter[i], yscale = object$yscale[i]))
}