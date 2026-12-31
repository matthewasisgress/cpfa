probhelper <- 
  function(method, nfac, family, nclass, opt.model, opt.param, C.pred, 
           C.train = NULL, ytrain = NULL, ycenter = NULL, yscale = NULL, 
           frac = NULL) 
{
    lnfac <- length(nfac)
    lmethod <- length(method)
    gauss <- (family == "gaussian")
    storprob <- vector("list", lmethod * lnfac)
    for (w in 1:lnfac) {
       colcount <- lmethod * (w - 1) + 1
       Cw <- as.matrix(C.pred[[w]])
       nobs <- nrow(Cw)
       if ('1' %in% method) {
         plr.fit <- opt.model[[w]][[1]]
         lambda.min <- opt.param$lambda[w]
         if (!(is.null(plr.fit$glmnet.fit))) {lambda.min <- plr.fit$lambda.min}
         if (nfac[w] == 1) {Cw.plr <- cbind(Cw, 0)} else {Cw.plr <- Cw}
         if (family == "multinomial") {
           plr.pred <- scorehelper(plr.fit, newx = Cw.plr, s = lambda.min)
         } else {
           plr.pred <- predict(plr.fit, newx = Cw.plr, type = "response", 
                               s = lambda.min)
         }
         storprob[[colcount]] <- matrix(as.numeric(plr.pred), nrow = nobs)
         colcount <- colcount + 1
       }
       if ('2' %in% method) {
         svm.fit <- opt.model[[w]][[2]]
         if (gauss == TRUE) {
           svm.pred <- rep(-svm.fit$rho, nrow(Cw))
           if (svm.fit$tot.nSV > 0L) {
             svm.pred <- as.numeric(predict(svm.fit, Cw))
           }
         } else {
           svm.pred <- svmhelper(svm.fit, Cw, frac = frac)
           svm.pred <- svm.pred[, as.character(1:nclass - 1), drop = FALSE]
         }
         storprob[[colcount]] <- svm.pred
         colcount <- colcount + 1
       }
       if ('3' %in% method) {
         rf.fit <- opt.model[[w]][[3]]
         Cw.rf <- Cw
         colnames(Cw.rf) <- NULL
         if (gauss == TRUE) {type.rf <- "response"} else {type.rf <- "prob"}
         storprob[[colcount]] <- predict(rf.fit, Cw.rf, type = type.rf)
         colcount <- colcount + 1
       }
       if ('4' %in% method) {
         nn.fit <- opt.model[[w]][[4]]
         storprob[[colcount]] <- predict(nn.fit, newdata = Cw, type = "raw")
         colcount <- colcount + 1
       }
       if ('5' %in% method) {
         rda.fit <- opt.model[[w]][[5]]
         rda.pred <- scorehelper(rda.fit, newx = Cw, x = C.train[[w]], 
                                 y = as.numeric(ytrain) - 1)
         storprob[[colcount]] <- matrix(rda.pred, ncol = nclass)
         colcount <- colcount + 1
       }
       if ('6' %in% method) {
         gbm.fit <- opt.model[[w]][[6]]
         gbm.pred <- predict(gbm.fit, xgb.DMatrix(data = Cw, nthread = 1))
         if ((family == "multinomial") && (!(is.matrix(gbm.pred)))) {
           gbm.pred <- matrix(gbm.pred, ncol = nclass, byrow = TRUE)
         }
         storprob[[colcount]] <- gbm.pred
       }
    }
    storprob <- lapply(storprob, function(p) {
                  p <- matrix(as.numeric(p), nrow = nobs)
                  if ((family == "binomial") && (ncol(p) == 2L)) {
                    p <- p[, 2, drop = FALSE]
                  }
                  if (gauss == TRUE) {p <- p * yscale + ycenter}
                  return(p)})
    omethods <- c("plr", "svm", "rf", "nn", "rda", "gbm")
    names(storprob) <- paste0("fac.", rep(nfac, each = lmethod), 
                              omethods[sort(as.numeric(method))])
    return(storprob)
}