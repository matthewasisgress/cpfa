imphelper <- 
  function(w, method, opt.model, C.pred, nfac, threshold, storrows, family, 
           y, ytrain, ylab, opt.param, train.weights, ycenter = NULL, 
           yscale = NULL, frac = NULL) 
{
    lmethod <- length(method)
    num_classes <- length(levels(y))
    type <- "response" 
    storfac <- matrix(NA, nrow = storrows, ncol = lmethod)
    colcount <- 1
    if ('1' %in% method) {
      plr.fit <- opt.model[[w]][[1]]
      if (!(is.null(plr.fit$glmnet.fit))) {
        plr.fit.class <- plr.fit$glmnet.fit$classnames
        lambda.min <- plr.fit$lambda.min
      }
      if (is.null(plr.fit$glmnet.fit)) {
        plr.fit.class <- plr.fit$classnames
        lambda.min <- opt.param[which(opt.param$nfac == nfac[w]), ]$lambda
      }
      if ((nfac[w] == 1) || (nfac[w] == 1L)) {
        C.pred.plr <- cbind(C.pred, 0)
      } else {
        C.pred.plr <- C.pred
      }
      if (family == "binomial") {
        vals <- as.numeric(predict(plr.fit, newx = C.pred.plr, type = type, 
                                   s = lambda.min, levels = plr.fit.class))
        storfac[, colcount] <- as.numeric(vals > threshold)
        colcount <- colcount + 1
      }
      if (family == "multinomial") {
        vals <- scorehelper(plr.fit, newx = C.pred.plr, s = lambda.min)
        storfac[, colcount] <- as.numeric((apply(vals, 1, which.max))) - 1
        colcount <- colcount + 1
      }
      if (family == "gaussian") {
        vals <- as.numeric(predict(plr.fit, newx = C.pred.plr, type = type, 
                                   s = lambda.min))
        storfac[, colcount] <- vals * yscale + ycenter
        colcount <- colcount + 1
      }
    }
    if ('2' %in% method) {
      svm.fit <- opt.model[[w]][[2]]
      if (family == "binomial") {
        svm.prob <- svmhelper(svm.fit, C.pred, frac = frac)
        svm.prob <- svm.prob[, which(colnames(svm.prob) == "1")]
        storfac[, colcount] <- as.numeric(svm.prob > threshold)
        colcount <- colcount + 1
      }
      if (family == "multinomial") {
        svm.prob <- svmhelper(svm.fit, C.pred, frac = frac)
        storfac[, colcount] <- as.numeric((apply(svm.prob, 1, which.max))) - 1
        colcount <- colcount + 1
      }
      if (family == "gaussian") {
        svm.pred <- as.numeric(predict(svm.fit, C.pred))
        storfac[, colcount] <- svm.pred * yscale + ycenter
        colcount <- colcount + 1
      }
    }
    if ('3' %in% method) {
      rf.fit <- opt.model[[w]][[3]]
      C.pred.rf <- C.pred
      colnames(C.pred.rf) <- NULL
      if (family == "binomial") {
        rf.prob <- predict(rf.fit, C.pred.rf, type = "prob")
        rf.prob <- rf.prob[, which(colnames(rf.prob) == "1")]
        storfac[, colcount] <- as.numeric(rf.prob > threshold)
        colcount <- colcount + 1
      }
      if (family == "multinomial") {
        rf.prob <- predict(rf.fit, C.pred.rf, type = "prob")
        storfac[, colcount] <- as.numeric((apply(rf.prob, 1, which.max))) - 1
        colcount <- colcount + 1
      }
      if (family == "gaussian") {
        rf.pred <- as.numeric(predict(rf.fit, C.pred.rf, type = "response"))
        storfac[, colcount] <- rf.pred * yscale + ycenter
        colcount <- colcount + 1
      }
    }
    if ('4' %in% method) {
      nn.fit <- opt.model[[w]][[4]]
      if (family == "binomial") {
        nn.prob <- predict(nn.fit, newdata = C.pred, type = "raw")
        nn.prob <- nn.prob[, which(colnames(nn.prob) == "y1")]
        storfac[, colcount] <- as.numeric(nn.prob > threshold)
        colcount <- colcount + 1
      }
      if (family == "multinomial") {
        nn.prob <- predict(nn.fit, newdata = C.pred, type = "raw")
        storfac[, colcount] <- as.numeric((apply(nn.prob, 1, which.max))) - 1
        colcount <- colcount + 1
      }
      if (family == "gaussian") {
        nn.pred <- as.numeric(predict(nn.fit, newdata = C.pred, type = "raw"))
        storfac[, colcount] <- nn.pred * yscale + ycenter
        colcount <- colcount + 1
      }
    }
    if ('5' %in% method) {
      rda.fit <- opt.model[[w]][[5]]
      if (family == "binomial") {
        rda.prob <- scorehelper(rda.fit, newx = C.pred, x = train.weights, 
                                y = as.numeric(ytrain) - 1)
        rda.prob <- matrix(rda.prob, ncol = num_classes)
        colnames(rda.prob) <- c(0, 1)
        rda.prob <- rda.prob[, which(colnames(rda.prob) == "1")]
        storfac[, colcount] <- as.numeric(rda.prob > threshold)
        colcount <- colcount + 1
      }
      if (family == "multinomial") {
        rda.prob <- scorehelper(rda.fit, newx = C.pred, x = train.weights, 
                                y = as.numeric(ytrain) - 1)
        rda.prob <- matrix(rda.prob, ncol = num_classes)
        storfac[, colcount] <- as.numeric((apply(rda.prob, 1, which.max))) - 1
        colcount <- colcount + 1
      }
    }
    if ('6' %in% method) {
      gbm.fit <- opt.model[[w]][[6]]
      xgdata <- xgb.DMatrix(data = C.pred, nthread = 1)
      if (family == "binomial") {
        gbm.pred <- predict(gbm.fit, xgdata)
        storfac[, colcount] <- as.numeric(gbm.pred > threshold)       
      }
      if (family == "multinomial") {
        gbm.pred <- predict(gbm.fit, xgdata)
        if (!(is.matrix(gbm.pred))) {
          gbm.pred <- matrix(gbm.pred, ncol = num_classes, byrow = TRUE)
        }
        storfac[, colcount] <- as.numeric((apply(gbm.pred, 1, which.max))) - 1
      }
      if (family == "gaussian") {
        gbm.pred <- as.numeric(predict(gbm.fit, xgdata))
        storfac[, colcount] <- gbm.pred * yscale + ycenter
      }
    } 
    return(storfac)
}