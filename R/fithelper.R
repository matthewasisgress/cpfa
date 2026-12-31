fithelper <- 
  function(method, nfac, family, nclass, opt.model, opt.param, C.train, ytrain, 
           weight = NULL, frac = NULL) 
{
    fitmodel <- vector("list", length(nfac))
    for (w in seq_along(nfac)) {
       fits <- vector("list", 6)
       Cw <- as.matrix(C.train[[w]])
       param <- opt.param[w, ]
       if ('1' %in% method) {
         if (nfac[w] == 1) {Cw.plr <- cbind(Cw, 0)} else {Cw.plr <- Cw}
         fits[[1]] <- glmnet(Cw.plr, ytrain, family = family, weights = weight, 
                             alpha = param$alpha, standardize = FALSE,
                             lambda = opt.model[[w]][[1]]$lambda,
                             control = list(maxit = 1e6))
       }
       if ('2' %in% method) {
         epsilon <- 0.1
         if (family == "gaussian") {epsilon <- param$epsilon}
         fits[[2]] <- svm(Cw, ytrain, gamma = param$gamma, cost = param$cost, 
                          epsilon = epsilon, class.weights = frac, 
                          scale = FALSE, kernel = "radial", 
                          probability = (family != "gaussian"), fitted = FALSE)
       }
       if ('3' %in% method) {
         Cw.rf <- Cw
         colnames(Cw.rf) <- NULL
         fits[[3]] <- randomForest(Cw.rf, ytrain, ntree = param$ntree, 
                                   nodesize = param$nodesize)
       }
       if ('4' %in% method) {
         if (family == "gaussian") {
           con.y <- as.matrix(ytrain)
         } else {
           con.y <- model.matrix(~y - 1, data.frame(y = ytrain))
         }
         fits[[4]] <- nnet(x = Cw, y = con.y, trace = FALSE, size = param$size, 
                           decay = param$decay, weights = as.matrix(weight),
                           linout = (family == "gaussian"), rang = 0.5, 
                           entropy = (family != "gaussian"), 
                           softmax = (family == "multinomial"), MaxNWts = 1e4)
       }
       if ('6' %in% method) {
         gbm.param <- list(booster = "gbtree", eta = param$eta, 
                           max_depth = param$max.depth, min_child_weight = 1, 
                           subsample = param$subsample, colsample_bytree = 1, 
                           nthread = 1)
         if (family == "gaussian") {
           gbm.param$objective <- "reg:squarederror"
           gbm.y <- ytrain
         } else {
           gbm.param$objective <- "binary:logistic"
           gbm.y <- as.numeric(ytrain) - 1
         }
         if (family == "multinomial") {
           gbm.param$objective <- "multi:softprob"
           gbm.param$num_class <- nclass
         }
         xgdata <- xgb.DMatrix(data = Cw, label = gbm.y, weight = weight, 
                               nthread = 1)
         fits[[6]] <- xgboost::xgb.train(params = gbm.param, data = xgdata, 
                                         nrounds = param$nrounds, verbose = 0)
       }
       fitmodel[[w]] <- fits
    }
    return(fitmodel)
}