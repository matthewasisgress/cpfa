kcv.gbm <-
  function(x, y, foldid = NULL, gbm.grid, nfolds = NULL, weights = NULL,          
           family = c("binomial", "multinomial", "gaussian"), 
           min_child_weight = 1,
           colsample_bytree = 1, booster = "gbtree", parallel = FALSE) 
{
    folds <- kcvcheck(y = y, nfolds = nfolds, parallel = parallel, 
                      foldid = foldid)
    nfolds <- folds$nfolds; foldid <- folds$foldid; parallel <- folds$parallel
    family <- match.arg(family)
    if ((family != "gaussian") && (!(is.factor(y)))) {y <- factor(y)}
    if ((is.null(weights)) && (family == "gaussian")) {
      weights <- rep(1, length(y))
    }
    if (is.null(weights)) {
      frac <- table(y) / length(y)
      names(frac) <- seq_along(levels(y)) - 1
      wtemp <- as.numeric(frac[y])
      weights <- 1 / (wtemp * (length(y) / sum(wtemp)))
    }
    if (family == "binomial") {objective <- "binary:logistic"; threshold <- 0.5}
    if (family == "multinomial") {objective <- "multi:softprob"}
    if (family == "gaussian") {
      objective <- "reg:squarederror"
    } else {
      num_classes <- length(levels(y))
      y <- as.numeric(y) - 1
    }
    grid.row <- nrow(gbm.grid)
    cv.gbm <- matrix(rep(0, grid.row * nfolds), ncol = nfolds)
    if (parallel == TRUE) {
      cv.gbm <- foreach(gg = 1:nfolds, .combine = cbind, 
                        .packages = 'xgboost') %dorng% {
                        x.train <- x[which(foldid != gg), , drop = FALSE]
                        y.train <- y[which(foldid != gg)]
                        trweights <- as.matrix(weights[which(foldid != gg)])
                        xgtrain <- xgb.DMatrix(data = x.train, label = y.train, 
                                               weight = trweights, nthread = 1)
                        x.test <- x[which(foldid == gg), , drop = FALSE]
                        y.test <- y[which(foldid == gg)]
                        xgtest <- xgb.DMatrix(data = x.test, nthread = 1)
                        stortune <- matrix(rep(0, grid.row), ncol = 1)
                        for (yy in 1:grid.row) {
                           params <- list(booster = booster,
                                          objective = objective,
                                          eta = gbm.grid[yy, 1],
                                          max_depth = gbm.grid[yy, 2],
                                          min_child_weight = min_child_weight,
                                          subsample = gbm.grid[yy, 3],
                                          colsample_bytree = colsample_bytree,
                                          nthread = 1)
                           if (family == "multinomial") {
                             params$num_class <- num_classes
                           }                                                    
                           gbm.fit <- xgboost::xgb.train(params = params, 
                                                      data = xgtrain,
                                                      nrounds = gbm.grid[yy, 4], 
                                                      verbose = 0)
                           gbm.pred <- predict(gbm.fit, xgtest)
                           if (family == "gaussian") {
                             stortune[yy, 1] <- mean((gbm.pred - y.test)^2)
                           } else {
                             if (family == "binomial") {
                               gbm.class <- as.numeric(gbm.pred > threshold)
                             } else {
                               if (!(is.matrix(gbm.pred))) {
                                 gbm.pred <- matrix(gbm.pred, byrow = TRUE,
                                                    ncol = num_classes)
                               }
                               gbm.class <- as.numeric((apply(gbm.pred, 1, 
                                                              which.max))) - 1
                             }
                             stortune[yy, 1] <- 1 - mean(gbm.class == y.test) 
                           }
                        }
                        cv.gbm[, gg] <- stortune
                }
    } else {
      for (gg in 1:nfolds) {
         x.train <- x[which(foldid != gg), , drop = FALSE]
         y.train <- y[which(foldid != gg)]
         trweights <- as.matrix(weights[which(foldid != gg)])
         xgtrain <- xgb.DMatrix(data = x.train, label = y.train, 
                                weight = trweights, nthread = 1)
         x.test <- x[which(foldid == gg), , drop = FALSE]
         y.test <- y[which(foldid == gg)]
         xgtest <- xgb.DMatrix(data = x.test, nthread = 1)
         stortune <- matrix(rep(0, grid.row), ncol = 1)
         for (yy in 1:grid.row) {
            params <- list(booster = booster, objective = objective,
                           eta = gbm.grid[yy, 1], max_depth = gbm.grid[yy, 2],
                           min_child_weight = min_child_weight,
                           subsample = gbm.grid[yy, 3],
                           colsample_bytree = colsample_bytree, nthread = 1)
            if (family == "multinomial") {params$num_class <- num_classes}
            gbm.fit <- xgboost::xgb.train(params = params, data = xgtrain,
                                          nrounds = gbm.grid[yy, 4], 
                                          verbose = 0)
            gbm.pred <- predict(gbm.fit, xgtest)
            if (family == "gaussian") {
              stortune[yy, 1] <- mean((gbm.pred - y.test)^2)
            } else {
              if (family == "binomial") {
                gbm.class <- as.numeric(gbm.pred > threshold)
              } else {
                if (!(is.matrix(gbm.pred))) {
                  gbm.pred <- matrix(gbm.pred, ncol = num_classes, byrow = TRUE)
                }
                gbm.class <- as.numeric((apply(gbm.pred, 1, which.max))) - 1
              }
              stortune[yy, 1] <- 1 - mean(gbm.class == y.test) 
            }
         }
         cv.gbm[, gg] <- stortune
      }
    }
    gbm.mean <- apply(cv.gbm, 1, mean)
    minid <- which.min(gbm.mean)
    params <- list(booster = booster, objective = objective, 
                   eta = gbm.grid[minid, 1], max_depth = gbm.grid[minid, 2],
                   min_child_weight = min_child_weight,
                   subsample = gbm.grid[minid, 3], 
                   colsample_bytree = colsample_bytree, nthread = 1)
    if (family == "multinomial") {params$num_class <- num_classes}
    xgdata <- xgb.DMatrix(data = x, label = y, weight = weights, nthread = 1)
    gbm.fit.best <- xgboost::xgb.train(params = params, data = xgdata, 
                                       nrounds = gbm.grid[minid, 4], 
                                       verbose = 0)
    return(list(gbm.grid.id = minid, gbm.fit = gbm.fit.best, 
                error = gbm.mean[minid]))
}