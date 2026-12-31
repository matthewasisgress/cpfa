kcv.nn <-
  function(x, y, foldid = NULL, nn.grid, nfolds = NULL, weights = NULL,
           linout = FALSE, censored = FALSE, skip = FALSE, rang = 0.5, 
           parallel = FALSE, entropy = FALSE, softmax = FALSE, 
           family = "binomial") 
{
    folds <- kcvcheck(y = y, nfolds = nfolds, parallel = parallel, 
                      foldid = foldid)
    nfolds <- folds$nfolds; foldid <- folds$foldid; parallel <- folds$parallel
    gauss <- (family == "gaussian")
    if ((gauss == FALSE) && (!(is.factor(y)))) {y <- factor(y)}
    if ((is.null(weights)) && (gauss == TRUE)) {weights <- rep(1, length(y))}
    if (is.null(weights)) {
      frac <- table(y) / length(y)
      names(frac) <- seq_along(levels(y)) - 1
      wtemp <- as.numeric(frac[y])
      weights <- 1 / (wtemp * (length(y) / sum(wtemp)))
    }
    x <- as.matrix(x)
    weights <- as.matrix(weights)                                               
    grid.row <- nrow(nn.grid)
    cv.nn <- matrix(rep(0, grid.row * nfolds), ncol = nfolds)
    if (parallel == TRUE) {
      cv.nn <- foreach (gg = 1:nfolds, .combine = cbind, 
                        .packages = 'nnet') %dorng% {
                        x.train <- x[which(foldid != gg), , drop = FALSE]
                        y.train <- y[which(foldid != gg)]
                        x.test <- x[which(foldid == gg), , drop = FALSE]
                        trweights <- as.matrix(weights[which(foldid != gg), ])
                        if (gauss == TRUE) {
                          y.test <- y[which(foldid == gg)]
                          con.ytrain <- as.matrix(y.train)
                        } else {
                          y.test <- as.numeric(y[which(foldid == gg)]) - 1
                          data.ytrain <- data.frame(y.train)
                          con.ytrain <- model.matrix(~y.train - 1, data.ytrain)
                        }
                        stortune <- matrix(rep(0, grid.row), ncol = 1)
                        for (yy in 1:grid.row) {
                           nn.fit <- nnet(x = x.train, y = con.ytrain, 
                                          trace = FALSE, size = nn.grid[yy, 1], 
                                          decay = nn.grid[yy, 2], 
                                          linout = linout, weights = trweights,
                                          censored = censored, skip = skip, 
                                          rang = rang, MaxNWts = 1e4,
                                          entropy = entropy, softmax = softmax)
                           nn.pred <- predict(nn.fit, newdata = x.test, 
                                              type = 'raw')
                           if (gauss == TRUE) {
                             stortune[yy, 1] <- mean((nn.pred[, 1] - y.test)^2)
                           } else {
                             y.pred <- as.numeric((apply(nn.pred, 1, 
                                                   which.max))) - 1
                             stortune[yy, 1] <- 1 - mean(y.pred == y.test)
                           }
                        }
                        cv.nn[, gg] <- stortune
               }
    } else {
      for (gg in 1:nfolds) {
         x.train <- x[which(foldid != gg), , drop = FALSE]
         y.train <- y[which(foldid != gg)]
         x.test <- x[which(foldid == gg), , drop = FALSE]
         trweights <- as.matrix(weights[which(foldid != gg), ])
         if (gauss == TRUE) {
           y.test <- y[which(foldid == gg)]
           con.ytrain <- as.matrix(y.train)
         } else {
           y.test <- as.numeric(y[which(foldid == gg)]) - 1
           data.ytrain <- data.frame(y.train)
           con.ytrain <- model.matrix(~y.train - 1, data.ytrain)
         }
         stortune <- matrix(rep(0, grid.row), ncol = 1)
         for (yy in 1:grid.row) {
            nn.fit <- nnet(x = x.train, y = con.ytrain, trace = FALSE,
                           size = nn.grid[yy, 1], decay = nn.grid[yy, 2],
                           linout = linout, censored = censored, skip = skip, 
                           weights = trweights, rang = rang, MaxNWts = 1e4,
                           entropy = entropy, softmax = softmax)
            nn.pred <- predict(nn.fit, newdata = x.test, type = 'raw')
            if (gauss == TRUE) {
              stortune[yy, 1] <- mean((nn.pred[, 1] - y.test)^2)
            } else {
              y.pred <- as.numeric((apply(nn.pred, 1, which.max))) - 1
              stortune[yy, 1] <- 1 - mean(y.pred == y.test) 
            }
         }
         cv.nn[, gg] <- stortune
      }
    }
    nn.mean <- apply(cv.nn, 1, mean)
    minid <- which.min(nn.mean)
    if (gauss == TRUE) {
      con.y <- as.matrix(y)
    } else {
      data.y <- data.frame(y)
      con.y <- model.matrix(~y - 1, data.y)
    }
    nn.fit.best <- nnet(x = x, y = con.y, trace = FALSE, 
                        size = nn.grid[minid, 1], decay = nn.grid[minid, 2], 
                        linout = linout, censored = censored, skip = skip, 
                        weights = weights, rang = rang, MaxNWts = 1e4, 
                        entropy = entropy, softmax = softmax)
    return(list(nn.grid.id = minid, nn.fit = nn.fit.best, 
                error = nn.mean[minid]))
}