kcv.svm <-
  function(x, y, foldid, svm.grid, nfolds = NULL, scale = TRUE, 
           kernel = "radial", degree = 3, coef0 = 0, nu = 0.5,
           class.weights = NULL, cachesize = 40, tolerance = 0.001,
           shrinking = TRUE, cross = 0, probability = TRUE, fitted = TRUE,
           na.action = na.omit, parallel = FALSE, family = "binomial") 
{
    kcvcheck(y = y, nfolds = nfolds, parallel = parallel, foldid = foldid)
    gauss <- (family == "gaussian")
    if (gauss == TRUE) {probability <- FALSE}
    if (ncol(svm.grid) == 2L) {svm.grid <- cbind(svm.grid, 0.1)}
    grid.row <- nrow(svm.grid)
    cv.svm <- matrix(rep(0, grid.row * nfolds), ncol = nfolds)
    if (parallel == TRUE) {
      cv.svm <- foreach (gg = 1:nfolds, .combine = cbind, 
                         .packages = 'e1071') %dorng% {
                         x.train <- x[which(foldid != gg), , drop = FALSE]
                         y.train <- y[which(foldid != gg)]
                         x.test <- x[which(foldid == gg), , drop = FALSE]
                         y.test <- y[which(foldid == gg)]
                         stortune <- matrix(rep(0, grid.row), ncol = 1)
                         for (yy in 1:grid.row) {
                            svm.fit <- svm(x.train, y.train, 
                                           gamma = svm.grid[yy, 1], 
                                           coef0 = coef0, 
                                           cost = svm.grid[yy, 2], nu = nu, 
                                           epsilon = svm.grid[yy, 3],
                                           class.weights = class.weights,
                                           cachesize = cachesize, 
                                           tolerance = tolerance, scale = scale,
                                           kernel = kernel, degree = degree,
                                           shrinking = shrinking, cross = cross,
                                           probability = probability, 
                                           fitted = fitted, 
                                           na.action = na.action)
                           svm.pred <- predict(svm.fit, x.test, 
                                               type = 'response')
                           if (gauss == TRUE) {
                             stortune[yy, 1] <- mean((svm.pred - y.test)^2)
                           } else {
                             stortune[yy, 1] <- 1 - mean(svm.pred == y.test) 
                           }
                         }
                         cv.svm[, gg] <- stortune
                }
    } else {
      for (gg in 1:nfolds) {
         x.train <- x[which(foldid != gg), , drop = FALSE]
         y.train <- y[which(foldid != gg)]
         x.test <- x[which(foldid == gg), , drop = FALSE]
         y.test <- y[which(foldid == gg)]
         stortune <- matrix(rep(0, grid.row), ncol = 1)
         for (yy in 1:grid.row) {
            svm.fit <- svm(x.train, y.train, gamma = svm.grid[yy, 1],
                           coef0 = coef0, cost = svm.grid[yy, 2], nu = nu,
                           epsilon = svm.grid[yy, 3],
                           class.weights = class.weights, cachesize = cachesize,
                           tolerance = tolerance, shrinking = shrinking,
                           cross = cross, probability = probability,
                           kernel = kernel, degree = degree, scale = scale,
                           fitted = fitted, na.action = na.action)
            svm.pred <- predict(svm.fit, x.test, type = 'response')
            if (gauss == TRUE) {
              stortune[yy, 1] <- mean((svm.pred - y.test)^2)
            } else {
              stortune[yy, 1] <- 1 - mean(svm.pred == y.test) 
            }
         }
         cv.svm[, gg] <- stortune
      }
    }
    svm.mean <- apply(cv.svm, 1, mean)
    minid <- which.min(svm.mean)
    svm.fit.best <- svm(x, y, gamma = svm.grid[minid, 1], coef0 = coef0,
                        cost = svm.grid[minid, 2], nu = nu, 
                        epsilon = svm.grid[minid, 3],
                        class.weights = class.weights, cachesize = cachesize,
                        tolerance = tolerance, shrinking = shrinking,
                        cross = cross, probability = probability, 
                        kernel = kernel, degree = degree, scale = scale,
                        fitted = fitted, na.action = na.action)
    return(list(svm.grid.id = minid, svm.fit = svm.fit.best,
                error = svm.mean[minid]))
}  