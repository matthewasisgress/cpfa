kcv.svm <-
  function(x, y, foldid = NULL, svm.grid, nfolds = NULL, scale = TRUE, 
           kernel = "radial", degree = 3, coef0 = 0, nu = 0.5,
           class.weights = NULL, cachesize = 40, tolerance = 0.001,
           shrinking = TRUE, cross = 0, probability = TRUE, fitted = TRUE,
           na.action = na.omit, parallel = FALSE, family = "binomial") 
{
    folds <- kcvcheck(y = y, nfolds = nfolds, parallel = parallel, 
                      foldid = foldid)
    nfolds <- folds$nfolds; foldid <- folds$foldid; parallel <- folds$parallel
    gauss <- (family == "gaussian")
    if ((gauss == FALSE) && (!(is.factor(y)))) {y <- factor(y)}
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
                                           probability = FALSE, 
                                           fitted = FALSE, 
                                           na.action = na.action)
                           if ((gauss == TRUE) && (svm.fit$tot.nSV == 0L)) {
                             svm.pred <- mean(range(y.train))
                           } else {
                             svm.pred <- predict(svm.fit, x.test, 
                                                 type = 'response')
                           }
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
                           cross = cross, probability = FALSE,
                           kernel = kernel, degree = degree, scale = scale,
                           fitted = FALSE, na.action = na.action)
            if ((gauss == TRUE) && (svm.fit$tot.nSV == 0L)) {
              svm.pred <- mean(range(y.train))
            } else {
              svm.pred <- predict(svm.fit, x.test, type = 'response')
            }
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
    svm.fit.best <- NULL
    fullfit <- function(yy, fitted) {
      return(svm(x, y, gamma = svm.grid[yy, 1], coef0 = coef0,
                 cost = svm.grid[yy, 2], nu = nu, epsilon = svm.grid[yy, 3], 
                 class.weights = class.weights, cachesize = cachesize, 
                 tolerance = tolerance, shrinking = shrinking, cross = cross, 
                 probability = probability, kernel = kernel, degree = degree, 
                 scale = scale, fitted = fitted, na.action = na.action))
    }
    for (yy in order(svm.mean)) {
       if ((gauss == TRUE) && (fullfit(yy, FALSE)$tot.nSV == 0L)) {next}
       svm.fit <- fullfit(yy, fitted)
       if (yy == minid) {svm.fit.best <- svm.fit}
       if ((probability == FALSE) || 
           (svmcheck(svm.fit, x, frac = class.weights))) {
         minid <- yy
         svm.fit.best <- svm.fit
         break
       }
    }
    if (is.null(svm.fit.best)) {
      stop("Method 'SVM' could not be fit because all values in input \n
           'epsilon' are too large for this response (i.e., a constant fits \n
           all observations).", call. = FALSE)
    }
    return(list(svm.grid.id = minid, svm.fit = svm.fit.best,
                error = svm.mean[minid]))
}  