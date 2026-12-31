gridmethods <- setdiff(names(bypackage), "plr")

handcv <- 
  function(dat, y, method, parallel) 
{
    nfolds <- max(dat$foldid)
    onefold <- function(k) {
      errors <- rep(NA, nrow(method$grid))
      out <- which(dat$foldid == k)
      x <- dat$x[-out, , drop = FALSE]
      for (g in 1:nrow(method$grid)) {
         fit <- method$fit(x, y[-out], method$grid[g, ], dat$weights[-out])
         pred <- method$pred(fit, dat$x[out, , drop = FALSE], x, y[-out])
         if (is.factor(y)) {
           errors[g] <- mean(as.character(pred) != as.character(y[out]))
         } else {
           errors[g] <- mean((pred - y[out])^2)
         }
      }
      return(errors)
    }
    if (parallel == TRUE) {
      "%dorng%" <- doRNG::"%dorng%"
      folds <- foreach::foreach(k = 1:nfolds)
      errors <- folds %dorng% onefold(k)
    } else {
      errors <- lapply(1:nfolds, onefold)
    }
    return(rowMeans(do.call(cbind, errors)))
}

compare <- 
  function(dat, y, nfolds, names = c("svm", "rf", "nn", "gbm"), 
           parallel = FALSE) 
{
    cl <- nlevels(y)
    family <- "gaussian"
    if (cl > 0) {family <- c("binomial", "multinomial")[cl - 1]}
    arg <- list(
      svm = list(scale = FALSE, class.weights = classwt(y, dat$weights)),
      rf = list(classwt = classwt(y, dat$weights)),
      nn = list(entropy = (cl > 0), softmax = (cl > 2), linout = (cl == 0)),
      gbm = list(), rda = list())
    if (cl > 0) {arg$nn$weights <- arg$gbm$weights <- dat$weights}
    for (name in names) {
       method <- bypackage[[name]]
       call <- c(list(x = dat$x, y = y, foldid = dat$foldid, nfolds = nfolds, 
                      parallel = parallel), arg[[name]])
       call[[paste0(name, ".grid")]] <- method$grid
       if (name == "rda") {
         call$y <- as.numeric(y) - 1
       } else {
         call$family <- family
       }
       set.seed(4)
       out <- do.call(paste0("kcv.", name), call)
       set.seed(4)
       errors <- handcv(dat, y, method, parallel)
       best <- out[[paste0(name, ".grid.id")]]
       expect_equal(out$error, min(errors), label = name)
       expect_equal(errors[best], min(errors), label = name)
       fit <- method$fit(dat$x, y, method$grid[best, ], dat$weights)
       pred <- lapply(list(out[[paste0(name, ".fit")]], fit), function(m) {
                 set.seed(1)
                 return(method$pred(m, dat$x, dat$x, y))})
       expect_equal(pred[[1]], pred[[2]], label = name)
    }
}

test_that("cross-validation errors are correct for two classes", {
  dat <- features()
  compare(dat, dat$y, 4, gridmethods)
})

test_that("cross-validation errors are correct for three classes", {
  dat <- features(3)
  compare(dat, dat$y, 4, gridmethods)
})

test_that("cross-validation errors are correct for a numeric response", {
  dat <- features()
  compare(dat, dat$ynum, 4)
})

test_that("cross-validation works with one observation per fold (bug 2)", {
  dat <- features(nobs = 20, nfolds = 20)
  compare(dat, dat$y, 20, gridmethods)
  compare(dat, dat$ynum, 20)
})

test_that("cross-validation works with one feature", {
  dat <- features()
  dat$x <- dat$x[, 1, drop = FALSE]
  compare(dat, dat$y, 4, gridmethods)
  compare(dat, dat$ynum, 4)
  dat <- features(3)
  dat$x <- dat$x[, 1, drop = FALSE]
  compare(dat, dat$y, 4, gridmethods)
})

test_that("parallel cross-validation errors are correct", {
  skip_on_cran()
  foreach::registerDoSEQ()
  for (nclass in 2:3) {
     dat <- features(nclass)
     compare(dat, dat$y, 4, gridmethods, parallel = TRUE)
  }
  compare(dat, dat$ynum, 4, parallel = TRUE)
  dat$x <- dat$x[, 1, drop = FALSE]
  compare(dat, dat$y, 4, gridmethods, parallel = TRUE)
  compare(dat, dat$ynum, 4, parallel = TRUE)
  dat <- features(nobs = 20, nfolds = 20)
  compare(dat, dat$y, 20, gridmethods, parallel = TRUE)
  compare(dat, dat$ynum, 20, parallel = TRUE)
})

test_that("a class without observations does not change the class labels", {
  dat <- features()
  y <- factor(as.numeric(dat$y) * 2 - 2, levels = 0:2)
  fit <- kcv.gbm(dat$x, y, foldid = dat$foldid, gbm.grid = bypackage$gbm$grid, 
                 nfolds = 4, weights = dat$weights, family = "multinomial")
  pred <- bypackage$gbm$pred(fit$gbm.fit, dat$x, dat$x, y)
  expect_gt(mean(pred == as.character(y)), 0.6)
  expect_true(all(pred != 1))
})

handplr <- 
  function(dat, family, alpha, lambda = NULL) 
{
    nfolds <- max(dat$foldid)
    fitplr <- function(rows, a, lambda) {
      quiet(
        glmnet::glmnet(dat$x[rows, ], dat$y[rows], family = family, 
                       alpha = alpha[a], weights = dat$weights[rows], 
                       lambda = lambda, standardize = FALSE, 
                       offset = dat$offset[rows], control = list(maxit = 1e6)))
    }
    loss <- wrong <- values <- vector("list", length(alpha))
    for (a in seq_along(alpha)) {
       values[[a]] <- fitplr(TRUE, a, lambda)$lambda
       loss[[a]] <- wrong[[a]] <- 0 * values[[a]]
       path <- values[[a]]
       if ((is.null(lambda)) && (nfolds > 2)) {path <- NULL}
       for (k in 1:nfolds) {
          train <- dat$foldid != k
          fit <- fitplr(train, a, path)
          measure <- function(w) {
            glmnet::assess.glmnet(fit, dat$x[!(train), ], dat$y[!(train)], 
                                  weights = w, s = values[[a]], 
                                  newoffset = dat$offset[!(train)])
          }
          if (family == "gaussian") {
            share <- 1 / nfolds
            if (nfolds > 2) {share <- mean(!(train))}
            loss[[a]] <- loss[[a]] + measure(NULL)$mse * share
            wrong[[a]] <- wrong[[a]] + measure(NULL)$mse / nfolds
          } else {
            w <- dat$weights[!(train)]
            share <- sum(w) / sum(dat$weights)
            loss[[a]] <- loss[[a]] + measure(w)$deviance * share
            wrong[[a]] <- wrong[[a]] + measure(NULL)$class / nfolds
          }
       }
    }
    best <- which.min(sapply(loss, min))
    chosen <- which.min(loss[[best]])
    return(list(alpha.id = best, lambda.min = values[[best]][chosen], 
                error = as.numeric(wrong[[best]][chosen])))
}

runplr <- 
  function(family, nfolds, alpha, lambda = NULL, nobs = 60, ...) 
{
    dat <- features(2 + (family == "multinomial"), nobs, nfolds)
    if (family == "gaussian") {
      dat$y <- dat$ynum
      dat$weights <- rep(1, nobs)
    }
    out <- quiet(
             kcv.plr(dat$x, dat$y, foldid = dat$foldid, alpha = alpha, 
                     nfolds = nfolds, family = family, lambda = lambda, 
                     weights = dat$weights, ...))
    if (nfolds > 2) {out$lambda.min <- out$plr.fit$lambda.min}
    return(list(dat = dat, out = out))
}

test_that("kcv.plr() chooses the lowest deviance and reports its error", {
  alpha <- c(1, 0, 0.5)
  for (family in c("binomial", "multinomial", "gaussian")) {
     nobs <- 59
     for (nfolds in c(2, 4)) {
        for (lambda in list(NULL, c(3, 0.3, 0.03), c(0.03, 0.3, 3))) {
           run <- runplr(family, nfolds, alpha, lambda, nobs)
           hand <- handplr(run$dat, family, alpha, lambda)
           expect_equal(run$out[names(hand)], hand, 
                        label = paste(family, nfolds, length(lambda)))
        }
     }
  }
})

test_that("kcv.plr() agrees with cv.glmnet() for three or more folds", {
  for (family in c("binomial", "multinomial", "gaussian")) {
     alpha <- c(0, 0.5, 1)
     run <- runplr(family, 4, alpha)
     dat <- run$dat
     fits <- lapply(alpha, function(a) {
               glmnet::cv.glmnet(dat$x, dat$y, family = family, alpha = a, 
                                 foldid = dat$foldid, weights = dat$weights, 
                                 type.measure = "default", 
                                 standardize = FALSE)})
     best <- which.min(sapply(fits, function(fit) min(fit$cvm)))
     expect_equal(run$out$alpha.id, best, label = family)
     parts <- setdiff(names(fits[[best]]), c("call", "glmnet.fit"))
     expect_equal(run$out$plr.fit[parts], fits[[best]][parts], label = family)
     expect_equal(coef(run$out$plr.fit, s = "lambda.min"), 
                  coef(fits[[best]], s = "lambda.min"), label = family)
     expect_null(run$out$plr.fit$fit.preval)
     expect_null(run$out$plr.fit$foldid)
     run <- runplr(family, 4, alpha, keep = TRUE)
     expect_equal(run$out$plr.fit$foldid, dat$foldid)
     expect_equal(NROW(run$out$plr.fit$fit.preval), 60)
  }
})

test_that("kcv.plr() fits the values of 'lambda' from the user", {
  lambda <- c(0.4, 0.05, 0.002)
  for (family in c("binomial", "multinomial", "gaussian")) {
     for (nfolds in c(2, 4)) {
        run <- runplr(family, nfolds, 0.5, lambda)
        fit <- run$out$plr.fit
        if (nfolds > 2) {fit <- fit$glmnet.fit}
        hand <- glmnet::glmnet(run$dat$x, run$dat$y, family = family, 
                               alpha = 0.5, weights = run$dat$weights, 
                               lambda = lambda, standardize = FALSE)
        expect_equal(fit$lambda, lambda)
        expect_equal(coef(fit, s = 0.05), coef(hand, s = 0.05))
     }
  }
})

test_that("kcv.plr() uses an offset with any number of folds", {
  offset <- rep(c(-1, 0, 2), 20)
  alpha <- c(0, 1)
  lambda <- c(0.3, 0.03)
  for (family in c("binomial", "gaussian")) {
     for (nfolds in c(2, 4)) {
        run <- runplr(family, nfolds, alpha, lambda, offset = offset)
        run$dat$offset <- offset
        hand <- handplr(run$dat, family, alpha, lambda)
        label <- paste(family, nfolds)
        expect_equal(run$out[names(hand)], hand, label = label)
        fit <- run$out$plr.fit
        if (nfolds > 2) {fit <- fit$glmnet.fit}
        hand <- glmnet::glmnet(run$dat$x, run$dat$y, family = family, 
                               alpha = alpha[run$out$alpha.id], 
                               weights = run$dat$weights, lambda = lambda, 
                               offset = offset, standardize = FALSE)
        expect_equal(coef(fit, s = lambda), coef(hand, s = lambda), 
                     label = label)
        plain <- runplr(family, nfolds, alpha, lambda)
        expect_false(isTRUE(all.equal(run$out$error, plain$out$error)), 
                     label = label)
     }
  }
})

test_that("kcv.plr() limits the deviance of a single observation", {
  dat <- list(x = cbind(rep(c(0, 10), 10) + rep(1:10, each = 2) / 10, 
                        rep(1:5, 4) / 5), 
              y = factor(rep(0:1, 10)), foldid = rep(1:2, each = 10), 
              weights = rep(1, 20))
  dat$x[c(1, 3), 1] <- c(10, 5)
  lambda <- 10^-(6:8)
  out <- quiet(
           kcv.plr(dat$x, dat$y, foldid = dat$foldid, alpha = 0, nfolds = 2, 
                   family = "binomial", lambda = lambda, 
                   weights = dat$weights))
  hand <- handplr(dat, "binomial", 0, lambda)
  expect_equal(out[names(hand)], hand)
  expect_equal(out$lambda.min, 1e-8)
})

test_that("kcv.plr() works if a fold cannot be fit for each 'lambda'", {
  skip_on_cran()
  dat <- features(3, nobs = 40, nfolds = 2)
  lambda <- 10^-(0:12)
  half <- dat$foldid == 2
  fit <- quiet(
           glmnet::glmnet(dat$x[half, ], dat$y[half], family = "multinomial", 
                          alpha = 0, weights = dat$weights[half], 
                          lambda = lambda, standardize = FALSE, 
                          control = list(maxit = 1e6)))
  expect_lt(length(fit$lambda), 13)
  out <- quiet(
           kcv.plr(dat$x, dat$y, foldid = dat$foldid, alpha = 0, nfolds = 2, 
                   family = "multinomial", lambda = lambda, 
                   weights = dat$weights))
  expect_equal(out$plr.fit$lambda, lambda)
  expect_lt(out$error, 0.6)
})

test_that("kcv.plr() adds a constant column to a single feature", {
  for (nfolds in c(2, 4)) {
     dat <- features(nfolds = nfolds)
     x <- dat$x[, 1, drop = FALSE]
     fits <- lapply(list(x, cbind(x, 0)), function(x) {
               quiet(
                 kcv.plr(x, dat$y, foldid = dat$foldid, alpha = c(0, 1), 
                         nfolds = nfolds, lambda = c(0.1, 0.01)))})
     expect_equal(fits[[1]]$error, fits[[2]]$error)
     coefs <- lapply(fits, function(fit) as.numeric(coef(fit$plr.fit)))
     expect_equal(coefs[[1]], coefs[[2]])
     expect_equal(coefs[[1]][1:3] != 0, c(TRUE, TRUE, FALSE))
  }
})

test_that("weights give each class the same total by default", {
  added <- list(gbm = list(gbm.grid = bypackage$gbm$grid[8, ]), 
                nn = list(nn.grid = bypackage$nn$grid[2, ], entropy = TRUE), 
                plr = list(alpha = 1, lambda = c(0.1, 0.01)))
  for (nfolds in c(2, 4)) {
     dat <- features(nfolds = nfolds)
     arg <- list(x = dat$x, y = dat$y, foldid = dat$foldid, nfolds = nfolds)
     for (name in names(added)) {
        prob <- lapply(list(dat$weights, NULL, rep(1, 60)), function(w) {
                  set.seed(5)
                  call <- c(arg, added[[name]], list(weights = w))
                  out <- quiet(do.call(paste0("kcv.", name), call))
                  fit <- out[[paste0(name, ".fit")]]
                  if (name == "gbm") {
                    return(predict(fit, xgboost::xgb.DMatrix(dat$x)))
                  }
                  if (name == "plr") {
                    return(as.numeric(predict(fit, dat$x, s = 0.01)))
                  }
                  return(as.numeric(predict(fit, dat$x)))})
        expect_equal(prob[[2]], prob[[1]], label = name)
        expect_false(isTRUE(all.equal(prob[[3]], prob[[1]])), label = name)
     }
     run <- runplr("gaussian", nfolds, 1, c(0.1, 0.01))
     out <- quiet(
              kcv.plr(run$dat$x, run$dat$y, foldid = run$dat$foldid, alpha = 1, 
                      nfolds = nfolds, family = "gaussian", 
                      lambda = c(0.1, 0.01)))
     expect_equal(out$error, run$out$error)
     expect_equal(coef(out$plr.fit, s = 0.01), coef(run$out$plr.fit, s = 0.01))
  }
})

test_that("kcv functions accept class labels of any kind", {
  for (nclass in 2:3) {
     for (nfolds in c(2, 4)) {
        dat <- features(nclass, nfolds = nfolds)
        codes <- as.numeric(dat$y)
        for (name in names(bypackage)) {
           run <- function(y, parallel = FALSE) {
             arg <- list(dat$x, y, foldid = dat$foldid, nfolds = nfolds, 
                         parallel = parallel)
             if (name == "plr") {
               arg <- c(arg, list(alpha = c(0, 1), lambda = c(0.1, 0.01)))
             } else {
               arg[[paste0(name, ".grid")]] <- bypackage[[name]]$grid
             }
             if (name != "rda") {
               arg$family <- c("binomial", "multinomial")[nclass - 1]
             }
             set.seed(5)
             out <- quiet(do.call(paste0("kcv.", name), arg))
             return(out[names(out) != paste0(name, ".fit")])
           }
           expected <- run(dat$y)
           expect_lt(expected$error, 0.5, label = name)
           for (y in list(codes - 1, codes, letters[codes], 
                          factor(c("x", "b", "k")[codes], c("x", "b", "k")))) {
              if (is.factor(y)) {y <- droplevels(y)}
              expect_no_warning(out <- run(y))
              expect_equal(out, expected, label = name)
           }
           expect_equal(run(dat$y, parallel = NULL), expected, label = name)
        }
     }
  }
})

test_that("kcv.svm() works without probabilities", {
  dat <- features()
  arg <- list(dat$x, dat$y, dat$foldid, bypackage$svm$grid, nfolds = 4)
  out <- do.call(kcv.svm, c(arg, list(probability = FALSE)))
  hand <- min(handcv(dat, dat$y, list(
                grid = bypackage$svm$grid, pred = bypackage$svm$pred, 
                fit = function(x, y, p, w) {
                  e1071::svm(x, y, gamma = p[[1]], cost = p[[2]])}), FALSE))
  expect_equal(out$error, hand)
  expect_null(attr(predict(out$svm.fit, dat$x), "probabilities"))
})

test_that("kcv.svm() calculates probabilities for the final model only", {
  dat <- features()
  used <- NULL
  local_mocked_bindings(svm = function(..., probability = FALSE) {
    used <<- c(used, probability)
    return(e1071::svm(..., probability = probability))}, .package = "cpfa")
  foreach::registerDoSEQ()
  for (parallel in c(FALSE, TRUE)) {
     used <- NULL
     out <- kcv.svm(dat$x, dat$y, foldid = dat$foldid, nfolds = 4, 
                    svm.grid = bypackage$svm$grid, parallel = parallel)
     expect_equal(used, c(rep(FALSE, 4 * nrow(bypackage$svm$grid)), TRUE))
     prob <- attr(predict(out$svm.fit, dat$x, probability = TRUE), 
                  "probabilities")
     expect_equal(dim(prob), c(60, 2))
  }
})

test_that("kcv.rf() accepts additional test data", {
  dat <- features()
  new <- features(nobs = 20)
  run <- function(...) {
    set.seed(5)
    return(kcv.rf(dat$x, dat$y, foldid = dat$foldid, nfolds = 4, 
                  rf.grid = bypackage$rf$grid, ...))
  }
  out <- run(xtest = new$x, ytest = new$y)
  expect_equal(out[c("rf.grid.id", "error")], run()[c("rf.grid.id", "error")])
  expect_equal(out$rf.fit$test$predicted, predict(out$rf.fit, new$x), 
               ignore_attr = TRUE)
})

test_that("kcv functions work with their default arguments", {
  dat <- features()
  y <- as.numeric(dat$y) - 1
  set.seed(6)
  expect_lt(kcv.plr(dat$x, dat$y, alpha = 1)$error, 0.5)
  expect_lt(kcv.svm(dat$x, dat$y, svm.grid = bypackage$svm$grid)$error, 0.5)
  expect_lt(kcv.rf(dat$x, dat$y, rf.grid = bypackage$rf$grid)$error, 0.5)
  expect_lt(kcv.nn(dat$x, dat$y, nn.grid = bypackage$nn$grid)$error, 0.5)
  expect_lt(kcv.gbm(dat$x, dat$y, gbm.grid = bypackage$gbm$grid)$error, 0.5)
  expect_lt(kcv.rda(dat$x, y, rda.grid = bypackage$rda$grid)$error, 0.5)
})

test_that("kcv functions have the expected default settings", {
  settings <- list(
    plr = list(standardize = FALSE, grouped = TRUE, keep = FALSE, maxit = 1e6),
    svm = list(scale = TRUE, kernel = "radial", degree = 3, coef0 = 0, 
               nu = 0.5, cachesize = 40, tolerance = 0.001, shrinking = TRUE, 
               cross = 0, probability = TRUE, fitted = TRUE),
    rf = list(importance = FALSE, localImp = FALSE, nPerm = 1, 
              norm.votes = TRUE, do.trace = FALSE, corr.bias = FALSE, 
              keep.inbag = FALSE),
    nn = list(linout = FALSE, censored = FALSE, skip = FALSE, rang = 0.5, 
              entropy = FALSE, softmax = FALSE),
    rda = list(regularization = "S", genelist = FALSE, trace = FALSE),
    gbm = list(min_child_weight = 1, colsample_bytree = 1, booster = "gbtree"))
  for (name in names(settings)) {
     values <- as.list(formals(paste0("kcv.", name)))
     expect_equal(values[names(settings[[name]])], settings[[name]], 
                  label = name)
  }
})

test_that("kcv.svm() uses 0.1 for 'epsilon' if it is not in the grid", {
  dat <- features()
  grid <- expand.grid(gamma = c(0.05, 0.5), cost = c(0.5, 2))
  fits <- lapply(list(grid, cbind(grid, 0.1), cbind(grid, 1)), function(g) {
            kcv.svm(dat$x, dat$ynum, foldid = dat$foldid, nfolds = 4, 
                    svm.grid = g, family = "gaussian")})
  expect_equal(fits[[1]]$error, fits[[2]]$error)
  expect_equal(fits[[1]]$svm.fit$epsilon, 0.1)
  expect_false(isTRUE(all.equal(fits[[1]]$error, fits[[3]]$error)))
})

test_that("svmcheck() finds probabilities that contradict the labels", {
  for (nclass in 2:3) {
     dat <- features(nclass)
     frac <- classwt(dat$y, dat$weights)
     set.seed(1)
     fit <- bypackage$svm$fit(dat$x, dat$y, c(0.5, 2, 0.1), dat$weights, 
                              probability = TRUE)
     expect_gt(mean(predict(fit, dat$x) == dat$y), 0.6)
     expect_true(svmcheck(fit, dat$x, frac = frac))
     expect_true(svmcheck(fit, dat$x))
     fit$probA <- -fit$probA
     fit$probB <- -fit$probB
     expect_false(svmcheck(fit, dat$x, frac = frac))
     expect_false(svmcheck(fit, dat$x))
     label <- predict(fit, dat$x)
     expect_true(svmcheck(fit, dat$x[label == "1", ], frac = frac))
  }
})

test_that("svmcheck() does not accept probabilities that are missing", {
  dat <- features()
  fit <- bypackage$svm$fit(dat$x, dat$y, c(0.5, 2, 0.1), dat$weights, 
                           probability = TRUE)
  prob <- indicators(predict(fit, dat$x))
  colnames(prob) <- c("0", "1")
  local_mocked_bindings(svmhelper = function(...) prob, .package = "cpfa")
  expect_true(svmcheck(fit, dat$x))
  prob[1, ] <- NaN
  expect_false(svmcheck(fit, dat$x))
})

test_that("svmcheck() compares all classes and uses their weights", {
  skip_on_cran()
  dat <- features(3)
  set.seed(1)
  fit <- bypackage$svm$fit(dat$x, dat$y, c(0.5, 2, 0.1), dat$weights, 
                           probability = TRUE)
  label <- predict(fit, dat$x)
  reverse <- function(pair) {
    fit$probA[pair] <- -fit$probA[pair]
    fit$probB[pair] <- -fit$probB[pair]
    return(fit)
  }
  first <- reverse(1)
  frac <- c("0" = 5, "1" = 1, "2" = 0.2)
  prob <- svmhelper(first, dat$x, frac = frac)
  means <- sapply(1:3, function(k) tapply(prob[, k], label == k - 1, mean))
  expect_equal(means[2, ] > means[1, ], c(FALSE, FALSE, TRUE))
  for (k in 0:2) {
     expect_false(svmcheck(first, dat$x[order(label != k), ], frac = frac))
  }
  last <- reverse(3)
  expect_true(svmcheck(last, dat$x))
  expect_false(svmcheck(last, dat$x, 
                        frac = c("0" = 0.05, "1" = 1, "2" = 5)))
})

test_that("kcv.svm() skips settings with contradictory probabilities", {
  dat <- features()
  run <- function() {
    set.seed(4)
    kcv.svm(dat$x, dat$y, foldid = dat$foldid, nfolds = 4, scale = FALSE, 
            svm.grid = bypackage$svm$grid, class.weights = frac)
  }
  frac <- classwt(dat$y, dat$weights)
  weights <- NULL
  set.seed(4)
  errors <- handcv(dat, dat$y, bypackage$svm, FALSE)
  first <- run()
  expect_equal(first$error, min(errors))
  for (nskip in c(1, 3, 8)) {
     count <- 0
     local_mocked_bindings(svmcheck = function(object, x, frac = NULL) {
                             count <<- count + 1
                             weights <<- frac
                             return(count > nskip)}, .package = "cpfa")
     out <- run()
     expect_equal(weights, frac)
     if (nskip == 8) {
       expect_equal(count, 8)
       expect_equal(out$svm.grid.id, first$svm.grid.id)
       expect_equal(out$error, min(errors))
     } else {
       expect_equal(count, nskip + 1)
       expect_equal(out$error, sort(errors)[nskip + 1])
       expect_equal(errors[out$svm.grid.id], out$error)
     }
     expect_equal(out$svm.fit$gamma, bypackage$svm$grid[out$svm.grid.id, 1])
     expect_equal(out$svm.fit$cost, bypackage$svm$grid[out$svm.grid.id, 2])
  }
  count <- 0
  kcv.svm(dat$x, dat$ynum, foldid = dat$foldid, nfolds = 4, 
          svm.grid = bypackage$svm$grid, family = "gaussian")
  expect_equal(count, 0)
})

test_that("SVM labels and probabilities agree for small values of 'gamma'", {
  grid <- expand.grid(c(0.00001, 0.1), c(1, 4))
  for (seed in 1:15) {
     set.seed(seed)
     y <- factor(rep(0:1, 30))
     x <- cbind(rnorm(60) + 1.5 * as.numeric(y), rnorm(60))
     fit <- kcv.svm(x, y, foldid = rep(1:5, each = 2, length.out = 60), 
                    nfolds = 5, svm.grid = grid, scale = FALSE)$svm.fit
     prob <- attr(predict(fit, x, probability = TRUE), "probabilities")
     fromprob <- mean((prob[, "1"] > 0.5) == (y == "1"))
     expect_gt(fromprob, mean(predict(fit, x) == y) - 0.15)
  }
})

test_that("kcv.gbm() accepts probabilities in a vector", {
  foreach::registerDoSEQ()
  dat <- features(3)
  errorgbm <- function(parallel) {
    out <- kcv.gbm(dat$x, dat$y, foldid = dat$foldid, nfolds = 4, 
                   gbm.grid = bypackage$gbm$grid, family = "multinomial", 
                   parallel = parallel)
    return(out$error)
  }
  expected <- errorgbm(FALSE)
  local_mocked_bindings(predict = vectorform, .package = "cpfa")
  expect_equal(errorgbm(FALSE), expected)
  expect_equal(errorgbm(TRUE), expected)
})

test_that("kcv.rf() rejects logical features", {
  dat <- features()
  expect_error(kcv.rf(dat$x > 1, dat$y, rf.grid = bypackage$rf$grid), 
               "logical value")
})

test_that("kcv.rf() stops if no feature varies within a fold (bug 91)", {
  dat <- features()
  run <- function(x, y, ...) {
    kcv.rf(x, y, foldid = dat$foldid, nfolds = 4, rf.grid = bypackage$rf$grid,
           ...)
  }
  x <- dat$x * (dat$foldid == 2)
  for (y in list(dat$y, features(3)$y)) {
     expect_error(run(x, y), "all features are\\s+constant")
     expect_error(run(x * 0, y), "all features are\\s+constant")
     expect_lt(run(cbind(x[, 1], dat$x), y)$error, 1)
  }
  hand <- mean(sapply(1:4, function(k) {
            out <- which(dat$foldid == k)
            mean((dat$ynum[out] - mean(dat$ynum[-out]))^2)}))
  set.seed(1)
  expect_equal(run(x * 0, dat$ynum, family = "gaussian")$error, hand, 
               tolerance = 0.1)
})

test_that("kcv.svm() can be used if 'epsilon' is large", {
  set.seed(4)
  x <- matrix(rnorm(80), 40)
  y <- as.numeric(scale(x[, 1] + rnorm(40)))
  foldid <- rep(1:4, 10)
  half <- diff(range(y)) / 2
  epsilon <- c(0.5, 0.99, 1.01, 2) * half
  constant <- 0
  hand <- sapply(epsilon, function(e) {
    mean(sapply(1:4, function(k) {
           train <- which(foldid != k)
           pred <- mean(range(y[train]))
           if (max(abs(y[train] - pred)) > e) {
             fit <- e1071::svm(x[train, ], y[train], gamma = 0.1, cost = 1, 
                               epsilon = e, scale = FALSE)
             pred <- predict(fit, x[-train, ])
           } else {
             constant <<- constant + 1
           }
           return(mean((y[-train] - pred)^2))}))
  })
  expect_equal(constant, 10)
  run <- function(e, ...) {
    kcv.svm(x, y, foldid, expand.grid(0.1, 1, e), nfolds = 4, scale = FALSE, 
            family = "gaussian", ...)
  }
  for (k in 1:2) {
     out <- run(epsilon[k])
     expect_equal(out$error, hand[k])
     expect_equal(predict(out$svm.fit, x), fitted(out$svm.fit))
  }
  for (k in 3:4) {expect_error(run(epsilon[k]), "too large")}
  best <- which.min(hand[1:2])
  out <- run(epsilon)
  expect_equal(out$svm.grid.id, best)
  expect_equal(out$error, hand[best])
  errors <- sapply(c(1, 10), function(unit) {
    kcv.svm(x, unit * y + unit, foldid, expand.grid(0.1, 1, 2.05), nfolds = 4, 
            family = "gaussian")$error
  })
  expect_equal(errors[2], 100 * errors[1])
  skip_on_cran()
  doParallel::registerDoParallel(2)
  on.exit(doParallel::stopImplicitCluster(), add = TRUE)
  on.exit(foreach::registerDoSEQ(), add = TRUE)
  expect_equal(run(epsilon, parallel = TRUE)$error, hand[best])
})
