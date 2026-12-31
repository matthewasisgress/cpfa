targets <- 
  function(y) 
{
    out <- indicators(y)
    if (nlevels(y) == 2) {out <- out[, 2, drop = FALSE]}
    return(out)
}

closedform <- 
  function(one, two, y, weight = 1) 
{
    d <- as.matrix(one - two)
    w <- sum(weight * d * (y - two)) / sum(weight * d^2)
    w <- min(max(w, 0), 1)
    return(c(w, 1 - w))
}

handfit <- 
  function(name, object, w, x, y, weight) 
{
    param <- as.list(object$opt.param[w, tuning[[name]], drop = FALSE])
    fitmodel <- bypackage[[tolower(name)]]$fit
    if (name == "PLR") {param$lambda <- object$opt.model[[w]][[1]]$lambda}
    if (name == "SVM") {
      param$epsilon <- c(object$opt.param$epsilon[w], 0.1)[1]
      return(fitmodel(x, y, param, weight, probability = is.factor(y)))
    }
    return(fitmodel(x, y, param, weight))
}

test_that("stackhelper() is correct for two models", {
  set.seed(1)
  for (k in 1:20) {
     y <- rnorm(30)
     p1 <- 0.8 * y + rnorm(30)
     p2 <- runif(1, -1, 1) * y + rnorm(30)
     out <- stackhelper(list(as.matrix(p1), as.matrix(p2)), y)
     expect_equal(out, closedform(p1, p2, y), tolerance = 1e-5)
     class <- factor(sample(0:2, 30, replace = TRUE), levels = 0:2)
     q1 <- prop.table(matrix(runif(90), 30) + targets(class), 1)
     q2 <- prop.table(matrix(runif(90), 30), 1)
     weight <- runif(30)
     out <- stackhelper(list(q1, q2), class, weight)
     expect_equal(out, closedform(q1, q2, targets(class), weight), 
                  tolerance = 1e-5)
  }
})

test_that("stackhelper() finds the best weights for several models", {
  set.seed(2)
  y <- factor(rep(0:1, 25))
  preds <- lapply(1:6, function(j) {
             as.matrix(plogis(rnorm(50) + j / 3 * (as.numeric(y) - 1.5)))})
  weight <- runif(50)
  out <- stackhelper(preds, y, weight)
  expect_true(all(out >= 0))
  expect_equal(sum(out), 1)
  p <- do.call(cbind, preds)
  loss <- function(w) sum(weight * (targets(y) - p %*% w)^2)
  slope <- -2 * crossprod(p, weight * (targets(y) - p %*% out))
  expect_equal(slope[out > 1e-6], rep(min(slope), sum(out > 1e-6)), 
               tolerance = 1e-4)
  expect_true(all(slope > min(slope) - 1e-4))
  for (j in 1:6) {expect_true(loss(out) <= loss(diag(6)[, j]) + 1e-8)}
  expect_equal(stackhelper(preds[c(1, 1)], y), c(0.5, 0.5))
  expect_equal(stackhelper(list(targets(y), preds[[1]]), y), c(1, 0), 
               tolerance = 1e-5)
})

test_that("stackhelper() does not depend on the unit of the response", {
  set.seed(4)
  y <- rnorm(40)
  preds <- lapply(1:3, function(j) as.matrix(y / j + rnorm(40)))
  out <- stackhelper(preds, y)
  expect_true(all(out > 0.05))
  for (unit in c(1e-6, 1e6)) {
     scaled <- lapply(preds, function(p) p * unit)
     expect_equal(stackhelper(scaled, y * unit), out, tolerance = 1e-5)
  }
})

test_that("fithelper() finds the tuned models when all data are used", {
  coefs <- function(beta) {
    if (is.list(beta)) {beta <- do.call(rbind, lapply(beta, as.matrix))}
    return(as.matrix(beta)[, -1])
  }
  for (family in c("binomial", "multinomial", "gaussian")) {
     fit <- tuned(family)
     object <- fit$object
     y <- fit$y
     if (family == "gaussian") {y <- (y - mean(y)) / sd(y)}
     refit <- fithelper(1:2, 1:2, family, nlevels(y), object$opt.model, 
                        object$opt.param, object$train.weights, y, 
                        object$priorweights$weight, object$priorweights$frac)
     for (w in 1:2) {
        x <- object$train.weights[[w]]
        old <- object$opt.model[[w]]
        new <- refit[[w]]
        expect_equal(coefs(new[[1]]$beta), coefs(old[[1]]$glmnet.fit$beta), 
                     tolerance = 1e-4)
        values <- lapply(list(new[[2]], old[[2]]), function(m) {
                    if (family == "gaussian") {return(predict(m, x))}
                    pred <- predict(m, x, decision.values = TRUE)
                    return(attr(pred, "decision.values"))})
        expect_equal(values[[1]], values[[2]])
     }
     expect_null(refit[[1]][[3]])
  }
})

test_that("fithelper() fits the same models as direct calls to packages", {
  for (family in c("binomial", "multinomial", "gaussian")) {
     fit <- tuned(family)
     object <- fit$object
     y <- fit$y
     methods <- ensmethods
     frac <- c("0" = 0.6, "1" = 1.4, "2" = 0.9)[levels(y)]
     weight <- frac[as.numeric(y)]
     if (family == "gaussian") {
       y <- (y - mean(y)) / sd(y)
       methods <- regmethods
       frac <- NULL
       weight <- rep(1, 45)
     }
     x <- lapply(object$train.weights, as.matrix)
     part <- lapply(x, function(m) m[1:30, , drop = FALSE])
     for (name in methods) {
        id <- match(name, allmethods)
        set.seed(5)
        expect_silent(
          refit <- fithelper(id, 1:2, family, nlevels(y), object$opt.model, 
                             object$opt.param, part, y[1:30], weight[1:30], 
                             frac))
        set.seed(5)
        for (w in 1:2) {
           hand <- handfit(name, object, w, part[[w]], y[1:30], weight[1:30])
           pred <- lapply(list(refit[[w]][[id]], hand), direct, x = x[[w]], 
                          param = object$opt.param[w, ], known = y[1:30])
           expect_equal(pred[[1]], pred[[2]], label = paste(family, name, w))
           if (w == 2) {expect_gt(sd(pred[[2]]), 0.05)}
        }
     }
  }
})

test_that("probhelper() gives the same values as predict()", {
  for (family in c("binomial", "multinomial", "gaussian")) {
     fit <- tuned(family)
     object <- fit$object
     x <- predict(object, newdata = fit$newx, type = "classify.weights")
     out <- probhelper(object$method, 1:2, family, nlevels(fit$y), 
                       object$opt.model, object$opt.param, x, 
                       object$train.weights, fit$y, object$ycenter, 
                       object$yscale, object$priorweights$frac)
     if (family == "gaussian") {type <- "response"} else {type <- "prob"}
     hand <- predict(object, newdata = fit$newx, type = type)
     expect_named(out, names(hand))
     for (j in names(hand)) {
        expect_equal(out[[j]], as.matrix(hand[[j]]), label = j, 
                     ignore_attr = TRUE)
     }
  }
})

test_that("rephelper() undoes the alignment of components", {
  skip_on_cran()
  for (model in c("parafac", "parafac2")) {
     object <- reordered("binomial", model)
     plain <- reordered("binomial", model, align = FALSE)
     for (i in 1:3) {
        out <- rephelper(object, i)
        expect_equal(out, rephelper(plain, i), ignore_attr = TRUE)
        expect_equal(out$C.pred, plain$predweights[[i]], ignore_attr = TRUE)
        expect_equal(out$C.train, 
                     plain$train.weights$Classtrain.weights[[i]], 
                     ignore_attr = TRUE)
        expect_equal(out$ytrain, plain$y[plain$trainIDs[[i]]])
     }
     expect_false(isTRUE(all.equal(object$predweights, plain$predweights, 
                                   check.attributes = FALSE)))
     set.seed(1)
     out <- enscpfa(object, weights = "stack", nfolds = 3)
     set.seed(1)
     hand <- enscpfa(plain, weights = "stack", nfolds = 3)
     expect_equal(out$measure, hand$measure)
     expect_equal(out$weights, hand$weights)
     expect_equal(ppm.all(object), ppm.all(plain))
     expect_equal(out$measure[1:2, 1:11, ], object$measure)
  }
  object <- replicated()
  i <- object$changeorders$nfac2[1, 1]
  object$changeorders$nfac2[1, 2:3] <- 2:1
  expect_equal(rephelper(object, i)$C.pred[[2]], ignore_attr = TRUE, 
               object$predweights[[i]][[2]][, 2:1])
})

test_that("rephelper() works for one test observation", {
  skip_on_cran()
  dat <- makeequal()
  objects <- lapply(c(TRUE, FALSE), function(align) {
               splits(dat$x, dat$y, nfac = 3, method = c("PLR", "SVM"), 
                      ratio = 0.98, seeds = 1:3, align = align)})
  expect_length(objects[[1]]$testIDs[[1]], 1)
  neworder <- objects[[1]]$changeorders$nfac3[, -1]
  expect_false(all(neworder == col(neworder)))
  for (i in 1:3) {
     expect_equal(rephelper(objects[[1]], i), rephelper(objects[[2]], i), 
                  ignore_attr = TRUE)
  }
  expect_equal(enscpfa(objects[[1]])$prob, enscpfa(objects[[2]])$prob)
})

test_that("ensembles for classification leave out RF and RDA", {
  for (family in c("binomial", "multinomial")) {
     fit <- tuned(family)
     hand <- enscpfa(fit$object, newdata = fit$newx, method = ensmethods)
     expect_equal(colnames(hand$weights), 
                  paste0("fac.", rep(1:2, each = 4), tolower(ensmethods)))
     expect_warning(out <- enscpfa(fit$object, newdata = fit$newx), 
                    "ignored: RF, RDA\\.")
     expect_equal(out, hand)
     expect_named(out$response, c(colnames(hand$weights), "fac.1ens", 
                                  "fac.2ens", "fac.allens"))
     for (name in c("RF", "RDA")) {
        expect_warning(out <- enscpfa(fit$object, newdata = fit$newx, 
                                      method = c(name, "SVM", "PLR")), 
                       paste0("ignored: ", name, "\\."))
        expect_named(out$response, 
                     c("fac.1plr", "fac.1svm", "fac.2plr", "fac.2svm", 
                       "fac.1ens", "fac.2ens", "fac.allens"))
        expect_error(enscpfa(fit$object, method = name), 
                     "At least one other method")
     }
     expect_error(enscpfa(fit$object, method = c("rf", "rda")), 
                  "At least one other method")
     object <- replicated(family)
     for (weights in c("equal", "stack")) {
        set.seed(1)
        hand <- quiet(enscpfa(object, method = ensmethods, weights = weights, 
                              nfolds = 3))
        set.seed(1)
        expect_warning(
          out <- quiet(enscpfa(object, weights = weights, nfolds = 3)), 
          "ignored: RF, RDA\\.")
        expect_equal(out, hand)
        expect_false(any(grepl("rf|rda", rownames(out$measure))))
     }
  }
  dat <- makedata("pca")
  object <- tfit(dat$x, dat$y, "pca", method = c("PLR", "RF"))
  expect_error(suppressWarnings(enscpfa(object)), "at least two models")
  expect_error(enscpfa(object, method = "PLR"), "those in input 'method'")
})

test_that("ensembles for regression can include RF", {
  fit <- tuned("gaussian")
  expect_silent(out <- enscpfa(fit$object, newdata = fit$newx))
  expect_equal(colnames(out$weights), 
               paste0("fac.", rep(1:2, each = 5), tolower(regmethods)))
  out <- enscpfa(fit$object, newdata = fit$newx, method = "RF")
  expect_equal(out$response$fac.allens, 
               (out$response$fac.1rf + out$response$fac.2rf) / 2)
})

test_that("equal weights give the mean across models", {
  for (family in c("binomial", "multinomial")) {
     fit <- tuned(family)
     prob <- predict(fit$object, newdata = fit$newx, type = "prob", 
                     method = ensmethods)
     out <- enscpfa(fit$object, newdata = fit$newx, method = ensmethods)
     expect_named(out, c("response", "prob", "weights"))
     expect_named(out$prob, c(names(prob), "fac.1ens", "fac.2ens", 
                              "fac.allens"))
     expect_named(out$response, names(out$prob))
     hand <- list(Reduce("+", prob[1:4]) / 4, Reduce("+", prob[5:8]) / 4, 
                  Reduce("+", prob) / 8)
     for (j in 1:3) {
        p <- out$prob[[8 + j]]
        expect_equal(p, hand[[j]], ignore_attr = TRUE)
        label <- out$response[[8 + j]]
        if (family == "binomial") {
          expect_equal(label, as.numeric(hand[[j]] > 0.5))
        } else {
          expect_equal(label, max.col(hand[[j]]) - 1)
          expect_equal(colnames(p), c("0", "1", "2"))
        }
     }
     expect_equal(out$response[1:8], ignore_attr = TRUE, 
                  predict(fit$object, newdata = fit$newx, type = "response", 
                          method = ensmethods))
     expect_equal(rowSums(out$weights), rep(1, 3), ignore_attr = TRUE)
  }
})

test_that("probabilities of ensembles do not exceed 1 by rounding error", {
  certain <- function(fits) {
    lapply(fits, function(fit) {
             fit[[4]]$wts <- fit[[4]]$wts * 1e4
             return(fit)})
  }
  for (family in c("binomial", "multinomial")) {
     dat <- makedata("pca", nclass = 2 + (family == "multinomial"))
     object <- tfit(dat$x, dat$y, "pca", nfac = 2:10, method = "NN", 
                    family = family)
     object$opt.model <- certain(object$opt.model)
     models <- paste0("fac.", 2:10, "nn")
     expect_equal(max(Reduce(pmin, enscpfa(object)$prob[models])), 1)
     weights <- matrix(1 / 9 + 1e-10, 1, 9, dimnames = list("own", models))
     for (w in list("equal", weights)) {
        out <- enscpfa(object, weights = w)
        prob <- out$prob[[10]]
        expect_equal(max(prob) - 1, 0, tolerance = 0)
        expect_equal(dim(prob), dim(out$prob[[1]]))
        expect_equal(sum(out$weights), 1, tolerance = 1e-14)
        expect_equal(ppm.all(out$prob, dat$y)[10, ], ppm(dat$y, prob), 
                     ignore_attr = TRUE)
     }
  }
  object <- splits(dat$x, factor(as.numeric(dat$y) > 1, labels = 0:1), "pca", 
                   nfac = 2:10, method = "NN", nrep = 2)
  object$opt.model <- lapply(object$opt.model, certain)
  expect_equal(dim(enscpfa(object)$measure), c(10, 16, 2))
})

test_that("ensembles with equal weights do not depend on random numbers", {
  for (family in c("binomial", "gaussian")) {
     fit <- tuned(family)
     methods <- ensmethods
     if (family == "gaussian") {methods <- regmethods}
     out <- lapply(1:2, function(seed) {
              set.seed(seed)
              return(enscpfa(fit$object, newdata = fit$newx, 
                             method = methods))})
     expect_identical(out[[1]], out[[2]])
  }
})

test_that("ensembles of predicted values are in original units", {
  fit <- tuned("gaussian")
  pred <- predict(fit$object, newdata = fit$newx, type = "response")
  out <- enscpfa(fit$object, newdata = fit$newx)
  expect_null(out$prob)
  expect_equal(out$response$fac.2ens, rowMeans(pred[, 6:10]))
  expect_equal(out$response$fac.allens, rowMeans(pred))
  expect_gt(cor(out$response$fac.2ens, fit$newy), 0.8)
})

test_that("weights from 'stack' match cross-validation done by hand", {
  dat <- makedata("pca", nclass = 3)
  binary <- factor(as.numeric(dat$y == 1))
  settings <- list(list("binomial", binary, 5, c("SVM", "GBM")), 
                   list("multinomial", dat$y, 5, c("PLR", "GBM")), 
                   list("gaussian", dat$ynum, 5, c("PLR", "NN")), 
                   list("gaussian", dat$ynum, 5, c("RF", "GBM")), 
                   list("binomial", binary, 60, c("PLR", "GBM")), 
                   list("gaussian", dat$ynum, 60, c("PLR", "SVM")))
  for (s in settings) {
     family <- s[[1]]
     y <- s[[2]]
     nfolds <- s[[3]]
     object <- tfit(dat$x, y, "pca", method = s[[4]], family = family)
     x <- unclass(object$train.weights[[1]])
     set.seed(3)
     out <- enscpfa(object, newdata = dat$x, weights = "stack", 
                    nfolds = nfolds)
     set.seed(3)
     weight <- rep(1, 60)
     if (family == "gaussian") {
       ord <- sample.int(60)
       target <- (y - mean(y)) / sd(y)
     } else {
       ord <- order(y, runif(60))
       target <- y
       share <- as.numeric(table(y)[y]) / 60
       weight <- mean(share) / share
     }
     foldid <- integer(60)
     foldid[ord] <- rep(sample.int(nfolds), length.out = 60)
     preds <- list(NULL, NULL)
     for (k in 1:nfolds) {
        train <- foldid != k
        for (j in 1:2) {
           fit <- handfit(s[[4]][j], object, 1, x[train, ], target[train], 
                          weight[train])
           pred <- direct(fit, object$opt.param, x[!(train), , drop = FALSE], 
                          known = y)
           if (family == "binomial") {pred <- pred[, ncol(pred), drop = FALSE]}
           if (k == 1) {preds[[j]] <- matrix(0, 60, ncol(pred))}
           preds[[j]][!(train), ] <- pred
        }
     }
     if (family != "gaussian") {target <- targets(y)}
     hand <- closedform(preds[[1]], preds[[2]], target, weight)
     label <- paste(family, nfolds)
     expect_equal(as.numeric(out$weights), hand, tolerance = 1e-3, 
                  label = label)
     expect_true(all(hand > 0.05), label = label)
     pred <- predict(object, newdata = dat$x, method = s[[4]], 
                     type = c("prob", "response")[1 + (family == "gaussian")])
     mix <- pred[[1]] * out$weights[1] + pred[[2]] * out$weights[2]
     if (family == "gaussian") {
       expect_equal(out$response[[3]], mix)
     } else {
       expect_equal(out$prob[[3]], mix, ignore_attr = TRUE)
     }
  }
})

test_that("enscpfa() evaluates ensembles for each split from cpfa()", {
  for (family in c("binomial", "multinomial", "gaussian")) {
     object <- replicated(family)
     methods <- ensmethods
     if (family == "gaussian") {methods <- regmethods}
     nmethod <- length(methods)
     out <- enscpfa(object, method = methods)
     models <- paste0("fac.", rep(1:2, each = nmethod), tolower(methods))
     expect_equal(rownames(out$measure), 
                  c(models, "fac.1ens", "fac.2ens", "fac.allens"))
     threshold <- 1:ncol(object$measure)
     expect_equal(out$measure[models, threshold, ], object$measure[models, , ])
     expect_equal(out$descriptive$mean, 
                  apply(out$measure, 1:2, mean, na.rm = TRUE))
     expect_equal(out$descriptive$sd, 
                  apply(out$measure, 1:2, sd, na.rm = TRUE))
     second <- nmethod + 1:nmethod
     for (i in 1:3) {
        known <- object$y[object$testIDs[[i]]]
        if (family == "gaussian") {
          hand <- rowMeans(out$response[[i]][, second])
          expect_equal(out$response[[i]]$fac.2ens, hand)
          expect_equal(out$measure["fac.2ens", "mse", i], 
                       mean((known - hand)^2))
          next
        }
        prob <- out$prob[[i]]
        hand <- Reduce("+", prob[second]) / nmethod
        expect_equal(prob$fac.2ens, hand)
        label <- aslabel(as.matrix(hand))
        expect_equal(out$response[[i]]$fac.2ens, label)
        expect_equal(out$measure["fac.2ens", "acc", i], 
                     mean(label == as.character(known)))
        level <- levels(object$y)
        expect_equal(out$measure["fac.2ens", 12:16, i], 
                     unlist(ppm(known, hand, level = level)))
     }
  }
})

test_that("weights from 'stack' are stored for each split", {
  for (family in c("binomial", "gaussian")) {
     object <- replicated(family)
     methods <- ensmethods
     if (family == "gaussian") {methods <- regmethods}
     run <- function() {
       set.seed(1)
       enscpfa(object, method = methods, weights = "stack", nfolds = 5)
     }
     out <- run()
     expect_equal(dim(out$weights), c(3, 2 * length(methods), 3))
     expect_equal(apply(out$weights, c(1, 3), sum), matrix(1, 3, 3), 
                  ignore_attr = TRUE)
     expect_true(all(out$weights >= 0))
     others <- grep("fac.2", colnames(out$weights))
     expect_true(all(out$weights["fac.1ens", others, ] == 0))
     expect_equal(run(), out)
  }
})

test_that("a matrix of weights can be supplied", {
  fit <- tuned()
  prob <- predict(fit$object, newdata = fit$newx, type = "prob", 
                  method = ensmethods)
  ensemble <- function(weights) {
    enscpfa(fit$object, newdata = fit$newx, method = ensmethods, 
            weights = weights)
  }
  weights <- matrix(0, 2, 8, dimnames = list(NULL, rev(names(prob))))
  weights[1, "fac.1svm"] <- 1
  weights[2, c("fac.1plr", "fac.2gbm")] <- c(0.25, 0.75)
  out <- ensemble(weights)
  expect_equal(out$prob$ens1, prob$fac.1svm)
  expect_equal(out$prob$ens2, 0.25 * prob$fac.1plr + 0.75 * prob$fac.2gbm)
  bad <- weights
  bad[1, 1] <- 0.5
  expect_error(ensemble(bad), "sum to 1")
  bad <- weights
  bad[2, 1:2] <- bad[2, 1:2] + c(-1, 1)
  expect_equal(sum(bad[2, ]), 1)
  expect_error(ensemble(bad), "0 or")
  bad[2, 1:2] <- NA
  expect_error(ensemble(bad), "0 or")
  single <- weights[2, , drop = FALSE]
  rownames(single) <- "my ensemble"
  out <- ensemble(single)
  expect_named(out$response, c(names(prob), "my ensemble"))
  expect_equal(out$weights, single[, names(prob), drop = FALSE])
  expect_equal(out$prob[["my ensemble"]], 
               0.25 * prob$fac.1plr + 0.75 * prob$fac.2gbm)
  expect_equal(ensemble(out$weights), out)
  for (name in list("fac.2gbm", "", NA)) {
     rownames(single) <- name
     expect_error(ensemble(single), "unique")
  }
  bad <- weights
  rownames(bad) <- c("a", "a")
  expect_error(ensemble(bad), "unique")
  rownames(bad) <- c("a", "fac.1plr")
  expect_error(ensemble(bad), "unique")
  expect_error(ensemble(weights[0, ]), "at least one row")
  expect_error(ensemble(weights[, -1]), "one column")
  expect_error(ensemble(cbind(weights, fac.1rf = 0)), "one column")
  expect_error(ensemble(1:8), "numeric matrix")
})

test_that("enscpfa() works with one new observation, methods, and z", {
  fit <- tuned("multinomial")
  one <- enscpfa(fit$object, newdata = subobs(fit$newx, 1), 
                 method = c("svm", "plr"))
  all <- enscpfa(fit$object, newdata = fit$newx, method = c("svm", "plr"))
  expect_equal(dim(one$prob$fac.2ens), c(1, 3))
  expect_equal(one$prob$fac.2ens[1, ], all$prob$fac.2ens[1, ])
  expect_named(one$response, c("fac.1plr", "fac.1svm", "fac.2plr", 
                               "fac.2svm", "fac.1ens", "fac.2ens", 
                               "fac.allens"))
  dat <- makedata("pca")
  z <- matrix(rnorm(60), dimnames = list(NULL, "age"))
  object <- tfit(dat$x, dat$y, "pca", method = c("PLR", "SVM"), z = z)
  out <- enscpfa(object, newdata = dat$x[1:5, ], newdata.z = z[1:5, , 
                                                               drop = FALSE])
  expect_length(out$prob$fac.2ens, 5)
  object <- splits(dat$x, dat$y, "pca", method = c("PLR", "SVM"), z = z)
  expect_equal(enscpfa(object)$measure[1:4, 1:11, ], object$measure)
  out <- quiet(enscpfa(object, weights = "stack", nfolds = 3))
  expect_equal(out$measure[1:4, 1:11, ], object$measure)
  object <- tfit(dat$x, dat$y, "pca", nfac = 1:2, method = c("PLR", "SVM"), 
                 z = z)
  out <- quiet(enscpfa(object, newdata = dat$x[1:5, ], weights = "stack", 
                       newdata.z = z[1:5, , drop = FALSE], nfolds = 3))
  expect_equal(rowSums(out$weights), rep(1, 3), ignore_attr = TRUE)
})

test_that("enscpfa() with one method combines numbers of components", {
  fit <- tuned()
  out <- enscpfa(fit$object, newdata = fit$newx, method = "PLR")
  expect_named(out$prob, c("fac.1plr", "fac.2plr", "fac.allens"))
  expect_equal(dimnames(out$weights), 
               list("fac.allens", c("fac.1plr", "fac.2plr")))
  expect_equal(out$prob$fac.allens, 
               (out$prob$fac.1plr + out$prob$fac.2plr) / 2)
})

test_that("enscpfa() leaves out undefined measures from the summary", {
  out <- enscpfa(withoutclass(aligned("multinomial")))
  expect_true(all(is.nan(out$measure[, c("tpr", "auc"), 1])))
  for (name in c("tpr", "auc")) {
     defined <- out$measure[, name, 2:3]
     expect_equal(out$descriptive$mean[, name], rowMeans(defined))
     expect_equal(out$descriptive$median[, name], rowMeans(defined))
     expect_equal(out$descriptive$sd[, name], apply(defined, 1, sd))
  }
})

test_that("enscpfa() uses 'threshold' for two classes only", {
  fit <- tuned()
  ensemble <- function(threshold) {
    out <- enscpfa(fit$object, newdata = fit$newx, method = ensmethods, 
                   threshold = threshold)
    return(data.frame(label = out$response$fac.2ens, prob = out$prob$fac.2ens))
  }
  out <- ensemble(0.8)
  expect_equal(out$label, (out$prob > 0.8) + 0)
  cutoff <- out$prob[5]
  out <- ensemble(cutoff)
  expect_equal(out$label, (out$prob > cutoff) + 0)
  expect_equal(out$label[5], 0)
  expect_true(all(ensemble(0)$label == 1))
  expect_true(all(ensemble(1)$label == 0))
  expect_error(ensemble(-0.1), "from 0 to 1")
  expect_error(ensemble(2), "from 0 to 1")
  expect_warning(enscpfa(tuned("gaussian")$object, threshold = 0.5), 
                 "'threshold' is ignored")
})

test_that("enscpfa() explains when a method cannot be fit within folds", {
  set.seed(4)
  x <- matrix(rnorm(240), 60)
  y <- factor(c(rep(0:1, length.out = 57), 2, 2, 2))
  object <- suppressWarnings(
              tfit(x, y, "pca", method = c("PLR", "SVM"), nfolds = 3, 
                   family = "multinomial", foldid = rep(1:3, 20)))
  expect_error(quiet(enscpfa(object, weights = "stack", nfolds = 2)), 
               "different value for 'nfolds'")
})

test_that("enscpfa() rejects invalid input", {
  object <- aligned()
  expect_error(enscpfa(1), "must be of class 'tunecpfa' or 'wrapcpfa'")
  expect_error(enscpfa(object, method = c("PLR", "LDA")), "is not valid")
  expect_error(enscpfa(object, method = character(0)), "at least one method")
  expect_error(enscpfa(replicated("gaussian"), method = c("PLR", "RDA")), 
               "not tuned")
  expect_error(enscpfa(object, weights = "best"), "should be one of")
  expect_error(enscpfa(object, weights = "stack", nfolds = 1), "2 or greater")
  expect_error(enscpfa(object, weights = "stack", nfolds = 43), "cannot be")
  expect_error(enscpfa(object, parallel = 1), "must be of class 'logical'")
  expect_warning(enscpfa(object, newdata = 1), "are ignored")
  object$priorweights <- NULL
  expect_error(enscpfa(object, weights = "stack"), "earlier version")
  dat <- makedata("pca")
  expect_error(enscpfa(tfit(dat$x, dat$y, "pca")), "at least two models")
})

test_that("stacking works if a constant fits the training data of a fold", {
  dat <- makedata("pca")
  y <- c(20, dat$scores[-1, 1])
  object <- tfit(dat$x, y, "pca", method = c("PLR", "SVM"), 
                 family = "gaussian", 
                 parameters = list(alpha = 0, gamma = 0.1, cost = 1, 
                                   epsilon = 2.5))
  out <- enscpfa(object, newdata = dat$x, weights = "stack", nfolds = 3)
  expect_equal(sum(out$weights), 1)
  expect_true(all(is.finite(as.matrix(out$response))))
  C.train <- object$train.weights[[1]]
  refit <- fithelper(2, 2, "gaussian", 0, object$opt.model, object$opt.param, 
                     list(C.train[-1, ]), (y[-1] - 3) / 2)
  expect_equal(refit[[1]][[2]]$tot.nSV, 0)
  out <- probhelper(2, 2, "gaussian", 0, refit, object$opt.param, 
                    list(C.train[1:7, ]), ycenter = 3, yscale = 2)
  expect_equal(out[[1]], matrix(mean(range(y[-1])), 7, 1))
})
