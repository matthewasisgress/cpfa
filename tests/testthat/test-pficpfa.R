modelorder <- 
  function(object, i, w) 
{
    nfac <- object$nfac[w]
    change <- object$changeorders[[w]]
    ord <- 1:nfac
    if (i %in% change[, 1]) {ord <- change[change[, 1] == i, -1]}
    return(c(order(ord), setdiff(1:ncol(object$predweights[[i]][[w]]), 1:nfac)))
}

handpfi <- 
  function(object, nshuffles, conditional = FALSE, parallel = FALSE, 
           forest = FALSE) 
{
    "%dorng%" <- doRNG::"%dorng%"
    methods <- object$method
    names(methods) <- tolower(methods)
    drops <- list()
    for (i in 1:3) {
       known <- object$y[object$testIDs[[i]]]
       for (w in seq_along(object$nfac)) {
          nfac <- object$nfac[w]
          x <- object$predweights[[i]][[w]]
          back <- modelorder(object, i, w)
          measures <- function(features) {
            pred <- lapply(methods, directone, object = object, i = i, w = w, 
                           x = features, ord = back)
            if (is.numeric(known)) {
              return(as.matrix(rpm.all(as.data.frame(pred), known)))
            }
            label <- as.data.frame(lapply(pred, aslabel))
            return(as.matrix(cpm.all(label, as.numeric(known) - 1, 
                                     level = levels(known))$cpms))
          }
          full <- measures(x)
          for (j in 1:ncol(x)) {
             fitted <- rep(0, nrow(x))
             if (forest == TRUE) {
               fit <- randomForest::randomForest(x[, -j, drop = FALSE], x[, j], 
                                                 ntree = 3, nodesize = 2)
               fitted <- ifelse(is.na(fit$predicted), mean(x[, j]), 
                                fit$predicted)
             } else if ((conditional == TRUE) && (ncol(x) > 1)) {
               others <- scale(x[, -j, drop = FALSE], scale = FALSE)
               penalty <- diag(0.01, ncol(others))
               beta <- qr.solve(rbind(others, penalty), 
                                c(x[, j] - mean(x[, j]), rep(0, ncol(others))))
               fitted <- mean(x[, j]) + others %*% beta
             }
             if (parallel == TRUE) {
               loop <- foreach::foreach(s = 1:nshuffles)
               allids <- loop %dorng% sample.int(nrow(x))
             }
             changes <- array(NA, c(dim(full), nshuffles))
             for (s in 1:nshuffles) {
                shuffled <- x
                if (parallel == TRUE) {
                  ids <- allids[[s]]
                } else {
                  ids <- sample.int(nrow(x))
                }
                shuffled[, j] <- fitted + (x[, j] - fitted)[ids]
                changes[, , s] <- full - measures(shuffled)
             }
             average <- apply(changes, 1:2, mean, na.rm = TRUE)
             name <- paste(nfac, j)
             drops[[name]] <- c(drops[[name]], list(average))
          }
       }
    }
    return(drops)
}

comparepfi <- 
  function(object, conditional = FALSE, parallel = FALSE, forest = FALSE) 
{
    type <- c("marginal", "conditional")[1 + conditional]
    model <- c("ridge", "rf")[1 + forest]
    force(object)
    foreach::registerDoSEQ()
    local_mocked_bindings(clusterSetRNGStream = function(...) NULL, 
                          registerDoParallel = function(...) NULL, 
                          .package = "cpfa")
    set.seed(7)
    if (conditional == TRUE) {
      out <- pficpfa(object, nshuffles = 3, type = type, parallel = parallel, 
                     cl = "none", conditional.model = model, ntree = 3, 
                     nodesize = 2)
    } else {
      expect_no_warning(
        out <- pficpfa(object, nshuffles = 3, parallel = parallel, cl = "none"))
    }
    set.seed(7)
    hand <- handpfi(object, 3, conditional, parallel, forest)
    for (name in names(hand)) {
       id <- as.numeric(strsplit(name, " ")[[1]])
       rows <- out[(out$nfac == id[1]) & (out$feature == id[2]), ]
       values <- sapply(hand[[name]], as.numeric)
       expect_equal(rows$mean, rowMeans(values, na.rm = TRUE), label = name)
       expect_equal(rows$median, apply(values, 1, median, na.rm = TRUE))
       expect_equal(rows$sd, apply(values, 1, sd, na.rm = TRUE))
       expect_equal(rows$nvalid, rowSums(!(is.na(values))))
       expect_equal(rows$n, rep(3, nrow(rows)))
    }
    return(out)
}

test_that("repsums() summarizes matrices with missing values", {
  mats <- list(matrix(1:4, 2, dimnames = list(c("a", "b"), c("x", "y"))), 
               matrix(c(3, NA, 5, 8), 2), matrix(c(8, 6, 7, NaN), 2))
  out <- repsums(mats)
  expect_equal(out$mean, matrix(c(4, 4, 5, 6), 2, 
                                dimnames = dimnames(mats[[1]])))
  expect_equal(out$median, matrix(c(3, 4, 5, 6), 2), ignore_attr = TRUE)
  expect_equal(out$sd, ignore_attr = TRUE, 
               matrix(c(sd(c(1, 3, 8)), sd(c(2, 6)), 2, sd(c(4, 8))), 2))
  expect_equal(out$nvalid, matrix(c(3, 2, 3, 2), 2), ignore_attr = TRUE)
  expect_equal(out$n, 3)
  out <- repsums(list(c(a = 1, b = 2), c(a = 3, b = 6)))
  expect_equal(out$mean, c(a = 2, b = 4))
})

test_that("a probability that equals the threshold belongs to class 0", {
  fit <- tuned()
  object <- fit$object
  prob <- predict(object, newdata = fit$newx, type = "prob")
  x <- predict(object, newdata = fit$newx, type = "classify.weights")
  for (k in 1:12) {
     w <- 1 + (k > 6)
     cutoff <- prob[[k]][5]
     hand <- as.numeric(prob[[k]] > cutoff)
     expect_equal(hand[5], 0)
     label <- predict(object, newdata = fit$newx, type = "response", 
                      threshold = cutoff)
     expect_equal(label[[k]], hand, label = names(prob)[k])
     label <- imphelper(w, as.character(1:6), object$opt.model, 
                        as.matrix(x[[w]]), 1:2, cutoff, 15, "binomial", fit$y, 
                        fit$y, fit$newy, object$opt.param, 
                        object$train.weights[[w]], 
                        frac = object$priorweights$frac)
     expect_equal(label[, k - 6 * (w - 1)], hand, label = names(prob)[k])
  }
})

test_that("pficpfa() works for output without weights for the classes", {
  dat <- makedata()
  object <- splits(dat$x, dat$y, method = c("PLR", "SVM"), align = TRUE, 
                   prior = c(0.85, 0.15))
  importance <- function(change) {
    set.seed(1)
    return(pficpfa(change(object), nshuffles = 2))
  }
  now <- importance(identity)
  older <- importance(function(x) {
             x$priorweights <- NULL
             return(x)})
  equal <- importance(function(x) {
             x$priorweights <- lapply(x$priorweights, function(p) {
                                 p$frac[] <- 1
                                 return(p)})
             return(x)})
  expect_equal(older, equal)
  expect_equal(older[older$method == "PLR", ], now[now$method == "PLR", ])
  expect_false(isTRUE(all.equal(older$mean, now$mean)))
})

test_that("importance is close to its expected value for a linear model", {
  skip_on_cran()
  dat <- makedata()
  z <- matrix(dat$scores[, 1] + rnorm(60, sd = 0.5))
  object <- splits(dat$x, dat$ynum, nfac = 2, family = "gaussian", z = z, 
                   align = TRUE)
  hand <- list(marginal = matrix(0, 3, 3), conditional = matrix(0, 3, 3))
  for (i in 1:3) {
     known <- dat$ynum[object$testIDs[[i]]]
     x <- object$predweights[[i]][[1]]
     back <- modelorder(object, i, 1)
     pred <- directone(object, i, 1, "PLR", x[, back])
     error <- known - pred
     for (j in 1:3) {
        added <- x
        added[, j] <- x[, j] + 1
        slope <- directone(object, i, 1, "PLR", added[, back])[1] - pred[1]
        parts <- list(marginal = x[, j] - mean(x[, j]), 
                      conditional = resid(lm(x[, j] ~ x[, -j])))
        for (type in names(parts)) {
           part <- parts[[type]]
           hand[[type]][i, j] <- 2 * slope * mean(error * part) + 
                                   2 * slope^2 * mean(part^2)
        }
     }
  }
  for (type in names(hand)) {
     set.seed(1)
     out <- pficpfa(object, nshuffles = 60, type = type)
     expect_equal(-out$mean[out$metric == "mse"], colMeans(hand[[type]]), 
                  tolerance = 0.05, label = type)
  }
  best <- sapply(hand, function(h) max(colMeans(h)))
  expect_gt(best[["marginal"]], 2 * best[["conditional"]])
})

test_that("importance is close to its expected value for one feature", {
  skip_on_cran()
  for (family in c("binomial", "multinomial")) {
     dat <- makedata(nclass = 2 + (family == "multinomial"))
     object <- splits(dat$x, dat$y, nfac = 1, family = family, align = TRUE, 
                      method = c("PLR", "SVM", "RDA", "GBM"))
     hand <- sapply(1:3, function(i) {
               known <- dat$y[object$testIDs[[i]]]
               sapply(directall(object, i), function(prob) {
                 label <- factor(aslabel(prob), levels = levels(known))
                 return(mean(label == known) - 
                          sum(table(known) * table(label)) / 18^2)
               })})
     set.seed(1)
     out <- pficpfa(object, nshuffles = 60)
     drops <- out$mean[out$metric == "acc"]
     expect_true(all(abs(drops - rowMeans(hand)) < 0.03), label = family)
     expect_true(all(rowMeans(hand) > 0.1), label = family)
  }
})

test_that("pficpfa() is correct for classification", {
  out <- comparepfi(aligned())
  expect_named(out, c("nfac", "feature", "method", "metric", "mean", 
                      "median", "sd", "n", "nvalid"))
  expect_equal(nrow(out), 3 * 2 * 11)
  comparepfi(aligned("multinomial"))
  for (nclass in 2:3) {
     dat <- makedata(nclass = nclass)
     comparepfi(splits(dat$x, dat$y, method = c("NN", "RDA", "GBM"), nfac = 2, 
                       family = c("binomial", "multinomial")[nclass - 1], 
                       align = TRUE))
  }
})

test_that("pficpfa() is correct for regression", {
  out <- comparepfi(replicated("gaussian"))
  expect_equal(unique(out$method), regmethods)
  expect_equal(unique(out$metric), 
               c("mse", "rmse", "mae", "mdae", "rsq", "cor"))
  dat <- makedata()
  object <- splits(dat$x, dat$ynum, method = c("PLR", "SVM"), nfolds = 2, 
                   family = "gaussian", align = TRUE)
  different <- sapply(object$opt.tune, function(p) diff(p$lambda) != 0)
  expect_true(all(different))
  comparepfi(object)
})

test_that("pficpfa() is correct when components were reordered", {
  skip_on_cran()
  for (model in c("parafac", "parafac2")) {
     orders <- reordered("binomial", model)$changeorders[[1]][, -1]
     expect_true(any(apply(orders, 1, function(ord) {
                       return(any(order(ord) != ord))})))
     comparepfi(reordered("binomial", model))
  }
  comparepfi(reordered("multinomial"))
  comparepfi(reordered("gaussian"), conditional = TRUE)
  dat <- makeequal()
  object <- splits(dat$x, dat$y, nfac = 3, method = "RDA", align = TRUE)
  orders <- object$changeorders[[1]][, -1]
  expect_true(any(orders != rep(1:3, each = nrow(orders))))
  comparepfi(object)
  object <- aligned()
  i <- object$changeorders$nfac2[1, 1]
  expect_equal(object$changeorders$nfac2[1, ], c(i, 1, 2))
  object$changeorders$nfac2[1, ] <- c(i, 2, 1)
  object$predweights[[i]][[2]] <- object$predweights[[i]][[2]][, 2:1]
  object$train.weights$Classtrain.weights[[i]][[2]] <- 
    object$train.weights$Classtrain.weights[[i]][[2]][, 2:1]
  comparepfi(object)
})

test_that("pficpfa() leaves out shuffles for which a measure is undefined", {
  dat <- makeequal()
  object <- splits(dat$x, dat$y, nfac = 3, ratio = 0.95, align = TRUE)
  expect_equal(lengths(object$testIDs), rep(3, 3))
  comparepfi(object)
  defined <- NULL
  original <- cpm.all
  local_mocked_bindings(cpm.all = function(...) {
    result <- original(...)
    defined <<- c(defined, !(is.na(result$cpms$npv)))
    return(result)}, .package = "cpfa")
  set.seed(7)
  pficpfa(object, nshuffles = 3)
  defined <- matrix(defined, 10)
  counts <- colSums(array(defined[-1, ], c(3, 3, 3)))
  expect_true(any(counts[, defined[1, ]] %in% 1:2))
})

test_that("pficpfa() works if splits have different numbers of observations", {
  object <- aligned()
  keep <- list(1:18, 1:12, 3:18)
  for (i in 1:3) {
     object$testIDs[[i]] <- object$testIDs[[i]][keep[[i]]]
     object$predweights[[i]] <- lapply(object$predweights[[i]], function(m) {
                                  return(m[keep[[i]], , drop = FALSE])})
  }
  expect_true(all(is.finite(comparepfi(object)$mean)))
})

test_that("importance is marginal for a model with one feature", {
  object <- splits(makedata()$x, makedata()$y, nfac = 1, align = TRUE)
  set.seed(3)
  expect_warning(out <- pficpfa(object, nshuffles = 3, type = "conditional"), 
                 "marginal\\s+feature importance was calculated")
  set.seed(3)
  expect_equal(out, pficpfa(object, nshuffles = 3))
})

test_that("pficpfa() is correct when code for parallel computing is used", {
  skip_on_cran()
  suppressWarnings(
    comparepfi(aligned(), conditional = TRUE, parallel = TRUE))
  comparepfi(aligned("multinomial"), parallel = TRUE)
  comparepfi(withoutclass(aligned("multinomial")), parallel = TRUE)
  comparepfi(aligned("gaussian", z = TRUE), conditional = TRUE, 
             parallel = TRUE)
  comparepfi(reordered("gaussian"), parallel = TRUE)
})

test_that("pficpfa() uses all classes when a split lacks one (bug 3)", {
  out <- comparepfi(withoutclass(aligned("multinomial")))
  expect_equal(unique(out$nvalid[out$metric == "tpr"]), 2)
})

test_that("pficpfa() accepts an abbreviated or missing family (bug 11)", {
  object <- aligned()
  set.seed(1)
  hand <- pficpfa(object, nshuffles = 2)
  for (family in list("bin", c("binomial", "multinomial"))) {
     object$family <- family
     set.seed(1)
     expect_equal(pficpfa(object, nshuffles = 2), hand)
  }
})

test_that("pficpfa() works for features from 'z' that have names (bug 10)", {
  dat <- makedata()
  z <- matrix(rnorm(60), dimnames = list(NULL, "age"))
  object <- splits(dat$x, dat$y, method = c("RF", "GBM"), z = z, 
                   align = TRUE)
  set.seed(1)
  out <- pficpfa(object, nshuffles = 5)
  accuracy <- out[out$metric == "acc", ]
  expect_equal(nrow(accuracy), (2 + 3) * 2)
  last <- (accuracy$feature == accuracy$nfac + 1)
  expect_lt(max(abs(accuracy$mean[last])), max(accuracy$mean[!(last)]))
})

test_that("pficpfa() works with one test observation (bug 12)", {
  for (family in c("binomial", "multinomial", "gaussian")) {
     dat <- makedata(nobs = 30, nclass = 2 + (family == "multinomial"))
     y <- dat$y
     methods <- allmethods
     if (family == "gaussian") {
       y <- dat$ynum
       methods <- regmethods
     }
     object <- splits(dat$x, y, nfac = 2, ratio = 0.95, family = family, 
                      method = methods, align = TRUE)
     expect_length(object$testIDs[[1]], 1)
     out <- pficpfa(object, nshuffles = 1)
     if (family == "gaussian") {metric <- "mse"} else {metric <- "err"}
     expect_true(all(out$mean[out$metric == metric] == 0))
  }
})

test_that("pficpfa() is correct for conditional importance", {
  expect_warning(comparepfi(aligned(), conditional = TRUE), 
                 "only one feature")
  object <- aligned("gaussian", z = TRUE)
  expect_no_warning(out <- comparepfi(object, conditional = TRUE))
  expect_equal(unique(out$feature[out$nfac == 2]), 1:3)
})

test_that("conditional importance works for features with large values", {
  dat <- makedata()
  out <- lapply(c(1, 1e10), function(unit) {
           set.seed(3)
           income <- matrix(rnorm(60, 5)) * unit
           object <- splits(dat$x, dat$y, nfac = 2, method = "RF", nrep = 2, 
                            z = income, seeds = 1:2, align = TRUE, 
                            compscale = FALSE)
           set.seed(4)
           return(quiet(pficpfa(object, nshuffles = 2, type = "conditional")))})
  expect_equal(out[[2]], out[[1]])
})

test_that("a component related to the response is more important", {
  skip_on_cran()
  for (family in c("binomial", "multinomial", "gaussian")) {
     object <- replicated(family)
     target <- object$targetmod[2]
     x <- object$train.weights$Classtrain.weights[[target]][[2]]
     y <- as.numeric(object$y[object$trainIDs[[target]]])
     best <- which.max(abs(cor(x, y)))
     set.seed(1)
     out <- pficpfa(object, nshuffles = 5)
     if (family == "gaussian") {metric <- "rsq"} else {metric <- "acc"}
     out <- out[(out$nfac == 2) & (out$metric == metric), ]
     expect_equal(nrow(out), 2 * length(object$method))
     high <- out$mean[out$feature == best]
     expect_true(all(high > out$mean[out$feature != best] + 0.1), 
                 label = family)
  }
})

test_that("pficpfa() can use random forest for conditional importance", {
  set.seed(1)
  out <- comparepfi(aligned("gaussian", z = TRUE), conditional = TRUE, 
                    forest = TRUE)
  expect_equal(nrow(out), (2 + 3) * 2 * 6)
  expect_true(all(is.finite(out$mean)))
  out <- pficpfa(aligned("gaussian", z = TRUE), nshuffles = 1, ntree = 1, 
                 nodesize = 1, type = "conditional", conditional.model = "rf")
  expect_true(all(is.finite(out$mean)))
})

test_that("'safealign' leaves out replications with poor alignment", {
  object <- aligned()
  object$tccb$nfac2[1, 2] <- 0.2
  set.seed(1)
  out <- pficpfa(object, nshuffles = 2)
  expect_equal(unique(out$n), 3)
  expect_no_warning(out <- pficpfa(object, nshuffles = 2, safealign = TRUE))
  expect_equal(unique(out$n[out$nfac == 2]), 2)
  expect_equal(unique(out$n[out$nfac == 1]), 3)
  out <- pficpfa(object, nshuffles = 2, safealign = TRUE, 
                 safealign.stat = "mean", safealign.threshold = 0.5)
  expect_equal(unique(out$n[out$nfac == 2]), 3)
  for (name in c("mean", "median")) {
     out <- pficpfa(object, nshuffles = 2, safealign = TRUE, 
                    safealign.stat = name, safealign.threshold = 0.7)
     expect_equal(unique(out$n[out$nfac == 2]), 2)
  }
  object$tccb$nfac2[, 2] <- 0.2
  expect_warning(out <- pficpfa(object, nshuffles = 2, safealign = TRUE), 
                 "no useable replication for .* with 2 components")
  expect_equal(unique(out$nfac), 1)
  object <- splits(makedata()$x, makedata()$y, nfac = 2, align = TRUE)
  object$tccb$nfac2[, 2] <- 0.2
  expect_error(pficpfa(object, safealign = TRUE), "for any component model")
  object <- splits(makedata()$x, makedata()$y, nrep = 2, align = TRUE)
  object$tccb$nfac2[, 2:3] <- 0.95
  out <- pficpfa(object, nshuffles = 2, safealign = TRUE)
  expect_equal(unique(out$n), 2)
})

test_that("pficpfa() uses the default values listed in the help file", {
  values <- list(nshuffles = 10, ridge.lambda = 1e-4, ntree = 500, 
                 nodesize = 5, safealign = FALSE, safealign.threshold = 0.9, 
                 parallel = FALSE)
  expect_equal(as.list(formals(pficpfa)[names(values)]), values)
})

test_that("pficpfa() rejects invalid input", {
  object <- aligned()
  expect_error(pficpfa(1), "must be of class 'wrapcpfa'")
  expect_error(pficpfa(replicated("binomial", "pca")), "only be used for")
  other <- object
  other$aligned <- FALSE
  expect_error(pficpfa(other), "'aligned = FALSE'")
  bad <- list(
    list("integer greater than 0", nshuffles = 0),
    list("integer greater than 0", nshuffles = 2.5),
    list("'nshuffles' must be of class 'numeric'", nshuffles = "5"),
    list("should be one of", type = "joint"),
    list("should be one of", type = "conditional", conditional.model = "nn"),
    list("positive number", type = "conditional", ridge.lambda = 0),
    list("'ntree' must be", type = "conditional", conditional.model = "rf",
         ntree = 0),
    list("'nodesize' must be", type = "conditional", 
         conditional.model = "rf", nodesize = 1.5),
    list("between 0 and 1", safealign.threshold = 1),
    list("between 0 and 1", safealign.threshold = 0),
    list("'safealign' must be of class", safealign = "yes"),
    list("'parallel' must be of class", parallel = 1))
  for (arg in bad) {
     expect_error(do.call(pficpfa, c(list(object = object), arg[-1])), 
                  arg[[1]], label = arg[[1]])
  }
})